#!/usr/bin/env python3
"""After AF3 finishes one prediction: write a plain-language report, a PAE image and the scores.

    python postprocess.py --out RESULTS_DIR --name NAME [--tier TIER]

Runs inside the AF3 container (needs numpy). Writes
    RESULTS_DIR/NAME/report.txt           scores per chain / chain pair, with a short interpretation
    RESULTS_DIR/NAME/pae.png              predicted aligned error of the top model
    RESULTS_DIR/best_models/NAME.cif      copy of the top-ranked model
    RESULTS_DIR/_pipeline/metrics/NAME.json   machine-readable scores (used by summary.csv)
The last line printed is a one-line score summary (shown by `af3 status`).
"""
import argparse
import csv
import datetime
import os
import shutil
import struct
import sys
import zlib

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from af3fasta.common import BEST_DIR, PIPELINE_DIR, read_json, write_json_atomic  # noqa: E402

PAE_MAX = 30.0  # Angstrom; colour scale saturates here


def write_png(path, rgb):
    """Minimal PNG writer (no matplotlib in the AF3 image). rgb: uint8 array HxWx3."""
    h, w, _ = rgb.shape
    raw = b''.join(b'\x00' + rgb[y].tobytes() for y in range(h))

    def chunk(tag, data):
        return struct.pack('>I', len(data)) + tag + data + struct.pack('>I', zlib.crc32(tag + data) & 0xffffffff)

    with open(path, 'wb') as f:
        f.write(b'\x89PNG\r\n\x1a\n' + chunk(b'IHDR', struct.pack('>IIBBBBB', w, h, 8, 2, 0, 0, 0))
                + chunk(b'IDAT', zlib.compress(raw, 6)) + chunk(b'IEND', b''))


def pae_colours(x):
    """0 A -> dark green, PAE_MAX A or more -> white (AlphaFold DB style)."""
    f = np.clip(x / PAE_MAX, 0.0, 1.0)[..., None]
    green, white = np.array([0, 90, 0], float), np.array([255, 255, 255], float)
    return (green + f * (white - green)).astype(np.uint8)


def pae_image(pae, token_chain_ids, path):
    n = pae.shape[0]
    if n < 600:                                   # enlarge small matrices
        k = int(np.ceil(600.0 / n))
        img = np.repeat(np.repeat(pae, k, 0), k, 1)
        scale = float(k)
    elif n > 1500:                                # shrink very large ones (block average)
        k = int(np.ceil(n / 1500.0))
        m = int(np.ceil(n / float(k))) * k
        padded = np.full((m, m), np.nan, np.float32)
        padded[:n, :n] = pae
        img = np.nanmean(padded.reshape(m // k, k, m // k, k), axis=(1, 3))
        scale = 1.0 / k
    else:
        img, scale = pae, 1.0
    rgb = pae_colours(img)
    size = rgb.shape[0]
    # black lines between chains
    for i in range(1, n):
        if token_chain_ids[i] != token_chain_ids[i - 1]:
            p = min(size - 1, int(round(i * scale)))
            rgb[p, :, :] = 0
            rgb[:, p, :] = 0
    # colour bar on the right: top = 0 A, bottom = PAE_MAX A, ticks every 5 A
    bar = pae_colours(np.repeat(np.linspace(0, PAE_MAX, size)[:, None], 24, 1))
    for a in range(0, int(PAE_MAX) + 1, 5):
        bar[min(size - 1, int(a / PAE_MAX * (size - 1))), :8] = 0
    gap = np.full((size, 12, 3), 255, np.uint8)
    write_png(path, np.concatenate([rgb, gap, bar], axis=1))


def fmt(x, nd=2):
    """Number for the report; AF3 leaves some per-chain scores empty (None), e.g. for single ions."""
    return '-' if x is None else '{:.{}f}'.format(x, nd)


def verdict(ptm, iptm, mean_plddt):
    lines = []
    if ptm is not None:
        lines.append('Overall fold: ' + ('likely correct (pTM > 0.5).' if ptm > 0.5 else
                                         'uncertain (pTM <= 0.5); treat the model with caution.'))
    if iptm is not None:
        if iptm > 0.8:
            lines.append('Interfaces: high confidence in how the parts fit together (ipTM > 0.8).')
        elif iptm >= 0.6:
            lines.append('Interfaces: grey zone (ipTM 0.6-0.8): the arrangement may or may not be right.')
        else:
            lines.append('Interfaces: low confidence (ipTM < 0.6): the predicted arrangement is probably not '
                         'reliable. This does not prove that the molecules do not bind.')
    if mean_plddt is not None and mean_plddt < 50:
        lines.append('Low pLDDT overall: much of this structure is predicted as disordered or unknown.')
    return lines


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--name', required=True)
    ap.add_argument('--tier', default='')
    args = ap.parse_args()

    d = os.path.join(args.out, args.name)
    pipe = os.path.join(args.out, PIPELINE_DIR)
    state = read_json(os.path.join(pipe, 'state', args.name + '.json'), {}) or {}
    summ = read_json(os.path.join(d, args.name + '_summary_confidences.json'))
    conf = read_json(os.path.join(d, args.name + '_confidences.json'))
    if summ is None or conf is None:
        raise SystemExit('AF3 confidence files not found in ' + d)

    token_chain = conf['token_chain_ids']
    chain_order = list(dict.fromkeys(token_chain))
    atom_chain = np.asarray(conf['atom_chain_ids'])
    atom_plddt = np.asarray(conf['atom_plddts'], dtype=float)
    chain_plddt = {c: float(atom_plddt[atom_chain == c].mean()) for c in chain_order}
    mean_plddt = float(atom_plddt.mean())
    chain_ptm = dict(zip(chain_order, summ.get('chain_ptm') or []))
    pair = summ.get('chain_pair_iptm') or []
    chain_pair_iptm = {'{}-{}'.format(a, b): pair[i][j]
                       for i, a in enumerate(chain_order) for j, b in enumerate(chain_order)
                       if i < j and i < len(pair) and j < len(pair[i])}

    # chain id -> description from the submission record
    info = {}
    for c in state.get('chains', []):
        for cid in c['ids']:
            info[cid] = (c['kind'], c['describe'])

    pae_image(np.asarray(conf['pae'], dtype=np.float32), token_chain, os.path.join(d, 'pae.png'))

    best_dir = os.path.join(args.out, BEST_DIR)
    os.makedirs(best_dir, exist_ok=True)
    shutil.copyfile(os.path.join(d, args.name + '_model.cif'), os.path.join(best_dir, args.name + '.cif'))

    with open(os.path.join(d, args.name + '_ranking_scores.csv')) as f:
        n_models = sum(1 for _ in csv.DictReader(f))
    ptm, iptm = summ.get('ptm'), summ.get('iptm')
    finished = datetime.datetime.now().strftime('%Y-%m-%d %H:%M')

    # ---- report.txt
    L = ['AlphaFold 3 prediction: ' + args.name,
         'Finished {}  ({} models: {} seed(s) x {} samples; GPU tier {})'.format(
             finished, n_models, state.get('seeds', '?'), state.get('samples', '?'), args.tier or '?'),
         '', 'Top-ranked model: ../best_models/{0}.cif  (same as {0}_model.cif here)'.format(args.name), '',
         'Overall:  ranking score {}   pTM {}   ipTM {}   mean pLDDT {:.1f}   clashes: {}   disordered fraction {}'
         .format(summ.get('ranking_score'), ptm, iptm if iptm is not None else '-', mean_plddt,
                 'YES - do not trust' if summ.get('has_clash') else 'no', summ.get('fraction_disordered')),
         '']
    L += ['  ' + v for v in verdict(ptm, iptm if len(chain_order) > 1 else None, mean_plddt)]
    L += ['', 'Per chain:', '  {:<6} {:<10} {:<8} {}'.format('chain', 'pLDDT', 'pTM', 'what')]
    for c in chain_order:
        L.append('  {:<6} {:<10} {:<8} {}'.format(c, fmt(chain_plddt[c], 1), fmt(chain_ptm.get(c)),
                                                 info.get(c, ('', ''))[1]))
    if len(chain_order) > 1:
        L += ['', 'Chain-pair ipTM (how confident AF3 is about each pair\'s relative position):']
        L.append('        ' + ''.join('{:>6}'.format(c) for c in chain_order))
        for i, a in enumerate(chain_order):
            row = ''.join('{:>6}'.format('-' if i == j else fmt(pair[i][j])) for j in range(len(chain_order)))
            L.append('  {:<6}{}'.format(a, row))
    L += ['',
          'How to read this:',
          '  pLDDT (0-100, per atom, stored in the B-factor column of the .cif): >90 very high, 70-90 confident,',
          '        50-70 low, <50 very low (often disordered regions).',
          '  pTM   (0-1): confidence in the overall fold; > 0.5 suggests it is close to the true structure.',
          '        A chain\'s own pTM means little for very short chains (peptides, short DNA) and ions.',
          '  ipTM  (0-1): confidence in how chains sit relative to each other; > 0.8 confident,',
          '        0.6-0.8 grey zone, < 0.6 probably wrong. Less reliable for very small molecules/peptides.',
          '  pae.png: expected position error between every pair of residues (row = aligned on, column =',
          '        scored). Dark green = low error (well-defined relative position), white = 30 A or more.',
          '        Black lines separate chains (in the order of the table above). Bar on the right: 0 A (top)',
          '        to 30 A (bottom), ticks every 5 A. Green blocks OFF the diagonal = confident interface.',
          '  All models of this prediction are in the seed-*_sample-* folders; ranking in *_ranking_scores.csv.',
          '  AF3 outputs are for non-commercial use, see TERMS_OF_USE.md in this folder.']
    with open(os.path.join(d, 'report.txt'), 'w') as f:
        f.write('\n'.join(L) + '\n')

    # ---- metrics json (summary.csv, af3 status)
    write_json_atomic(os.path.join(pipe, 'metrics', args.name + '.json'), {
        'name': args.name, 'input_hash': state.get('input_hash'), 'finished': finished, 'tier': args.tier,
        'tokens': state.get('tokens'), 'seeds': state.get('seeds'), 'samples': state.get('samples'),
        'n_models': n_models, 'ranking_score': summ.get('ranking_score'), 'ptm': ptm, 'iptm': iptm,
        'mean_plddt': round(mean_plddt, 2), 'has_clash': summ.get('has_clash'),
        'fraction_disordered': summ.get('fraction_disordered'),
        'chain_ptm': chain_ptm, 'chain_mean_plddt': {k: round(v, 2) for k, v in chain_plddt.items()},
        'chain_pair_iptm': chain_pair_iptm,
        'chains': [info.get(c, ('', c))[1] for c in chain_order],
        'model': os.path.join(BEST_DIR, args.name + '.cif')})

    print('ranking {} | pTM {} | ipTM {} | mean pLDDT {:.0f}'.format(
        summ.get('ranking_score'), ptm, iptm if iptm is not None else '-', mean_plddt))


if __name__ == '__main__':
    main()
