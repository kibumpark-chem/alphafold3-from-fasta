"""`af3 status`, `af3 cancel`, `af3 summary`, `af3 import-msa`: everything after submission."""
import csv
import glob
import os
import sys
import time

from af3fasta import slurm
from af3fasta.common import BEST_DIR, read_json
from af3fasta.layout import Layout

HOW_TO_READ = """How to read your AlphaFold 3 results
=====================================

summary.csv / SUMMARY.txt   one line per prediction, best first (open summary.csv in Excel).
best_models/NAME.cif        the top-ranked model of each prediction. Open it in ChimeraX, PyMOL or
                            Mol* (https://molstar.org/viewer). Confidence (pLDDT) is stored in the
                            B-factor column; ChimeraX colours it with:  color bfactor palette alphafold
NAME/report.txt             scores per chain and per chain pair, with a short interpretation.
NAME/pae.png                predicted aligned error of the top model (see below).
NAME/                       everything AlphaFold 3 wrote: all models (seed-*_sample-*), full scores.

The scores (all from AlphaFold 3 itself)
  pLDDT  0-100, per residue/atom. >90 very high, 70-90 confident, 50-70 low,
         <50 very low; long stretches below 50 are usually disordered regions.
  pTM    0-1, confidence in the overall fold. Above 0.5: the overall fold is probably right.
         The per-chain pTM of very short chains (peptides, short DNA) and of ions means little.
  ipTM   0-1, complexes only: confidence in how the chains are placed relative to each other.
         >0.8 confident; 0.6-0.8 grey zone (could be right or wrong); <0.6 probably wrong.
         Values for very small partners (ions, small ligands, short peptides) are less reliable.
  chain_pair_iptm   the same, for every pair of chains (e.g. A-B: protein A with protein B).
  ranking_score     what AF3 uses to choose the top model: 0.8 ipTM + 0.2 pTM + 0.5 disorder - 100 clash.
  has_clash = 1     severe steric clashes: do not trust that model.
  PAE (pae.png)     expected error (Angstrom) in the position of residue j when the model is
                    superimposed on residue i. Dark green = small error, white = 30 A or more.
                    Green blocks between two chains = AF3 is confident about that interface.

Keep in mind
  * A confident prediction is a hypothesis, not an experimental result.
  * A low ipTM does not prove that two proteins do not interact (AF3 misses some real complexes,
    especially transient ones or those needing partners/modifications that were not included).
  * Disordered regions can look like long loops or spaghetti; low pLDDT tells you to ignore them.
  * AlphaFold 3 outputs may only be used non-commercially (TERMS_OF_USE.md in every folder).
"""

ORDER = {'FAILED': 0, 'STOPPED': 1, 'RUNNING': 2, 'WAITING': 3, 'DONE': 4, 'CANCELLED': 5}


def _ago(epoch):
    return time.strftime('%m-%d %H:%M', time.localtime(epoch)) if epoch else ''


def _fmt(x, nd=2):
    return '-' if x is None else ('{:.%df}' % nd).format(x) if isinstance(x, float) else str(x)


def prediction_state(lay, name, live, ended):
    """(STATUS, details) for one prediction, from files + the Slurm queue."""
    met = lay.read_metrics(name)
    if met:
        return 'DONE', 'ranking {}  pTM {}  ipTM {}  pLDDT {}  -> {}/{}.cif'.format(
            _fmt(met.get('ranking_score')), _fmt(met.get('ptm')), _fmt(met.get('iptm')),
            _fmt(met.get('mean_plddt'), 0), BEST_DIR, name)
    st = lay.read_state(name) or {}
    status = lay.read_status(name) or ('QUEUED', 0, '')
    job = st.get('gpu_job')
    j = live.get(job)
    if j:
        if j['state'] == 'RUNNING':
            if status[0] == 'RUNNING':
                return 'RUNNING', 'on GPU since {} (tier {}, job {})'.format(_ago(status[1]), st.get('tier'), job)
            return 'WAITING', 'next in GPU job {} (running another prediction first)'.format(job)
        keys = st.get('msa_keys', [])
        done = sum(1 for k in keys if lay.msa_done(k))
        if done < len(keys):
            running = sum(1 for k, mj in st.get('msa_jobs', {}).items()
                          if live.get(mj, {}).get('state') == 'RUNNING')
            return 'WAITING', 'MSA search: {}/{} chain(s) done, {} running now (CPU)'.format(
                done, len(keys), running)
        if status[0] == 'QUEUED' and 'resubmitted' in status[2]:
            return 'WAITING', status[2]
        if 'Dependency' in j['reason']:
            return 'WAITING', 'MSAs ready; GPU job {} still waits for the MSA search of another ' \
                              'prediction it also runs'.format(job)
        why = {'Priority': 'other users\' jobs are ahead in the queue',
               'Resources': 'next in line, waiting for a GPU to free up'}.get(j['reason'], 'Slurm: ' + j['reason'])
        return 'WAITING', 'for a GPU in {} (job {}; {})'.format(j['partition'], job, why)
    if status[0] in ('FAILED', 'DONE'):   # DONE without scores = the report step failed
        return 'FAILED', status[2]
    if status[0] == 'CANCELLED':
        return 'CANCELLED', status[2]
    how = ended.get(job, 'unknown')
    return 'STOPPED', 'GPU job {} ended ({}) before this prediction finished; run the same af3 command ' \
                      'again to continue'.format(job, how)


def collect(lay):
    names = lay.prediction_names()
    live = {}
    if slurm.available():
        live = {j['id']: j for j in slurm.my_jobs()}
    gpu_jobs = {(lay.read_state(n) or {}).get('gpu_job') for n in names}
    ended = slurm.finished_states([j for j in gpu_jobs if j and j not in live])
    rows = []
    for n in names:
        s, detail = prediction_state(lay, n, live, ended)
        rows.append((n, s, detail))
    return rows


def status(cfg, out):
    lay = Layout(out, cfg.msa_cache)
    if not lay.exists():
        print('No AlphaFold 3 results folder at {} (use --out to point to another one).'.format(lay.out))
        return 1
    rows = collect(lay)
    if not rows:
        print('Nothing submitted yet in {}.'.format(lay.out))
        return 0
    width = max(12, max(len(n) for n, _, _ in rows))
    print('AlphaFold 3 predictions in {}   ({})\n'.format(lay.out, time.strftime('%Y-%m-%d %H:%M')))
    print('  {:<{w}}  {:<9}  {}'.format('PREDICTION', 'STATUS', 'DETAILS', w=width))
    for n, s, d in sorted(rows, key=lambda r: (ORDER.get(r[1], 9), r[0])):
        print('  {:<{w}}  {:<9}  {}'.format(n, s, d, w=width))
    counts = {}
    for _, s, _ in rows:
        counts[s] = counts.get(s, 0) + 1
    print('\n' + ', '.join('{} {}'.format(v, k.lower()) for k, v in sorted(counts.items(), key=lambda kv: ORDER.get(kv[0], 9))))
    if counts.get('DONE'):
        write_summary(lay, rows, quiet=True)
        print('Scores of finished predictions: {}'.format(os.path.join(lay.out, 'summary.csv')))
    if counts.get('FAILED') or counts.get('STOPPED'):
        print('Logs: {}'.format(lay.logs))
    return 0


def write_summary(lay, rows=None, quiet=False):
    rows = rows if rows is not None else collect(lay)
    done, other = [], []
    for n, s, d in rows:
        (done if s == 'DONE' else other).append((n, s, d))
    mets = {n: lay.read_metrics(n) for n, _, _ in done}
    done.sort(key=lambda r: -(mets[r[0]].get('ranking_score') or 0))

    cols = ['name', 'status', 'ranking_score', 'ptm', 'iptm', 'mean_plddt', 'has_clash', 'fraction_disordered',
            'chain_pair_iptm', 'chains', 'tokens', 'models', 'best_model', 'report', 'finished', 'note']
    with open(os.path.join(lay.out, 'summary.csv'), 'w') as f:
        w = csv.writer(f)
        w.writerow(cols)
        for n, s, d in done:
            m = mets[n]
            w.writerow([n, s, m.get('ranking_score'), m.get('ptm'), m.get('iptm'), m.get('mean_plddt'),
                        m.get('has_clash'), m.get('fraction_disordered'),
                        ' '.join('{}:{}'.format(k, v) for k, v in sorted((m.get('chain_pair_iptm') or {}).items())),
                        ' | '.join(m.get('chains') or []), m.get('tokens'), m.get('n_models'),
                        m.get('model'), os.path.join(n, 'report.txt'), m.get('finished'), ''])
        for n, s, d in other:
            w.writerow([n, s] + [''] * (len(cols) - 3) + [d])

    lines = ['AlphaFold 3 results in {}  ({})'.format(lay.out, time.strftime('%Y-%m-%d %H:%M')), '',
             '{:<30} {:>8} {:>6} {:>6} {:>7}  {}'.format('prediction', 'ranking', 'pTM', 'ipTM', 'pLDDT', 'best model')]
    for n, _, _ in done:
        m = mets[n]
        lines.append('{:<30} {:>8} {:>6} {:>6} {:>7}  {}'.format(
            n, _fmt(m.get('ranking_score')), _fmt(m.get('ptm')), _fmt(m.get('iptm')),
            _fmt(m.get('mean_plddt'), 1), m.get('model')))
    if other:
        lines += ['', 'Not finished:']
        lines += ['  {:<28} {:<9} {}'.format(n, s, d) for n, s, d in other]
    lines += ['', 'What the numbers mean: HOW_TO_READ_RESULTS.txt']
    with open(os.path.join(lay.out, 'SUMMARY.txt'), 'w') as f:
        f.write('\n'.join(lines) + '\n')
    with open(os.path.join(lay.out, 'HOW_TO_READ_RESULTS.txt'), 'w') as f:
        f.write(HOW_TO_READ)
    if not quiet:
        print('\n'.join(lines))
    return len(done), len(other)


def summary(cfg, out):
    lay = Layout(out, cfg.msa_cache)
    if not lay.exists():
        print('No results folder at ' + lay.out)
        return 1
    write_summary(lay)
    return 0


def _runs(lay):
    for path in sorted(glob.glob(os.path.join(lay.runs, '*', 'jobs.json'))):
        rec = read_json(path)
        if rec:
            yield path, rec


def cancel(cfg, out, yes=False):
    lay = Layout(out, cfg.msa_cache)
    if not lay.exists():
        print('No results folder at ' + lay.out)
        return 1
    live = slurm.my_jobs()
    live_base = {j['id'].split('_')[0]: j for j in live}
    ids = set()
    for _, rec in _runs(lay):
        for jid in [rec.get('msa_job'), rec.get('summary_job')] + list(rec.get('gpu_jobs', [])):
            if jid and str(jid).split('_')[0] in live_base:
                ids.add(str(jid).split('_')[0])
    if not ids:
        print('No queued or running AlphaFold 3 jobs for {}.'.format(lay.out))
        return 0
    print('Jobs to cancel: ' + ', '.join('{} ({})'.format(i, live_base[i]['name']) for i in sorted(ids)))
    if not yes:
        if not sys.stdin.isatty():
            print('Add --yes to confirm.')
            return 1
        if input('Cancel these jobs? Finished predictions are kept. [y/N] ').strip().lower() not in ('y', 'yes'):
            print('Nothing cancelled.')
            return 0
    slurm.cancel(sorted(ids))
    for n in lay.prediction_names():
        if not lay.read_metrics(n):
            st = lay.read_state(n) or {}
            if st.get('gpu_job') in ids:
                with open(lay.status_file(n), 'w') as f:
                    f.write('CANCELLED\t{:.0f}\tcancelled by you; run the same af3 command again to restart\n'
                            .format(time.time()))
    print('Cancelled. Run the same af3 command again later to resume (finished parts are reused).')
    return 0


def import_msa(cfg, out, paths):
    """Store protein/RNA MSAs from existing AF3 *_data.json files in the MSA cache (advanced).

    `af3 --msa-from PATH my.fasta` does the same for just the chains a submission needs.
    """
    from af3fasta.common import cache_key
    from af3fasta.inputs import InputError
    from af3fasta.msa_reuse import polymer_chains_with_msa, remember_cache, write_cache_entry
    lay = Layout(out, cfg.msa_cache)
    lay.make_dirs()
    n = 0
    for path in paths:
        try:
            chains = polymer_chains_with_msa(path)
        except ValueError as e:
            raise InputError('{}: not a valid AlphaFold 3 JSON file ({})'.format(path, e))
        for kind, body in chains:
            key = cache_key(kind, body['sequence'])
            if lay.msa_done(key):
                continue
            write_cache_entry(lay.cache, key, kind, body, path)
            n += 1
            print('cached {} {} ({} residues) from {}'.format(kind, key, len(body['sequence']), path))
    print('{} chain(s) imported into {}'.format(n, lay.cache))
    remember_cache(lay.cache)
    return 0
