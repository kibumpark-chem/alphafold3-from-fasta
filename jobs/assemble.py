#!/usr/bin/env python3
"""Fill cached MSAs and templates into an AF3 input JSON (runs on the GPU node).

    python assemble.py --skeleton _pipeline/inputs/NAME.json --cache MSA_CACHE --out work/NAME.json

The skeleton is the AF3 input built from the FASTA file, without MSAs. Every
protein chain gets `unpairedMsa`, `pairedMsa` and `templates`, and every RNA
chain gets `unpairedMsa`, copied from the cached one-chain data-pipeline
result for its exact sequence. Fields the user already set (JSON inputs) are
left alone. The result is what run_alphafold.py --norun_data_pipeline needs.

Combining per-chain results this way gives the same features as running the
data pipeline on the whole complex: AF3 searches each chain separately and
pairs MSA rows across chains (by species, from `pairedMsa`) only during
featurisation.
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from af3fasta.common import cache_key  # noqa: E402

FIELDS = {'protein': ('unpairedMsa', 'pairedMsa', 'templates'), 'rna': ('unpairedMsa',)}
PATH_FIELD = {'unpairedMsa': 'unpairedMsaPath', 'pairedMsa': 'pairedMsaPath'}


def cached_chain(cache, kind, sequence):
    key = cache_key(kind, sequence)
    path = os.path.join(cache, key, 'data.json')
    if not os.path.isfile(os.path.join(cache, key, 'DONE')) or not os.path.isfile(path):
        raise SystemExit('MSA search result missing for {} chain {}... ({}): the MSA job for it failed or '
                         'did not finish; see _pipeline/logs/msa_*.log'.format(kind, sequence[:12], key))
    with open(path) as f:
        data = json.load(f)
    for entry in data['sequences']:
        if kind in entry and entry[kind]['sequence'] == sequence:
            return entry[kind]
    raise SystemExit('cache entry {} does not contain the expected sequence'.format(key))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--skeleton', required=True)
    ap.add_argument('--cache', required=True)
    ap.add_argument('--out', required=True)
    args = ap.parse_args()

    with open(args.skeleton) as f:
        job = json.load(f)
    filled = 0
    for entry in job['sequences']:
        (kind, body), = entry.items()
        if kind not in FIELDS:
            continue
        missing = [k for k in FIELDS[kind] if k not in body and PATH_FIELD.get(k) not in body]
        if not missing:
            continue
        src = cached_chain(args.cache, kind, body['sequence'])
        for k in missing:
            body[k] = src.get(k) if src.get(k) is not None else ([] if k == 'templates' else '')
        filled += 1

    tmp = args.out + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(job, f)
    os.replace(tmp, args.out)
    print('assembled {}: MSAs/templates filled for {} chain entr{}'.format(
        job['name'], filled, 'y' if filled == 1 else 'ies'))


if __name__ == '__main__':
    main()
