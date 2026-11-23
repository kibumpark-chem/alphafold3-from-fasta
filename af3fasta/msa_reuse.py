"""Find MSAs that were already searched, so the same chain is never searched twice.

The MSA + template search (CPU, 15-90 min per chain) only depends on the chain's
sequence. Before submitting, `af3` looks for a finished search of every
protein/RNA chain, by exact sequence, in this order:

  1. the MSA cache of the current results folder        (submit.msa_needs)
  2. places given with --msa-from: an af3 results folder, an MSA cache folder,
     a folder with AlphaFold 3 output (*_data.json), or such a file
  3. the MSA caches of every results folder you submitted from before. They are
     remembered in ~/.af3fasta/msa_caches.txt, so reuse across folders needs no flag.

Whatever is found is hard-linked (or copied) into the current results folder's
cache at submission, so the results folder stays self-contained and the GPU job
does not depend on the other folder still existing.
"""
import glob
import json
import os
import re
import shutil

from af3fasta.common import PIPELINE_DIR, cache_key, read_env_file, write_json_atomic

KEY_RE = re.compile(r'^(protein|rna)_[0-9a-f]{20}$')
REGISTRY = os.path.join('~', '.af3fasta', 'msa_caches.txt')
MAX_REMEMBERED = 500
SCAN_DEPTH = 3          # how deep --msa-from FOLDER is searched for results folders / *_data.json


class MsaSourceError(Exception):
    pass


class Source(object):
    """Where a finished MSA was found."""

    def __init__(self, kind, path, origin):
        self.kind = kind        # 'cache': path = cache entry folder; 'json': path = AF3 *_data.json file
        self.path = path
        self.origin = origin    # what to show the user (a results folder, cache folder or file)


# --------------------------------------------------------------------------- remembered caches
def registry_file():
    return os.path.expanduser(REGISTRY)


def remembered_caches():
    """MSA cache folders of results folders used before (most recent first, existing only)."""
    try:
        with open(registry_file()) as f:
            lines = [l.strip() for l in f]
    except OSError:
        return []
    seen, out = set(), []
    for path in reversed(lines):
        if path and not path.startswith('#') and path not in seen and os.path.isdir(path):
            seen.add(path)
            out.append(path)
    return out


def remember_cache(cache):
    """Add a cache folder to ~/.af3fasta/msa_caches.txt. Never fails the caller."""
    cache = os.path.abspath(cache)
    try:
        keep = [c for c in reversed(remembered_caches()) if c != cache] + [cache]
        path = registry_file()
        os.makedirs(os.path.dirname(path), exist_ok=True)
        tmp = '{}.tmp{}'.format(path, os.getpid())
        with open(tmp, 'w') as f:
            f.write('# MSA caches of your af3 results folders (oldest first). af3 reuses MSAs found\n'
                    '# here instead of searching the same sequence again. Safe to edit or delete.\n')
            f.write('\n'.join(keep[-MAX_REMEMBERED:]) + '\n')
        os.replace(tmp, path)
    except OSError:
        pass


# --------------------------------------------------------------------------- locating sources
def results_folder_caches(folder):
    """MSA cache folder(s) used by an af3 results folder (the default one + any configured one)."""
    pipe = os.path.join(folder, PIPELINE_DIR)
    caches = [os.path.join(pipe, 'msa_cache')]
    for env in sorted(glob.glob(os.path.join(pipe, 'runs', '*', 'env.sh'))):
        try:
            c = read_env_file(env).get('AF3_CACHE')
        except (OSError, ValueError, IndexError):
            c = None
        if c:
            caches.append(c)
    return [c for c in caches if os.path.isdir(c)]


def origin_of(cache):
    """.../RESULTS/_pipeline/msa_cache -> .../RESULTS (what the user knows); else the folder itself."""
    parent = os.path.dirname(cache)
    if os.path.basename(cache) == 'msa_cache' and os.path.basename(parent) == PIPELINE_DIR:
        return os.path.dirname(parent)
    return cache


def _scan(folder, depth, caches, jsons):
    try:
        names = os.listdir(folder)
    except OSError:
        return
    if PIPELINE_DIR in names and os.path.isdir(os.path.join(folder, PIPELINE_DIR)):
        caches.extend(results_folder_caches(folder))          # an af3 results folder
        return
    if any(KEY_RE.match(n) for n in names):
        caches.append(folder)                                 # an MSA cache folder itself
        return
    for n in sorted(names):
        full = os.path.join(folder, n)
        if n.endswith('_data.json') and os.path.isfile(full):
            jsons.append(full)                                # AlphaFold 3 output
        elif depth > 0 and not n.startswith('.') and os.path.isdir(full):
            _scan(full, depth - 1, caches, jsons)


def polymer_chains_with_msa(path):
    """[(kind, body)] protein/RNA chains of an AF3 JSON file that carry a searched MSA."""
    with open(path) as f:
        job = json.load(f)
    out = []
    for entry in (job.get('sequences') or []) if isinstance(job, dict) else []:
        if not isinstance(entry, dict) or len(entry) != 1:
            continue
        (kind, body), = entry.items()
        # An empty unpairedMsa means "no MSA on purpose" (single-sequence mode): never reuse that.
        if kind in ('protein', 'rna') and isinstance(body, dict) and body.get('sequence') \
                and body.get('unpairedMsa'):
            out.append((kind, body))
    return out


class MsaFinder(object):
    """Looks up finished MSAs outside the current results folder (read-only)."""

    def __init__(self, paths=(), remembered=True, exclude=None):
        self.caches = []        # [(cache folder, origin)]
        self.jsons = []         # [AF3 JSON file]
        # real paths already listed; the current results folder's own cache is never a source
        self._seen = {os.path.realpath(exclude)} if exclude else set()
        for p in paths:
            self._add_path(p)
        if remembered:
            for c in remembered_caches():
                self._add_cache(c, origin_of(c))

    def _add_cache(self, cache, origin):
        real = os.path.realpath(cache)
        if real not in self._seen:
            self._seen.add(real)
            self.caches.append((cache, origin))

    def _add_path(self, path):
        full = os.path.abspath(os.path.expanduser(path))
        if os.path.isfile(full):
            if not full.lower().endswith('.json'):
                raise MsaSourceError('--msa-from {}: expected a folder or an AlphaFold 3 .json file '
                                     '(e.g. NAME_data.json)'.format(path))
            self.jsons.append(full)
            return
        if not os.path.isdir(full):
            raise MsaSourceError('--msa-from {}: no such file or folder'.format(path))
        caches, jsons = [], []
        _scan(full, SCAN_DEPTH, caches, jsons)
        if not caches and not jsons:
            raise MsaSourceError('--msa-from {}: found no af3 results folder, MSA cache or AlphaFold 3 '
                                 '*_data.json file there'.format(path))
        for c in caches:
            self._add_cache(c, origin_of(c))
        self.jsons.extend(j for j in jsons if j not in self.jsons)

    def find(self, needed):
        """needed: {cache key: Chain}. Returns {key: Source} for the keys found somewhere."""
        found = {}
        for cache, origin in self.caches:
            if len(found) == len(needed):
                break
            try:
                present = set(os.listdir(cache))      # one directory read instead of a stat per key
            except OSError:
                continue
            for key in needed:
                d = os.path.join(cache, key)
                if key in present and key not in found and os.path.isfile(os.path.join(d, 'DONE')) \
                        and os.access(os.path.join(d, 'data.json'), os.R_OK):
                    found[key] = Source('cache', d, origin)
        for path in self.jsons:
            missing = {k: c for k, c in needed.items() if k not in found}
            if not missing:
                break
            try:
                with open(path) as f:
                    text = f.read()
                # cheap pre-filter: the file must at least contain one of the sequences
                if not any(c.sequence in text for c in missing.values()):
                    continue
                for kind, body in polymer_chains_with_msa(path):
                    key = cache_key(kind, body['sequence'])
                    if key in missing and key not in found:
                        found[key] = Source('json', path, path)
            except (OSError, ValueError):
                continue
        return found


# --------------------------------------------------------------------------- copying into the cache
def write_cache_entry(cache, key, kind, body, origin):
    """Store one chain (with its MSAs/templates) as a finished cache entry."""
    d = os.path.join(cache, key)
    os.makedirs(d, exist_ok=True)
    chain = {k: v for k, v in body.items() if k != 'description'}
    chain['id'] = 'A'
    write_json_atomic(os.path.join(d, 'data.json'), {
        'name': key, 'modelSeeds': [1], 'dialect': 'alphafold3', 'version': 2,
        'sequences': [{kind: chain}]})
    _finish_entry(d, kind, body['sequence'], origin)


def _finish_entry(d, kind, sequence, origin):
    with open(os.path.join(d, 'info.txt'), 'w') as f:
        f.write('{}\t{}\treused from {}\n{}\n'.format(kind, len(sequence), origin, sequence))
    open(os.path.join(d, 'DONE'), 'w').close()


def adopt(cache, found, chains):
    """Bring found MSAs into `cache`. found: {key: Source}; chains: {key: Chain}.

    Returns {key: error message} for the ones that could not be brought in.
    """
    failed = {}
    by_json = {}
    for key, src in sorted(found.items()):
        if src.kind == 'json':
            by_json.setdefault(src.path, []).append(key)
            continue
        try:
            d = os.path.join(cache, key)
            os.makedirs(d, exist_ok=True)
            dst = os.path.join(d, 'data.json')
            tmp = '{}.tmp{}'.format(dst, os.getpid())
            if os.path.lexists(tmp):
                os.remove(tmp)
            try:
                os.link(os.path.join(src.path, 'data.json'), tmp)   # no extra disk space
            except OSError:
                shutil.copyfile(os.path.join(src.path, 'data.json'), tmp)
            os.replace(tmp, dst)
            _finish_entry(d, chains[key].kind, chains[key].sequence, src.origin)
        except OSError as e:
            failed[key] = str(e)
    for path, keys in by_json.items():
        try:
            bodies = {cache_key(k, b['sequence']): (k, b) for k, b in polymer_chains_with_msa(path)}
        except (OSError, ValueError) as e:
            failed.update((key, str(e)) for key in keys)
            continue
        for key in keys:
            if key not in bodies:
                failed[key] = 'no longer in {}'.format(path)
                continue
            try:
                write_cache_entry(cache, key, bodies[key][0], bodies[key][1], path)
            except OSError as e:
                failed[key] = str(e)
    return failed
