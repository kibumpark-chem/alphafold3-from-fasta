"""Small helpers shared by the login-node code and the in-container job helpers.

Standard library only, Python 3.6 compatible: jobs/assemble.py imports this
module inside the AF3 container (Python 3.12) as well.
"""
import hashlib
import json
import math
import os
import re

# run_alphafold.py default --buckets. Inputs are padded up to the next bucket;
# GPU memory and run time depend on the padded size.
BUCKETS = (256, 512, 768, 1024, 1280, 1536, 2048, 2560, 3072, 3584, 4096, 4608, 5120)

# Layout of a results folder (relative to it).
PIPELINE_DIR = '_pipeline'      # everything internal lives here
BEST_DIR = 'best_models'        # copies of the top-ranked model of each prediction
RESERVED_NAMES = {PIPELINE_DIR, BEST_DIR, 'summary', 'logs'}


def bucket_for(tokens):
    """Padded size AF3 will use for an input with `tokens` tokens."""
    for b in BUCKETS:
        if tokens <= b:
            return b
    return tokens  # above the largest bucket AF3 compiles for the exact size


def cache_key(kind, sequence):
    """Key of the MSA cache entry for one polymer chain (protein or rna)."""
    h = hashlib.sha256('{}:{}'.format(kind, sequence).encode()).hexdigest()
    return '{}_{}'.format(kind, h[:20])


def chain_id(index):
    """0 -> A, 25 -> Z, 26 -> AA, 27 -> BA ... (the AF3 / mmCIF convention)."""
    num = index + 1
    out = []
    while num > 0:
        num -= 1
        out.append(chr(ord('A') + num % 26))
        num //= 26
    return ''.join(out)


def sanitise_name(text):
    """Turn a file name / FASTA header into a safe prediction name."""
    text = re.sub(r'\s+', '_', text.strip())
    text = re.sub(r'[^A-Za-z0-9_.-]', '_', text)
    text = re.sub(r'_+', '_', text).strip('_.-')
    return text[:80] or 'prediction'


def input_hash(skeleton, samples):
    """Fingerprint of everything that changes a prediction's result."""
    blob = json.dumps({'sequences': skeleton.get('sequences'),
                       'modelSeeds': skeleton.get('modelSeeds'),
                       'bondedAtomPairs': skeleton.get('bondedAtomPairs'),
                       'userCCD': skeleton.get('userCCD'),
                       'samples': samples}, sort_keys=True)
    return hashlib.sha256(blob.encode()).hexdigest()[:16]


def parse_duration(text):
    """Slurm time 'D-HH:MM:SS', 'HH:MM:SS', 'MM:SS' or 'MM' -> seconds."""
    text = str(text).strip()
    days = 0
    if '-' in text:
        d, text = text.split('-', 1)
        days = int(d)
    parts = [int(p) for p in text.split(':')]
    if len(parts) == 3:
        h, m, s = parts
    elif len(parts) == 2:
        h, m, s = (0, parts[0], parts[1]) if days == 0 else (parts[0], parts[1], 0)
    else:
        h, m, s = (0, parts[0], 0) if days == 0 else (parts[0], 0, 0)
    return days * 86400 + h * 3600 + m * 60 + s


def slurm_time(seconds):
    """Seconds -> Slurm 'D-HH:MM:SS', rounded up to whole minutes."""
    minutes = int(math.ceil(seconds / 60.0))
    d, rem = divmod(minutes, 1440)
    h, m = divmod(rem, 60)
    return '{}-{:02d}:{:02d}:00'.format(d, h, m) if d else '{:02d}:{:02d}:00'.format(h, m)


def human_duration(seconds):
    """Seconds -> '~25 min' / '~3.5 h' / '~2.1 days'."""
    if seconds < 90 * 60:
        return '~{} min'.format(max(1, int(round(seconds / 60.0))))
    if seconds < 48 * 3600:
        return '~{:.1f} h'.format(seconds / 3600.0)
    return '~{:.1f} days'.format(seconds / 86400.0)


def write_json_atomic(path, obj):
    tmp = '{}.tmp{}'.format(path, os.getpid())
    with open(tmp, 'w') as f:
        json.dump(obj, f, indent=1)
    os.replace(tmp, path)


def find_weights(folder):
    """Path of the AlphaFold 3 weights file (af3.bin / af3.bin.zst) in `folder`, or None."""
    if not folder or not os.path.isdir(folder):
        return None
    for f in sorted(os.listdir(folder)):
        if re.search(r'\.bin(\.zst)?(\.\d+)?$', f) and os.path.getsize(os.path.join(folder, f)) > 10 ** 8:
            return os.path.join(folder, f)
    return None


def read_env_file(path):
    """{NAME: value} from the `export NAME=value` lines of a run's env.sh."""
    import shlex
    env = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith('export ') and '=' in line:
                k, v = line[len('export '):].split('=', 1)
                env[k] = shlex.split(v)[0] if v else ''
    return env


def read_json(path, default=None):
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError):
        return default
