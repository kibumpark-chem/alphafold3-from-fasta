"""`af3 FILES...`: build inputs, plan the jobs, and submit them to Slurm.

Job graph for one submission:

    [CPU] af3-msa     array job, one task per NEW unique protein/RNA chain
                      (AF3 data pipeline: jackhmmer/nhmmer MSAs + template search)
          |  afterany (each GPU job waits only for the chains it needs)
    [GPU] af3_NAME    one or more jobs; each runs its predictions one after another:
                      fill MSAs from the cache -> run_alphafold --norun_data_pipeline
                      -> pae.png, report.txt, metrics
          |  afterany
    [CPU] AF3_results_ready   writes summary.csv and sends one email
"""
import json
import os
import shlex
import subprocess
import sys
import time

from collections import Counter, namedtuple

from af3fasta import slurm
from af3fasta.common import find_weights, human_duration, read_env_file, read_json, write_json_atomic  # noqa: F401
from af3fasta.inputs import InputError
from af3fasta.layout import Layout
from af3fasta.msa_reuse import MsaFinder, MsaSourceError, adopt, remember_cache
from af3fasta.plan import assign_tiers

# MSA situation of the unique protein/RNA chains of a submission, each {cache key: Chain}:
#   new = to search; cached = finished in this results folder; running = being searched for this
#   results folder; found = {key: (Chain, Source)} finished elsewhere, copied in at submission.
MsaPlan = namedtuple('MsaPlan', 'new cached running found')

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
JOBS = os.path.join(REPO, 'jobs')
WEIGHTS_URL = 'https://storage.googleapis.com/alphafold3/af3.bin.zst'
WEIGHTS_TERMS = 'https://github.com/google-deepmind/alphafold3/blob/main/WEIGHTS_TERMS_OF_USE.md'


def cmd_name():
    return os.environ.get('AF3_CMD', 'af3')


# --------------------------------------------------------------------------- weights
def download_weights(folder, assume_yes=False):
    """Download the user's own copy of the AF3 weights from Google (after accepting the terms)."""
    print('\nAlphaFold 3 needs its model weights (~1 GB). Google provides them free for')
    print('NON-COMMERCIAL use, under these terms (please read them):')
    print('    ' + WEIGHTS_TERMS)
    print('Each user must download their own copy directly from Google; do not share the file.')
    if not assume_yes:
        if not sys.stdin.isatty():
            print('\nRun "{} setup" in a terminal to accept the terms and download them.'.format(cmd_name()))
            return None
        answer = input('\nDo you accept these terms and want to download the weights to {} ? [y/N] '
                       .format(folder)).strip().lower()
        if answer not in ('y', 'yes'):
            print('Not downloaded.')
            return None
    os.makedirs(folder, exist_ok=True)
    dest = os.path.join(folder, 'af3.bin.zst')
    tmp = dest + '.part'
    print('Downloading {}\n  -> {}'.format(WEIGHTS_URL, dest))
    try:
        if subprocess.call(['curl', '-L', '--fail', '--progress-bar', '-o', tmp, WEIGHTS_URL]) != 0:
            raise OSError('curl failed')
    except OSError:
        import urllib.request
        urllib.request.urlretrieve(WEIGHTS_URL, tmp)
    if os.path.getsize(tmp) < 10 ** 8:
        os.remove(tmp)
        raise OSError('the download is incomplete; please try again')
    os.replace(tmp, dest)
    os.chmod(dest, 0o600)
    print('Done. (AlphaFold 3 reads the compressed .zst file directly; no need to unpack it.)')
    return dest


def ensure_weights(cfg, interactive):
    w = find_weights(cfg.weights)
    if w:
        return w
    print('\nNo AlphaFold 3 weights (af3.bin or af3.bin.zst) found in {}'.format(cfg.weights))
    if interactive:
        w = download_weights(cfg.weights)
    if not w:
        raise InputError('AlphaFold 3 weights are missing. Run "{} setup" once to download them, or point to '
                         'an existing copy with --weights FOLDER (or export AF3_WEIGHTS=FOLDER).'
                         .format(cmd_name()))
    return w


# --------------------------------------------------------------------------- SMILES check
def check_smiles_in_container(cfg, predictions, warnings):
    """Validate SMILES ligands with RDKit inside the container and get exact heavy-atom counts."""
    chains = [c for p in predictions for c in p.chains if c.kind == 'ligand' and c.smiles]
    if not chains:
        return
    smiles = sorted({c.smiles for c in chains})
    code = ('import json,sys\nfrom rdkit import Chem, RDLogger\nRDLogger.DisableLog("rdApp.*")\n'
            'out={}\nfor s in json.load(sys.stdin):\n  m=Chem.MolFromSmiles(s)\n'
            '  out[s]=None if m is None else m.GetNumHeavyAtoms()\nprint(json.dumps(out))\n')
    print('Checking {} SMILES string(s) with RDKit (inside the AF3 container)...'.format(len(smiles)))
    try:
        p = subprocess.run([cfg.runtime, 'exec', cfg.container, 'python', '-c', code],
                           input=json.dumps(smiles), stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                           universal_newlines=True, timeout=300)
        result = json.loads(p.stdout.strip().splitlines()[-1])
    except (OSError, ValueError, IndexError, subprocess.TimeoutExpired) as e:
        warnings.append('could not check SMILES with RDKit ({}); a bad SMILES will only fail on the GPU node'
                        .format(type(e).__name__))
        return
    bad = [s for s, n in result.items() if n is None]
    if bad:
        raise InputError('RDKit cannot read these SMILES strings:\n  ' + '\n  '.join(bad))
    for c in chains:
        c.tokens_per_copy = result[c.smiles]


# --------------------------------------------------------------------------- planning
def classify_existing(predictions, lay, live_ids, force):
    """Split predictions into (to_run, skipped[(pred, why)]). Raises on a name clash."""
    todo, skipped = [], []
    for p in predictions:
        metrics = lay.read_metrics(p.name)
        state = lay.read_state(p.name)
        if state and state.get('gpu_job') in live_ids:
            skipped.append((p, 'already queued/running (job {}); "{} cancel" to stop it'.format(
                state['gpu_job'], cmd_name())))
            continue
        if metrics and not force:
            if metrics.get('input_hash') == p.hash():
                skipped.append((p, 'already finished -> {}/best_models/{}.cif'.format(
                    pretty_path(lay.out), p.name)))
                continue
            raise InputError('A finished prediction called "{}" already exists in {} but its input or settings '
                             'were different. Rename your file, use another results folder (--out), or add '
                             '--force to replace the old result.'.format(p.name, lay.out))
        todo.append(p)
    return todo, skipped


def msa_needs(todo, lay, live_ids, finder=None):
    """Sort the unique protein/RNA chains of `todo` into an MsaPlan (read-only).

    `finder` (an MsaFinder) is asked for the chains that would otherwise be searched.
    """
    new, cached, running, found = {}, {}, {}, {}
    for p in todo:
        for c in p.chains:
            if not c.msa_key or c.msa_key in new or c.msa_key in cached or c.msa_key in running:
                continue
            if lay.msa_done(c.msa_key):
                cached[c.msa_key] = c
            elif lay.msa_job(c.msa_key) in live_ids:
                running[c.msa_key] = c
            else:
                new[c.msa_key] = c
    if finder and new:
        for key, src in finder.find(new).items():
            found[key] = (new.pop(key), src)
    return MsaPlan(new, cached, running, found)


def pretty_path(path):
    """Short form of a path for messages: relative below the current folder, ~ below home."""
    path = os.path.abspath(path)
    cwd, home = os.getcwd(), os.path.expanduser('~')
    if path == cwd or path.startswith(cwd + os.sep):
        return os.path.relpath(path)
    if path.startswith(home + os.sep):
        return '~' + path[len(home):]
    return path


def msa_note(p, c, msa, uses):
    """Per-chain MSA status shown by `af3 check`. uses: {key: number of predictions with that chain}."""
    key = c.msa_key
    if not key:
        return 'MSA: from your JSON' if p.from_json and c.kind in ('protein', 'rna') else ''
    if key in msa.cached:
        return 'MSA: reuse (this results folder)'
    if key in msa.found:
        return 'MSA: reuse (earlier run, listed below)'
    if key in msa.running:
        return 'MSA: search already running'
    if uses.get(key, 0) > 1:
        return 'MSA: new search, done once for {} predictions'.format(uses[key])
    return 'MSA: new search'


def used_slots(cfg, live_jobs):
    return {t.name: slurm.count_in_partitions(live_jobs, t.partitions) for t in cfg.tiers}


def print_plan(cfg, lay, todo, skipped, jobs, msa, slurm_ok):
    new, cached, running, found = msa
    uses = Counter(k for p in todo for k in p.msa_keys)
    print('\nResults folder: {}'.format(lay.out))
    for p, why in skipped:
        print('  skip {:<28} {}'.format(p.name, why))
    if not todo:
        return
    print('\nPredictions ({}), {} seed(s) x {} samples each:'.format(
        len(todo), todo[0].seeds if todo else 0, todo[0].samples if todo else 0))
    for p in todo:
        tier = p.tier
        gpu = '{} [{}]'.format(tier.label, tier.name) if tier else '-'
        print('  {:<28} {:>6} tokens (padded {:>5})  ->  {}  {}'.format(
            p.name, p.tokens, p.bucket, gpu, human_duration(p.estimate) if p.estimate else ''))
        for c in p.chains:
            print('      {:<8} {:<36} {}'.format(','.join(c.ids)[:8], c.describe(), msa_note(p, c, msa, uses)).rstrip())
    if jobs:
        print('\nGPU jobs ({}):'.format(len(jobs)))
        for i, j in enumerate(jobs, 1):
            names = ', '.join(p.name for p in j.predictions)
            print('  {}. partition {:<14} time limit {:<11} {}'.format(
                i, j.tier.partition, j.slurm_time, names if len(names) < 70 else names[:67] + '...'))
    if new or cached or running or found:
        n_chains = sum(c.copies for p in todo for c in p.chains if c.msa_key)
        print('\nMSAs: {} protein/RNA chain(s), {} unique sequence(s): {} to search, {} already searched, '
              '{} being searched now.'.format(n_chains, len(uses), len(new), len(cached) + len(found),
                                              len(running)))
        if found:
            print('  Reused from: {}'.format(', '.join(sorted({pretty_path(s.origin) for _, s in found.values()}))))
        if new:
            longest = max(len(c.sequence) for c in new.values())
            print('  New searches run on CPU (partition {}), usually 15-90 min per chain (longest here: '
                  '{} residues); chains run in parallel.'.format(cfg.msa['partition'], longest))
        elif not running:
            print('  No MSA search needed: the GPU job(s) can start as soon as a GPU is free.')
    if not slurm_ok:
        print('\n(Slurm not found on this machine: GPU slots could not be checked.)')


# --------------------------------------------------------------------------- submission
def write_env(path, cfg, lay, run_id, samples, binds):
    """Settings file sourced by the job scripts. Every host path is a real path (no symlinks):
    the container cannot bind a folder reached through a symlink that leaves the mount."""
    py = sys.executable or 'python3'
    real = os.path.realpath
    binds = {real(b) for b in binds} - {lay.out, lay.cache}
    values = [
        ('AF3_REPO', real(REPO)), ('AF3_CONFIG', real(cfg.path)), ('AF3_OUT', lay.out), ('AF3_PIPE', lay.pipe),
        ('AF3_CACHE', lay.cache), ('AF3_RUN_ID', run_id), ('AF3_CONTAINER', real(cfg.container)),
        ('AF3_RUNTIME', cfg.runtime), ('AF3_RUN_ALPHAFOLD', cfg.run_alphafold),
        ('AF3_DATABASES', real(cfg.databases)), ('AF3_WEIGHTS', real(cfg.weights)), ('AF3_SAMPLES', str(samples)),
        ('AF3_BINDS', ','.join(sorted(binds))), ('AF3_HOST_PYTHON', py),
    ]
    with open(path, 'w') as f:
        f.write('# Settings for the jobs of run {} (written by af3; sourced by jobs/*.sh)\n'.format(run_id))
        for k, v in values:
            f.write('export {}={}\n'.format(k, shlex.quote(v)))


def gpu_job_options(cfg, lay, tier, names, time_str, dependency=None):
    job_name = 'af3_' + names[0][:24] + ('+{}'.format(len(names) - 1) if len(names) > 1 else '')
    opts = ['--job-name=' + job_name, '--partition=' + tier.partition, '--gres=' + tier.gres,
            '--cpus-per-task={}'.format(tier.cpus), '--mem=' + tier.mem, '--time=' + time_str,
            '--output=' + os.path.join(lay.logs, 'gpu_%j.log')]
    if dependency:
        opts.append('--dependency=' + dependency)
    return opts + tier.extra_sbatch + cfg.extra_sbatch


def submit_gpu_job(cfg, lay, run_dir, env_file, tier, names, time_str, dependency=None, tag=''):
    """Submit one GPU job that runs the predictions `names` one after another."""
    list_file = os.path.join(run_dir, 'gpu_{}{}.txt'.format(tier.name, tag))
    with open(list_file, 'w') as f:
        f.write('\n'.join(names) + '\n')
    args = [env_file, list_file, tier.name, '1' if tier.unified_memory else '0',
            str(tier.unified_memory_fraction)]
    return slurm.sbatch(gpu_job_options(cfg, lay, tier, names, time_str, dependency),
                        os.path.join(JOBS, 'gpu_job.sh'), args)


def set_status(lay, name, state, message):
    with open(lay.status_file(name), 'w') as f:
        f.write('{}\t{:.0f}\t{}\n'.format(state, time.time(), message))


def submit(cfg, lay, todo, jobs, msa, binds, args):
    new, cached, running, found = msa
    new = dict(new)
    lay.make_dirs()

    # 0) MSAs searched before for another results folder (or given with --msa-from): link/copy them
    #    into this folder's cache. One that cannot be brought in is simply searched again.
    failed = adopt(lay.cache, {k: s for k, (c, s) in found.items()}, {k: c for k, (c, s) in found.items()})
    for key, why in sorted(failed.items()):
        print('WARNING: could not reuse the MSA of {} ({}); it will be searched again.'.format(
            found[key][0].label, why))
        new[key] = found[key][0]
    n_reused = len(found) - len(failed)

    run_id = time.strftime('%Y%m%d-%H%M%S')
    run_dir = os.path.join(lay.runs, run_id)
    os.makedirs(run_dir)
    env_file = os.path.join(run_dir, 'env.sh')
    write_env(env_file, cfg, lay, run_id, args.samples, binds)

    # Old output (replaced with --force, or left by a failed run) is moved aside, never deleted.
    for p in todo:
        old = os.path.join(lay.out, p.name)
        if os.path.isdir(old):
            os.renames(old, os.path.join(lay.pipe, 'old', '{}_{}'.format(p.name, run_id)))
        for f in (lay.metrics_json(p.name), os.path.join(lay.best, p.name + '.cif')):
            if os.path.exists(f):
                os.remove(f)
        write_json_atomic(os.path.join(lay.inputs, p.name + '.json'), p.skeleton)

    # 1) CPU: MSA/template search for each new unique chain (one array job)
    dep_of = {}
    for key in running:
        dep_of[key] = lay.msa_job(key)
    msa_job = None
    if new:
        keys = sorted(new)
        for key in keys:
            c = new[key]
            d = lay.cache_entry(key)
            os.makedirs(d, exist_ok=True)
            write_json_atomic(os.path.join(d, 'input.json'), {
                'name': key, 'modelSeeds': [1], 'dialect': 'alphafold3', 'version': min(cfg.json_version, 2),
                'sequences': [{c.kind: {'id': 'A', 'sequence': c.sequence}}]})
            with open(os.path.join(d, 'info.txt'), 'w') as f:
                f.write('{}\t{}\t{}\n{}\n'.format(c.kind, len(c.sequence), c.label, c.sequence))
        tasks = os.path.join(run_dir, 'msa_tasks.txt')
        with open(tasks, 'w') as f:
            f.write('\n'.join(keys) + '\n')
        m = cfg.msa
        opts = ['--job-name=af3-msa', '--partition=' + m['partition'], '--cpus-per-task={}'.format(m['cpus']),
                '--mem=' + m['mem'], '--time=' + m['time'],
                '--array=0-{}%{}'.format(len(keys) - 1, m['max_parallel']),
                '--output=' + os.path.join(lay.logs, 'msa_%A_%a.log')] + m['extra_sbatch'] + cfg.extra_sbatch
        msa_job = slurm.sbatch(opts, os.path.join(JOBS, 'msa_job.sh'), [env_file, tasks])
        for i, key in enumerate(keys):
            dep_of[key] = '{}_{}'.format(msa_job, i)
            with open(os.path.join(lay.cache_entry(key), 'job'), 'w') as f:
                f.write(dep_of[key] + '\n')

    # 2) GPU: prediction jobs, each waiting only for the MSAs it needs
    gpu_ids = []
    for k, job in enumerate(jobs, 1):
        deps = sorted({dep_of[key] for p in job.predictions for key in p.msa_keys if key in dep_of})
        dependency = 'afterany:' + ':'.join(deps) if deps else None
        jid = submit_gpu_job(cfg, lay, run_dir, env_file, job.tier, [p.name for p in job.predictions],
                             job.slurm_time, dependency, tag='_{}'.format(k))
        gpu_ids.append(jid)
        job.job_id = jid
        for p in job.predictions:
            waiting = [key for key in p.msa_keys if key in dep_of]
            set_status(lay, p.name, 'QUEUED', 'waiting for MSA search' if waiting else 'waiting for a GPU')

    # 3) CPU: summary + one email when everything is done
    s = cfg.summary
    opts = ['--job-name=AF3_results_ready', '--partition=' + s['partition'], '--cpus-per-task={}'.format(s['cpus']),
            '--mem=' + s['mem'], '--time=' + s['time'], '--dependency=afterany:' + ':'.join(gpu_ids),
            '--output=' + os.path.join(lay.logs, 'summary_%j.log')] + s['extra_sbatch'] + cfg.extra_sbatch
    if cfg.mail_type.upper() != 'NONE' and not args.no_email:
        opts.append('--mail-type=' + cfg.mail_type)
        if args.email:
            opts.append('--mail-user=' + args.email)
    summary_job = slurm.sbatch(opts, os.path.join(JOBS, 'summary_job.sh'), [env_file])

    # 4) remember what was submitted (used by `af3 status`, `af3 cancel`, escalation)
    record = {'run': run_id, 'msa_job': msa_job, 'gpu_jobs': gpu_ids, 'summary_job': summary_job,
              'predictions': [p.name for p in todo], 'cmdline': ' '.join(sys.argv[1:])}
    write_json_atomic(os.path.join(run_dir, 'jobs.json'), record)
    for job in jobs:
        for p in job.predictions:
            write_json_atomic(lay.state_json(p.name), {
                'name': p.name, 'source': os.path.abspath(p.source), 'run': run_id,
                'tier': job.tier.name, 'partition': job.tier.partition, 'gpu_job': job.job_id,
                'summary_job': summary_job, 'msa_keys': p.msa_keys,
                'msa_jobs': {k: dep_of[k] for k in p.msa_keys if k in dep_of},
                'tokens': p.tokens, 'bucket': p.bucket, 'seeds': p.seeds, 'samples': p.samples,
                'estimate_s': round(p.estimate), 'input_hash': p.hash(),
                'chains': [{'ids': c.ids, 'kind': c.kind, 'label': c.label, 'describe': c.describe(False)}
                           for c in p.chains],
                'submitted': time.strftime('%Y-%m-%d %H:%M:%S')})
    remember_cache(lay.cache)   # later runs in other results folders can reuse these MSAs
    return run_id, msa_job, gpu_ids, summary_job, len(new), n_reused


# --------------------------------------------------------------------------- command
def run(cfg, args, predictions, warnings, binds):
    lay = Layout(args.out, cfg.msa_cache)
    slurm_ok = slurm.available()
    live_jobs = slurm.my_jobs() if slurm_ok else []
    live_ids = {j['id'] for j in live_jobs}

    if any(c.smiles for p in predictions for c in p.chains):
        check_smiles_in_container(cfg, predictions, warnings)
    todo, skipped = classify_existing(predictions, lay, live_ids, args.force)
    try:
        finder = MsaFinder(getattr(args, 'msa_from', None) or [], exclude=lay.cache)
    except MsaSourceError as e:
        raise InputError(str(e))
    msa = msa_needs(todo, lay, live_ids, finder)
    forced = cfg.tier(args.gpu) if args.gpu else None
    if forced:
        for p in todo:
            if not forced.holds(p.bucket):
                warnings.append('{}: {} padded tokens is above what tier "{}" is configured for ({}); it may '
                                'run out of GPU memory'.format(p.name, p.bucket, forced.name, forced.max_tokens))
    jobs, problems = assign_tiers(todo, cfg.tiers, used_slots(cfg, live_jobs), forced)

    for w in warnings:
        print('WARNING: ' + w)
    print_plan(cfg, lay, todo, skipped, jobs, msa, slurm_ok)
    for p in todo:
        if p.tokens > 8000:
            print('\nNOTE: {} has {} tokens. Inputs this large take many hours and may still run out of '
                  'memory; consider predicting smaller sub-complexes.'.format(p.name, p.tokens))
    if problems:
        print('\nCannot place these predictions:')
        for p, why in problems:
            print('  {}: {}'.format(p.name, why))
        print('Wait for your running jobs to finish, or submit fewer predictions at once.')
        return 1
    if not todo:
        print('\nNothing to do.')
        return 0
    if args.check:
        print('\nCheck only: nothing was submitted. Run the same command without "check" to submit.')
        if not find_weights(cfg.weights):
            print('NOTE: no AlphaFold 3 weights in {} yet; "{} setup" downloads them.'.format(cfg.weights, cmd_name()))
        return 0
    if not slurm_ok:
        raise InputError('sbatch was not found: run this on a cluster login node.')
    ensure_weights(cfg, interactive=sys.stdin.isatty())

    run_id, msa_job, gpu_ids, summary_job, n_new, n_reused = submit(cfg, lay, todo, jobs, msa, binds, args)
    print('\nSubmitted (run {}):'.format(run_id))
    if n_reused:
        print('  MSAs        {} chain(s) reused from earlier runs (no search needed)'.format(n_reused))
    if msa_job:
        print('  MSA search  job {} ({} chain(s))'.format(msa_job, n_new))
    print('  GPU         job(s) {}'.format(', '.join(gpu_ids)))
    print('  summary     job {}{}'.format(summary_job, '' if args.no_email or cfg.mail_type.upper() == 'NONE'
                                          else '  -> you get one email when everything is done'))
    rel = pretty_path(lay.out)
    print('\nCheck progress:   {} status{}'.format(
        cmd_name(), '' if lay.out == os.path.realpath(cfg.results_path()) else ' --out ' + shlex.quote(lay.out)))
    print('Results will be:  {}/summary.csv  and  {}/best_models/'.format(rel, rel))
    return 0


# --------------------------------------------------------------------------- escalation
def escalate(env_file, name, from_tier, running_job=None):
    """Called by a GPU job when NAME ran out of GPU memory: resubmit it to the next bigger tier.

    Prints the new job id. Exit code 1 if there is no bigger tier (or no free slot).
    """
    from types import SimpleNamespace
    from af3fasta.config import Config
    from af3fasta.plan import estimate_seconds, time_limit
    from af3fasta.common import slurm_time

    env = read_env_file(env_file)
    cfg = Config(env['AF3_CONFIG'])
    lay = Layout(env['AF3_OUT'], env['AF3_CACHE'])
    st = lay.read_state(name)
    cur = cfg.tier(from_tier)
    bigger = [t for t in cfg.tiers_after(from_tier)
              if t.max_tokens is None or (cur.max_tokens is not None and t.max_tokens > cur.max_tokens)]
    live = slurm.my_jobs()
    tier = next((t for t in bigger if slurm.count_in_partitions(live, t.partitions) < t.max_jobs), None)
    if tier is None or st is None:
        sys.stderr.write('no bigger GPU tier with a free slot after "{}"\n'.format(from_tier))
        return 1
    pred = SimpleNamespace(bucket=st['bucket'], seeds=st['seeds'], samples=st['samples'])
    limit = slurm_time(time_limit(estimate_seconds(pred, tier), tier))
    run_dir = os.path.join(lay.runs, st['run'])
    jid = submit_gpu_job(cfg, lay, run_dir, env_file, tier, [name], limit, None,
                         tag='_retry_{}'.format(name))
    st.update({'tier': tier.name, 'partition': tier.partition, 'gpu_job': jid,
               'escalated_from': from_tier})
    write_json_atomic(lay.state_json(name), st)
    rec_path = os.path.join(run_dir, 'jobs.json')
    rec = read_json(rec_path) or {}
    rec.setdefault('gpu_jobs', []).append(jid)
    write_json_atomic(rec_path, rec)
    # Keep the summary/email job waiting for the new job too.
    live_ids = {j['id'] for j in live}
    waiting_for = [j for j in rec['gpu_jobs'] if j in live_ids or j == running_job or j == jid]
    if rec.get('summary_job') and rec['summary_job'] in live_ids:
        try:
            slurm.set_dependency(rec['summary_job'], 'afterany:' + ':'.join(waiting_for))
        except slurm.SlurmError as e:
            sys.stderr.write('could not update the summary job: {}\n'.format(e))
    print(jid)
    return 0
