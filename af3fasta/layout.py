"""Where everything lives inside a results folder.

  af3_results/
    summary.csv  SUMMARY.txt  HOW_TO_READ_RESULTS.txt   <- scores of all predictions
    best_models/NAME.cif                                 <- top-ranked model of each prediction
    NAME/                                                <- full AlphaFold 3 output + pae.png + report.txt
    _pipeline/                                           <- internals (users can ignore)
      inputs/NAME.json      AF3 input as built from the FASTA (no MSAs yet)
      msa_cache/KEY/        MSA + template search result per unique chain
      runs/RUN_ID/          job scripts' settings (env.sh), job lists, plan.txt
      state/NAME.json       what was submitted for NAME (jobs, GPU tier, ...)
      state/NAME.status     last status written by the jobs
      metrics/NAME.json     scores of finished predictions
      logs/                 Slurm and AlphaFold logs
      work/                 temporary full inputs (deleted after success)
      jax_cache/            compiled-model cache shared by GPU jobs
"""
import os

from af3fasta.common import BEST_DIR, PIPELINE_DIR, read_json


class Layout(object):
    # Real paths (symlinks resolved) everywhere: Singularity/Apptainer refuse to bind a folder
    # reached through a symlink that points outside the mount (e.g. ~/group_folder -> /n/lab/...),
    # failing with "path escapes from parent".
    def __init__(self, out, msa_cache='auto'):
        self.out = os.path.realpath(os.path.expanduser(out))
        self.pipe = os.path.join(self.out, PIPELINE_DIR)
        if msa_cache in (None, '', 'auto'):
            self.cache = os.path.join(self.pipe, 'msa_cache')
        else:
            self.cache = os.path.realpath(os.path.expanduser(msa_cache))
        self.inputs = os.path.join(self.pipe, 'inputs')
        self.runs = os.path.join(self.pipe, 'runs')
        self.state = os.path.join(self.pipe, 'state')
        self.metrics = os.path.join(self.pipe, 'metrics')
        self.logs = os.path.join(self.pipe, 'logs')
        self.work = os.path.join(self.pipe, 'work')
        self.jax_cache = os.path.join(self.pipe, 'jax_cache')
        self.best = os.path.join(self.out, BEST_DIR)

    def make_dirs(self):
        for d in (self.out, self.pipe, self.cache, self.inputs, self.runs, self.state,
                  self.metrics, self.logs, self.work, self.jax_cache, self.best):
            if not os.path.isdir(d):
                os.makedirs(d)

    def exists(self):
        return os.path.isdir(self.pipe)

    # ---- per prediction
    def state_json(self, name):
        return os.path.join(self.state, name + '.json')

    def status_file(self, name):
        return os.path.join(self.state, name + '.status')

    def metrics_json(self, name):
        return os.path.join(self.metrics, name + '.json')

    def read_state(self, name):
        return read_json(self.state_json(name))

    def read_metrics(self, name):
        return read_json(self.metrics_json(name))

    def read_status(self, name):
        """(STATE, epoch, message) written by the jobs, or None."""
        try:
            with open(self.status_file(name)) as f:
                parts = f.read().strip().split('\t', 2)
            return parts[0], float(parts[1]), parts[2] if len(parts) > 2 else ''
        except (OSError, ValueError, IndexError):
            return None

    def prediction_names(self):
        if not os.path.isdir(self.state):
            return []
        return sorted(f[:-5] for f in os.listdir(self.state) if f.endswith('.json'))

    # ---- per MSA cache entry
    def cache_entry(self, key):
        return os.path.join(self.cache, key)

    def msa_done(self, key):
        return os.path.isfile(os.path.join(self.cache, key, 'DONE'))

    def msa_job(self, key):
        try:
            with open(os.path.join(self.cache, key, 'job')) as f:
                return f.read().strip()
        except OSError:
            return None
