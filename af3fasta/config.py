"""Load the site configuration (config/*.ini).

Selection order: --config FILE, then $AF3_CONFIG, then config/harvard_fasrc.ini.
"""
import configparser
import os

from af3fasta.common import parse_duration

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_CONFIG = os.path.join(REPO, 'config', 'harvard_fasrc.ini')


class ConfigError(Exception):
    pass


class GpuTier(object):
    """One [gpu.NAME] section: a class of GPU the planner can send jobs to."""

    def __init__(self, name, sec):
        self.name = name
        try:
            self.label = sec.get('label', name)
            self.partition = sec['partition'].replace(' ', '')
            self.max_tokens = int(sec.get('max_tokens', '0')) or None
            self.max_time = parse_duration(sec['max_time'])
            self.max_jobs = int(sec.get('max_jobs', '1000'))
            self.speed = float(sec.get('speed', '1.0'))
            self.unified_memory = sec.getboolean('unified_memory', False)
            self.unified_memory_fraction = float(sec.get('unified_memory_fraction', '3.2'))
            self.cpus = int(sec.get('cpus', '8'))
            self.mem = sec.get('mem', '64G')
            self.gres = sec.get('gres', 'gpu:1')
            self.extra_sbatch = sec.get('extra_sbatch', '').split()
        except (KeyError, ValueError) as e:
            raise ConfigError('section [gpu.{}]: {}'.format(name, e))

    @property
    def partitions(self):
        return set(self.partition.split(','))

    def holds(self, bucket):
        return self.max_tokens is None or bucket <= self.max_tokens


class Config(object):
    def __init__(self, path=None):
        path = path or os.environ.get('AF3_CONFIG') or DEFAULT_CONFIG
        path = os.path.abspath(os.path.expanduser(path))
        if not os.path.isfile(path):
            raise ConfigError('config file not found: {}'.format(path))
        cp = configparser.ConfigParser(inline_comment_prefixes=('#', ';'), interpolation=None)
        cp.read(path)
        self.path = path
        self.cp = cp
        try:
            af = cp['alphafold']
            self.container = os.path.expanduser(af['container'])
            self.runtime = af.get('runtime', 'singularity')
            self.run_alphafold = af.get('run_alphafold', '/app/alphafold/run_alphafold.py')
            self.databases = os.path.expanduser(af['databases'])
            self.weights = os.path.expanduser(os.environ.get('AF3_WEIGHTS') or af.get('weights', '~/af3_weights'))
            self.json_version = int(af.get('json_version', '4'))
            self.extra_binds = [b.strip() for b in af.get('extra_binds', '').split(',') if b.strip()]

            d = cp['defaults']
            self.output = d.get('output', 'af3_results')
            self.seeds = int(d.get('seeds', '1'))
            self.samples = int(d.get('samples', '5'))
            self.msa_cache = d.get('msa_cache', 'auto')

            s = cp['slurm']
            self.extra_sbatch = s.get('extra_sbatch', '').split()
            self.mail_type = s.get('mail_type', 'END')
            self.msa = self._job_section('msa')
            self.summary = self._job_section('summary')
        except KeyError as e:
            raise ConfigError('{}: missing section or key {}'.format(path, e))

        self.tiers = [GpuTier(name.split('.', 1)[1], cp[name])
                      for name in cp.sections() if name.startswith('gpu.')]
        if not self.tiers:
            raise ConfigError('{}: no [gpu.NAME] sections'.format(path))

    def _job_section(self, name):
        sec = self.cp[name]
        return {
            'partition': sec['partition'].replace(' ', ''),
            'cpus': int(sec.get('cpus', '1')),
            'mem': sec.get('mem', '4G'),
            'time': sec.get('time', '01:00:00'),
            'max_parallel': int(sec.get('max_parallel', '20')),
            'extra_sbatch': sec.get('extra_sbatch', '').split(),
        }

    def tier(self, name):
        for t in self.tiers:
            if t.name == name:
                return t
        raise ConfigError('unknown GPU tier "{}"; choose from: {}'.format(
            name, ', '.join(t.name for t in self.tiers)))

    def tiers_after(self, name):
        names = [t.name for t in self.tiers]
        return self.tiers[names.index(name) + 1:] if name in names else []
