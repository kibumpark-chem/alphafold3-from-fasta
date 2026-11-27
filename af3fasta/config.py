"""Load the site configuration (config/*.ini) and the user's own settings.

Site config selection: --config FILE, then $AF3_CONFIG, then config/harvard_fasrc.ini.

User settings (~/.af3fasta/settings.ini, written by `af3 setup`):
  default_dir   used instead of the home folder: results go to DIR/af3_results (--out NAME:
                DIR/NAME) and the weights to DIR/af3_weights. Unset = results inside the
                folder you run af3 from, weights in the site default (~/af3_weights).
  weights       an existing weights folder elsewhere (`af3 setup --weights FOLDER`)
Weights: --weights / $AF3_WEIGHTS, then `weights`, then whichever of DIR/af3_weights and the
site default holds the weights (DIR/af3_weights if neither does, so a download goes there).
"""
import configparser
import os

from af3fasta.common import find_weights, parse_duration

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_CONFIG = os.path.join(REPO, 'config', 'harvard_fasrc.ini')
SETTINGS = os.path.join('~', '.af3fasta', 'settings.ini')
SETTING_KEYS = ('default_dir', 'weights')


def settings_file():
    return os.path.expanduser(os.environ.get('AF3_SETTINGS') or SETTINGS)


def read_settings():
    """{key: value} from the user's settings file ({} if there is none)."""
    cp = configparser.ConfigParser(interpolation=None)
    try:
        cp.read(settings_file())
    except configparser.Error as e:
        raise ConfigError('{}: {} (fix or delete the file, then run "af3 setup")'.format(settings_file(), e))
    return {k: v for k, v in (cp['af3'].items() if cp.has_section('af3') else []) if k in SETTING_KEYS and v}


def write_settings(**changes):
    """Update the user's settings file. A value of None removes that setting."""
    values = read_settings()
    for k, v in changes.items():
        if v is None:
            values.pop(k, None)
        else:
            values[k] = v
    path = settings_file()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = '{}.tmp{}'.format(path, os.getpid())
    with open(tmp, 'w') as f:
        f.write('# Your af3 settings, written by "af3 setup". Run "af3 setup" again to change them.\n')
        f.write('#   default_dir  used instead of your home folder: results in default_dir/af3_results,\n')
        f.write('#                weights in default_dir/af3_weights\n')
        f.write('#   weights      an existing AlphaFold 3 weights folder elsewhere (af3.bin or af3.bin.zst)\n[af3]\n')
        for k in SETTING_KEYS:
            if k in values:
                f.write('{} = {}\n'.format(k, values[k]))
    os.replace(tmp, path)
    return values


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
        user = read_settings()
        self.default_dir = os.path.abspath(os.path.expanduser(user['default_dir'])) \
            if user.get('default_dir') else None
        self.results_base = self.default_dir
        try:
            af = cp['alphafold']
            self.container = os.path.expanduser(af['container'])
            self.runtime = af.get('runtime', 'singularity')
            self.run_alphafold = af.get('run_alphafold', '/app/alphafold/run_alphafold.py')
            self.databases = os.path.expanduser(af['databases'])
            self.site_weights = os.path.expanduser(af.get('weights', '~/af3_weights'))
            explicit = os.environ.get('AF3_WEIGHTS') or user.get('weights')
            if explicit:
                self.weights = os.path.expanduser(explicit)
            else:
                places = ([os.path.join(self.default_dir, 'af3_weights')] if self.default_dir else []) \
                    + [self.site_weights]
                self.weights = next((p for p in places if find_weights(p)), places[0])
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

    def results_path(self, out=None):
        """Absolute results folder for --out (None = the default results folder).

        Absolute paths, and paths starting with ./ or ../, are used as they are. Other
        relative names go inside the default_dir from `af3 setup` (or the current folder).
        """
        out = os.path.expanduser(out or self.output)
        here = out in ('.', '..') or out.startswith(('.' + os.sep, '..' + os.sep))
        if self.results_base and not os.path.isabs(out) and not here:
            out = os.path.join(self.results_base, out)
        return os.path.abspath(out)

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
