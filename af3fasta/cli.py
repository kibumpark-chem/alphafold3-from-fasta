"""Command line: `af3 ...` (the bash wrapper ../af3 runs `python3 -m af3fasta ...`)."""
import argparse
import os
import sys

from af3fasta import __version__

USAGE = """\
AlphaFold 3 from FASTA files  (v{v})          af3 = {cmd}

  af3 my_protein.fasta          predict the structure(s); results go to {results}
  af3 check my_protein.fasta    show what would happen (size, GPU, time) without submitting
  af3 status                    how far along are my predictions?
  af3 cancel                    stop everything that is still queued/running
  af3 setup                     one-time setup: your AlphaFold 3 weights and your default folder

One FASTA file = one prediction; every sequence in the file is a chain of the same model.
Give several files (or a folder) to run several predictions. Examples and the full input
format (DNA, RNA, ligands, copies=N): {repo}/docs/INPUT_FORMAT.md

MSAs are reused automatically: a sequence already searched in any results folder you used
before is not searched again (`af3 check` shows "MSA: reuse" or "MSA: new search" per chain).

Options for predictions:
  --out DIR          results folder (default: {results}). A plain name such as
                     --out my_project goes {where}.
  --seeds N          random seeds per prediction (default 1; 5 x more models, slower)
  --samples N        models per seed (default 5)
  --split            treat every sequence of a FASTA file as its own prediction
  --gpu TIER         force a GPU tier from the config ({tiers})
  --force            redo predictions that already finished
  --msa-from PATH    also reuse MSAs from PATH: someone else's results folder, or AlphaFold 3
                     output (a folder or *_data.json file) from runs made without af3.
                     Can be given several times. Only exact sequence matches are reused.
  --email ADDRESS    where the "results ready" email goes (default: your cluster account email)
  --no-email         no email
  --weights DIR      folder with af3.bin / af3.bin.zst (default: {weights})
  --config FILE      site configuration (default: config/harvard_fasrc.ini or $AF3_CONFIG)
"""

SUBCOMMANDS = ('check', 'status', 'cancel', 'setup', 'summary', 'import-msa', 'escalate', 'help')


def build_parser(sub):
    p = argparse.ArgumentParser(prog='af3', add_help=False)
    p.add_argument('-h', '--help', action='store_true')
    p.add_argument('--config')
    p.add_argument('--out')
    if sub in ('run', 'check'):
        p.add_argument('files', nargs='*')
        p.add_argument('--seeds', type=int)
        p.add_argument('--samples', type=int)
        p.add_argument('--split', action='store_true')
        p.add_argument('--gpu')
        p.add_argument('--force', action='store_true')
        p.add_argument('--msa-from', action='append', metavar='PATH')
        p.add_argument('--email')
        p.add_argument('--no-email', action='store_true')
        p.add_argument('--weights')
        p.add_argument('--check', action='store_true')
    elif sub == 'cancel':
        p.add_argument('--yes', action='store_true')
    elif sub == 'import-msa':
        p.add_argument('files', nargs='+')
    elif sub == 'escalate':
        p.add_argument('--env', required=True)
        p.add_argument('--name', required=True)
        p.add_argument('--from-tier', required=True)
        p.add_argument('--running-job')
    elif sub == 'setup':
        p.add_argument('--weights')
        p.add_argument('--default-dir')
        p.add_argument('--accept-terms', action='store_true')
    return p


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    sub = argv.pop(0) if argv and argv[0] in SUBCOMMANDS else 'run'
    args = build_parser(sub).parse_args(argv)

    from af3fasta.config import Config, ConfigError, REPO
    from af3fasta.inputs import InputError
    from af3fasta.slurm import SlurmError
    try:
        if getattr(args, 'weights', None):
            os.environ['AF3_WEIGHTS'] = os.path.abspath(os.path.expanduser(args.weights))
        cfg = Config(args.config)
        cmd = os.environ.get('AF3_CMD', 'af3')
        if sub == 'help' or args.help or (sub == 'run' and not args.files):
            print(USAGE.format(v=__version__, cmd=cmd, repo=REPO, tiers=', '.join(t.name for t in cfg.tiers),
                               results=cfg.results_path(), weights=cfg.weights,
                               where='inside ' + cfg.results_base if cfg.results_base
                               else 'inside the folder you run af3 from'))
            return 0
        out = cfg.results_path(args.out)

        if sub in ('run', 'check'):
            from af3fasta.inputs import load_predictions
            from af3fasta.submit import run
            args.check = args.check or sub == 'check'
            args.out = out
            args.seeds = args.seeds or cfg.seeds
            args.samples = args.samples or cfg.samples
            if args.seeds < 1 or args.samples < 1:
                raise InputError('--seeds and --samples must be at least 1')
            predictions, warnings, binds = load_predictions(
                args.files, args.seeds, args.samples, cfg.json_version, split=args.split)
            binds |= set(cfg.extra_binds)
            return run(cfg, args, predictions, warnings, binds)
        if sub == 'status':
            from af3fasta.manage import status
            return status(cfg, out)
        if sub == 'summary':
            from af3fasta.manage import summary
            return summary(cfg, out)
        if sub == 'cancel':
            from af3fasta.manage import cancel
            return cancel(cfg, out, args.yes)
        if sub == 'import-msa':
            from af3fasta.manage import import_msa
            return import_msa(cfg, out, args.files)
        if sub == 'escalate':
            from af3fasta.submit import escalate
            return escalate(args.env, args.name, args.from_tier, args.running_job)
        if sub == 'setup':
            return setup(cfg, args)
    except (InputError, ConfigError, SlurmError) as e:
        print('\nERROR: {}'.format(e), file=sys.stderr)
        return 2
    except OSError as e:
        print('\nERROR: {} (check that the folder exists and that you can write to it)'.format(e),
              file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print('\nInterrupted.', file=sys.stderr)
        return 130
    return 0


UNSET_WORDS = ('home', 'none', 'unset')


def ask(question):
    """input() that returns None when nobody can answer (not a terminal)."""
    if not sys.stdin.isatty():
        return None
    try:
        return input(question).strip()
    except EOFError:
        return None


def check_writable(folder, what):
    from af3fasta.inputs import InputError
    folder = os.path.abspath(os.path.expanduser(folder))
    try:
        os.makedirs(folder, exist_ok=True)
    except OSError as e:
        raise InputError('cannot create the {} {} ({})'.format(what, folder, e.strerror))
    if not os.access(folder, os.W_OK | os.X_OK):
        raise InputError('you cannot write to the {} {}'.format(what, folder))
    return folder


def setup(cfg, args):
    """One-time setup: check the site, choose where results go, get the user's own weights.

    Choices are saved in ~/.af3fasta/settings.ini; running setup again shows and changes them.
    """
    from af3fasta.config import Config, settings_file, write_settings
    from af3fasta.submit import download_weights, find_weights
    ok = True
    for what, path in (('AlphaFold 3 container', cfg.container), ('genetic databases', cfg.databases)):
        found = os.path.exists(path)
        ok &= found
        print('{:<24} {}  {}'.format(what, 'OK     ' if found else 'MISSING', path))

    # 1) the default folder: used instead of the home folder for results and weights
    default = args.default_dir
    if default is None:
        print('\nDefault folder for af3. It is used instead of your home folder, which is small (about 100 GB):')
        print('results go to DEFAULT/af3_results and the weights (~1 GB) to DEFAULT/af3_weights. One prediction')
        print('takes 0.1-2 GB, so a folder in your lab\'s storage is best (ask your lab for its path).')
        print('  now: {}'.format(cfg.default_dir or 'none (results next to where you run af3, weights in {})'
                                 .format(cfg.site_weights)))
        default = ask('  Default folder (Enter = keep this, "home" = none): ')
    if default:
        if default.lower() in UNSET_WORDS:
            write_settings(default_dir=None)
        else:
            write_settings(default_dir=check_writable(default, 'default folder'))

    # 2) the user's own weights: an existing copy (--weights) is remembered; otherwise download one
    if args.weights:
        if not find_weights(cfg.weights):
            from af3fasta.inputs import InputError
            raise InputError('no af3.bin or af3.bin.zst in {}'.format(cfg.weights))
        write_settings(weights=cfg.weights)
    cfg = Config(cfg.path)
    w = find_weights(cfg.weights)
    print('\n{:<24} {}  {}'.format('your model weights', 'OK     ' if w else 'MISSING', w or cfg.weights))
    if not w:
        w = download_weights(check_writable(cfg.weights, 'weights folder'), assume_yes=args.accept_terms)

    if not ok:
        print('\nThe container or databases are missing: ask your cluster admins, or edit {}'.format(cfg.path))
    link_command()
    print('\nYour settings ({}):'.format(settings_file()))
    print('  default folder  {}'.format(cfg.default_dir or 'none'))
    print('  results go to   {}'.format(cfg.results_path()))
    print('                  (--out NAME puts a project in {})'.format(
        os.path.join(cfg.results_base, 'NAME') if cfg.results_base else 'NAME/ inside the folder you run af3 from'))
    print('  weights         {}'.format(w or cfg.weights + '   <- MISSING'))
    print('Run "af3 setup" again any time to change them.')
    if not w:
        print('\nNOT READY: the AlphaFold 3 weights are missing. Run "af3 setup" again in a terminal and type y to')
        print('download them, or point to a copy you already have: af3 setup --weights /folder/with/af3.bin')
    else:
        from af3fasta.config import REPO
        example = os.path.join(REPO, 'examples', '01_monomer_ubiquitin.fasta')
        home = os.path.expanduser('~')
        if example.startswith(home + os.sep):
            example = '~' + example[len(home):]
        print('\nReady. Open a new terminal, then try the first example:  af3 check {}'.format(example))
    return 0 if (ok and w) else 1


BASHRC_MARK = '# added by af3 setup: find commands in ~/bin in every kind of terminal'
BASHRC_LINE = 'case ":$PATH:" in *":$HOME/bin:"*) ;; *) export PATH="$HOME/bin:$PATH" ;; esac'


def ensure_bin_on_path():
    """Make sure every shell finds ~/bin. Returns the file changed, or None.

    RHEL/Rocky add ~/bin to PATH only in ~/.bash_profile, which login shells read (ssh, the
    OnDemand shell). Terminals in VS Code/Jupyter and srun sessions are non-login shells that
    read only ~/.bashrc, so there `af3` would be "command not found".
    """
    rc = os.path.expanduser('~/.bashrc')
    try:
        with open(rc) as f:
            text = f.read()
    except OSError:
        text = ''
    if BASHRC_MARK in text:
        return None
    with open(rc, 'a') as f:
        f.write('{}{}\n{}\n'.format('' if not text or text.endswith('\n') else '\n', BASHRC_MARK, BASHRC_LINE))
    return rc


def _is_af3_copy(path):
    """True if `path` is the `af3` launcher of a copy of this program (any clone, any place)."""
    real = os.path.realpath(path)
    return os.path.basename(real) == 'af3' and \
        os.path.isfile(os.path.join(os.path.dirname(real), 'af3fasta', 'cli.py'))


def link_command():
    """Put an `af3` link in ~/bin and make sure every kind of terminal finds it."""
    from af3fasta.config import REPO
    import shutil
    target = os.path.join(REPO, 'af3')
    link = os.path.expanduser('~/bin/af3')
    found = shutil.which('af3')
    changed = False
    if os.path.lexists(link) and os.path.realpath(link) == os.path.realpath(target):
        print('{:<24} {}  {}'.format('af3 command', 'OK     ', link))
    elif os.path.islink(link) and (_is_af3_copy(link) or not os.path.exists(link)):
        # a link to another (older, moved or deleted) copy of this program: point it here
        os.remove(link)
        os.symlink(target, link)
        print('{:<24} {}  {} -> {}'.format('af3 command', 'UPDATED', link, target))
        changed = True
    elif os.path.lexists(link) or (found and os.path.realpath(found) != os.path.realpath(target)):
        print('\nTip: another "af3" command already exists ({}); keep using {}'.format(
            link if os.path.lexists(link) else found, target))
        return
    else:
        os.makedirs(os.path.dirname(link), exist_ok=True)
        os.symlink(target, link)
        print('{:<24} {}  {} -> {}'.format('af3 command', 'CREATED', link, target))
        changed = True
    shell = os.path.basename(os.environ.get('SHELL', 'bash'))
    if shell != 'bash':
        print('Note: your shell is {}, not bash. If "af3" is not found, add ~/bin to PATH in its startup file, '
              'or type {}'.format(shell, target))
    try:
        rc = ensure_bin_on_path()
    except OSError as e:
        rc = None
        print('Note: could not update ~/.bashrc ({}); if "af3" is not found, type {} instead'.format(
            e.strerror, target))
    if rc:
        print('{:<24} {}  one line in {} so every terminal finds af3'.format('af3 on PATH', 'ADDED  ', rc))
        changed = True
    if changed:
        print('Open a new terminal (or run: source ~/.bashrc); then you can simply type:  af3 help')
