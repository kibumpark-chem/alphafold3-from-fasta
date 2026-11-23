"""Command line: `af3 ...` (the bash wrapper ../af3 runs `python3 -m af3fasta ...`)."""
import argparse
import os
import sys

from af3fasta import __version__

USAGE = """\
AlphaFold 3 from FASTA files  (v{v})          af3 = {cmd}

  af3 my_protein.fasta          predict the structure(s); results go to ./af3_results/
  af3 check my_protein.fasta    show what would happen (size, GPU, time) without submitting
  af3 status                    how far along are my predictions?
  af3 cancel                    stop everything that is still queued/running
  af3 setup                     one-time download of your copy of the AlphaFold 3 weights

One FASTA file = one prediction; every sequence in the file is a chain of the same model.
Give several files (or a folder) to run several predictions. Examples and the full input
format (DNA, RNA, ligands, copies=N): {repo}/docs/INPUT_FORMAT.md

MSAs are reused automatically: a sequence already searched in any results folder you used
before is not searched again (`af3 check` shows "MSA: reuse" or "MSA: new search" per chain).

Options for predictions:
  --out DIR          results folder (default: ./af3_results)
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
  --weights DIR      folder with af3.bin / af3.bin.zst (default: ~/af3_weights)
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
            print(USAGE.format(v=__version__, cmd=cmd, repo=REPO, tiers=', '.join(t.name for t in cfg.tiers)))
            return 0
        out = args.out or cfg.output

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
            return setup(cfg, args.accept_terms)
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


def setup(cfg, accept_terms):
    """Check the site config and download the user's own copy of the weights."""
    from af3fasta.submit import download_weights, find_weights
    ok = True
    for what, path in (('AlphaFold 3 container', cfg.container), ('genetic databases', cfg.databases)):
        found = os.path.exists(path)
        ok &= found
        print('{:<24} {}  {}'.format(what, 'OK     ' if found else 'MISSING', path))
    w = find_weights(cfg.weights)
    print('{:<24} {}  {}'.format('your model weights', 'OK     ' if w else 'MISSING', w or cfg.weights))
    if not w:
        w = download_weights(cfg.weights, assume_yes=accept_terms)
    if not ok:
        print('\nThe container or databases are missing: ask your cluster admins, or edit {}'.format(cfg.path))
    link_command()
    return 0 if (ok and w) else 1


def link_command():
    """Put an `af3` link in ~/bin so users can type plain `af3` (Rocky/RHEL put ~/bin on PATH)."""
    from af3fasta.config import REPO
    import shutil
    target = os.path.join(REPO, 'af3')
    found = shutil.which('af3')
    if found and os.path.realpath(found) == os.path.realpath(target):
        print('{:<24} {}  {}'.format('af3 command', 'OK     ', found))
        return
    link = os.path.expanduser('~/bin/af3')
    if os.path.lexists(link) or found:
        print('\nTip: an "af3" command already exists ({}); keep using {}'.format(found or link, target))
        return
    os.makedirs(os.path.dirname(link), exist_ok=True)
    os.symlink(target, link)
    print('{:<24} {}  {} -> {}'.format('af3 command', 'CREATED', link, target))
    print('From your next login you can simply type:  af3 my_protein.fasta')
