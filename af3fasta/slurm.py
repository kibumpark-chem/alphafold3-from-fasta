"""Thin wrappers around sbatch / squeue / sacct / scancel / scontrol."""
import getpass
import os
import shutil
import subprocess


class SlurmError(Exception):
    pass


def _run(cmd):
    try:
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    except OSError as e:
        raise SlurmError('could not run {}: {}'.format(cmd[0], e))
    return p.returncode, p.stdout, p.stderr


def available():
    return shutil.which('sbatch') is not None and shutil.which('squeue') is not None


def user():
    return os.environ.get('USER') or getpass.getuser()


def sbatch(options, script, args=()):
    """Submit; return the job id (string). `options` is a list of sbatch flags."""
    cmd = ['sbatch', '--parsable'] + list(options) + [script] + list(args)
    code, out, err = _run(cmd)
    if code != 0:
        raise SlurmError('sbatch failed: {}\n  command: {}'.format(err.strip(), ' '.join(cmd)))
    return out.strip().split(';')[0]


def my_jobs():
    """Your queued/running jobs, array tasks expanded: [{id, partition, state, name, reason}]."""
    code, out, err = _run(['squeue', '-h', '-r', '-u', user(), '-o', '%i|%P|%T|%j|%r'])
    if code != 0:
        raise SlurmError('squeue failed: ' + err.strip())
    jobs = []
    for line in out.splitlines():
        parts = line.split('|')
        if len(parts) >= 5:
            jobs.append({'id': parts[0], 'partition': parts[1], 'state': parts[2],
                         'name': parts[3], 'reason': parts[4]})
    return jobs


def count_in_partitions(jobs, partitions):
    return sum(1 for j in jobs if set(j['partition'].split(',')) & set(partitions))


def finished_states(job_ids):
    """{job id: state} for jobs that left the queue (COMPLETED, FAILED, TIMEOUT, ...)."""
    ids = sorted({str(j) for j in job_ids if j})
    if not ids or shutil.which('sacct') is None:
        return {}
    code, out, _ = _run(['sacct', '-n', '-P', '-X', '-j', ','.join(ids), '-o', 'JobID,State'])
    states = {}
    if code == 0:
        for line in out.splitlines():
            if '|' in line:
                jid, st = line.split('|', 1)
                states[jid] = st.split()[0] if st else st
    return states


def cancel(job_ids):
    ids = [str(j) for j in job_ids if j]
    if ids:
        code, _, err = _run(['scancel'] + ids)
        if code != 0:
            raise SlurmError('scancel failed: ' + err.strip())


def set_dependency(job_id, dependency):
    code, _, err = _run(['scontrol', 'update', 'JobId={}'.format(job_id), 'Dependency={}'.format(dependency)])
    if code != 0:
        raise SlurmError('scontrol update failed: ' + err.strip())
