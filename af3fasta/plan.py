"""Run-time estimates and GPU tier selection.

Run time per seed on one full A100 80GB comes from the AF3 performance docs
(compile-free inference, github.com/google-deepmind/alphafold3/docs/performance.md):

    tokens    1024  2048  3072  4096  5120
    seconds     62   275   703  1434  2547

Between those points we interpolate on a log-log scale; below 1024 we scale
with tokens^2 and above 5120 with tokens^2.6. A tier's `speed` multiplies
this (MIG slice ~2.8x slower, measured on FASRC). On top we add a fixed
overhead for starting the container, loading the weights, compiling the model
and featurising each seed on the CPU.

These numbers only set Slurm time limits and choose the GPU, so they are
deliberately rough and padded (SAFETY, MARGIN).
"""
import math

from af3fasta.common import slurm_time

A100_SECONDS_PER_SEED = [(1024, 62.0), (2048, 275.0), (3072, 703.0), (4096, 1434.0), (5120, 2547.0)]
SAFETY = 1.5            # time limit = SAFETY x estimate + MARGIN
MARGIN = 15 * 60
MIN_TIME_LIMIT = 60 * 60


def a100_seconds_per_seed(bucket, samples):
    pts = A100_SECONDS_PER_SEED
    if bucket <= pts[0][0]:
        t = pts[0][1] * (bucket / float(pts[0][0])) ** 2
    elif bucket >= pts[-1][0]:
        t = pts[-1][1] * (bucket / float(pts[-1][0])) ** 2.6
    else:
        for (n0, t0), (n1, t1) in zip(pts, pts[1:]):
            if n0 <= bucket <= n1:
                f = math.log(bucket / float(n0)) / math.log(n1 / float(n0))
                t = math.exp(math.log(t0) + f * (math.log(t1) - math.log(t0)))
                break
    # The trunk dominates; each extra diffusion sample adds roughly 5 %.
    return max(t, 6.0) * (0.75 + 0.05 * samples)


def estimate_seconds(pred, tier):
    """Expected wall time of one prediction on one GPU of this tier."""
    per_seed = tier.speed * a100_seconds_per_seed(pred.bucket, pred.samples)
    overhead = 300 + 20 * max(1.0, pred.bucket / 1024.0) * pred.seeds
    return overhead + pred.seeds * per_seed


def time_limit(seconds, tier):
    t = max(MIN_TIME_LIMIT, SAFETY * seconds + MARGIN)
    t = int(math.ceil(t / 900.0) * 900)  # whole quarter hours
    return min(t, tier.max_time)


def fits_in_time(seconds, tier):
    return SAFETY * seconds + MARGIN <= tier.max_time


class GpuJob(object):
    def __init__(self, tier):
        self.tier = tier
        self.predictions = []
        self.seconds = 0.0

    def add(self, pred, seconds):
        self.predictions.append(pred)
        self.seconds += seconds

    @property
    def time_limit(self):
        return time_limit(self.seconds, self.tier)

    @property
    def slurm_time(self):
        return slurm_time(self.time_limit)


def assign_tiers(predictions, tiers, used_slots, forced=None):
    """Pack predictions into GPU jobs.

    used_slots: {tier name: number of your jobs already queued/running there}.
    Returns (jobs, problems) where problems lists predictions that fit nowhere.
    """
    jobs = {t.name: [] for t in tiers}
    problems = []
    # Big ones first: they have the fewest options, and it packs better.
    for pred in sorted(predictions, key=lambda p: -p.bucket * p.seeds):
        candidates = [forced] if forced else [t for t in tiers if t.holds(pred.bucket)]
        placed = False
        reasons = []
        for tier in candidates:
            sec = estimate_seconds(pred, tier)
            if not fits_in_time(sec, tier):
                reasons.append('{}: would need more than its {} h limit'.format(
                    tier.name, tier.max_time // 3600))
                continue
            tier_jobs = jobs[tier.name]
            if len(tier_jobs) + used_slots.get(tier.name, 0) < tier.max_jobs:
                job = GpuJob(tier)
                tier_jobs.append(job)
            else:
                fitting = [j for j in tier_jobs if fits_in_time(j.seconds + sec, tier)]
                if not fitting:
                    reasons.append('{}: all {} job slots in use'.format(tier.name, tier.max_jobs))
                    continue
                job = min(fitting, key=lambda j: j.seconds)
            job.add(pred, sec)
            pred.tier, pred.estimate = tier, sec
            placed = True
            break
        if not placed:
            if not candidates:
                reasons.append('no GPU tier holds {} tokens'.format(pred.bucket))
            problems.append((pred, '; '.join(reasons)))
    ordered = [j for t in tiers for j in jobs[t.name]]
    return ordered, problems
