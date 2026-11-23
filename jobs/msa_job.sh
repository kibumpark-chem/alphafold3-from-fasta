#!/usr/bin/env bash
# =============================================================================
# CPU job (Slurm array): MSA + template search for ONE unique chain per task.
# Submitted by `af3`; you never need to run this by hand.
#
#   sbatch --array=0-N ... msa_job.sh ENV_FILE TASK_LIST
#
# Task i takes line i+1 of TASK_LIST: a cache key such as protein_3f9a... .
# The cache folder <cache>/<key>/ already holds input.json (a one-chain AF3
# input). This runs AF3's own data pipeline on it (run_alphafold.py
# --norun_inference: jackhmmer for proteins, nhmmer for RNA, plus the template
# search) and stores the result as <cache>/<key>/data.json + DONE.
#
# Why one chain per task: AF3 searches every chain on its own anyway and only
# pairs MSAs across chains later, when it featurises the full complex. So the
# result can be reused for any complex containing this chain, and all chains
# of a complex are searched in parallel.
#
# Safe to rerun or requeue: a finished key is skipped, and AF3 writes its
# output only at the very end.
# =============================================================================
set -uo pipefail
ENV_FILE=$1
TASKS=$2
# shellcheck source=/dev/null
source "$ENV_FILE"

key=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$TASKS")
dir="$AF3_CACHE/$key"
[ -n "$key" ] && [ -f "$dir/input.json" ] || { echo "no task $SLURM_ARRAY_TASK_ID in $TASKS" >&2; exit 2; }
if [ -f "$dir/DONE" ]; then
  echo "$key: already done"; exit 0
fi

ncpu=${SLURM_CPUS_PER_TASK:-8}
tmp="$dir/tmp_${SLURM_JOB_ID}"
rm -rf "$tmp"; mkdir -p "$tmp"
echo "$(date '+%F %T') $key ($(head -1 "$dir/info.txt" | cut -f1,2,3)) on $(hostname), $ncpu CPUs"

# Every path the container needs, bound at the same path inside.
binds="$AF3_DATABASES,$AF3_CACHE"

"$AF3_RUNTIME" exec --bind "$binds" "$AF3_CONTAINER" \
  python "$AF3_RUN_ALPHAFOLD" \
    --json_path="$dir/input.json" \
    --output_dir="$tmp" \
    --db_dir="$AF3_DATABASES" \
    --norun_inference \
    --force_output_dir \
    --jackhmmer_n_cpu="$ncpu" \
    --nhmmer_n_cpu="$ncpu"
status=$?

result="$tmp/$key/${key}_data.json"
if [ $status -eq 0 ] && [ -s "$result" ]; then
  mv "$result" "$dir/data.json" && touch "$dir/DONE" && rm -rf "$tmp"
  echo "$(date '+%F %T') $key: done -> $dir/data.json"
else
  echo "$(date '+%F %T') $key: MSA search FAILED (exit $status); temporary files kept in $tmp" >&2
  exit 1
fi
