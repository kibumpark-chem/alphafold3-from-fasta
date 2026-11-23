#!/usr/bin/env bash
# =============================================================================
# GPU job: run AlphaFold 3 for the predictions listed in JOB_LIST, one after
# another. Submitted by `af3`; you never need to run this by hand.
#
#   sbatch --gres=gpu:1 ... gpu_job.sh ENV_FILE JOB_LIST TIER UNIFIED_MEMORY(0|1) MEM_FRACTION
#
# For each prediction NAME:
#   1. jobs/assemble.py    fills the MSAs + templates of every protein/RNA chain
#                          from the MSA cache into _pipeline/inputs/NAME.json
#   2. run_alphafold.py    --norun_data_pipeline (network only; no database search here)
#   3. jobs/postprocess.py pae.png, report.txt, scores, best_models/NAME.cif
# Progress is written to _pipeline/state/NAME.status for `af3 status`.
#
# If AF3 runs out of GPU memory, the prediction is resubmitted to the next
# (bigger) GPU tier of the config automatically (`python -m af3fasta escalate`).
# A prediction that already has scores is skipped, so rerunning is safe.
# =============================================================================
set -uo pipefail
ENV_FILE=$1
JOB_LIST=$2
TIER=$3
UNIFIED=${4:-0}
MEM_FRACTION=${5:-3.2}
# shellcheck source=/dev/null
source "$ENV_FILE"
export PYTHONPATH="$AF3_REPO${PYTHONPATH:+:$PYTHONPATH}"

set_status() {  # NAME STATE MESSAGE
  printf '%s\t%s\t%s\n' "$2" "$(date +%s)" "$3" > "$AF3_PIPE/state/$1.status"
}

# Everything the container must see, bound at the same path inside (duplicates removed).
binds=$({ printf '%s\n' "$AF3_OUT" "$AF3_CACHE" "$AF3_WEIGHTS" "$AF3_REPO"; tr ',' '\n' <<< "${AF3_BINDS:-}"; } \
        | awk 'NF && !seen[$0]++' | paste -sd, -)
in_container() { "$AF3_RUNTIME" exec --bind "$binds" "$@"; }

# Unified memory lets JAX spill GPU memory into CPU RAM (for very large inputs).
# `env` runs after the image's own environment setup, so these values win.
xla_env=()
if [ "$UNIFIED" = 1 ]; then
  xla_env=(env XLA_PYTHON_CLIENT_PREALLOCATE=false TF_FORCE_UNIFIED_MEMORY=true
           XLA_CLIENT_MEM_FRACTION="$MEM_FRACTION")
fi

echo "$(date '+%F %T') GPU job $SLURM_JOB_ID, tier $TIER, on $(hostname)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null || true

mapfile -t names < <(grep -v '^\s*$' "$JOB_LIST")
fail=0
for name in "${names[@]}"; do
  log="$AF3_PIPE/logs/${name}_${SLURM_JOB_ID}.log"
  if [ -f "$AF3_PIPE/metrics/$name.json" ]; then
    echo "== $name: already finished, skipping"; continue
  fi
  echo "== $name: start $(date '+%F %T')  (log: $log)"
  set_status "$name" RUNNING "on GPU (tier $TIER, $(hostname), job $SLURM_JOB_ID)"
  work="$AF3_PIPE/work/$name.json"

  # 1) full AF3 input = FASTA-derived input + cached MSAs/templates
  if ! in_container "$AF3_CONTAINER" python "$AF3_REPO/jobs/assemble.py" \
        --skeleton "$AF3_PIPE/inputs/$name.json" --cache "$AF3_CACHE" --out "$work" > "$log" 2>&1; then
    set_status "$name" FAILED "$(tail -n 1 "$log")"
    echo "== $name: FAILED to assemble input: $(tail -n 1 "$log")" >&2
    fail=1; continue
  fi

  # 2) AF3 refuses to overwrite: move output left by an interrupted run aside
  if [ -d "$AF3_OUT/$name" ]; then
    mkdir -p "$AF3_PIPE/old"
    mv "$AF3_OUT/$name" "$AF3_PIPE/old/${name}_incomplete_$(date +%Y%m%d-%H%M%S)"
  fi

  # 3) structure prediction
  in_container --nv "$AF3_CONTAINER" ${xla_env[@]+"${xla_env[@]}"} python "$AF3_RUN_ALPHAFOLD" \
      --json_path="$work" \
      --model_dir="$AF3_WEIGHTS" \
      --output_dir="$AF3_OUT" \
      --norun_data_pipeline \
      --num_diffusion_samples="$AF3_SAMPLES" \
      --jax_compilation_cache_dir="$AF3_PIPE/jax_cache" >> "$log" 2>&1
  rc=$?

  if [ $rc -eq 0 ] && [ -s "$AF3_OUT/$name/${name}_model.cif" ]; then
    # 4) pae.png, report.txt, scores
    if in_container "$AF3_CONTAINER" python "$AF3_REPO/jobs/postprocess.py" \
          --out "$AF3_OUT" --name "$name" --tier "$TIER" >> "$log" 2>&1; then
      set_status "$name" DONE "$(tail -n 1 "$log")"
    else
      set_status "$name" DONE "finished, but the report could not be written (see $log)"
    fi
    rm -f "$work"
    echo "== $name: done $(date '+%F %T')"
  elif grep -qiE "RESOURCE_EXHAUSTED|out of memory" "$log"; then
    echo "== $name: ran out of GPU memory on tier $TIER" >&2
    if new_job=$("$AF3_HOST_PYTHON" -m af3fasta escalate --env "$ENV_FILE" --name "$name" \
                 --from-tier "$TIER" --running-job "$SLURM_JOB_ID" 2>>"$log"); then
      set_status "$name" QUEUED "ran out of GPU memory on tier $TIER; resubmitted to a bigger GPU as job $new_job"
      echo "== $name: resubmitted as job $new_job"
    else
      set_status "$name" FAILED "ran out of GPU memory even on the largest GPU tier (see $log)"
      fail=1
    fi
  else
    set_status "$name" FAILED "AlphaFold 3 stopped with an error (exit $rc); see $log"
    echo "== $name: FAILED (exit $rc), see $log" >&2
    fail=1
  fi
done
exit $fail
