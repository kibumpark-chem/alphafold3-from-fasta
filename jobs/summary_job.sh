#!/usr/bin/env bash
# =============================================================================
# CPU job that runs after all GPU jobs of a submission (afterany): writes
# summary.csv / SUMMARY.txt / HOW_TO_READ_RESULTS.txt in the results folder.
# Slurm emails you when it ends (--mail-type set by `af3`), so this is the
# "your results are ready" message.
#
#   sbatch --dependency=afterany:... summary_job.sh ENV_FILE
# =============================================================================
set -uo pipefail
# shellcheck source=/dev/null
source "$1"
export PYTHONPATH="$AF3_REPO${PYTHONPATH:+:$PYTHONPATH}"
"$AF3_HOST_PYTHON" -m af3fasta summary --out "$AF3_OUT" --config "$AF3_CONFIG"
