#!/bin/bash
set -euo pipefail

phase=${1:?Usage: run_alfak_inference_array.sh phase1|phase2}
: "${PROJECT_DIR:?Export PROJECT_DIR before submitting.}"
: "${R_LIBS_USER:?Export R_LIBS_USER before submitting.}"
: "${SLURM_ARRAY_TASK_ID:?Submit through Slurm.}"
if [[ -n "${R_MODULE:-}" ]]; then module load "$R_MODULE"; fi
case "$phase" in
  phase1) script=04_alfak_inference/04_fit_alfak_landscapes.R ;;
  phase2) script=06_phase2_alfak_inference/06_fit_phase2_landscapes.R ;;
  *) echo "Unknown phase: $phase" >&2; exit 2 ;;
esac

fits_per_task=${FITS_PER_TASK:-100}
fit_start=$(( (SLURM_ARRAY_TASK_ID - 1) * fits_per_task + 1 ))
args=("$PROJECT_DIR" 1 45 "$fit_start" "$fits_per_task")
if [[ -n "${ALFAK_MANIFEST:-}" ]]; then args+=("$ALFAK_MANIFEST"); fi
cd "$PROJECT_DIR"
exec Rscript "$script" "${args[@]}"
