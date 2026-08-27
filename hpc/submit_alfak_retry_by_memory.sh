#!/bin/bash
# Retry only unfinished phase-1 ALFA-K fits through increasing Slurm memory tiers.

set -euo pipefail

PROJECT_DIR=${PROJECT_DIR:-$(pwd)}
RESULTS_DIR=${RESULTS_DIR:-"$PROJECT_DIR/results"}
LOG_DIR=${LOG_DIR:-"$RESULTS_DIR/logs"}
MANIFEST_DIR=${MANIFEST_DIR:-"$RESULTS_DIR/manifests/alfak_retry_$(date +%Y%m%d_%H%M%S)"}
R_LIBS_USER=${R_LIBS_USER:?Export R_LIBS_USER before submitting.}
ALFAKR_SOURCE=${ALFAKR_SOURCE:-"$PROJECT_DIR/packages/alfakR"}
ALFAKR_COMPILE=${ALFAKR_COMPILE:-false}
R_MODULE=${R_MODULE:-}
NBOOT=${NBOOT:-45}
FITS_PER_TASK=${FITS_PER_TASK:-1}
QOS=${QOS:-large}
TIME_LIMIT=${TIME_LIMIT:-1-00:00:00}
MEMORY_TIERS=${MEMORY_TIERS:-"32G 64G 128G 256G 512G"}
POLL_SECONDS=${POLL_SECONDS:-60}

mkdir -p "$LOG_DIR" "$MANIFEST_DIR"
if [[ "$FITS_PER_TASK" -lt 1 ]]; then
  echo "FITS_PER_TASK must be a positive integer." >&2
  exit 2
fi

run_rscript() {
  if [[ -n "$R_MODULE" ]]; then module load "$R_MODULE"; fi
  Rscript "$@"
}

pending_count() {
  awk 'NR > 1 { n++ } END { print n + 0 }' "$1"
}

wait_for_job() {
  local job_id=$1
  local queued
  while true; do
    if ! queued=$(squeue -h -j "$job_id" -o "%i"); then
      echo "Could not query Slurm job $job_id; refusing to submit another tier." >&2
      return 1
    fi
    if [[ -z "$queued" ]]; then return 0; fi
    sleep "$POLL_SECONDS"
  done
}

attempt=0
for memory in $MEMORY_TIERS; do
  attempt=$((attempt + 1))
  manifest="$MANIFEST_DIR/phase1_pending_${attempt}_${memory//[^[:alnum:]]/}.csv"
  run_rscript "$PROJECT_DIR/hpc/build_alfak_pending_manifest.R" "$PROJECT_DIR" phase1 "$manifest" "$NBOOT"
  pending=$(pending_count "$manifest")
  echo "Phase-1 ALFA-K pending before ${memory}: $pending"
  if [[ "$pending" -eq 0 ]]; then exit 0; fi

  array_count=$(( (pending + FITS_PER_TASK - 1) / FITS_PER_TASK ))
  job_id=$(sbatch --parsable \
    --job-name="mis-p1-alfak-${memory//[^[:alnum:]]/}" \
    --qos="$QOS" --time="$TIME_LIMIT" --cpus-per-task=1 --mem="$memory" \
    --array=1-"$array_count" \
    --output="$LOG_DIR/%x_%A_%a.out" --error="$LOG_DIR/%x_%A_%a.err" \
    --export=ALL,PROJECT_DIR="$PROJECT_DIR",R_LIBS_USER="$R_LIBS_USER",ALFAKR_SOURCE="$ALFAKR_SOURCE",ALFAKR_COMPILE="$ALFAKR_COMPILE",R_MODULE="$R_MODULE",FITS_PER_TASK="$FITS_PER_TASK",ALFAK_MANIFEST="$manifest" \
    "$PROJECT_DIR/hpc/run_inference_array.sbatch")
  echo "Submitted phase-1 ALFA-K at ${memory}: $job_id"
  wait_for_job "$job_id"
done

final_manifest="$MANIFEST_DIR/phase1_pending_final.csv"
run_rscript "$PROJECT_DIR/hpc/build_alfak_pending_manifest.R" "$PROJECT_DIR" phase1 "$final_manifest" "$NBOOT"
pending=$(pending_count "$final_manifest")
if [[ "$pending" -gt 0 ]]; then
  echo "Phase-1 ALFA-K still has $pending unfinished fit(s): $final_manifest" >&2
  exit 1
fi
