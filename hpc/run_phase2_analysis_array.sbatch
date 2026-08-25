#!/bin/bash
# One paired scenario-analysis task per selected landscape.
#SBATCH --job-name=phase2-analysis
#SBATCH --cpus-per-task=1
#SBATCH --time=1-00:00:00
#SBATCH --mem=4G
#SBATCH --qos=large

set -euo pipefail
: "${PROJECT_DIR:?Export PROJECT_DIR before submitting.}"
: "${R_LIBS_USER:?Export R_LIBS_USER before submitting.}"
: "${SLURM_ARRAY_TASK_ID:?Submit through Slurm.}"
export LANDSCAPE_MANIFEST=${LANDSCAPE_MANIFEST:-data/landscapes/test_set/manifest.csv}
if [[ -n "${R_MODULE:-}" ]]; then
  module load "$R_MODULE"
fi
cd "$PROJECT_DIR"
Rscript 07_phase2_scenario_analysis/07_compare_phase2_scenarios.R "$PROJECT_DIR" "$SLURM_ARRAY_TASK_ID"
