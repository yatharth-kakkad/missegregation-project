#!/bin/bash
# One array element runs one phase-2 ABM simulation:
# one scenario x one landscape x one phase-1 rate x one replicate x one phase-2 rate.
# Submit with --array=1-${N}, chunked with TASK_OFFSET when N exceeds the
# cluster MaxArraySize. N = 2 scenarios * n_landscapes * 10 * 10 * 10.
#SBATCH --job-name=phase2-grf-abm
#SBATCH --cpus-per-task=1
#SBATCH --time=1-00:00:00
#SBATCH --mem=4G
#SBATCH --qos=large

set -euo pipefail
: "${PROJECT_DIR:?Export PROJECT_DIR before submitting.}"
: "${R_LIBS_USER:?Export R_LIBS_USER before submitting.}"
: "${SLURM_ARRAY_TASK_ID:?Submit through Slurm.}"

export LANDSCAPE_MANIFEST=${LANDSCAPE_MANIFEST:-data/landscapes/test_set/manifest.csv}
n_landscapes=$(Rscript -e 'p<-Sys.getenv("PROJECT_DIR"); source(file.path(p,"R","project_helpers.R")); cat(nrow(read_landscape_manifest(p)))')
n_p1=$(Rscript -e 'p<-Sys.getenv("PROJECT_DIR"); source(file.path(p,"R","project_helpers.R")); cat(nrow(read_phase_parameters(p,"phase1")))')
n_p2=$(Rscript -e 'p<-Sys.getenv("PROJECT_DIR"); source(file.path(p,"R","project_helpers.R")); cat(nrow(read_phase_parameters(p,"phase2")))')
n_replicates=${N_REPLICATES:-10}
scenarios=(preserved_grf phase1_alfak)
n_scenarios=${#scenarios[@]}
per_replicate=$(( n_p2 * n_scenarios ))
per_phase1_rate=$(( n_replicates * per_replicate ))
per_landscape=$(( n_p1 * per_phase1_rate ))
total_tasks=$(( n_landscapes * per_landscape ))
task_id=$(( ${TASK_OFFSET:-0} + SLURM_ARRAY_TASK_ID ))
if (( task_id < 1 || task_id > total_tasks )); then
  echo "Phase-2 ABM task id out of range: $task_id (valid 1-${total_tasks})" >&2
  exit 1
fi
zero_based=$(( task_id - 1 ))
p2_index=$(( zero_based % n_p2 + 1 ))
scenario_index=$(( (zero_based / n_p2) % n_scenarios ))
replicate_id=$(( (zero_based / per_replicate) % n_replicates + 1 ))
phase1_index=$(( (zero_based / per_phase1_rate) % n_p1 + 1 ))
landscape_index=$(( zero_based / per_landscape + 1 ))
scenario=${scenarios[$scenario_index]}

cd "$PROJECT_DIR"
Rscript 05_phase2_inferred_abm/05_run_phase2_inferred_abm.R \
  "$PROJECT_DIR" "${SLURM_CPUS_PER_TASK:-1}" "$landscape_index" "$phase1_index" "$replicate_id" "$p2_index" "$scenario" \
  "${N_STEPS_PHASE2:-2000}"
