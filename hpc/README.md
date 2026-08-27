# HPC execution (Slurm)

Load an R module with C++17 support, then use a persistent library location;
do not use node-local temporary storage for `R_LIBS_USER`.

```sh
export PROJECT_DIR=/path/to/Missegregation_Project
export R_LIBS_USER=/path/to/persistent/Rlib
export LANDSCAPE_MANIFEST=data/landscapes/test_set/manifest.csv
cd "$PROJECT_DIR"
Rscript hpc/install_r_environment.R "$PROJECT_DIR"
```

The setup step installs all CRAN dependencies and recompiles `alfakR` from
source for the cluster's Linux architecture. It requires network access to
CRAN (or set `R_REPOSITORY` to the institution's CRAN mirror) and a C++17
compiler. Run it on a login or build node, not in every array task.

Generate the two shared prerequisites once:

```sh
Rscript 01_reference_ploidy/01_derive_reference_ploidy.R "$PROJECT_DIR"
Rscript 02_landscape_generation/02_generate_landscapes.R "$PROJECT_DIR" 20
```

The second command accepts the landscape count as its second argument. It
also writes `data/landscapes/grf_generation_parameters.csv`, which records
the exact GRF lambda, seeds, fixed settings, file digests, and centroid
coordinates for every generated landscape. It also selects the lowest-Q1 and
highest-Q3 wavelength landscapes into `data/landscapes/test_set/manifest.csv`.
The HPC scripts use that two-landscape manifest by default; set
`LANDSCAPE_MANIFEST=data/landscapes/manifest.csv` for the later full run.

Submit the phase-1 ABM as one independent array element per ABM simulation:
one landscape, one phase-1 missegregation rate, and one replicate.

```sh
n_landscapes=$(Rscript -e 'cat(nrow(read.csv(Sys.getenv("LANDSCAPE_MANIFEST"), stringsAsFactors = FALSE)))')
phase1_tasks=$(( n_landscapes * 10 * 10 ))
sbatch --array=1-${phase1_tasks} hpc/run_abm_array.sbatch
```

Wait for every ABM element to succeed. A failed simulation or fit returns a
non-zero exit code, so Slurm records the element as failed. Per-landscape
status files are written under `outputs/phase1/status/`; each simulation owns
one subtree under `outputs/phase1/abm/`.

Afterward, submit phase-1 ALFA-K fits with the retry driver. These fits are the
fitness source for the `phase1_alfak` phase-2 scenario. The driver builds a pending
manifest before every submission, so Slurm arrays contain only fits without a
complete, provenance-matching `fit_metadata.rds` and `landscape.Rds`.

```sh
MEMORY_TIERS="32G 64G 128G 256G 512G" FITS_PER_TASK=1 \
  bash hpc/submit_alfak_retry_by_memory.sh
```

Update the `#SBATCH` time and memory directives after a one-landscape ABM
smoke run and one-fit smoke run on the target cluster. The templates avoid
shared output writes: each array element owns a landscape or inference result.

## Phase 2

For every selected landscape, the second phase forms a 10 × 10 grid from one
shared Latin-hypercube rate set. Its diagonal contains exact no-change
continuations, and every grid cell
has 10 matched phase-1 lineages and two fitness scenarios: `preserved_grf` and
`phase1_alfak`. Phase 2 therefore contains
`2 × n_landscapes × 10 × 10 × 10` trajectories and requires completed phase-1
endpoints plus completed phase-1 ALFA-K fits. If the task count exceeds the
cluster MaxArraySize, submit chunks with `TASK_OFFSET`.

```sh
n_p1=$(Rscript -e 'source("R/project_helpers.R"); cat(nrow(read_phase_parameters(getwd(), "phase1")))')
n_p2=$(Rscript -e 'source("R/project_helpers.R"); cat(nrow(read_phase_parameters(getwd(), "phase2")))')
phase2_tasks=$(( 2 * n_landscapes * n_p1 * 10 * n_p2 ))
max_array_tasks=100000
offset=0
while [ "$offset" -lt "$phase2_tasks" ]; do
  chunk=$(( phase2_tasks - offset ))
  if [ "$chunk" -gt "$max_array_tasks" ]; then chunk=$max_array_tasks; fi
  sbatch --array=1-${chunk} --export=ALL,TASK_OFFSET=${offset} hpc/run_phase2_abm_array.sbatch
  offset=$(( offset + chunk ))
done
```

After all phase-2 ABMs succeed, compute the paired scenario analysis in one
task per selected landscape, then build the figures from its compact CSV
shards. This analyzes biological outcomes directly; it does not repeat the
published ALFA-K validation by re-fitting phase 2.

```sh
set -e
sbatch --wait --array=1-${n_landscapes} hpc/run_phase2_analysis_array.sbatch
Rscript 08_phase2_visualization/08_make_phase2_figures.R "$PROJECT_DIR"
```

The analysis array writes separate shards under
`outputs/phase2/analysis/by_landscape/`. The final R command first validates
that the complete expected grid is present, then writes combined replicate
tables, distribution summaries, a figure manifest, 300-dpi PNGs, and editable
SVGs under `outputs/phase2/analysis/combined/` and
`outputs/phase2/figures/{main,supplementary}/`.

The phase-2 array writes status tables under `outputs/phase2/status/`. A task
with complete provenance-matching metadata is skipped on resubmission; failed
tasks exit non-zero and can be rerun using the same array index and offset.
The default phase-2 duration is 2,000 integration steps. Set
`N_STEPS_PHASE2` before submission for a longer stationarity run; the duration
is recorded in provenance, so mismatched existing outputs are recomputed.
