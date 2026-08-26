# Two-stage karyotype-fitness landscape simulation

This repository studies how chromosome-missegregation rates before and after
an intervention interact with the fitness landscape governing karyotype
evolution. It combines a bounded agent-based model (ABM), synthetic Gaussian
random-field (GRF) fitness landscapes, and ALFA-K local landscape inference.

The central experiment asks two different questions for every generating
landscape:

1. What happens when the original fitness landscape remains fixed and only the
   population distribution and missegregation rate change?
2. What happens when phase 2 instead uses the local landscape inferred by
   ALFA-K from that exact phase-1 lineage?

The first scenario is the fixed-landscape control. The second tests the
consequences of using an inference-conditioned local fitness map. It is **not**
evidence that treatment or the microenvironment changed the biological
landscape; that claim would require an independently specified phase-2
selection pressure or new longitudinal measurements under the altered
condition.

## Experimental design

Each karyotype is a vector of integer copy numbers for chromosomes 1–22.
Chromosome-specific copy-number bounds and reference ploidy are derived from
the bundled untreated PDX reference data. The diploid state is excluded from
the modeled tumor population. Cell division, death, missegregation, and
population culling occur in the ABM at 0.1-day integration steps.

At a division, the number of chromosome-copy errors is sampled as
`Binomial(total chromosome copies, p_mis)`. Each selected copy produces a
one-copy gain in one daughter and a one-copy loss in the other, subject to the
empirical copy-number bounds or the finite ALFA-K support described below.
Thus `p_mis` is a per-chromosome-copy error probability per division, not the
probability that a cell has any error.

Twenty GRF landscapes are generated with one wavelength from each stratum of
a one-dimensional Latin hypercube over λ ∈ [0.2, 1.6]. Smaller λ produces
rougher local variation; larger λ produces smoother variation at the scale of
neighboring karyotypes. Exact seeds, centroids, wavelengths, and file digests
are recorded in `data/landscapes/grf_generation_parameters.csv`.

Both phases use the same deterministic 10-point Latin hypercube over
`p_mis ∈ [0.00025, 0.01]` (0.025%–1.0%). Its Cartesian product gives the full
10 × 10 interaction matrix, while the diagonal supplies an exact continuation
control (`p_mis_phase2 = p_mis_phase1`) for every phase-1 lineage. Every rate
pair has 10 matched stochastic replicates under both phase-2 scenarios.

| Phase-2 scenario | Initial population | Operative fitness map | Purpose |
|---|---|---|---|
| `preserved_grf` | Complete phase-1 endpoint, rescaled to 10,000 cells | Original bounded generating GRF | Fixed-landscape control |
| `phase1_alfak` | Phase-1 endpoint states with finite ALFA-K predictions, rescaled to 10,000 cells | ALFA-K map fitted to that landscape × phase-1 rate × replicate | Inference-conditioned local-map scenario |

The preserved-GRF scenario is the primary biological experiment: changing
`p_mis` changes movement through a fixed landscape, not the landscape itself.
The ALFA-K scenario is a secondary inference-conditioned sensitivity analysis.
The two scenarios share the generating landscape, phase-1 lineage, phase-2
rate, replicate ID, and random seed. This paired design isolates the effect of
the operative phase-2 map as far as the different finite supports permit.

### Why finite support is reported explicitly

[ALFA-K](https://doi.org/10.1038/s41467-025-67750-0) estimates a local
landscape around longitudinally observed karyotypes and assumes that fitness
is static within an observation window. It does not estimate the complete
22-dimensional karyotype space. The `phase1_alfak` scenario therefore:

- retains only phase-1 endpoint cells with finite ALFA-K fitness estimates;
- rejects attempted daughter states outside that fitted support; and
- records retained cell fraction, retained karyotype fraction, attempted
  daughters, and support-rejection fraction for every run.

These diagnostics are part of the primary interpretation, not optional quality
control. Phase-2 outcomes are evaluated directly; the pipeline does not repeat
the synthetic and experimental validation already presented in the ALFA-K
paper.

## Initial HPC test set

The first cluster run deliberately uses two of the 20 generated landscapes:

- `landscape_02`: lowest wavelength in Q1 (λ = 0.2000083; rough contrast)
- `landscape_20`: highest wavelength in Q3 (λ = 1.1964675; smoother contrast)

The deterministic selection is stored in
`data/landscapes/test_set/manifest.csv`. HPC scripts use it by default. Set
`LANDSCAPE_MANIFEST=data/landscapes/manifest.csv` only after the test run is
reviewed and approved.

The test set contains 200 phase-1 trajectories and 4,000 phase-2 trajectories:

```text
phase 1: 2 landscapes × 10 p_mis values × 10 replicates = 200
phase 2: 2 scenarios × 2 landscapes × 10 p_mis1 × 10 replicates × 10 p_mis2 = 4,000
```

The later full 20-landscape run would contain 2,000 phase-1 and 40,000 phase-2
trajectories.

## Pipeline

| Stage | Script | Output |
|---|---|---|
| 1. Reference support | `01_reference_ploidy/01_derive_reference_ploidy.R` | PDX-informed ploidy and copy-number bounds |
| 2. Landscapes | `02_landscape_generation/02_generate_landscapes.R` | GRFs, generation manifest, deterministic test set |
| 3. Phase-1 ABM | `03_bounded_grf_abm/03_run_bounded_grf_abm.R` | Phase-1 trajectories and endpoints |
| 4. Phase-1 ALFA-K | `04_alfak_inference/04_fit_alfak_landscapes.R` | One local fitted landscape per phase-1 lineage |
| 5. Phase-2 ABM | `05_phase2_inferred_abm/05_run_phase2_inferred_abm.R` | Both paired scenarios over the 10 × 10 rate grid |
| 6. Analysis | `07_phase2_scenario_analysis/07_compare_phase2_scenarios.R` | Preserved-GRF trajectories, memory, transient responses, stationarity, matched continuation controls, and secondary scenario contrasts |
| 7. Results assembly | `08_phase2_visualization/08_make_phase2_figures.R` | Validated combined tables and publication-ready PNG and SVG figures |

Phase-1 ALFA-K fits must finish before phase 2. There is intentionally no
phase-2 ALFA-K refit: the scientific comparison is between simulated outcomes,
not another validation of the inference algorithm.

## Output structure

All current-run outputs use the structure below. Generated outputs, including
historical exploratory runs, are excluded from version control:

```text
outputs/
├── parameters/
│   ├── p_mis_phase1_lhs.csv
│   └── p_mis_phase2_lhs.csv
├── phase1/
│   ├── abm/<landscape>/<p_mis_phase1>/<replicate>/
│   │   ├── abm_observations.rds
│   │   ├── final_karyotypes.csv
│   │   ├── trajectory_summary.csv
│   │   └── run_metadata.rds
│   ├── alfak/<landscape>/<p_mis_phase1>/<replicate>/
│   │   ├── landscape.Rds
│   │   └── fit_metadata.rds
│   └── status/
└── phase2/
    ├── abm/<scenario>/<landscape>/<p_mis_phase1>/<replicate>/<p_mis_phase2>/
    │   ├── phase2_initialization.rds
    │   ├── abm_observations.rds
    │   ├── final_karyotypes.csv
    │   └── run_metadata.rds
    ├── status/
    ├── analysis/
    │   ├── by_landscape/<landscape>/
    │   │   ├── phase1_endpoint_metrics.csv
    │   │   ├── phase2_scenario_metrics.csv
    │   │   ├── phase2_paired_contrasts.csv
    │   │   ├── preserved_grf_trajectory_metrics.csv
    │   │   ├── preserved_grf_transient_metrics.csv
    │   │   ├── preserved_grf_no_change_contrasts.csv
    │   │   ├── preserved_grf_history_memory.csv
    │   │   ├── preserved_grf_history_half_life.csv
    │   │   ├── preserved_grf_rate_effects_over_time.csv
    │   │   └── preserved_grf_initial_state_response.csv
    │   └── combined/
    │       ├── *_metrics.csv
    │       ├── *_distribution_summary.csv
    │       └── figure_manifest.csv
    └── figures/
        ├── main/
        └── supplementary/
```

Directory names contain both the LHS index and exact rate, for example
`p_mis_03_0.00481234`. Individual-run metadata contain seeds, file digests,
model version, input provenance, landscape source, support coverage, and
rejection counts. A completed run with matching provenance is skipped safely
on restart.

## Analysis outputs and figures

The combined directory contains raw replicate-level tables and summaries with
`n`, mean, standard deviation, median, and interquartile range for every rate
pair. Preserved-GRF intervention contrasts are computed against the exact
matched diagonal continuation from the same phase-1 lineage. The secondary
landscape contrasts are always `phase1_alfak − preserved_grf`.

Primary figures are saved as both 300-dpi PNG and editable vector SVG:

1. Phase-1 fitness versus diversity.
2. Time-resolved contributions of phase-1 history, phase-2 rate, and their
   interaction.
3. Population-distribution memory decay and its empirical half-life.
4. Starting-state modifiers of the phase-2 response and the relationship
   between GRF wavelength and history persistence.
5. Cumulative fitness and effective-diversity responses relative to the
   matched no-change continuation.
6. Terminal preserved-GRF fitness and effective diversity.

Raw change-score heatmaps and ALFA-K finite-support diagnostics are
supplementary because a change score can depend on phase 1 even when the
terminal state depends only on phase 2. `figure_manifest.csv` gives the exact
title, role, and path of every rendered figure.

### Preserved-GRF estimands

The ABM is Markovian: phase-1 `p_mis` affects phase 2 through the population at
the intervention boundary. It is therefore expected to lose a direct endpoint
association if different histories converge under a common phase-2 rate. The
primary estimands are instead:

- excess between-history total-variation distance above within-history
  stochastic dispersion;
- empirical history half-life (first of two consecutive observations at or
  below 50%) and residual endpoint memory;
- cumulative fitness and effective-diversity response, maximum fitness loss,
  peak diversity, and dominant-karyotype turnover;
- late-time fitness/diversity slopes and terminal step-to-step distribution
  distance as stationarity diagnostics; and
- the extent to which starting fitness, effective diversity, and dominant
  fraction modify the response to phase-2 `p_mis`.

Rate-effect and starting-state models report effect sizes rather than treating
timepoints or cells as independent replicates. The independent phase-1
lineages are the stochastic replicate units. Two landscapes remain a pilot;
generalization across topology requires the full landscape set.

The original generating GRF is used as the common reference when comparing
fitness between scenarios. ALFA-K fitness values are local relative estimates
and should not be compared numerically to GRF values as though they shared an
absolute biological scale.

## Running locally

Use an R installation with C++17 support. Dependency versions are recorded in
`renv.lock`; `renv::restore()` can recreate the project library. Install the
bundled ALFA-K package before running the ABMs:

```sh
export R_LIBS_USER=/path/to/persistent/Rlib
R CMD INSTALL --preclean -l "$R_LIBS_USER" packages/alfakR
Rscript 01_reference_ploidy/01_derive_reference_ploidy.R .
Rscript 02_landscape_generation/02_generate_landscapes.R . 20
```

Each simulation script accepts indices so local smoke tests and Slurm array
elements run exactly one owned output subtree:

```sh
Rscript 03_bounded_grf_abm/03_run_bounded_grf_abm.R . 1 1 1 1
Rscript 04_alfak_inference/04_fit_alfak_landscapes.R . 1 45 1 1
Rscript 05_phase2_inferred_abm/05_run_phase2_inferred_abm.R . 1 1 1 1 1 preserved_grf
Rscript 05_phase2_inferred_abm/05_run_phase2_inferred_abm.R . 1 1 1 1 1 phase1_alfak
```

For the cluster workflow, task counts, chunking, retry behavior, and submission
commands, see [`hpc/README.md`](hpc/README.md). Scientific details and
interpretation boundaries are also summarized in
[`docs/PHASE2_DESIGN.md`](docs/PHASE2_DESIGN.md).

## Reproducibility and interpretation

- Landscape and shared phase-1/phase-2 LHS seeds are fixed.
- Paired phase-2 scenarios use the same ABM seed for a given landscape, rate
  pair, and replicate.
- Every generated landscape and major input is protected by recorded digests.
- Failed tasks return non-zero status; missing grid cells stop downstream
  analysis rather than being silently averaged.
- The two-landscape run is a computational and interpretive pilot, not a basis
  for population-level claims across landscape topology.
- The 20 generated landscapes sample wavelength, but they are synthetic
  replicates rather than biological tumors.
- Results conditional on the ALFA-K scenario must be discussed together with
  support coverage and rejection diagnostics.

## Reference

Beck RJ, Li T, Andor N. *ALFA-K: Local adaptive mapping of karyotype fitness
landscapes.* Nature Communications 17, 1015 (2026).
[https://doi.org/10.1038/s41467-025-67750-0](https://doi.org/10.1038/s41467-025-67750-0)
