# Paired phase-2 fitness scenarios

For each selected GRF landscape, phase-1 `p_mis` value, matched replicate, and
phase-2 `p_mis` value, phase 2 runs two scenarios:

1. `preserved_grf`: continue the complete phase-1 endpoint on the original,
   chromosome-bounded generating GRF.
2. `phase1_alfak`: continue the endpoint states covered by that replicate's
   phase-1 ALFA-K fit on the fitted local landscape.

The design uses one shared 10-point Latin hypercube for phase 1 and phase 2,
giving a 10 × 10 rate-pair matrix, exact no-change continuations on the
diagonal, and 10 matched replicates per scenario:

`2 scenarios × n_landscapes × 10 × 10 × 10` phase-2 trajectories.

The scenario switch occurs between ALFA-K observation windows, so each fit
retains ALFA-K's static-within-window assumption. `phase1_alfak` uses the
documented finite ALFA-K prediction support rather than claiming a full
22-dimensional landscape. Unsupported phase-1 endpoint states are excluded
and the retained cell/karyotype fractions are recorded. Daughters outside the
local fitness map are also counted separately from biological copy-boundary
rejections.

`phase1_alfak` is an inference-conditioned local-fitness scenario, not evidence
of a treatment- or microenvironment-induced landscape shift. A biological
environment-switch claim would require an independently specified phase-2
selection pressure or corresponding experimental data.

Both scenarios use the same phase-1 lineage, phase-2 rate, replicate ID, and
random seed. This supports paired analysis while preserving the original-GRF
scenario as the fixed-landscape control.

The preserved-GRF analysis is primary. It measures time-resolved karyotype
distribution memory, history half-life, cumulative fitness and effective-
diversity responses, dominant-karyotype turnover, late-time stationarity, and
starting-state modification of the phase-2 response. Each intervention is
compared with the exact `p_mis_phase2 = p_mis_phase1` continuation of the same
phase-1 lineage. The analysis does not re-fit phase 2 or repeat the published
ALFA-K validation.

Raw within-scenario change heatmaps are supplementary: subtraction of a
phase-1-dependent starting value can produce apparent two-axis structure even
when the endpoint is controlled by phase 2. Main figures instead report
complete trajectories, effective diversity, matched continuation contrasts,
memory decay, and terminal values. Paired landscape contrasts are always
`phase1_alfak - preserved_grf`. The original GRF provides the common fitness
reference because ALFA-K estimates are local and do not share its absolute
numeric scale.

Every plot is backed by replicate-level CSVs plus summaries containing the
mean, standard deviation, median, and interquartile range. Main figures are
written as 300-dpi PNG and vector SVG; finite-support rejection diagnostics
are retained as primary or supplementary interpretation aids rather than
discarded as implementation details.
