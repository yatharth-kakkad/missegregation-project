\name{run_karyotype_abm}
\alias{run_karyotype_abm}
\title{Run the compiled karyotype agent-based model}
\usage{
run_karyotype_abm(
  initial_population_r, fitness_map_r, p_missegregation, dt, n_steps,
  max_population_size, culling_survival_fraction = 0.1,
  record_interval = 1L, seed = -1L, grf_centroids = matrix(0, 0),
  grf_lambda = NA_real_, lower_copy_numbers = integer(0),
  upper_copy_numbers = integer(0), excluded_karyotypes = character(0)
)
}
\arguments{
  \item{initial_population_r}{Named list of non-negative integer cell counts.}
  \item{fitness_map_r}{Named list of fitness values used outside GRF mode.}
  \item{p_missegregation}{Per-chromosome missegregation probability in \code{[0, 1]}.}
  \item{dt}{Positive simulation step duration.}
  \item{n_steps}{Number of simulation steps.}
  \item{max_population_size}{Population cap; non-positive values disable culling.}
  \item{culling_survival_fraction}{Maximum fraction retained during culling.}
  \item{record_interval}{Positive recording interval, or \code{-1} for culling events only.}
  \item{seed}{Integer RNG seed; \code{-1} requests a random seed.}
  \item{grf_centroids}{Numeric centroid matrix for GRF mode.}
  \item{grf_lambda}{Positive GRF wavelength.}
  \item{lower_copy_numbers,upper_copy_numbers}{Optional chromosome-specific bounds.}
  \item{excluded_karyotypes}{Karyotype strings removed from the simulation.}
}
\value{A named list of population-count vectors indexed by simulation step.}
\description{Low-level R interface to the compiled karyotype ABM used by the project pipeline.}
