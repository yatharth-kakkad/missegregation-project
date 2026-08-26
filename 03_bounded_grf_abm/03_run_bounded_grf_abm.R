#!/usr/bin/env Rscript

# Generate a chromosome-specifically bounded GRF ABM. Initial karyotype
# candidates are sampled from the bounded GRF, then converted to cell counts
# from an x0 frequency vector using the same integer-allocation logic as
# alfakR's ABM wrapper. Every in-bounds descendant receives fitness directly
# from the GRF. Bounds are empirical PDX support, not the small FQ + NN
# inference shell.

args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args) >= 1L) normalizePath(args[[1]]) else getwd()
workers <- if (length(args) >= 2L) as.integer(args[[2]]) else max(1L, parallel::detectCores(logical = TRUE) - 1L)
landscape_index <- if (length(args) >= 3L) as.integer(args[[3]]) else NA_integer_
p_index_filter <- if (length(args) >= 4L) as.integer(args[[4]]) else NA_integer_
replicate_filter <- if (length(args) >= 5L) as.integer(args[[5]]) else NA_integer_
if (!is.finite(workers) || workers < 1L) stop("`workers` must be a positive integer.", call. = FALSE)
if (!is.na(landscape_index) && (!is.finite(landscape_index) || landscape_index < 1L)) {
  stop("`landscape_index` must be a positive integer.", call. = FALSE)
}
if (!is.na(p_index_filter) && (!is.finite(p_index_filter) || p_index_filter < 1L)) {
  stop("`p_index` must be a positive integer.", call. = FALSE)
}
source(file.path(project_dir, "R", "project_helpers.R"))
load_project_alfak(project_dir)
if (!is.na(replicate_filter) && (!is.finite(replicate_filter) || replicate_filter < 1L)) {
  stop("`replicate_id` must be a positive integer.", call. = FALSE)
}

landscape_dir <- file.path(project_dir, "data", "landscapes")
reference_inputs <- read_reference_bounds(project_dir)
reference <- reference_inputs$reference
reference_digest <- reference_inputs$reference_digest
bound_profile <- reference_inputs$bounds
bound_profile_digest <- reference_inputs$bounds_digest
lower_copy_numbers <- reference_inputs$lower
upper_copy_numbers <- reference_inputs$upper
reference_mean_ploidy <- reference$reference_mean_ploidy
arm_loci <- readRDS(file.path(project_dir, "data", "salehi_reference", "raw", "arm_loci.Rds"))
length_table <- aggregate(end ~ chrom, data = subset(arm_loci, chrom %in% as.character(1:22)), FUN = max)
chromosome_lengths <- length_table$end[match(as.character(seq_len(22L)), length_table$chrom)]
output_paths <- pipeline_output_paths(project_dir)
results_dir <- Sys.getenv("BOUNDED_GRF_RESULTS_DIR", unset = output_paths$phase1_abm)
parameter_dir <- Sys.getenv("PARAMETER_RESULTS_DIR", unset = output_paths$parameters)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

n_cells <- 10000L
n_steps <- if (length(args) >= 6L) as.integer(args[[6]]) else 2000L
if (!is.finite(n_steps) || n_steps < 0L) stop("`n_steps` must be a non-negative integer.", call. = FALSE)
dt <- 0.1
record_interval <- 50L # Preserve 5-day summaries; integration uses every 0.1-day step.
n_replicates <- 10L
n_p_mis <- 10L
n_frequent_karyotypes <- 50L
diploid_tag <- paste(rep.int(2L, 22L), collapse = ".")
model_version <- "bounded_grf_v8_support_diagnostics"
landscape_digest_cache <- new.env(parent = emptyenv())

landscape_digest <- function(landscape_id) {
  cached_file_digest(file.path(landscape_dir, paste0(landscape_id, ".rds")), landscape_digest_cache)
}

weighted_ploidy <- function(karyotypes) {
  karyotypes <- as.matrix(karyotypes)
  drop(karyotypes %*% chromosome_lengths / sum(chromosome_lengths))
}

make_reference_ploidy_seed <- function() {
  state <- pmax(lower_copy_numbers, pmin(upper_copy_numbers, rep.int(floor(reference_mean_ploidy), length(lower_copy_numbers))))
  while (weighted_ploidy(matrix(state, nrow = 1L)) < reference_mean_ploidy) {
    candidates <- which(state < upper_copy_numbers)
    if (!length(candidates)) break
    chromosome <- sample(candidates, 1L)
    state[[chromosome]] <- state[[chromosome]] + 1L
  }
  state
}

# Sample distinct, plausible initial FQ states from the bounded GRF.  This is
# a Metropolis chain on one-missegregation moves; the ploidy factor only
# defines the starting x0 ensemble and does not modify the GRF during the ABM.
sample_initial_fq <- function(landscape, n_fq, seed, burnin = 1000L, thin = 20L, ploidy_sd = 0.35, ploidy_band = 0.35) {
  set.seed(seed)
  state <- make_reference_ploidy_seed()
  score <- function(x) {
    if (abs(weighted_ploidy(matrix(x, nrow = 1L)) - reference_mean_ploidy) > ploidy_band) return(0)
    if (identical(paste(x, collapse = "."), diploid_tag)) return(0)
    f <- grf_fitness(matrix(x, nrow = 1L), landscape$centroids, landscape$lambda)[[1L]]
    max(f, .Machine$double.eps) * exp(-0.5 * ((weighted_ploidy(matrix(x, nrow = 1L)) - reference_mean_ploidy) / ploidy_sd)^2)
  }
  current_score <- score(state)
  attempts <- 0L
  accepted <- character()
  accepted_scores <- numeric()
  max_attempts <- burnin + thin * n_fq * 100L
  while (length(accepted) < n_fq && attempts < max_attempts) {
    attempts <- attempts + 1L
    candidate <- state
    chromosome <- sample.int(length(candidate), 1L)
    candidate[[chromosome]] <- candidate[[chromosome]] + sample(c(-1L, 1L), 1L)
    if (candidate[[chromosome]] >= lower_copy_numbers[[chromosome]] && candidate[[chromosome]] <= upper_copy_numbers[[chromosome]]) {
      candidate_score <- score(candidate)
      if (candidate_score > 0 && stats::runif(1) < min(1, candidate_score / current_score)) {
        state <- candidate
        current_score <- candidate_score
      }
    }
    if (attempts > burnin && attempts %% thin == 0L && current_score > 0) {
      tag <- paste(state, collapse = ".")
      if (!(tag %in% accepted)) {
        accepted <- c(accepted, tag)
        accepted_scores <- c(accepted_scores, current_score)
      }
    }
  }
  if (length(accepted) < n_fq) stop("Could not sample the requested number of distinct in-bounds FQ states; increase bounds or sampler budget.", call. = FALSE)
  data.frame(
    karyotype = accepted[seq_len(n_fq)],
    x0_weight = accepted_scores[seq_len(n_fq)],
    stringsAsFactors = FALSE
  )
}

prepare_initial_population_from_x0 <- function(x0, total_size) {
  if (is.null(names(x0)) || any(!nzchar(names(x0)))) stop("`x0` must be a named numeric vector.", call. = FALSE)
  if (anyDuplicated(names(x0))) stop("`x0` must not contain duplicate karyotypes.", call. = FALSE)
  initial_counts <- allocate_counts_exact(x0, total_size, tie_breaker = rep.int("", length(x0)))
  positive <- initial_counts > 0
  if (!any(positive)) stop("Initial population for ABM is zero after filtering zero counts.", call. = FALSE)
  positive_counts <- as.integer(initial_counts[positive])
  names(positive_counts) <- names(initial_counts)[positive]
  allocated_counts <- as.integer(initial_counts)
  names(allocated_counts) <- names(initial_counts)
  list(
    tags = names(initial_counts)[positive],
    counts = positive_counts,
    x0 = x0 / sum(x0),
    allocated_counts = allocated_counts
  )
}

estimate_peak_reference <- function(landscape, seed, n_draws = 100000L) {
  set.seed(seed)
  draws <- sapply(seq_len(landscape$n_chromosomes), function(i) {
    sample.int(upper_copy_numbers[[i]] - lower_copy_numbers[[i]] + 1L, n_draws, replace = TRUE) + lower_copy_numbers[[i]] - 1L
  })
  max(grf_fitness(draws, landscape$centroids, landscape$lambda))
}

state_summary <- function(counts, landscape, peak_threshold) {
  if (!length(counts)) {
    return(data.frame(population = 0, diversity = 0, peak_cells = 0, peak_percent = NA_real_))
  }
  k <- do.call(rbind, strsplit(names(counts), ".", fixed = TRUE))
  storage.mode(k) <- "numeric"
  fit <- grf_fitness(k, landscape$centroids, landscape$lambda)
  population <- sum(counts)
  peak_cells <- sum(counts[fit >= peak_threshold])
  data.frame(population = population, diversity = sum(counts > 0), peak_cells = peak_cells,
             peak_percent = 100 * peak_cells / population)
}

write_initial_population <- function(landscape, results_landscape_dir) {
  initial_path <- file.path(results_landscape_dir, "initial_population.csv")
  candidate_path <- file.path(results_landscape_dir, "initial_x0_candidates.csv")
  meta_path <- file.path(results_landscape_dir, "initialization.rds")
  landscape_number <- as.integer(sub(".*_", "", landscape$landscape_id))
  seed <- 710000L + landscape_number
  expected_provenance <- list(
    model_version = model_version,
    landscape_id = landscape$landscape_id,
    landscape_digest = landscape_digest(landscape$landscape_id),
    reference_digest = reference_digest,
    bound_profile_digest = bound_profile_digest,
    seed = seed,
    n_cells = n_cells,
    n_frequent_karyotypes = n_frequent_karyotypes,
    initial_population_method = "bounded_grf_x0_largest_remainder",
    x0_weight_method = "bounded-GRF Metropolis score: max(GRF fitness, eps) times Gaussian ploidy weight",
    allocation_method = "project_allocate_counts_exact",
    target_ploidy = reference_mean_ploidy,
    ploidy_band = 0.35
  )
  if (file.exists(initial_path) && file.exists(candidate_path) && file.exists(meta_path)) {
    existing <- readRDS(meta_path)
    if (provenance_matches(existing, expected_provenance)) return(invisible(NULL))
  }
  candidates <- sample_initial_fq(landscape, n_frequent_karyotypes, seed = seed)
  x0 <- stats::setNames(candidates$x0_weight, candidates$karyotype)
  allocated <- prepare_initial_population_from_x0(x0, n_cells)
  counts <- allocated$counts
  fq_tags <- allocated$tags
  names(counts) <- fq_tags
  initial <- list(
    counts = unname(counts),
    tags = fq_tags,
    x0 = allocated$x0,
    x0_candidate_counts = allocated$allocated_counts,
    sampler = list(method = "bounded-GRF Metropolis x0 candidate sample", n_fq = n_frequent_karyotypes,
                   x0_weight_method = "bounded-GRF score times Gaussian ploidy weight",
                   allocation_method = "project allocate_counts_exact with zero-count filtering",
                   target_ploidy = reference_mean_ploidy, ploidy_band = 0.35, model_version = model_version),
    provenance = expected_provenance
  )
  candidate_k <- do.call(rbind, strsplit(candidates$karyotype, ".", fixed = TRUE))
  storage.mode(candidate_k) <- "numeric"
  candidate_fitness <- grf_fitness(candidate_k, landscape$centroids, landscape$lambda)
  candidate_counts <- allocated$allocated_counts[candidates$karyotype]
  write_csv_atomic(data.frame(karyotype = candidates$karyotype, x0_weight = candidates$x0_weight,
                              x0_frequency = allocated$x0[candidates$karyotype],
                              allocated_count = as.integer(candidate_counts),
                              fitness = candidate_fitness,
                              weighted_ploidy = weighted_ploidy(candidate_k)),
                   candidate_path, row.names = FALSE)
  k <- do.call(rbind, strsplit(fq_tags, ".", fixed = TRUE))
  storage.mode(k) <- "numeric"
  fitness <- grf_fitness(k, landscape$centroids, landscape$lambda)
  write_csv_atomic(data.frame(karyotype = initial$tags, count = initial$counts, fitness = fitness,
                              x0_frequency = allocated$x0[fq_tags],
                              weighted_ploidy = weighted_ploidy(k)), initial_path, row.names = FALSE)
  write_rds_atomic(initial, meta_path)
}

prepare_landscape <- function(landscape_id) {
  landscape <- readRDS(file.path(landscape_dir, paste0(landscape_id, ".rds")))
  landscape_result_dir <- file.path(results_dir, landscape_id)
  dir.create(landscape_result_dir, recursive = TRUE, showWarnings = FALSE)
  lock_dir <- file.path(landscape_result_dir, ".prepare_landscape.lock")
  if (!dir.create(lock_dir, showWarnings = FALSE)) {
    for (attempt in seq_len(1800L)) {
      if (!dir.exists(lock_dir)) return(prepare_landscape(landscape_id))
      Sys.sleep(2)
    }
    stop("Timed out waiting for landscape preparation lock: ", lock_dir, call. = FALSE)
  }
  on.exit(unlink(lock_dir, recursive = TRUE), add = TRUE)
  write_initial_population(landscape, landscape_result_dir)
  peak_path <- file.path(landscape_result_dir, "peak_reference.rds")
  peak_seed <- 810000L + as.integer(sub(".*_", "", landscape_id))
  peak_n_draws <- 100000L
  peak_provenance <- list(
    model_version = "peak_reference_v1",
    landscape_id = landscape_id,
    landscape_digest = landscape_digest(landscape_id),
    reference_digest = reference_digest,
    bound_profile_digest = bound_profile_digest,
    seed = peak_seed,
    n_uniform_draws = peak_n_draws,
    threshold_fraction = 0.95
  )
  if (file.exists(peak_path)) {
    existing <- readRDS(peak_path)
    if (provenance_matches(existing, peak_provenance)) return(invisible(NULL))
  }
  peak_max <- estimate_peak_reference(landscape, seed = peak_seed, n_draws = peak_n_draws)
  write_rds_atomic(list(estimated_domain_max_fitness = peak_max, peak_threshold = 0.95 * peak_max,
                        domain = "empirical chromosome-specific bounded GRF", n_uniform_draws = peak_n_draws,
                        provenance = peak_provenance), peak_path)
}

validate_p_mis_table <- function(path, expected) {
  if (!file.exists(path)) return(FALSE)
  existing <- tryCatch(read.csv(path, stringsAsFactors = FALSE), error = function(e) e)
  if (inherits(existing, "error")) return(FALSE)
  invalid_param <- !all(names(expected) %in% names(existing)) ||
    nrow(existing) != nrow(expected) ||
    !identical(as.integer(existing$p_index), as.integer(expected$p_index)) ||
    !isTRUE(all.equal(existing$p_mis, expected$p_mis, tolerance = 1e-12, check.attributes = FALSE))
  if (invalid_param) {
    stop("Existing p_mis parameter file does not match the deterministic LHS table.", call. = FALSE)
  }
  TRUE
}

ensure_p_mis_table <- function(path, expected, timeout_seconds = 120, poll_seconds = 0.25) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (validate_p_mis_table(path, expected)) return(invisible(path))

  lock_dir <- paste0(path, ".lock")
  if (dir.create(lock_dir, showWarnings = FALSE)) {
    on.exit(unlink(lock_dir, recursive = TRUE, force = TRUE), add = TRUE)
    if (!validate_p_mis_table(path, expected)) write_csv_atomic(expected, path, row.names = FALSE)
    if (!validate_p_mis_table(path, expected)) {
      stop("Could not create a readable p_mis parameter file.", call. = FALSE)
    }
    return(invisible(path))
  }

  deadline <- Sys.time() + timeout_seconds
  while (Sys.time() < deadline) {
    if (validate_p_mis_table(path, expected)) return(invisible(path))
    Sys.sleep(poll_seconds)
  }
  stop("Timed out waiting for the p_mis parameter file to be created by another task.", call. = FALSE)
}

manifest <- read_landscape_manifest(project_dir)
if (!is.na(landscape_index)) {
  if (landscape_index > nrow(manifest)) stop("`landscape_index` exceeds the number of landscapes.", call. = FALSE)
  manifest <- manifest[landscape_index, , drop = FALSE]
}
param_table <- lhs_p_mis_table(n_p_mis, seed = 20260713L)
# A shared stratified grid preserves the 10 x 10 design and supplies exact
# p_mis_phase2 = p_mis_phase1 continuation controls on its diagonal.
phase2_param_table <- param_table
param_path <- file.path(parameter_dir, "p_mis_phase1_lhs.csv")
phase2_param_path <- file.path(parameter_dir, "p_mis_phase2_lhs.csv")
ensure_p_mis_table(param_path, param_table)
ensure_p_mis_table(phase2_param_path, phase2_param_table)
p_mis_lhs_digest <- file_digest(param_path)
if (!is.na(p_index_filter) && p_index_filter > nrow(param_table)) stop("`p_index` exceeds the p_mis table.", call. = FALSE)
if (!is.na(replicate_filter) && replicate_filter > n_replicates) stop("`replicate_id` exceeds the replicate count.", call. = FALSE)
p_mis <- param_table$p_mis
p_indices <- if (is.na(p_index_filter)) seq_along(p_mis) else p_index_filter
replicate_ids <- if (is.na(replicate_filter)) seq_len(n_replicates) else replicate_filter

tasks <- list()
for (landscape_id in manifest$landscape_id) {
  for (p_index in p_indices) {
    for (replicate_id in replicate_ids) {
      tasks[[length(tasks) + 1L]] <- list(landscape_id = landscape_id, p_index = p_index, p_mis = p_mis[[p_index]], replicate_id = replicate_id)
    }
  }
}
for (landscape_id in unique(vapply(tasks, `[[`, character(1), "landscape_id"))) {
  prepare_landscape(landscape_id)
}

run_task <- function(task) {
  landscape <- readRDS(file.path(landscape_dir, paste0(task$landscape_id, ".rds")))
  landscape_result_dir <- file.path(results_dir, task$landscape_id)
  dir.create(landscape_result_dir, recursive = TRUE, showWarnings = FALSE)
  initial <- readRDS(file.path(landscape_result_dir, "initialization.rds"))
  initial_counts <- initial$counts
  names(initial_counts) <- initial$tags
  p_dir <- file.path(landscape_result_dir, sprintf("p_mis_%02d_%.8f", task$p_index, task$p_mis))
  replicate_dir <- file.path(p_dir, sprintf("replicate_%02d", task$replicate_id))
  dir.create(replicate_dir, recursive = TRUE, showWarnings = FALSE)
  final_path <- file.path(replicate_dir, "final_karyotypes.csv")
  summary_path <- file.path(replicate_dir, "trajectory_summary.csv")
  observations_path <- file.path(replicate_dir, "abm_observations.rds")
  metadata_path <- file.path(replicate_dir, "run_metadata.rds")
  initial_path <- file.path(landscape_result_dir, "initialization.rds")
  expected_provenance <- list(
    model_version = model_version,
    task = task,
    landscape_digest = landscape_digest(task$landscape_id),
    reference_digest = reference_digest,
    bound_profile_digest = bound_profile_digest,
    p_mis_lhs_digest = p_mis_lhs_digest,
    initialization_digest = file_digest(initial_path),
    n_cells = n_cells,
    n_steps = n_steps,
    dt = dt,
    record_interval = record_interval,
    culling_survival_fraction = 0.999,
    excluded_karyotypes = diploid_tag
  )
  if (file.exists(final_path) && file.exists(summary_path) && file.exists(observations_path) && file.exists(metadata_path)) {
    previous <- readRDS(metadata_path)
    if (provenance_matches(previous, expected_provenance)) return(data.frame(status = "skipped", task))
  }

  peak_reference <- readRDS(file.path(landscape_result_dir, "peak_reference.rds"))
  peak_max <- peak_reference$estimated_domain_max_fitness
  peak_threshold <- peak_reference$peak_threshold
  seed <- 910000L + as.integer(sub(".*_", "", task$landscape_id)) * 1000L + task$p_index * 10L + task$replicate_id
  raw <- alfakR::run_karyotype_abm(
    initial_population_r = as.list(initial_counts),
    fitness_map_r = stats::setNames(list(), character(0)),
    p_missegregation = task$p_mis,
    dt = dt,
    n_steps = n_steps,
    max_population_size = n_cells,
    culling_survival_fraction = 0.999,
    record_interval = record_interval,
    seed = seed,
    grf_centroids = landscape$centroids,
    grf_lambda = landscape$lambda,
    lower_copy_numbers = lower_copy_numbers,
    upper_copy_numbers = upper_copy_numbers,
    excluded_karyotypes = diploid_tag
  )
  boundary_rejections <- unname(attr(raw, "boundary_rejections")[[1L]])
  daughter_attempts <- unname(attr(raw, "daughter_attempts")[[1L]])
  saveRDS(raw_to_observations(raw, dt), observations_path)
  summaries <- lapply(names(raw), function(step) {
    counts <- raw[[step]]
    s <- state_summary(counts, landscape, peak_threshold)
    cbind(time_days = as.numeric(step) * dt, step = as.integer(step), s)
  })
  summaries <- do.call(rbind, summaries)
  final_counts <- raw[[tail(names(raw), 1L)]]
  k <- do.call(rbind, strsplit(names(final_counts), ".", fixed = TRUE))
  storage.mode(k) <- "numeric"
  final_fitness <- grf_fitness(k, landscape$centroids, landscape$lambda)
  utils::write.csv(data.frame(karyotype = names(final_counts), count = as.numeric(final_counts), fitness = final_fitness,
                              is_peak = final_fitness >= peak_threshold), final_path, row.names = FALSE)
  utils::write.csv(summaries, summary_path, row.names = FALSE)
  saveRDS(list(task = task, seed = seed, peak_reference_max = peak_max, peak_threshold = peak_threshold,
               integration_dt_days = dt, n_steps = n_steps, record_interval_steps = record_interval,
               carrying_capacity = n_cells, culling_survival_fraction = 0.999,
               fitness_mode = "full GRF evaluated on every in-bounds karyotype",
               excluded_karyotypes = diploid_tag,
               bounds = bound_profile, reference_mean_ploidy = reference_mean_ploidy,
               boundary_rejections = boundary_rejections, daughter_attempts = daughter_attempts,
               boundary_rejection_fraction = if (daughter_attempts) boundary_rejections / daughter_attempts else 0,
               model_version = model_version,
               provenance = expected_provenance),
          metadata_path)
  data.frame(status = "completed", task,
             final_population = tail(summaries$population, 1L),
             final_diversity = tail(summaries$diversity, 1L),
             final_peak_percent = tail(summaries$peak_percent, 1L))
}

run_task_safely <- function(task) {
  tryCatch(run_task(task), error = function(e) data.frame(
    status = "failed", landscape_id = task$landscape_id, p_index = task$p_index,
    p_mis = task$p_mis, replicate_id = task$replicate_id, message = conditionMessage(e)
  ))
}
status <- parallel_lapply(tasks, run_task_safely, workers)
status <- bind_status(status)
dir.create(output_paths$phase1_status, recursive = TRUE, showWarnings = FALSE)
status_path <- if (is.na(landscape_index) && is.na(p_index_filter) && is.na(replicate_filter)) {
  file.path(output_paths$phase1_status, "run_status.csv")
} else {
  status_suffix <- paste(
    if (is.na(landscape_index)) "all_landscapes" else manifest$landscape_id[[1L]],
    if (is.na(p_index_filter)) "all_p" else sprintf("p_%02d", p_index_filter),
    if (is.na(replicate_filter)) "all_replicates" else sprintf("replicate_%02d", replicate_filter),
    sep = "_"
  )
  file.path(output_paths$phase1_status, paste0("run_status_", status_suffix, ".csv"))
}
utils::write.csv(status, status_path, row.names = FALSE)
if (any(status$status == "failed")) quit(status = 1L)
