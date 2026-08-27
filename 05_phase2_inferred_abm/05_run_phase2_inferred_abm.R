#!/usr/bin/env Rscript

# Continue every phase-1 endpoint under two phase-2 fitness scenarios:
# the preserved generating GRF and the local landscape inferred by phase-1 ALFA-K.

args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args)) normalizePath(args[[1]]) else getwd()
workers <- if (length(args) >= 2L) as.integer(args[[2]]) else 1L
landscape_index <- if (length(args) >= 3L) as.integer(args[[3]]) else NA_integer_
p1_index <- if (length(args) >= 4L) as.integer(args[[4]]) else NA_integer_
replicate_filter <- if (length(args) >= 5L) as.integer(args[[5]]) else NA_integer_
p2_index <- if (length(args) >= 6L) as.integer(args[[6]]) else NA_integer_
scenario_filter <- if (length(args) >= 7L) args[[7]] else NA_character_
n_steps <- if (length(args) >= 8L) as.integer(args[[8]]) else 2000L
if (!is.finite(workers) || workers < 1L) stop("`workers` must be a positive integer.", call. = FALSE)
for (value in list(landscape_index = landscape_index, p1_index = p1_index,
                   replicate_id = replicate_filter, p2_index = p2_index)) {
  if (!is.na(value) && (!is.finite(value) || value < 1L)) stop("Task indices must be positive integers.", call. = FALSE)
}
if (!is.finite(n_steps) || n_steps < 0L) stop("`n_steps` must be a non-negative integer.", call. = FALSE)
source(file.path(project_dir, "R", "project_helpers.R"))
if (!is.na(scenario_filter) && !scenario_filter %in% phase2_scenarios) {
  stop("`scenario` must be one of: ", paste(phase2_scenarios, collapse = ", "), call. = FALSE)
}
load_project_alfak(project_dir)

output_paths <- pipeline_output_paths(project_dir)
phase1_root <- output_paths$phase1_abm
phase1_fit_root <- output_paths$phase1_alfak
out_root <- output_paths$phase2_abm
status_root <- output_paths$phase2_status
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
landscape_dir <- file.path(project_dir, "data", "landscapes")
reference_inputs <- read_reference_bounds(project_dir)
lower_copy_numbers <- reference_inputs$lower
upper_copy_numbers <- reference_inputs$upper
phase1_parameters <- read_phase_parameters(project_dir, "phase1")
phase2_parameters <- read_phase_parameters(project_dir, "phase2")
phase1_parameter_digest <- file_digest(file.path(output_paths$parameters, "p_mis_phase1_lhs.csv"))
phase2_parameter_digest <- file_digest(file.path(output_paths$parameters, "p_mis_phase2_lhs.csv"))
n_replicates <- 10L
n_cells <- 10000L
dt <- 0.1
record_interval <- 50L
diploid_tag <- paste(rep.int(2L, 22L), collapse = ".")
model_version <- "phase2_dual_landscape_v4_separate_boundary_support"
allocation_method <- "largest_remainder_hash_ties_v1"

landscape_path <- function(landscape_id) file.path(landscape_dir, paste0(landscape_id, ".rds"))

source_paths <- function(landscape_id, p1, replicate_id) {
  p1_dir <- p_mis_dir(p1$p_index, p1$p_mis)
  replicate_dir <- sprintf("replicate_%02d", replicate_id)
  list(
    p1_dir = p1_dir,
    replicate_dir = replicate_dir,
    final_path = file.path(phase1_root, landscape_id, p1_dir, replicate_dir, "final_karyotypes.csv"),
    original_landscape_path = landscape_path(landscape_id),
    alfak_landscape_path = file.path(phase1_fit_root, landscape_id, p1_dir, replicate_dir, "landscape.Rds")
  )
}

read_alfak_landscape <- function(path) {
  x <- readRDS(path)
  if (!is.data.frame(x) || !all(c("k", "mean") %in% names(x))) stop("Invalid phase-1 ALFA-K landscape: ", path, call. = FALSE)
  x <- x[is.finite(x$mean) & !duplicated(x$k) & x$k != diploid_tag, c("k", "mean"), drop = FALSE]
  states <- do.call(rbind, strsplit(x$k, ".", fixed = TRUE)); storage.mode(states) <- "numeric"
  in_bounds <- ncol(states) == length(lower_copy_numbers) &
    rowSums(states < rep(lower_copy_numbers, each = nrow(states)) |
              states > rep(upper_copy_numbers, each = nrow(states))) == 0
  x <- x[in_bounds, , drop = FALSE]
  if (!nrow(x)) stop("Phase-1 ALFA-K landscape has no finite supported karyotypes: ", path, call. = FALSE)
  x
}

prepare_initial_population <- function(final_path, supported_karyotypes = NULL) {
  final <- read.csv(final_path, stringsAsFactors = FALSE)
  if (!all(c("karyotype", "count") %in% names(final))) stop("Invalid phase-1 final population: ", final_path, call. = FALSE)
  endpoint <- stats::aggregate(count ~ karyotype, final[final$count > 0, c("karyotype", "count")], sum)
  endpoint <- endpoint[endpoint$karyotype != diploid_tag, , drop = FALSE]
  source_cells <- sum(endpoint$count)
  source_karyotypes <- nrow(endpoint)
  if (!is.null(supported_karyotypes)) endpoint <- endpoint[endpoint$karyotype %in% supported_karyotypes, , drop = FALSE]
  endpoint <- endpoint[order(endpoint$karyotype), , drop = FALSE]
  if (!nrow(endpoint)) stop("No phase-1 endpoint karyotypes have fitness in the selected phase-2 landscape: ", final_path, call. = FALSE)
  if (nrow(endpoint) > n_cells) stop("Cannot retain every supported endpoint karyotype in a 10,000-cell phase-2 population.", call. = FALSE)
  weights <- stats::setNames(endpoint$count, endpoint$karyotype)
  counts <- allocate_counts_exact(weights, n_cells, min_count = 1L, tie_breaker = endpoint$karyotype)
  list(
    tags = endpoint$karyotype,
    counts = as.integer(counts[endpoint$karyotype]),
    source = "supported phase-1 terminal population, proportionally rescaled to 10,000 cells",
    retained_cell_fraction = sum(endpoint$count) / source_cells,
    retained_karyotype_fraction = nrow(endpoint) / source_karyotypes,
    provenance = list(
      allocation_method = allocation_method,
      source_final_digest = file_digest(final_path),
      fitness_support_digest = if (is.null(supported_karyotypes)) NA_character_ else object_digest(sort(supported_karyotypes)),
      n_cells = n_cells,
      excluded_karyotypes = diploid_tag
    )
  )
}

prepare_source <- function(task) {
  paths <- source_paths(task$landscape_id, task$p1, task$replicate_id)
  required <- c(paths$final_path, paths$original_landscape_path)
  if (task$scenario == "phase1_alfak") required <- c(required, paths$alfak_landscape_path)
  stop_if_missing_files(required, "phase-1 endpoint or fitness source")
  original <- readRDS(paths$original_landscape_path)
  if (!is.list(original) || is.null(original$centroids) || is.null(original$lambda)) stop("Invalid original GRF landscape: ", paths$original_landscape_path, call. = FALSE)
  if (task$scenario == "preserved_grf") {
    return(list(initial = prepare_initial_population(paths$final_path), original = original,
                fitness_map = stats::setNames(list(), character(0)),
                centroids = original$centroids, lambda = original$lambda,
                lower = lower_copy_numbers, upper = upper_copy_numbers,
                source_path = paths$original_landscape_path,
                source_label = "preserved original bounded GRF"))
  }
  inferred <- read_alfak_landscape(paths$alfak_landscape_path)
  list(initial = prepare_initial_population(paths$final_path, inferred$k), original = original,
       fitness_map = stats::setNames(as.list(inferred$mean), inferred$k),
       centroids = matrix(numeric(0), 0, 0), lambda = NA_real_,
       lower = lower_copy_numbers, upper = upper_copy_numbers,
       source_path = paths$alfak_landscape_path,
       source_label = "phase-1 ALFA-K local inferred landscape")
}

manifest <- read_landscape_manifest(project_dir)
if (!is.na(landscape_index)) {
  if (landscape_index > nrow(manifest)) stop("`landscape_index` exceeds the selected manifest.", call. = FALSE)
  manifest <- manifest[landscape_index, , drop = FALSE]
}
if (!is.na(p1_index)) {
  if (p1_index > nrow(phase1_parameters)) stop("`p1_index` exceeds the phase-1 p_mis table.", call. = FALSE)
  phase1_parameters <- phase1_parameters[p1_index, , drop = FALSE]
}
if (!is.na(p2_index)) {
  if (p2_index > nrow(phase2_parameters)) stop("`p2_index` exceeds the phase-2 p_mis table.", call. = FALSE)
  phase2_parameters <- phase2_parameters[p2_index, , drop = FALSE]
}
if (!is.na(replicate_filter) && replicate_filter > n_replicates) stop("`replicate_id` exceeds the replicate count.", call. = FALSE)
replicate_ids <- if (is.na(replicate_filter)) seq_len(n_replicates) else replicate_filter
scenarios <- if (is.na(scenario_filter)) phase2_scenarios else scenario_filter

tasks <- list()
for (scenario in scenarios) for (landscape_id in manifest$landscape_id) for (i in seq_len(nrow(phase1_parameters))) for (replicate_id in replicate_ids) for (j in seq_len(nrow(phase2_parameters))) {
  tasks[[length(tasks) + 1L]] <- list(scenario = scenario, landscape_id = landscape_id,
                                      p1 = phase1_parameters[i, ], replicate_id = replicate_id,
                                      p2 = phase2_parameters[j, ])
}

run_task <- function(task) {
  p1_dir <- p_mis_dir(task$p1$p_index, task$p1$p_mis)
  p2_dir <- p_mis_dir(task$p2$p_index, task$p2$p_mis)
  out_dir <- file.path(out_root, task$scenario, task$landscape_id, p1_dir,
                       sprintf("replicate_%02d", task$replicate_id), p2_dir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  metadata_path <- file.path(out_dir, "run_metadata.rds")
  paths <- source_paths(task$landscape_id, task$p1, task$replicate_id)
  source_path <- if (task$scenario == "preserved_grf") paths$original_landscape_path else paths$alfak_landscape_path
  stop_if_missing_files(c(paths$final_path, paths$original_landscape_path, source_path), "phase-2 source")
  expected_provenance <- list(
    model_version = model_version,
    task = list(scenario = task$scenario, landscape_id = task$landscape_id,
                p1_index = task$p1$p_index, p_mis_phase1 = task$p1$p_mis,
                p2_index = task$p2$p_index, p_mis_phase2 = task$p2$p_mis,
                replicate_id = task$replicate_id),
    phase1_parameter_digest = phase1_parameter_digest,
    phase2_parameter_digest = phase2_parameter_digest,
    source_final_digest = file_digest(paths$final_path),
    source_landscape_digest = file_digest(source_path),
    original_landscape_digest = file_digest(paths$original_landscape_path),
    reference_digest = reference_inputs$reference_digest,
    bound_profile_digest = reference_inputs$bounds_digest,
    n_cells = n_cells, n_steps = n_steps, dt = dt, record_interval = record_interval,
    culling_survival_fraction = 0.999, excluded_karyotypes = diploid_tag
  )
  if (file.exists(metadata_path) && provenance_matches(readRDS(metadata_path), expected_provenance)) {
    return(data.frame(status = "skipped", scenario = task$scenario, landscape_id = task$landscape_id,
                      p1_index = task$p1$p_index, p2_index = task$p2$p_index, replicate_id = task$replicate_id))
  }
  source <- prepare_source(task)
  write_rds_atomic(source$initial, file.path(out_dir, "phase2_initialization.rds"))
  seed <- 1200000L + as.integer(sub(".*_", "", task$landscape_id)) * 100000L +
    task$p1$p_index * 1000L + task$replicate_id * 100L + task$p2$p_index
  raw <- alfakR::run_karyotype_abm(
    initial_population_r = stats::setNames(as.list(source$initial$counts), source$initial$tags),
    fitness_map_r = source$fitness_map, p_missegregation = task$p2$p_mis,
    dt = dt, n_steps = n_steps, max_population_size = n_cells,
    culling_survival_fraction = 0.999, record_interval = record_interval, seed = seed,
    grf_centroids = source$centroids, grf_lambda = source$lambda,
    lower_copy_numbers = source$lower, upper_copy_numbers = source$upper,
    excluded_karyotypes = diploid_tag
  )
  boundary_rejections <- unname(attr(raw, "boundary_rejections")[[1L]])
  fitness_support_rejections <- unname(attr(raw, "fitness_support_rejections")[[1L]])
  daughter_attempts <- unname(attr(raw, "daughter_attempts")[[1L]])
  saveRDS(raw_to_observations(raw, dt), file.path(out_dir, "abm_observations.rds"))
  final_counts <- raw[[tail(names(raw), 1L)]]
  k <- do.call(rbind, strsplit(names(final_counts), ".", fixed = TRUE)); storage.mode(k) <- "numeric"
  original_fitness <- grf_fitness(k, source$original$centroids, source$original$lambda)
  source_fitness <- if (task$scenario == "preserved_grf") original_fitness else as.numeric(unlist(source$fitness_map[names(final_counts)]))
  utils::write.csv(data.frame(karyotype = names(final_counts), count = as.numeric(final_counts),
                              fitness = source_fitness, original_grf_fitness = original_fitness),
                   file.path(out_dir, "final_karyotypes.csv"), row.names = FALSE)
  saveRDS(list(
    scenario = task$scenario, landscape_id = task$landscape_id,
    p_mis_phase1 = task$p1$p_mis, p_mis_phase2 = task$p2$p_mis,
    replicate_id = task$replicate_id, seed = seed, n_steps = n_steps,
    source_final_path = paths$final_path, source_landscape_path = source$source_path,
    phase2_landscape_source = source$source_label,
    phase2_support = if (task$scenario == "preserved_grf") "every in-bounds karyotype" else "finite phase-1 ALFA-K prediction support",
    retained_initial_cell_fraction = source$initial$retained_cell_fraction,
    retained_initial_karyotype_fraction = source$initial$retained_karyotype_fraction,
    boundary_rejections = boundary_rejections,
    boundary_rejection_fraction = if (daughter_attempts) boundary_rejections / daughter_attempts else 0,
    fitness_support_rejections = fitness_support_rejections,
    daughter_attempts = daughter_attempts,
    fitness_support_rejection_fraction = if (daughter_attempts) fitness_support_rejections / daughter_attempts else 0,
    bounds = reference_inputs$bounds, excluded_karyotypes = diploid_tag,
    model_version = model_version, provenance = expected_provenance
  ), metadata_path)
  data.frame(status = "completed", scenario = task$scenario, landscape_id = task$landscape_id,
             p1_index = task$p1$p_index, p2_index = task$p2$p_index, replicate_id = task$replicate_id)
}

safe_run_task <- function(task) tryCatch(run_task(task), error = function(e) data.frame(
  status = "failed", scenario = task$scenario, landscape_id = task$landscape_id,
  p1_index = task$p1$p_index, p2_index = task$p2$p_index,
  replicate_id = task$replicate_id, message = conditionMessage(e)))
status <- bind_status(parallel_lapply(tasks, safe_run_task, workers))
suffix <- paste(if (is.na(landscape_index)) "all_landscapes" else manifest$landscape_id[[1L]],
                if (is.na(p1_index)) "all_p1" else sprintf("p1_%02d", p1_index),
                if (is.na(replicate_filter)) "all_replicates" else sprintf("replicate_%02d", replicate_filter),
                if (is.na(p2_index)) "all_p2" else sprintf("p2_%02d", p2_index),
                if (is.na(scenario_filter)) "all_scenarios" else scenario_filter, sep = "_")
dir.create(status_root, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(status, file.path(status_root, paste0("run_status_", suffix, ".csv")), row.names = FALSE)
if (any(status$status == "failed")) quit(status = 1L)
