#!/usr/bin/env Rscript

# Three-way topology analysis: original GRF, phase-1 inference, and phase-2
# inference. Original-GRF topology is evaluated on finite inferred prediction
# supports; observed and frequent-fit support overlap are reported separately.
args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args)) normalizePath(args[[1]]) else getwd()
landscape_index <- if (length(args) >= 2L) as.integer(args[[2]]) else NA_integer_
if (!requireNamespace("igraph", quietly = TRUE)) stop("Package 'igraph' is required.", call. = FALSE)
source(file.path(project_dir, "R", "project_helpers.R"))

phase1_fit_root <- file.path(project_dir, "outputs", "alfak_inference")
phase1_abm_root <- file.path(project_dir, "outputs", "bounded_grf")
phase2_fit_root <- file.path(project_dir, "outputs", "phase2_alfak_inference")
phase2_abm_root <- file.path(project_dir, "outputs", "phase2_abm")
out_dir <- file.path(project_dir, "outputs", "phase2_topology")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
manifest <- read.csv(file.path(project_dir, "data", "landscapes", "manifest.csv"), stringsAsFactors = FALSE)
if (!all(c("landscape_id") %in% names(manifest))) stop("Invalid landscape manifest.", call. = FALSE)
if (is.na(landscape_index) || !is.finite(landscape_index) || landscape_index < 1L || landscape_index > nrow(manifest)) {
  stop(sprintf("Run one landscape index (1-%d) per task.", nrow(manifest)), call. = FALSE)
}

parse_karyotypes <- function(tags) {
  x <- do.call(rbind, strsplit(tags, ".", fixed = TRUE))
  storage.mode(x) <- "numeric"
  x
}
truth_fitness <- function(tags, landscape) {
  grf_fitness(parse_karyotypes(tags), landscape$centroids, landscape$lambda)
}
build_edges <- function(tags) {
  index <- setNames(seq_along(tags), tags)
  states <- parse_karyotypes(tags)
  rows <- lapply(seq_along(tags), function(i) {
    candidates <- character()
    for (j in seq_len(ncol(states))) {
      plus <- states[i, ]; plus[j] <- plus[j] + 1L
      candidates <- c(candidates, paste(plus, collapse = "."))
      if (states[i, j] > 0) { minus <- states[i, ]; minus[j] <- minus[j] - 1L; candidates <- c(candidates, paste(minus, collapse = ".")) }
    }
    child <- unique(candidates[candidates %in% tags])
    child <- child[index[child] > i]
    if (length(child)) data.frame(from = tags[i], to = child, stringsAsFactors = FALSE)
  })
  do.call(rbind, Filter(Negate(is.null), rows))
}
topology_metrics <- function(tags, fitness) {
  edges <- build_edges(tags)
  if (is.null(edges)) edges <- data.frame(from = character(), to = character())
  graph <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = data.frame(name = tags))
  adjacent <- igraph::as_adj_list(graph, mode = "all")
  names(fitness) <- tags
  maxima <- vapply(seq_along(tags), function(i) {
    neighbours <- names(adjacent[[i]])
    !length(neighbours) || all(fitness[[tags[i]]] >= fitness[neighbours])
  }, logical(1))
  c(nodes = length(tags), edges = nrow(edges), components = igraph::components(graph)$no,
    local_maxima = sum(maxima), edge_density = if (length(tags) > 1L) 2 * nrow(edges) / (length(tags) * (length(tags) - 1L)) else 0)
}
spearman <- function(x, y) if (length(x) < 2L || !all(is.finite(x)) || !all(is.finite(y))) NA_real_ else suppressWarnings(stats::cor(x, y, method = "spearman"))
prefix_metrics <- function(prefix, values) stats::setNames(as.list(values), paste0(prefix, "_", names(values)))
clean_map <- function(x, path) {
  if (!is.data.frame(x) || !all(c("k", "mean", "fq") %in% names(x))) stop("Invalid inferred landscape: ", path, call. = FALSE)
  x <- x[is.finite(x$mean) & !duplicated(x$k), c("k", "mean", "fq")]
  if (nrow(x) < 2L) stop("Too little inferred support: ", path, call. = FALSE)
  x
}
observed_support <- function(path) {
  observed <- readRDS(path)
  if (!is.list(observed) || is.null(observed$x) || is.null(rownames(observed$x))) stop("Invalid ABM observations: ", path, call. = FALSE)
  rownames(observed$x)[rowSums(observed$x) > 0]
}

landscape_id <- manifest$landscape_id[[landscape_index]]
truth <- readRDS(file.path(project_dir, "data", "landscapes", paste0(landscape_id, ".rds")))
parameters <- read_phase1_parameters(project_dir)
expected <- expected_phase2_grid(parameters, landscape_id)
paths <- file.path(phase2_fit_root, expected$relative, "landscape.Rds")
phase2_observation_paths <- file.path(phase2_abm_root, expected$relative, "abm_observations.rds")
phase2_final_paths <- file.path(phase2_abm_root, expected$relative, "final_karyotypes.csv")
phase1_expected <- unique(expected[, c("landscape_id", "p1_dir", "replicate_id")])
phase1_paths <- file.path(phase1_fit_root, phase1_expected$landscape_id, phase1_expected$p1_dir, phase1_expected$replicate_id, "landscape.Rds")
phase1_observation_paths <- file.path(phase1_abm_root, phase1_expected$landscape_id, phase1_expected$p1_dir, phase1_expected$replicate_id, "abm_observations.rds")
stop_if_missing_files(paths, paste0(landscape_id, " phase-2 inferred landscape"))
stop_if_missing_files(phase2_observation_paths, paste0(landscape_id, " phase-2 observations"))
stop_if_missing_files(phase2_final_paths, paste0(landscape_id, " phase-2 final population"))
stop_if_missing_files(phase1_paths, paste0(landscape_id, " phase-1 inferred landscape"))
stop_if_missing_files(phase1_observation_paths, paste0(landscape_id, " phase-1 observations"))
metric_rows <- list(); summary_rows <- list()
for (i in seq_along(paths)) {
  path <- paths[[i]]
  relative <- expected$relative[[i]]
  p1_dir <- expected$p1_dir[[i]]
  replicate_id <- expected$replicate_id[[i]]
  p2_dir <- expected$p2_dir[[i]]
  phase2 <- clean_map(readRDS(path), path)
  phase1_path <- file.path(phase1_fit_root, landscape_id, p1_dir, replicate_id, "landscape.Rds")
  phase1 <- clean_map(readRDS(phase1_path), phase1_path)
  phase1_observation_path <- file.path(phase1_abm_root, landscape_id, p1_dir, replicate_id, "abm_observations.rds")
  phase1_observed <- observed_support(phase1_observation_path)
  phase2_observed <- observed_support(phase2_observation_paths[[i]])
  phase1_frequent <- phase1$k[phase1$fq %in% TRUE]
  phase2_frequent <- phase2$k[phase2$fq %in% TRUE]
  shared <- intersect(phase1$k, phase2$k)
  union <- union(phase1$k, phase2$k)
  p1_fit_shared <- phase1$mean[match(shared, phase1$k)]
  p2_fit_shared <- phase2$mean[match(shared, phase2$k)]
  truth_p1 <- truth_fitness(phase1$k, truth)
  truth_p2 <- truth_fitness(phase2$k, truth)
  truth_union <- truth_fitness(union, truth)
  support <- as.list(support_overlap_metrics(phase1$k, phase2$k))
  observed_support_metrics <- prefix_metrics("observed_support", support_overlap_metrics(phase1_observed, phase2_observed))
  frequent_support_metrics <- prefix_metrics("frequent_support", support_overlap_metrics(phase1_frequent, phase2_frequent))
  row <- c(list(landscape_id = landscape_id, p1_dir = p1_dir, replicate_id = replicate_id, p2_dir = p2_dir),
    support, observed_support_metrics, frequent_support_metrics,
    prefix_metrics("phase1_inferred", topology_metrics(phase1$k, phase1$mean)),
    prefix_metrics("phase2_inferred", topology_metrics(phase2$k, phase2$mean)),
    prefix_metrics("original_grf_on_phase1_support", topology_metrics(phase1$k, truth_p1)),
    prefix_metrics("original_grf_on_phase2_support", topology_metrics(phase2$k, truth_p2)),
    prefix_metrics("original_grf_on_union_support", topology_metrics(union, truth_union)),
    list(
      phase1_original_grf_spearman = spearman(phase1$mean, truth_p1),
      phase2_original_grf_spearman = spearman(phase2$mean, truth_p2),
      phase1_phase2_shared_spearman = spearman(p1_fit_shared, p2_fit_shared),
      phase1_phase2_shared_rmse = centered_rmse(p1_fit_shared, p2_fit_shared),
      phase1_phase2_shared_raw_rmse = if (length(shared)) sqrt(mean((p1_fit_shared - p2_fit_shared)^2)) else NA_real_
    ))
  metric_rows[[relative]] <- as.data.frame(row, stringsAsFactors = FALSE)
  final <- read.csv(phase2_final_paths[[i]], stringsAsFactors = FALSE)
  original_fitness <- truth_fitness(final$karyotype, truth)
  summary_rows[[relative]] <- data.frame(landscape_id, p1_dir, replicate_id, p2_dir,
    terminal_population = sum(final$count), terminal_diversity = sum(final$count > 0),
    mean_phase2_abm_source_grf_fitness = stats::weighted.mean(final$fitness, final$count),
    mean_original_grf_fitness = stats::weighted.mean(original_fitness, final$count))
}
metrics <- do.call(rbind, metric_rows)
terminal <- do.call(rbind, summary_rows)
validate_phase2_grid_rows(metrics, expected, paste0(landscape_id, " topology metrics"))
validate_phase2_grid_rows(terminal, expected, paste0(landscape_id, " terminal fitness"))
utils::write.csv(metrics, file.path(out_dir, sprintf("phase2_topology_metrics_%s.csv", landscape_id)), row.names = FALSE)
utils::write.csv(terminal, file.path(out_dir, sprintf("phase2_terminal_fitness_%s.csv", landscape_id)), row.names = FALSE)
