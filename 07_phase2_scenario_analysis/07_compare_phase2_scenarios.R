#!/usr/bin/env Rscript

# Summarize phase-1 endpoints and paired phase-2 outcomes for one landscape.
args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args)) normalizePath(args[[1]]) else getwd()
landscape_index <- if (length(args) >= 2L) as.integer(args[[2]]) else NA_integer_
source(file.path(project_dir, "R", "project_helpers.R"))

output_paths <- pipeline_output_paths(project_dir)
phase1_root <- output_paths$phase1_abm
phase2_root <- output_paths$phase2_abm
manifest <- read_landscape_manifest(project_dir)
if (is.na(landscape_index) || landscape_index < 1L || landscape_index > nrow(manifest)) {
  stop(sprintf("Run one selected landscape index (1-%d) per task.", nrow(manifest)), call. = FALSE)
}

trajectory_divergence <- function(a, b) {
  steps <- intersect(colnames(a$x), colnames(b$x))
  if (!length(steps)) stop("Paired trajectories have no shared recorded steps.", call. = FALSE)
  tv <- vapply(steps, function(step) {
    left <- a$x[, step]; names(left) <- rownames(a$x)
    right <- b$x[, step]; names(right) <- rownames(b$x)
    total_variation_distance(left, right)
  }, numeric(1))
  terminal <- unname(tail(tv, 1L))
  c(initial_total_variation = tv[[1L]], terminal_total_variation = terminal,
    phase2_change_in_total_variation = terminal - tv[[1L]],
    mean_total_variation = mean(tv, na.rm = TRUE))
}

landscape_id <- manifest$landscape_id[[landscape_index]]
phase1_parameters <- read_phase_parameters(project_dir, "phase1")
phase2_parameters <- read_phase_parameters(project_dir, "phase2")
p1_dirs <- p_mis_dir(phase1_parameters$p_index, phase1_parameters$p_mis)
p2_dirs <- p_mis_dir(phase2_parameters$p_index, phase2_parameters$p_mis)
rate1 <- stats::setNames(phase1_parameters$p_mis, p1_dirs)
rate2 <- stats::setNames(phase2_parameters$p_mis, p2_dirs)
expected <- expected_phase2_grid(phase1_parameters, phase2_parameters, landscape_id)
final_paths <- file.path(phase2_root, expected$relative, "final_karyotypes.csv")
metadata_paths <- file.path(phase2_root, expected$relative, "run_metadata.rds")
observation_paths <- file.path(phase2_root, expected$relative, "abm_observations.rds")
initial_paths <- file.path(phase2_root, expected$relative, "phase2_initialization.rds")
stop_if_missing_files(c(final_paths, metadata_paths, observation_paths, initial_paths), paste0(landscape_id, " phase-2 output"))
landscape <- readRDS(file.path(project_dir, "data", "landscapes", paste0(landscape_id, ".rds")))

phase1_grid <- expand.grid(p1_dir = p1_dirs,
                           replicate_id = sprintf("replicate_%02d", seq_len(10L)),
                           stringsAsFactors = FALSE)
phase1_paths <- file.path(phase1_root, landscape_id, phase1_grid$p1_dir,
                          phase1_grid$replicate_id, "final_karyotypes.csv")
stop_if_missing_files(phase1_paths, paste0(landscape_id, " phase-1 endpoint"))
phase1_endpoints <- do.call(rbind, lapply(seq_len(nrow(phase1_grid)), function(i) {
  endpoint <- read.csv(phase1_paths[[i]], stringsAsFactors = FALSE)
  endpoint <- endpoint[endpoint$count > 0, , drop = FALSE]
  data.frame(
    landscape_id = landscape_id,
    p1_dir = phase1_grid$p1_dir[[i]],
    p_mis_phase1 = unname(rate1[phase1_grid$p1_dir[[i]]]),
    replicate_id = phase1_grid$replicate_id[[i]],
    terminal_population = sum(endpoint$count),
    terminal_karyotype_diversity = nrow(endpoint),
    dominant_karyotype_count = max(endpoint$count),
    dominant_karyotype_fraction = max(endpoint$count) / sum(endpoint$count),
    mean_original_grf_fitness = stats::weighted.mean(endpoint$fitness, endpoint$count)
  )
}))

rows <- lapply(seq_len(nrow(expected)), function(i) {
  final <- read.csv(final_paths[[i]], stringsAsFactors = FALSE)
  metadata <- readRDS(metadata_paths[[i]])
  initial <- readRDS(initial_paths[[i]])
  initial_k <- do.call(rbind, strsplit(initial$tags, ".", fixed = TRUE)); storage.mode(initial_k) <- "numeric"
  initial_fitness <- grf_fitness(initial_k, landscape$centroids, landscape$lambda)
  initial_mean_fitness <- stats::weighted.mean(initial_fitness, initial$counts)
  terminal_mean_fitness <- stats::weighted.mean(final$original_grf_fitness, final$count)
  data.frame(
    expected[i, c("scenario", "landscape_id", "p1_dir", "replicate_id", "p2_dir")],
    p_mis_phase1 = unname(rate1[expected$p1_dir[[i]]]),
    p_mis_phase2 = unname(rate2[expected$p2_dir[[i]]]),
    initial_population = sum(initial$counts),
    initial_diversity = length(initial$tags),
    initial_mean_original_grf_fitness = initial_mean_fitness,
    terminal_population = sum(final$count),
    terminal_diversity = sum(final$count > 0),
    mean_original_grf_fitness = terminal_mean_fitness,
    phase2_change_in_diversity = sum(final$count > 0) - length(initial$tags),
    phase2_change_in_original_grf_fitness = terminal_mean_fitness - initial_mean_fitness,
    retained_initial_cell_fraction = metadata$retained_initial_cell_fraction,
    retained_initial_karyotype_fraction = metadata$retained_initial_karyotype_fraction,
    boundary_rejections = metadata$boundary_rejections,
    boundary_rejection_fraction = metadata$boundary_rejection_fraction,
    fitness_support_rejections = metadata$fitness_support_rejections,
    daughter_attempts = metadata$daughter_attempts,
    fitness_support_rejection_fraction = metadata$fitness_support_rejection_fraction
  )
})
metrics <- do.call(rbind, rows)
validate_phase2_grid_rows(metrics, expected, paste0(landscape_id, " scenario metrics"))

base <- expected[expected$scenario == "preserved_grf", c("landscape_id", "p1_dir", "replicate_id", "p2_dir")]
contrasts <- lapply(seq_len(nrow(base)), function(i) {
  key <- base[i, ]
  match_key <- expected$landscape_id == key$landscape_id & expected$p1_dir == key$p1_dir &
    expected$replicate_id == key$replicate_id & expected$p2_dir == key$p2_dir
  preserved_index <- which(match_key & expected$scenario == "preserved_grf")
  alfak_index <- which(match_key & expected$scenario == "phase1_alfak")
  preserved <- metrics[match_key & metrics$scenario == "preserved_grf", ]
  inferred <- metrics[match_key & metrics$scenario == "phase1_alfak", ]
  divergence <- trajectory_divergence(readRDS(observation_paths[[preserved_index]]), readRDS(observation_paths[[alfak_index]]))
  data.frame(
    key,
    p_mis_phase1 = unname(rate1[key$p1_dir]),
    p_mis_phase2 = unname(rate2[key$p2_dir]),
    alfak_minus_preserved_terminal_population = inferred$terminal_population - preserved$terminal_population,
    alfak_minus_preserved_terminal_diversity = inferred$terminal_diversity - preserved$terminal_diversity,
    alfak_minus_preserved_original_grf_fitness = inferred$mean_original_grf_fitness - preserved$mean_original_grf_fitness,
    retained_initial_cell_fraction = inferred$retained_initial_cell_fraction,
    retained_initial_karyotype_fraction = inferred$retained_initial_karyotype_fraction,
    boundary_rejections = inferred$boundary_rejections,
    boundary_rejection_fraction = inferred$boundary_rejection_fraction,
    fitness_support_rejections = inferred$fitness_support_rejections,
    fitness_support_rejection_fraction = inferred$fitness_support_rejection_fraction,
    as.list(divergence)
  )
})
contrasts <- do.call(rbind, contrasts)

out_dir <- file.path(output_paths$phase2_analysis_by_landscape, landscape_id)
write_csv_atomic(phase1_endpoints, file.path(out_dir, "phase1_endpoint_metrics.csv"), row.names = FALSE)
write_csv_atomic(metrics, file.path(out_dir, "phase2_scenario_metrics.csv"), row.names = FALSE)
write_csv_atomic(contrasts, file.path(out_dir, "phase2_paired_contrasts.csv"), row.names = FALSE)
