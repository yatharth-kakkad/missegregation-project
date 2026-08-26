#!/usr/bin/env Rscript

# Summarize phase-1 endpoints, paired phase-2 scenarios, and preserved-GRF dynamics.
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
  c(initial_total_variation = tv[[1L]], terminal_total_variation = tail(tv, 1L),
    phase2_change_in_total_variation = tail(tv, 1L) - tv[[1L]],
    mean_total_variation = mean(tv, na.rm = TRUE))
}

summarize_observation <- function(observed, landscape, key) {
  x <- as.matrix(observed$x)
  k <- do.call(rbind, strsplit(rownames(x), ".", fixed = TRUE)); storage.mode(k) <- "numeric"
  fitness <- grf_fitness(k, landscape$centroids, landscape$lambda)
  named_counts <- function(j) stats::setNames(x[, j], rownames(x))
  rows <- lapply(seq_len(ncol(x)), function(j) {
    counts <- x[, j]
    positive <- counts > 0
    counts <- counts[positive]
    diversity <- effective_diversity(counts)
    dominant <- which.max(counts)
    data.frame(
      key, step = as.integer(colnames(x)[[j]]), time_days = observed$passage_times[[j]],
      population = sum(counts), karyotype_richness = length(counts),
      effective_diversity_shannon = diversity[["shannon"]],
      effective_diversity_inverse_simpson = diversity[["inverse_simpson"]],
      mean_original_grf_fitness = stats::weighted.mean(fitness[positive], counts),
      dominant_karyotype = names(counts)[[dominant]],
      dominant_karyotype_fraction = counts[[dominant]] / sum(counts),
      total_variation_from_initial = total_variation_distance(named_counts(1L), named_counts(j)),
      total_variation_from_previous = if (j == 1L) 0 else total_variation_distance(named_counts(j - 1L), named_counts(j)),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

summarize_transient <- function(x) {
  initial_fitness <- x$mean_original_grf_fitness[[1L]]
  initial_diversity <- x$effective_diversity_shannon[[1L]]
  late <- tail(seq_len(nrow(x)), max(3L, ceiling(0.2 * nrow(x))))
  slope <- function(value) {
    if (length(unique(x$time_days[late])) < 2L) return(NA_real_)
    unname(stats::coef(stats::lm(value[late] ~ x$time_days[late]))[[2L]])
  }
  data.frame(
    x[1L, c("landscape_id", "p1_dir", "replicate_id", "p2_dir", "p_mis_phase1", "p_mis_phase2")],
    rate_ratio = x$p_mis_phase2[[1L]] / x$p_mis_phase1[[1L]],
    log10_rate_ratio = log10(x$p_mis_phase2[[1L]] / x$p_mis_phase1[[1L]]),
    intervention_direction = if (x$p_mis_phase2[[1L]] == x$p_mis_phase1[[1L]]) "no_change" else
      if (x$p_mis_phase2[[1L]] > x$p_mis_phase1[[1L]]) "increase" else "decrease",
    is_no_change = x$p_mis_phase2[[1L]] == x$p_mis_phase1[[1L]],
    initial_mean_original_grf_fitness = initial_fitness,
    initial_effective_diversity = initial_diversity,
    initial_dominant_karyotype_fraction = x$dominant_karyotype_fraction[[1L]],
    fitness_change_auc = trapezoid_auc(x$time_days, x$mean_original_grf_fitness - initial_fitness),
    cumulative_fitness_deficit = trapezoid_auc(x$time_days, pmax(0, initial_fitness - x$mean_original_grf_fitness)),
    effective_diversity_change_auc = trapezoid_auc(x$time_days, x$effective_diversity_shannon - initial_diversity),
    maximum_fitness_loss = initial_fitness - min(x$mean_original_grf_fitness),
    time_to_minimum_fitness_days = x$time_days[[which.min(x$mean_original_grf_fitness)]],
    peak_effective_diversity = max(x$effective_diversity_shannon),
    time_to_peak_diversity_days = x$time_days[[which.max(x$effective_diversity_shannon)]],
    dominant_karyotype_switches = sum(x$dominant_karyotype[-1L] != head(x$dominant_karyotype, -1L)),
    terminal_dominant_differs_from_initial = as.integer(tail(x$dominant_karyotype, 1L) != x$dominant_karyotype[[1L]]),
    terminal_mean_original_grf_fitness = tail(x$mean_original_grf_fitness, 1L),
    terminal_effective_diversity = tail(x$effective_diversity_shannon, 1L),
    terminal_dominant_karyotype_fraction = tail(x$dominant_karyotype_fraction, 1L),
    terminal_total_variation_from_initial = tail(x$total_variation_from_initial, 1L),
    terminal_step_total_variation = tail(x$total_variation_from_previous, 1L),
    late_fitness_slope_per_day = slope(x$mean_original_grf_fitness),
    late_effective_diversity_slope_per_day = slope(x$effective_diversity_shannon)
  )
}

eta_squared <- function(value, group) {
  total <- sum((value - mean(value))^2)
  if (!is.finite(total) || total <= 0) return(0)
  fitted <- ave(value, group, FUN = mean)
  sum((fitted - mean(value))^2) / total
}

rate_effects <- function(x, measures) {
  groups <- split(seq_len(nrow(x)), x$time_days)
  do.call(rbind, lapply(groups, function(index) do.call(rbind, lapply(measures, function(measure) {
    d <- x[index, ]; d$response <- d[[measure]]
    full <- stats::lm(response ~ p1_dir * p2_dir, data = d)
    data.frame(
      landscape_id = d$landscape_id[[1L]], time_days = d$time_days[[1L]], measure = measure,
      phase1_history_partial_r2 = partial_r_squared(stats::lm(response ~ p2_dir, data = d), full),
      phase2_rate_partial_r2 = partial_r_squared(stats::lm(response ~ p1_dir, data = d), full),
      interaction_partial_r2 = partial_r_squared(stats::lm(response ~ p1_dir + p2_dir, data = d), full)
    )
  }))))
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

phase1_grid <- expand.grid(p1_dir = p1_dirs, replicate_id = sprintf("replicate_%02d", seq_len(10L)), stringsAsFactors = FALSE)
phase1_paths <- file.path(phase1_root, landscape_id, phase1_grid$p1_dir, phase1_grid$replicate_id, "final_karyotypes.csv")
stop_if_missing_files(phase1_paths, paste0(landscape_id, " phase-1 endpoint"))
phase1_endpoints <- do.call(rbind, lapply(seq_len(nrow(phase1_grid)), function(i) {
  endpoint <- read.csv(phase1_paths[[i]], stringsAsFactors = FALSE)
  endpoint <- endpoint[endpoint$count > 0, , drop = FALSE]
  data.frame(
    landscape_id = landscape_id, p1_dir = phase1_grid$p1_dir[[i]],
    p_mis_phase1 = unname(rate1[phase1_grid$p1_dir[[i]]]), replicate_id = phase1_grid$replicate_id[[i]],
    terminal_population = sum(endpoint$count), terminal_karyotype_diversity = nrow(endpoint),
    terminal_effective_diversity = effective_diversity(endpoint$count)[["shannon"]],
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
  initial_effective_diversity <- effective_diversity(initial$counts)[["shannon"]]
  terminal_effective_diversity <- effective_diversity(final$count)[["shannon"]]
  initial_mean_fitness <- stats::weighted.mean(initial_fitness, initial$counts)
  terminal_mean_fitness <- stats::weighted.mean(final$original_grf_fitness, final$count)
  data.frame(
    expected[i, c("scenario", "landscape_id", "p1_dir", "replicate_id", "p2_dir")],
    p_mis_phase1 = unname(rate1[expected$p1_dir[[i]]]), p_mis_phase2 = unname(rate2[expected$p2_dir[[i]]]),
    is_no_change = unname(rate1[expected$p1_dir[[i]]]) == unname(rate2[expected$p2_dir[[i]]]),
    initial_population = sum(initial$counts), initial_diversity = length(initial$tags),
    initial_effective_diversity = initial_effective_diversity, initial_mean_original_grf_fitness = initial_mean_fitness,
    terminal_population = sum(final$count), terminal_diversity = sum(final$count > 0),
    terminal_effective_diversity = terminal_effective_diversity, mean_original_grf_fitness = terminal_mean_fitness,
    phase2_change_in_diversity = sum(final$count > 0) - length(initial$tags),
    phase2_change_in_effective_diversity = terminal_effective_diversity - initial_effective_diversity,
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
    key, p_mis_phase1 = unname(rate1[key$p1_dir]), p_mis_phase2 = unname(rate2[key$p2_dir]),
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

preserved_index <- which(expected$scenario == "preserved_grf")
trajectory <- do.call(rbind, lapply(preserved_index, function(i) summarize_observation(
  readRDS(observation_paths[[i]]), landscape,
  data.frame(landscape_id = landscape_id, p1_dir = expected$p1_dir[[i]],
             replicate_id = expected$replicate_id[[i]], p2_dir = expected$p2_dir[[i]],
             p_mis_phase1 = unname(rate1[expected$p1_dir[[i]]]),
             p_mis_phase2 = unname(rate2[expected$p2_dir[[i]]]))
)))
trajectory_groups <- split(seq_len(nrow(trajectory)), interaction(trajectory$p1_dir, trajectory$replicate_id,
                                                                   trajectory$p2_dir, drop = TRUE))
transient <- do.call(rbind, lapply(trajectory_groups, function(index) summarize_transient(trajectory[index, ])))

sham_key <- paste(transient$p1_dir, transient$replicate_id)
sham <- transient[transient$is_no_change, ]
if (nrow(sham) != length(unique(sham_key))) stop("Each phase-1 lineage must have one exact no-change continuation.", call. = FALSE)
sham_index <- match(sham_key, paste(sham$p1_dir, sham$replicate_id))
if (anyNA(sham_index)) stop("Missing exact no-change continuation.", call. = FALSE)
sham_contrasts <- transient[c("landscape_id", "p1_dir", "replicate_id", "p2_dir", "p_mis_phase1",
                               "p_mis_phase2", "rate_ratio", "log10_rate_ratio", "intervention_direction", "is_no_change")]
for (measure in c("fitness_change_auc", "cumulative_fitness_deficit", "effective_diversity_change_auc",
                  "maximum_fitness_loss", "terminal_mean_original_grf_fitness", "terminal_effective_diversity")) {
  sham_contrasts[[paste0(measure, "_minus_no_change")]] <- transient[[measure]] - sham[[measure]][sham_index]
}

memory_rows <- list()
for (p2_dir in p2_dirs) {
  index <- preserved_index[expected$p2_dir[preserved_index] == p2_dir]
  observations <- lapply(observation_paths[index], readRDS)
  steps <- colnames(observations[[1L]]$x)
  if (any(vapply(observations, function(x) !identical(colnames(x$x), steps), logical(1)))) {
    stop("Preserved-GRF trajectories do not share recorded timepoints.", call. = FALSE)
  }
  p1_group <- expected$p1_dir[index]
  for (j in seq_along(steps)) {
    distributions <- lapply(observations, function(x) {
      counts <- x$x[, j]; positive <- counts > 0
      stats::setNames(counts[positive], rownames(x$x)[positive])
    })
    signal <- history_distribution_signal(distributions, p1_group)
    scalar <- trajectory[trajectory$p2_dir == p2_dir & trajectory$step == as.integer(steps[[j]]), ]
    memory_rows[[length(memory_rows) + 1L]] <- data.frame(
      landscape_id = landscape_id, p2_dir = p2_dir, p_mis_phase2 = unname(rate2[p2_dir]),
      step = as.integer(steps[[j]]), time_days = observations[[1L]]$passage_times[[j]], as.list(signal),
      fitness_history_eta_squared = eta_squared(scalar$mean_original_grf_fitness, scalar$p1_dir),
      diversity_history_eta_squared = eta_squared(scalar$effective_diversity_shannon, scalar$p1_dir),
      dominant_fraction_history_eta_squared = eta_squared(scalar$dominant_karyotype_fraction, scalar$p1_dir)
    )
  }
}
memory <- do.call(rbind, memory_rows)
memory <- do.call(rbind, lapply(split(memory, memory$p2_dir), function(x) {
  x <- x[order(x$time_days), ]
  initial <- x$excess_history_signal[[1L]]
  x$relative_history_signal <- if (is.finite(initial) && initial > 0) x$excess_history_signal / initial else NA_real_
  x
}))
half_life <- do.call(rbind, lapply(split(memory, memory$p2_dir), function(x) {
  x <- x[order(x$time_days), ]
  below <- which(x$relative_history_signal <= 0.5 & c(x$relative_history_signal[-1L] <= 0.5, FALSE))
  data.frame(
    landscape_id = x$landscape_id[[1L]], p2_dir = x$p2_dir[[1L]], p_mis_phase2 = x$p_mis_phase2[[1L]],
    history_half_life_days = if (length(below)) x$time_days[[below[[1L]]]] else NA_real_,
    terminal_relative_history_signal = tail(x$relative_history_signal, 1L),
    late_mean_relative_history_signal = mean(tail(x$relative_history_signal, min(3L, nrow(x))), na.rm = TRUE),
    converged_to_ten_percent_by_endpoint = tail(x$relative_history_signal, 1L) <= 0.1
  )
}))

effects <- rate_effects(trajectory, c("mean_original_grf_fitness", "effective_diversity_shannon",
                                      "dominant_karyotype_fraction"))
state_response <- do.call(rbind, lapply(
  c("initial_mean_original_grf_fitness", "initial_effective_diversity", "initial_dominant_karyotype_fraction"),
  function(feature) do.call(rbind, lapply(
    c("fitness_change_auc", "effective_diversity_change_auc", "terminal_total_variation_from_initial"),
    function(outcome) {
      d <- transient
      d$response <- d[[outcome]]; d$starting_state <- d[[feature]]; d$log_p2 <- log10(d$p_mis_phase2)
      full <- stats::lm(response ~ log_p2 * starting_state, data = d)
      data.frame(
        landscape_id = landscape_id, starting_state_feature = feature, outcome = outcome,
        model_r_squared = summary(full)$r.squared,
        state_by_phase2_interaction_partial_r2 = partial_r_squared(
          stats::lm(response ~ log_p2 + starting_state, data = d), full)
      )
    }
  ))
))
out_dir <- file.path(output_paths$phase2_analysis_by_landscape, landscape_id)
write_csv_atomic(phase1_endpoints, file.path(out_dir, "phase1_endpoint_metrics.csv"), row.names = FALSE)
write_csv_atomic(metrics, file.path(out_dir, "phase2_scenario_metrics.csv"), row.names = FALSE)
write_csv_atomic(contrasts, file.path(out_dir, "phase2_paired_contrasts.csv"), row.names = FALSE)
write_csv_atomic(trajectory, file.path(out_dir, "preserved_grf_trajectory_metrics.csv"), row.names = FALSE)
write_csv_atomic(transient, file.path(out_dir, "preserved_grf_transient_metrics.csv"), row.names = FALSE)
write_csv_atomic(sham_contrasts, file.path(out_dir, "preserved_grf_no_change_contrasts.csv"), row.names = FALSE)
write_csv_atomic(memory, file.path(out_dir, "preserved_grf_history_memory.csv"), row.names = FALSE)
write_csv_atomic(half_life, file.path(out_dir, "preserved_grf_history_half_life.csv"), row.names = FALSE)
write_csv_atomic(effects, file.path(out_dir, "preserved_grf_rate_effects_over_time.csv"), row.names = FALSE)
write_csv_atomic(state_response, file.path(out_dir, "preserved_grf_initial_state_response.csv"), row.names = FALSE)
