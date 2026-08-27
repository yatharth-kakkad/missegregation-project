#!/usr/bin/env Rscript

# Combine landscape-level results and produce the publication figure set.
args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args)) normalizePath(args[[1]]) else getwd()
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required.", call. = FALSE)
source(file.path(project_dir, "R", "project_helpers.R"))

output_paths <- pipeline_output_paths(project_dir)
manifest <- read_landscape_manifest(project_dir)
landscape_ids <- manifest$landscape_id
if (!"selection_stratum" %in% names(manifest)) manifest$selection_stratum <- "selected landscape"
manifest$landscape_label <- sprintf("%s: %s\n(wavelength λ = %.3f)",
                                    manifest$landscape_id, manifest$selection_stratum, manifest$lambda)
landscape_labels <- stats::setNames(manifest$landscape_label, manifest$landscape_id)
dir.create(output_paths$phase2_analysis_combined, recursive = TRUE, showWarnings = FALSE)
dir.create(output_paths$phase2_figures_main, recursive = TRUE, showWarnings = FALSE)
dir.create(output_paths$phase2_figures_supplementary, recursive = TRUE, showWarnings = FALSE)

read_shards <- function(filename) {
  paths <- file.path(output_paths$phase2_analysis_by_landscape, landscape_ids, filename)
  stop_if_missing_files(paths, filename)
  do.call(rbind, lapply(paths, read.csv, stringsAsFactors = FALSE))
}

summarize_distributions <- function(data, keys, measures) {
  missing <- setdiff(c(keys, measures), names(data))
  if (length(missing)) stop("Distribution input is missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
  non_numeric <- measures[!vapply(data[measures], is.numeric, logical(1))]
  if (length(non_numeric)) stop("Distribution measures must be numeric: ", paste(non_numeric, collapse = ", "), call. = FALSE)
  groups <- split(seq_len(nrow(data)), interaction(data[keys], drop = TRUE, lex.order = TRUE))
  do.call(rbind, lapply(groups, function(index) {
    out <- data[index[[1L]], keys, drop = FALSE]
    out$n_replicates <- length(index)
    for (measure in measures) {
      x <- data[[measure]][index]
      values <- c(mean = mean(x, na.rm = TRUE), sd = stats::sd(x, na.rm = TRUE),
                  q25 = unname(stats::quantile(x, 0.25, na.rm = TRUE)),
                  median = stats::median(x, na.rm = TRUE),
                  q75 = unname(stats::quantile(x, 0.75, na.rm = TRUE)))
      for (statistic in names(values)) out[[paste(statistic, measure, sep = "_")]] <- values[[statistic]]
    }
    out
  }))
}

phase1 <- read_shards("phase1_endpoint_metrics.csv")
metrics <- read_shards("phase2_scenario_metrics.csv")
contrasts <- read_shards("phase2_paired_contrasts.csv")
trajectory <- read_shards("preserved_grf_trajectory_metrics.csv")
transient <- read_shards("preserved_grf_transient_metrics.csv")
no_change <- read_shards("preserved_grf_no_change_contrasts.csv")
memory <- read_shards("preserved_grf_history_memory.csv")
half_life <- read_shards("preserved_grf_history_half_life.csv")
rate_effect <- read_shards("preserved_grf_rate_effects_over_time.csv")
state_response <- read_shards("preserved_grf_initial_state_response.csv")
phase1_parameters <- read_phase_parameters(project_dir, "phase1")
phase2_parameters <- read_phase_parameters(project_dir, "phase2")
expected <- do.call(rbind, lapply(landscape_ids, function(id) expected_phase2_grid(phase1_parameters, phase2_parameters, id)))
validate_phase2_grid_rows(metrics, expected, "combined phase-2 scenario metrics")
paired_keys <- c("landscape_id", "p1_dir", "replicate_id", "p2_dir")
expected_pairs <- expected[expected$scenario == "preserved_grf", paired_keys]
observed_pair_key <- do.call(paste, c(contrasts[paired_keys], sep = "\r"))
expected_pair_key <- do.call(paste, c(expected_pairs, sep = "\r"))
if (anyDuplicated(observed_pair_key) || !setequal(observed_pair_key, expected_pair_key)) {
  stop("Paired scenario contrasts do not match the complete expected grid.", call. = FALSE)
}
expected_phase1 <- expand.grid(landscape_id = landscape_ids,
                               p1_dir = p_mis_dir(phase1_parameters$p_index, phase1_parameters$p_mis),
                               replicate_id = sprintf("replicate_%02d", seq_len(10L)), stringsAsFactors = FALSE)
phase1_key <- do.call(paste, c(phase1[c("landscape_id", "p1_dir", "replicate_id")], sep = "\r"))
expected_phase1_key <- do.call(paste, c(expected_phase1, sep = "\r"))
if (anyDuplicated(phase1_key) || !setequal(phase1_key, expected_phase1_key)) {
  stop("Phase-1 endpoint metrics do not match the complete expected grid.", call. = FALSE)
}

phase1_summary <- summarize_distributions(
  phase1, c("landscape_id", "p1_dir", "p_mis_phase1"),
  c("terminal_karyotype_diversity", "dominant_karyotype_fraction", "mean_original_grf_fitness")
)
scenario_summary <- summarize_distributions(
  metrics, c("scenario", "landscape_id", "p1_dir", "p_mis_phase1", "p2_dir", "p_mis_phase2"),
  c("terminal_population", "terminal_diversity", "terminal_effective_diversity", "mean_original_grf_fitness",
    "phase2_change_in_diversity", "phase2_change_in_effective_diversity", "phase2_change_in_original_grf_fitness",
    "retained_initial_cell_fraction", "boundary_rejection_fraction",
    "fitness_support_rejection_fraction")
)
transient_summary <- summarize_distributions(
  transient, c("landscape_id", "p1_dir", "p_mis_phase1", "p2_dir", "p_mis_phase2"),
  c("fitness_change_auc", "cumulative_fitness_deficit", "effective_diversity_change_auc",
    "maximum_fitness_loss", "peak_effective_diversity", "dominant_karyotype_switches",
    "terminal_dominant_differs_from_initial", "terminal_mean_original_grf_fitness",
    "terminal_effective_diversity", "terminal_total_variation_from_initial",
    "terminal_step_total_variation", "late_fitness_slope_per_day", "late_effective_diversity_slope_per_day")
)
no_change_summary <- summarize_distributions(
  no_change, c("landscape_id", "p1_dir", "p_mis_phase1", "p2_dir", "p_mis_phase2"),
  c("fitness_change_auc_minus_no_change", "cumulative_fitness_deficit_minus_no_change",
    "effective_diversity_change_auc_minus_no_change", "maximum_fitness_loss_minus_no_change",
    "terminal_mean_original_grf_fitness_minus_no_change", "terminal_effective_diversity_minus_no_change")
)
half_life$lambda <- manifest$lambda[match(half_life$landscape_id, manifest$landscape_id)]
landscape_memory <- do.call(rbind, lapply(split(half_life, half_life$landscape_id), function(x) {
  value <- mean(x$history_half_life_days, na.rm = TRUE)
  data.frame(landscape_id = x$landscape_id[[1L]], lambda = x$lambda[[1L]],
             mean_history_half_life_days = if (is.nan(value)) NA_real_ else value)
}))
contrast_summary <- summarize_distributions(
  contrasts, c("landscape_id", "p1_dir", "p_mis_phase1", "p2_dir", "p_mis_phase2"),
  c("alfak_minus_preserved_terminal_population", "alfak_minus_preserved_terminal_diversity",
    "alfak_minus_preserved_original_grf_fitness", "initial_total_variation",
    "terminal_total_variation", "phase2_change_in_total_variation", "mean_total_variation",
    "retained_initial_cell_fraction", "boundary_rejection_fraction",
    "fitness_support_rejection_fraction")
)

combined <- list(
  phase1_endpoint_metrics = phase1,
  phase1_endpoint_distribution_summary = phase1_summary,
  phase2_scenario_metrics = metrics,
  phase2_scenario_distribution_summary = scenario_summary,
  phase2_paired_contrasts = contrasts,
  phase2_paired_contrast_distribution_summary = contrast_summary,
  preserved_grf_trajectory_metrics = trajectory,
  preserved_grf_transient_metrics = transient,
  preserved_grf_transient_distribution_summary = transient_summary,
  preserved_grf_no_change_contrasts = no_change,
  preserved_grf_no_change_contrast_distribution_summary = no_change_summary,
  preserved_grf_history_memory = memory,
  preserved_grf_history_half_life = half_life,
  preserved_grf_landscape_memory_summary = landscape_memory,
  preserved_grf_rate_effects_over_time = rate_effect,
  preserved_grf_initial_state_response = state_response
)
for (name in names(combined)) {
  write_csv_atomic(combined[[name]], file.path(output_paths$phase2_analysis_combined, paste0(name, ".csv")), row.names = FALSE)
}

add_plot_fields <- function(data) {
  data$landscape_label <- factor(landscape_labels[data$landscape_id], levels = landscape_labels)
  p1_values <- sort(unique(phase1_parameters$p_mis))
  p2_values <- sort(unique(phase2_parameters$p_mis))
  if ("p_mis_phase1" %in% names(data)) {
    data$p1_factor <- factor(data$p_mis_phase1, levels = p1_values,
                             labels = sprintf("%.3f%%", 100 * p1_values))
  }
  if ("p_mis_phase2" %in% names(data)) {
    data$p2_factor <- factor(data$p_mis_phase2, levels = p2_values,
                             labels = sprintf("%.3f%%", 100 * p2_values))
  }
  if ("scenario" %in% names(data)) {
    data$scenario_label <- factor(data$scenario, levels = phase2_scenarios,
                                  labels = c("Preserved generating landscape", "Phase-1 ALFA-K landscape"))
  }
  data
}
phase1 <- add_plot_fields(phase1)
phase1_summary <- add_plot_fields(phase1_summary)
phase1_summary <- phase1_summary[order(phase1_summary$landscape_id, phase1_summary$p_mis_phase1), ]
scenario_summary <- add_plot_fields(scenario_summary)
contrast_summary <- add_plot_fields(contrast_summary)
contrasts <- add_plot_fields(contrasts)
transient_summary <- add_plot_fields(transient_summary)
no_change_summary <- add_plot_fields(no_change_summary)
memory <- add_plot_fields(memory)
half_life <- add_plot_fields(half_life)
rate_effect <- add_plot_fields(rate_effect)
state_response <- add_plot_fields(state_response)
landscape_memory <- add_plot_fields(landscape_memory)

publication_theme <- ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold"),
    strip.text = ggplot2::element_text(face = "bold", size = 10),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
    legend.title = ggplot2::element_text(size = 10)
  )

figure_rows <- list()
save_figure <- function(plot, id, title, role = "main", width = 11, height = 7) {
  out_dir <- if (role == "main") output_paths$phase2_figures_main else output_paths$phase2_figures_supplementary
  png <- file.path(out_dir, paste0(id, ".png"))
  svg <- file.path(out_dir, paste0(id, ".svg"))
  ggplot2::ggsave(png, plot, width = width, height = height, dpi = 300, bg = "white")
  ggplot2::ggsave(svg, plot, width = width, height = height, bg = "white")
  figure_rows[[length(figure_rows) + 1L]] <<- data.frame(
    figure_id = id, title = title, role = role,
    png = sub(paste0("^", project_dir, "/"), "", png),
    svg = sub(paste0("^", project_dir, "/"), "", svg)
  )
}

endpoint_plot <- ggplot2::ggplot(phase1, ggplot2::aes(mean_original_grf_fitness,
                                                       terminal_karyotype_diversity,
                                                       color = p_mis_phase1)) +
  ggplot2::geom_point(alpha = 0.22, size = 1.5) +
  ggplot2::geom_path(data = phase1_summary,
                     ggplot2::aes(mean_mean_original_grf_fitness,
                                  mean_terminal_karyotype_diversity,
                                  group = landscape_label),
                     color = "grey45", linewidth = 0.6) +
  ggplot2::geom_point(data = phase1_summary,
                      ggplot2::aes(mean_mean_original_grf_fitness,
                                   mean_terminal_karyotype_diversity,
                                   color = p_mis_phase1), size = 3) +
  ggplot2::scale_color_gradient(low = "#2166ac", high = "#b2182b",
                                labels = function(x) sprintf("%.3f%%", 100 * x)) +
  ggplot2::facet_wrap(~landscape_label, scales = "free") +
  ggplot2::labs(
    title = "Phase-1 endpoint state before the phase-2 intervention",
    x = "Cell-weighted mean fitness on the generating landscape",
    y = "Karyotype diversity (unique states)",
    color = expression(p[mis]~"during phase 1")
  ) + publication_theme
save_figure(endpoint_plot, "figure_1_phase1_endpoint_fitness_vs_diversity",
            "Phase-1 endpoint fitness versus karyotype diversity")

effect_columns <- c(phase1_history_partial_r2 = "Phase-1 history",
                    phase2_rate_partial_r2 = "Phase-2 rate",
                    interaction_partial_r2 = "Rate interaction")
effect_long <- do.call(rbind, lapply(names(effect_columns), function(column) data.frame(
  rate_effect[c("landscape_label", "time_days", "measure")],
  effect = effect_columns[[column]], partial_r2 = rate_effect[[column]]
)))
effect_long$measure <- factor(effect_long$measure,
  levels = c("mean_original_grf_fitness", "effective_diversity_shannon", "dominant_karyotype_fraction"),
  labels = c("Mean fitness", "Effective diversity", "Dominant-karyotype fraction"))
effect_plot <- ggplot2::ggplot(effect_long, ggplot2::aes(time_days, partial_r2, color = effect)) +
  ggplot2::geom_line(linewidth = 0.8) +
  ggplot2::facet_grid(measure ~ landscape_label) +
  ggplot2::scale_y_continuous(limits = c(0, 1)) +
  ggplot2::labs(title = "Phase-1 history is progressively replaced by the phase-2 rate",
                x = "Days after phase-2 intervention", y = expression("Partial "*R^2), color = NULL) +
  publication_theme + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0))
save_figure(effect_plot, "figure_2_rate_effects_over_time",
            "Time-resolved contributions of phase-1 history and phase-2 rate")

memory_plot <- ggplot2::ggplot(memory, ggplot2::aes(time_days, relative_history_signal,
                                                     color = p_mis_phase2, group = p2_dir)) +
  ggplot2::geom_hline(yintercept = 0.5, color = "grey65", linetype = 2) +
  ggplot2::geom_line(linewidth = 0.8) +
  ggplot2::facet_wrap(~landscape_label) +
  ggplot2::scale_color_gradient(low = "#2166ac", high = "#b2182b",
                                labels = function(x) sprintf("%.3f%%", 100 * x)) +
  ggplot2::labs(title = "Loss of phase-1 population-distribution memory",
                x = "Days after phase-2 intervention", y = "History signal relative to phase-2 start",
                color = expression(p[mis]~"during phase 2")) +
  publication_theme + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0))
save_figure(memory_plot, "figure_3_history_memory_decay",
            "Preserved-GRF history-memory decay")

half_life_plot <- ggplot2::ggplot(half_life, ggplot2::aes(p_mis_phase2, history_half_life_days)) +
  ggplot2::geom_line(color = "grey45") + ggplot2::geom_point(size = 2.5, color = "#762a83") +
  ggplot2::facet_wrap(~landscape_label) +
  ggplot2::scale_x_continuous(labels = function(x) sprintf("%.2f%%", 100 * x)) +
  ggplot2::labs(title = "Landscape- and rate-specific half-life of phase-1 history",
                x = expression(p[mis]~"during phase 2"), y = "Empirical history half-life (days)") +
  publication_theme + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
save_figure(half_life_plot, "figure_4_history_half_life",
            "History half-life by phase-2 rate and landscape")

state_response$starting_state_feature <- factor(state_response$starting_state_feature,
  levels = c("initial_mean_original_grf_fitness", "initial_effective_diversity", "initial_dominant_karyotype_fraction"),
  labels = c("Initial mean fitness", "Initial effective diversity", "Initial dominant fraction"))
state_response$outcome <- factor(state_response$outcome,
  levels = c("fitness_change_auc", "effective_diversity_change_auc", "terminal_total_variation_from_initial"),
  labels = c("Cumulative fitness response", "Cumulative diversity response", "Terminal distribution shift"))
state_plot <- ggplot2::ggplot(state_response,
  ggplot2::aes(starting_state_feature, outcome, fill = state_by_phase2_interaction_partial_r2)) +
  ggplot2::geom_tile(color = "white") + ggplot2::facet_wrap(~landscape_label) +
  ggplot2::scale_fill_viridis_c(limits = c(0, 1)) +
  ggplot2::labs(title = "Starting population features that modify the phase-2 response",
                x = NULL, y = NULL, fill = expression("Interaction partial "*R^2)) + publication_theme
save_figure(state_plot, "figure_5_initial_state_response_modifiers",
            "Initial-state modifiers of the phase-2 response")

wavelength_plot <- ggplot2::ggplot(landscape_memory,
  ggplot2::aes(lambda, mean_history_half_life_days, label = landscape_id)) +
  ggplot2::geom_point(size = 3, color = "#1b7837") + ggplot2::geom_text(vjust = -0.7, check_overlap = TRUE) +
  ggplot2::labs(title = "Landscape wavelength and persistence of evolutionary history",
                x = "GRF wavelength (lambda)", y = "Mean history half-life across phase-2 rates (days)") +
  publication_theme + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0))
save_figure(wavelength_plot, "figure_6_wavelength_vs_history_memory",
            "GRF wavelength versus history persistence")

heatmap <- function(data, column, title, fill, divergent = TRUE, facet_scenario = FALSE) {
  plot <- ggplot2::ggplot(data, ggplot2::aes(p1_factor, p2_factor, fill = .data[[column]])) +
    ggplot2::geom_tile(color = "grey95", linewidth = 0.15) +
    ggplot2::facet_grid(if (facet_scenario) scenario_label ~ landscape_label else . ~ landscape_label) +
    ggplot2::labs(title = title, x = expression(p[mis]~"during phase 1"),
                  y = expression(p[mis]~"during phase 2"), fill = fill) + publication_theme
  if (divergent) {
    limit <- max(abs(data[[column]]), na.rm = TRUE)
    if (!is.finite(limit) || limit == 0) limit <- 1
    plot + ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                                         midpoint = 0, limits = c(-limit, limit))
  } else {
    plot + ggplot2::scale_fill_viridis_c(na.value = "grey90")
  }
}

fitness_burden <- heatmap(
  no_change_summary, "mean_fitness_change_auc_minus_no_change",
  "Cumulative fitness response relative to matched no-change continuation",
  "Fitness-change AUC\nminus no change"
)
save_figure(fitness_burden, "figure_7a_no_change_adjusted_fitness_burden",
            "No-change-adjusted cumulative fitness response")

diversity_burden <- heatmap(
  no_change_summary, "mean_effective_diversity_change_auc_minus_no_change",
  "Cumulative effective-diversity response relative to matched no-change continuation",
  "Diversity-change AUC\nminus no change"
)
save_figure(diversity_burden, "figure_7b_no_change_adjusted_diversity_burden",
            "No-change-adjusted cumulative effective-diversity response")

preserved_terminal <- scenario_summary[scenario_summary$scenario == "preserved_grf", ]
terminal_fitness <- heatmap(
  preserved_terminal, "mean_mean_original_grf_fitness",
  "Terminal fitness on the preserved generating landscape", "Mean terminal\nfitness",
  divergent = FALSE
)
save_figure(terminal_fitness, "figure_8a_preserved_terminal_fitness",
            "Preserved-GRF terminal fitness")

terminal_diversity <- heatmap(
  preserved_terminal, "mean_terminal_effective_diversity",
  "Terminal effective karyotype diversity on the preserved landscape", "Mean effective\ndiversity",
  divergent = FALSE
)
save_figure(terminal_diversity, "figure_8b_preserved_terminal_effective_diversity",
            "Preserved-GRF terminal effective diversity")

fitness_change <- heatmap(
  scenario_summary, "mean_phase2_change_in_original_grf_fitness",
  "Fitness change during phase 2", "Mean fitness\nchange", facet_scenario = TRUE
)
save_figure(fitness_change, "figure_s3_phase2_fitness_change_heatmaps",
            "Descriptive phase-2 change in generating-landscape fitness", "supplementary", height = 8.5)

diversity_change <- heatmap(
  scenario_summary, "mean_phase2_change_in_diversity",
  "Karyotype-diversity change during phase 2", "Mean diversity\nchange", facet_scenario = TRUE
)
save_figure(diversity_change, "figure_s4_phase2_diversity_change_heatmaps",
            "Descriptive phase-2 change in karyotype diversity", "supplementary", height = 8.5)

tv_plot <- heatmap(
  contrast_summary, "mean_terminal_total_variation",
  "Terminal population-distribution divergence between scenarios",
  "Mean total\nvariation", divergent = FALSE
)
save_figure(tv_plot, "figure_s5_terminal_distribution_divergence",
            "Terminal karyotype-distribution divergence between scenarios", "supplementary")

coverage <- unique(contrasts[c("landscape_id", "p1_dir", "replicate_id", "p_mis_phase1",
                               "retained_initial_cell_fraction", "landscape_label")])
coverage_plot <- ggplot2::ggplot(coverage, ggplot2::aes(p_mis_phase1, retained_initial_cell_fraction,
                                                         group = interaction(landscape_id, p_mis_phase1))) +
  ggplot2::geom_boxplot(outlier.size = 0.4, width = diff(range(phase1_parameters$p_mis)) / 18) +
  ggplot2::facet_wrap(~landscape_label) +
  ggplot2::scale_x_continuous(labels = function(x) sprintf("%.3f%%", 100 * x)) +
  ggplot2::scale_y_continuous(limits = c(0, 1), labels = function(x) sprintf("%d%%", round(100 * x))) +
  ggplot2::labs(
    title = "Phase-1 cells retained by the finite ALFA-K landscape",
    x = expression(p[mis]~"during phase 1"),
    y = "Cell fraction with finite ALFA-K fitness"
  ) + publication_theme
save_figure(coverage_plot, "figure_s6_alfak_initial_support_coverage",
            "Phase-1 endpoint coverage by the finite ALFA-K landscape", "supplementary")

tv_change <- heatmap(
  contrast_summary, "mean_phase2_change_in_total_variation",
  "Change in scenario divergence during phase 2", "Mean change in\ntotal variation"
)
save_figure(tv_change, "figure_s7_change_in_distribution_divergence",
            "Change in karyotype-distribution divergence during phase 2", "supplementary")

rejections <- heatmap(
  contrast_summary, "mean_fitness_support_rejection_fraction",
  "Attempted daughter states outside ALFA-K support",
  "Mean rejected\ndaughter fraction", divergent = FALSE
)
save_figure(rejections, "figure_s8_alfak_support_rejections",
            "Attempted daughter states rejected outside finite ALFA-K support", "supplementary")

write_csv_atomic(do.call(rbind, figure_rows),
                 file.path(output_paths$phase2_analysis_combined, "figure_manifest.csv"), row.names = FALSE)
