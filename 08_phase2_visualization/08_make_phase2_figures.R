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
  c("terminal_population", "terminal_diversity", "mean_original_grf_fitness",
    "phase2_change_in_diversity", "phase2_change_in_original_grf_fitness",
    "retained_initial_cell_fraction", "boundary_rejection_fraction",
    "fitness_support_rejection_fraction")
)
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
  phase2_paired_contrast_distribution_summary = contrast_summary
)
for (name in names(combined)) {
  write_csv_atomic(combined[[name]], file.path(output_paths$phase2_analysis_combined, paste0(name, ".csv")), row.names = FALSE)
}

add_plot_fields <- function(data) {
  data$landscape_label <- factor(landscape_labels[data$landscape_id], levels = landscape_labels)
  p1_values <- sort(unique(phase1_parameters$p_mis))
  p2_values <- sort(unique(phase2_parameters$p_mis))
  data$p1_factor <- factor(data$p_mis_phase1, levels = p1_values,
                           labels = sprintf("%.3f%%", 100 * p1_values))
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
    plot + ggplot2::scale_fill_viridis_c(limits = c(0, 1), na.value = "grey90")
  }
}

fitness_change <- heatmap(
  scenario_summary, "mean_phase2_change_in_original_grf_fitness",
  "Fitness change during phase 2", "Mean fitness\nchange", facet_scenario = TRUE
)
save_figure(fitness_change, "figure_2a_phase2_fitness_change_heatmaps",
            "Phase-2 change in generating-landscape fitness", height = 8.5)

diversity_change <- heatmap(
  scenario_summary, "mean_phase2_change_in_diversity",
  "Karyotype-diversity change during phase 2", "Mean diversity\nchange", facet_scenario = TRUE
)
save_figure(diversity_change, "figure_2b_phase2_diversity_change_heatmaps",
            "Phase-2 change in karyotype diversity", height = 8.5)

tv_plot <- heatmap(
  contrast_summary, "mean_terminal_total_variation",
  "Terminal population-distribution divergence between scenarios",
  "Mean total\nvariation", divergent = FALSE
)
save_figure(tv_plot, "figure_3_terminal_distribution_divergence",
            "Terminal karyotype-distribution divergence between scenarios")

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
save_figure(coverage_plot, "figure_4_alfak_initial_support_coverage",
            "Phase-1 endpoint coverage by the finite ALFA-K landscape")

tv_change <- heatmap(
  contrast_summary, "mean_phase2_change_in_total_variation",
  "Change in scenario divergence during phase 2", "Mean change in\ntotal variation"
)
save_figure(tv_change, "figure_s1_change_in_distribution_divergence",
            "Change in karyotype-distribution divergence during phase 2", "supplementary")

rejections <- heatmap(
  contrast_summary, "mean_fitness_support_rejection_fraction",
  "Attempted daughter states outside ALFA-K support",
  "Mean rejected\ndaughter fraction", divergent = FALSE
)
save_figure(rejections, "figure_s2_alfak_support_rejections",
            "Attempted daughter states rejected outside finite ALFA-K support", "supplementary")

write_csv_atomic(do.call(rbind, figure_rows),
                 file.path(output_paths$phase2_analysis_combined, "figure_manifest.csv"), row.names = FALSE)
