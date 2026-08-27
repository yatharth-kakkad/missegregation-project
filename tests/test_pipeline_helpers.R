source(file.path("R", "project_helpers.R"))

seed <- alfak_fit_seed("phase1", "landscape_01/p_mis_01/replicate_01")
p1 <- lhs_p_mis_table(10L, 1L)
p2 <- p1
selected <- select_test_landscapes(data.frame(landscape_id = sprintf("landscape_%02d", 1:20), lambda = 1:20))
grid <- expected_phase2_grid(p1[1:2, ], p2[1:2, ], "landscape_01", n_replicates = 2L)
paths <- pipeline_output_paths("/project")
allocated <- allocate_counts_exact(c(a = 1, b = 1, c = 1), 2, tie_breaker = rep("", 3))
diversity <- effective_diversity(c(5, 5))
memory <- history_distribution_signal(
  list(c(a = 10), c(a = 8, b = 2), c(b = 10), c(a = 2, b = 8)),
  c("low", "low", "high", "high")
)
effect_data <- data.frame(y = 1:8, x = rep(1:4, each = 2))
effect_full <- stats::lm(y ~ x, effect_data)
effect_reduced <- stats::lm(y ~ 1, effect_data)
left <- list(x = matrix(c(10, 0, 0, 10), 2, dimnames = list(c("a", "b"), c("0", "2000"))))
right <- list(x = matrix(c(10, 0, 5, 5), 2, dimnames = list(c("a", "b"), c("0", "2000"))))
divergence <- trajectory_divergence(left, right)
stopifnot(
  identical(seed, alfak_fit_seed("phase1", "landscape_01/p_mis_01/replicate_01")),
  seed != alfak_fit_seed("phase2", "landscape_01/p_mis_01/replicate_01"),
  nrow(p1) == 10L,
  length(unique(floor((p1$p_mis - 0.00025) / ((0.01 - 0.00025) / 10)))) == 10L,
  identical(p1$p_mis, p2$p_mis),
  identical(selected$landscape_id, c("landscape_01", "landscape_15")),
  nrow(grid) == 16L,
  identical(unique(grid$scenario), phase2_scenarios),
  identical(paths$phase2_figures_main, "/project/outputs/phase2/figures/main"),
  identical(allocated, c(a = 1, b = 1, c = 0)),
  isTRUE(all.equal(unname(diversity), c(2, 2))),
  isTRUE(all.equal(trapezoid_auc(c(0, 1, 2), c(0, 1, 0)), 1)),
  memory[["between_history_total_variation"]] > memory[["within_history_total_variation"]],
  partial_r_squared(effect_reduced, effect_full) > 0.9,
  identical(names(divergence), c("initial_total_variation", "terminal_total_variation",
                                 "phase2_change_in_total_variation", "mean_total_variation")),
  identical(total_variation_distance(c(a = 1, b = 0), c(a = 0, b = 1)), 1),
  identical(total_variation_distance(c(a = 1), c(a = 2)), 0)
)
