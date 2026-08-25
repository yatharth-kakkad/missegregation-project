source(file.path("R", "project_helpers.R"))

seed <- alfak_fit_seed("phase1", "landscape_01/p_mis_01/replicate_01")
p1 <- lhs_p_mis_table(10L, 1L)
p2 <- lhs_p_mis_table(10L, 2L)
selected <- select_test_landscapes(data.frame(landscape_id = sprintf("landscape_%02d", 1:20), lambda = 1:20))
grid <- expected_phase2_grid(p1[1:2, ], p2[1:2, ], "landscape_01", n_replicates = 2L)
paths <- pipeline_output_paths("/project")
allocated <- allocate_counts_exact(c(a = 1, b = 1, c = 1), 2, tie_breaker = rep("", 3))
stopifnot(
  identical(seed, alfak_fit_seed("phase1", "landscape_01/p_mis_01/replicate_01")),
  seed != alfak_fit_seed("phase2", "landscape_01/p_mis_01/replicate_01"),
  nrow(p1) == 10L,
  length(unique(floor((p1$p_mis - 0.00025) / ((0.01 - 0.00025) / 10)))) == 10L,
  !identical(p1$p_mis, p2$p_mis),
  identical(selected$landscape_id, c("landscape_01", "landscape_15")),
  nrow(grid) == 16L,
  identical(unique(grid$scenario), phase2_scenarios),
  identical(paths$phase2_figures_main, "/project/outputs/phase2/figures/main"),
  identical(allocated, c(a = 1, b = 1, c = 0)),
  identical(total_variation_distance(c(a = 1, b = 0), c(a = 0, b = 1)), 1),
  identical(total_variation_distance(c(a = 1), c(a = 2)), 0)
)
