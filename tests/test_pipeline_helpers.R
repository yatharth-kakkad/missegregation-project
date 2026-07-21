source(file.path("R", "project_helpers.R"))

seed <- alfak_fit_seed("phase1", "landscape_01/p_mis_01/replicate_01")
stopifnot(
  identical(seed, alfak_fit_seed("phase1", "landscape_01/p_mis_01/replicate_01")),
  seed != alfak_fit_seed("phase2", "landscape_01/p_mis_01/replicate_01"),
  identical(unname(support_overlap_metrics(c("a", "b"), c("b", "c"))[["jaccard"]]), 1 / 3),
  identical(centered_rmse(c(1, 2, 3), c(11, 12, 13)), 0)
)
