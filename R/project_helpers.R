raw_to_observations <- function(raw, dt) {
  steps <- names(raw)
  tags <- sort(unique(unlist(lapply(raw, names), use.names = FALSE)))
  x <- matrix(0L, nrow = length(tags), ncol = length(steps), dimnames = list(tags, steps))
  for (step in steps) x[names(raw[[step]]), step] <- as.integer(raw[[step]])
  list(x = x, dt = dt, passage_times = as.numeric(steps) * dt)
}

file_digest <- function(path) {
  if (!file.exists(path)) stop("Required file is missing: ", path, call. = FALSE)
  unname(tools::md5sum(path))
}

object_digest <- function(x) {
  path <- tempfile("object_digest_")
  on.exit(unlink(path), add = TRUE)
  saveRDS(x, path, version = 2)
  file_digest(path)
}

cached_file_digest <- function(path, cache) {
  if (!exists(path, envir = cache, inherits = FALSE)) {
    assign(path, file_digest(path), envir = cache)
  }
  get(path, envir = cache, inherits = FALSE)
}

grf_fitness <- function(karyotypes, centroids, lambda) {
  karyotypes <- as.matrix(karyotypes)
  vapply(seq_len(nrow(karyotypes)), function(i) {
    distance <- sqrt(rowSums((centroids - rep(karyotypes[i, ], each = nrow(centroids)))^2))
    sum(sin(distance / lambda)) / (pi * sqrt(nrow(centroids)))
  }, numeric(1))
}

read_reference_bounds <- function(project_dir) {
  reference <- readRDS(file.path(project_dir, "data", "reference_ploidy", "reference_ploidy.rds"))
  bounds <- reference$bound_profile
  bounds$lower_copy_number <- pmax(1L, as.integer(bounds$lower_copy_number))
  bounds$upper_copy_number <- as.integer(bounds$upper_copy_number)
  if (any(bounds$upper_copy_number < bounds$lower_copy_number)) {
    stop("Reference copy-number bounds have upper_copy_number < lower_copy_number after enforcing min copy 1.", call. = FALSE)
  }
  list(
    reference = reference,
    reference_digest = object_digest(reference),
    bounds = bounds,
    bounds_digest = object_digest(bounds),
    lower = bounds$lower_copy_number,
    upper = bounds$upper_copy_number
  )
}

phase2_scenarios <- c("preserved_grf", "phase1_alfak")

pipeline_output_paths <- function(project_dir) {
  root <- file.path(project_dir, "outputs")
  list(
    root = root,
    parameters = file.path(root, "parameters"),
    phase1_abm = file.path(root, "phase1", "abm"),
    phase1_alfak = file.path(root, "phase1", "alfak"),
    phase1_status = file.path(root, "phase1", "status"),
    phase2_abm = file.path(root, "phase2", "abm"),
    phase2_status = file.path(root, "phase2", "status"),
    phase2_analysis = file.path(root, "phase2", "analysis"),
    phase2_analysis_by_landscape = file.path(root, "phase2", "analysis", "by_landscape"),
    phase2_analysis_combined = file.path(root, "phase2", "analysis", "combined"),
    phase2_figures_main = file.path(root, "phase2", "figures", "main"),
    phase2_figures_supplementary = file.path(root, "phase2", "figures", "supplementary")
  )
}

landscape_manifest_path <- function(project_dir) {
  configured <- Sys.getenv("LANDSCAPE_MANIFEST", unset = "data/landscapes/manifest.csv")
  if (!grepl("^/", configured)) configured <- file.path(project_dir, configured)
  normalizePath(configured, mustWork = TRUE)
}

read_landscape_manifest <- function(project_dir) {
  manifest <- read.csv(landscape_manifest_path(project_dir), stringsAsFactors = FALSE)
  if (!all(c("landscape_id", "lambda") %in% names(manifest)) || !nrow(manifest)) {
    stop("Invalid or empty landscape manifest.", call. = FALSE)
  }
  manifest
}

select_test_landscapes <- function(manifest) {
  if (!all(c("landscape_id", "lambda") %in% names(manifest)) || nrow(manifest) < 2L) {
    stop("At least two landscapes with IDs and wavelengths are required.", call. = FALSE)
  }
  ranked <- manifest[order(manifest$lambda, manifest$landscape_id), , drop = FALSE]
  ranks <- unique(c(1L, max(2L, floor(0.75 * nrow(ranked)))))
  selected <- ranked[ranks, , drop = FALSE]
  selected$selection_stratum <- c("lowest wavelength in Q1", "highest wavelength in Q3")[seq_len(nrow(selected))]
  selected$wavelength_rank <- ranks
  selected
}

lhs_p_mis_table <- function(n = 10L, seed, min_rate = 0.00025, max_rate = 0.01) {
  if (!is.finite(n) || n < 1L || n != floor(n)) stop("`n` must be a positive integer.", call. = FALSE)
  set.seed(seed)
  unit <- sample((seq_len(n) - stats::runif(n)) / n)
  data.frame(p_index = seq_len(n), p_mis = min_rate + unit * (max_rate - min_rate))
}

parallel_lapply <- function(x, fn, workers) {
  if (.Platform$OS.type == "windows" || workers <= 1L) lapply(x, fn) else
    parallel::mclapply(x, fn, mc.cores = workers, mc.preschedule = FALSE)
}

write_rds_atomic <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(paste0(basename(path), "_"), tmpdir = dirname(path))
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(object, tmp)
  if (!file.rename(tmp, path)) stop("Could not write RDS atomically: ", path, call. = FALSE)
  invisible(path)
}

write_csv_atomic <- function(object, path, ...) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(paste0(basename(path), "_"), tmpdir = dirname(path))
  on.exit(unlink(tmp), add = TRUE)
  utils::write.csv(object, tmp, ...)
  if (!file.rename(tmp, path)) stop("Could not write CSV atomically: ", path, call. = FALSE)
  invisible(path)
}

load_project_alfak <- function(project_dir) {
  source_path <- Sys.getenv("ALFAKR_SOURCE", unset = "")
  if (!nzchar(source_path)) {
    suppressPackageStartupMessages(library(alfakR))
    return(invisible("installed"))
  }
  source_path <- normalizePath(source_path, mustWork = TRUE)
  if (!requireNamespace("pkgload", quietly = TRUE)) {
    stop("Package 'pkgload' is required when ALFAKR_SOURCE is set.", call. = FALSE)
  }
  compile <- tolower(Sys.getenv("ALFAKR_COMPILE", unset = "false")) %in% c("1", "true", "yes")
  if (!compile) {
    dll_path <- file.path(source_path, "src", paste0("alfakR", .Platform$dynlib.ext))
    if (!file.exists(dll_path)) {
      stop("Compiled repo alfakR DLL is missing: ", dll_path,
           "\nRun once before submitting: ALFAKR_SOURCE=/path/to/packages/alfakR ALFAKR_COMPILE=true Rscript -e 'source(\"R/project_helpers.R\"); load_project_alfak(getwd())'",
           call. = FALSE)
    }
  }
  pkgload::load_all(source_path, compile = compile, quiet = TRUE, export_all = FALSE,
                    helpers = FALSE, attach_testthat = FALSE)
  invisible(source_path)
}

provenance_matches <- function(previous, expected) {
  is.list(previous) && is.list(previous$provenance) && identical(previous$provenance, expected)
}

alfak_fit_seed <- function(phase, relative) {
  bytes <- utf8ToInt(paste(phase, relative, sep = "/"))
  modulus <- .Machine$integer.max - 1
  hash <- Reduce(function(value, byte) (value * 131 + byte) %% modulus, bytes, init = 0)
  as.integer(hash) + 1L
}

alfak_expected_provenance <- function(observation_path, nboot, fit_seed) {
  abm_pm <- read_abm_missegregation_rate(observation_path)
  list(
    fit_mode = alfak_fit_mode,
    observation_digest = file_digest(observation_path),
    observation_steps = alfak_observation_steps,
    karyotype_selection = alfak_karyotype_selection,
    nboot = as.integer(nboot),
    minobs = alfak_minobs,
    minobs_candidates = alfak_minobs_candidates,
    minobs_strategy = alfak_minobs_strategy,
    minobs_fallback_policy = alfak_minobs_fallback_policy,
    n0 = 1e4,
    nb = 1e4,
    pm = abm_pm,
    fit_seed = as.integer(fit_seed),
    rng_kind = RNGkind()
  )
}

alfak_fit_paths <- function(observation_path, abm_root, out_root) {
  relative <- sub(paste0("^", abm_root, "/"), "", dirname(observation_path))
  out_dir <- file.path(out_root, relative)
  list(
    relative = relative,
    out_dir = out_dir,
    metadata_path = file.path(out_dir, "fit_metadata.rds"),
    landscape_path = file.path(out_dir, "landscape.Rds")
  )
}

alfak_fit_completion_status <- function(observation_path, abm_root, out_root, nboot, phase) {
  paths <- alfak_fit_paths(observation_path, abm_root, out_root)
  if (!file.exists(paths$metadata_path)) {
    return(c(paths, list(complete = FALSE, reason = "missing_metadata")))
  }
  if (!file.exists(paths$landscape_path)) {
    return(c(paths, list(complete = FALSE, reason = "missing_landscape")))
  }
  previous <- tryCatch(readRDS(paths$metadata_path), error = function(e) e)
  if (inherits(previous, "error")) {
    return(c(paths, list(complete = FALSE, reason = paste0("invalid_metadata: ", conditionMessage(previous)))))
  }
  fit_seed <- alfak_fit_seed(phase, paths$relative)
  expected <- tryCatch(alfak_expected_provenance(observation_path, nboot, fit_seed), error = function(e) e)
  if (inherits(expected, "error")) {
    return(c(paths, list(complete = FALSE, reason = paste0("invalid_expected_provenance: ", conditionMessage(expected)))))
  }
  if (!provenance_matches(previous, expected)) {
    return(c(paths, list(complete = FALSE, reason = "provenance_mismatch")))
  }
  c(paths, list(complete = TRUE, reason = "complete"))
}

stable_string_hash <- function(x) {
  vapply(x, function(one) {
    ints <- utf8ToInt(one)
    if (!length(ints)) return(0)
    sum(as.double(ints) * seq_along(ints)) %% .Machine$integer.max
  }, numeric(1), USE.NAMES = FALSE)
}

allocate_counts_exact <- function(weights, total, min_count = 0L, tie_breaker = names(weights)) {
  if (!length(weights)) stop("`weights` must not be empty.", call. = FALSE)
  if (!is.finite(total) || total < 0 || total != floor(total)) stop("`total` must be a non-negative integer.", call. = FALSE)
  if (!is.finite(min_count) || min_count < 0 || min_count != floor(min_count)) stop("`min_count` must be a non-negative integer.", call. = FALSE)
  if (any(!is.finite(weights)) || any(weights < 0)) stop("`weights` must be finite and non-negative.", call. = FALSE)
  if (sum(weights) <= 0) stop("At least one weight must be positive.", call. = FALSE)
  base <- rep.int(as.numeric(min_count), length(weights))
  remaining <- as.numeric(total) - sum(base)
  if (remaining < 0) stop("`total` is smaller than the requested minimum counts.", call. = FALSE)
  raw_extra <- remaining * as.numeric(weights) / sum(weights)
  extra <- floor(raw_extra)
  remainder <- as.integer(remaining - sum(extra))
  if (remainder > 0L) {
    fractional <- raw_extra - extra
    if (is.null(tie_breaker) || length(tie_breaker) != length(weights)) tie_breaker <- as.character(seq_along(weights))
    order_index <- order(-fractional, stable_string_hash(as.character(tie_breaker)), seq_along(weights))
    extra[order_index[seq_len(remainder)]] <- extra[order_index[seq_len(remainder)]] + 1
  }
  counts <- base + extra
  names(counts) <- names(weights)
  counts
}

alfak_observation_steps <- c(0, 1000, 2000)
alfak_karyotype_selection <- "union_of_selected_timepoints"
alfak_minobs_candidates <- c(20L, 10L, 5L, 3L, 1L)
alfak_minobs <- alfak_minobs_candidates[[1L]]
alfak_minobs_fallback_policy <- "retry_all_alfak_fit_errors"
alfak_minobs_strategy <- paste0("fallback_", paste(alfak_minobs_candidates, collapse = "_"),
                                "_", alfak_minobs_fallback_policy)
alfak_fit_mode <- sprintf("timepoint_union_karyotypes_steps_0_1000_2000_minobs_%s_v2", alfak_minobs_strategy)

collapse_minobs_attempts <- function(x) paste(as.integer(x), collapse = ";")

fit_alfak_with_minobs_fallback <- function(yi, outdir, passage_times, nboot, n0, nb, pm,
                                           landscape_data_output = FALSE,
                                           minobs_candidates = alfak_minobs_candidates) {
  if (!length(minobs_candidates)) stop("`minobs_candidates` must not be empty.", call. = FALSE)
  minobs_candidates <- as.integer(minobs_candidates)
  if (any(is.na(minobs_candidates)) || any(minobs_candidates < 1L)) {
    stop("`minobs_candidates` must be positive integers.", call. = FALSE)
  }
  attempts <- list()
  for (i in seq_along(minobs_candidates)) {
    current_minobs <- minobs_candidates[[i]]
    if (dir.exists(outdir)) unlink(outdir, recursive = TRUE)
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
    result <- tryCatch({
      alfak(yi, outdir = outdir, passage_times = passage_times,
            minobs = current_minobs, nboot = nboot, n0 = n0, nb = nb, pm = pm,
            landscape_data_output = landscape_data_output)
      NULL
    }, error = function(e) e)
    if (!inherits(result, "error")) {
      attempts[[length(attempts) + 1L]] <- data.frame(
        minobs = current_minobs, status = "completed", message = NA_character_
      )
      return(list(
        success = TRUE,
        selected_minobs = current_minobs,
        attempted_minobs = minobs_candidates[seq_len(i)],
        fallback_used = i > 1L,
        attempts = bind_status(attempts),
        message = NA_character_
      ))
    }
    message <- conditionMessage(result)
    attempts[[length(attempts) + 1L]] <- data.frame(
      minobs = current_minobs, status = "failed", message = message
    )
    if (i == length(minobs_candidates)) {
      if (dir.exists(outdir)) unlink(outdir, recursive = TRUE)
      return(list(
        success = FALSE,
        selected_minobs = NA_integer_,
        attempted_minobs = minobs_candidates[seq_len(i)],
        fallback_used = i > 1L,
        attempts = bind_status(attempts),
        message = message
      ))
    }
  }
  stop("unreachable ALFAK fallback state.", call. = FALSE)
}

prepare_observed_input <- function(observation_path, observation_steps = alfak_observation_steps) {
  observed <- readRDS(observation_path)
  if (!is.list(observed) || is.null(observed$x) || is.null(observed$dt) || is.null(observed$passage_times)) {
    stop("Invalid ABM observation object: ", observation_path, call. = FALSE)
  }
  x <- as.matrix(observed$x)
  if (is.null(rownames(x)) || any(!nzchar(rownames(x)))) {
    stop("ABM observation matrix must have karyotype row names: ", observation_path, call. = FALSE)
  }
  if (is.null(colnames(x)) || any(!nzchar(colnames(x)))) {
    stop("ABM observation matrix must have timepoint column names: ", observation_path, call. = FALSE)
  }
  if (length(observed$passage_times) != ncol(x)) {
    stop("ABM observation passage_times length does not match observation columns: ", observation_path, call. = FALSE)
  }
  step_labels <- as.character(observation_steps)
  keep_cols <- match(step_labels, colnames(x))
  if (anyNA(keep_cols)) {
    stop("ABM observation is missing required timepoint column(s): ",
         paste(step_labels[is.na(keep_cols)], collapse = ", "),
         " in ", observation_path, call. = FALSE)
  }
  x <- x[, keep_cols, drop = FALSE]
  passage_times <- observed$passage_times[keep_cols]
  # ALFAK input support is the union of karyotypes observed at the selected steps.
  observed_rows <- rowSums(x) > 0
  if (!any(observed_rows)) stop("No observed karyotypes for ", observation_path, call. = FALSE)
  x <- x[observed_rows, , drop = FALSE]
  zero_depth <- colSums(x) <= 0
  if (any(zero_depth)) {
    stop("ABM observation has zero-depth timepoint(s): ",
         paste(colnames(x)[zero_depth], collapse = ", "),
         " in ", observation_path, call. = FALSE)
  }
  list(yi = list(x = x, dt = observed$dt), passage_times = passage_times,
       observed_karyotypes = rownames(x),
       observation_steps = as.numeric(colnames(x)),
       karyotype_selection = alfak_karyotype_selection,
       fit_mode = alfak_fit_mode)
}

read_abm_missegregation_rate <- function(observation_path) {
  metadata_path <- file.path(dirname(observation_path), "run_metadata.rds")
  if (!file.exists(metadata_path)) stop("ABM run metadata is missing for ", observation_path, call. = FALSE)
  metadata <- readRDS(metadata_path)
  candidates <- list(
    if (!is.null(metadata$p_mis_phase2)) metadata$p_mis_phase2 else NULL,
    if (is.list(metadata$task) && !is.null(metadata$task$p_mis)) metadata$task$p_mis else NULL,
    if (is.list(metadata$provenance) && is.list(metadata$provenance$task) && !is.null(metadata$provenance$task$p_mis_phase2)) metadata$provenance$task$p_mis_phase2 else NULL,
    if (is.list(metadata$provenance) && is.list(metadata$provenance$task) && !is.null(metadata$provenance$task$p_mis)) metadata$provenance$task$p_mis else NULL
  )
  candidates <- Filter(Negate(is.null), candidates)
  if (!length(candidates)) stop("ABM missegregation rate is missing from ", metadata_path, call. = FALSE)
  rate <- as.numeric(candidates[[1L]])[[1L]]
  if (!is.finite(rate) || rate < 0 || rate > 1) {
    stop("Invalid ABM missegregation rate in ", metadata_path, call. = FALSE)
  }
  rate
}

bind_status <- function(rows) {
  columns <- unique(unlist(lapply(rows, names), use.names = FALSE))
  do.call(rbind, lapply(rows, function(x) {
    x[setdiff(columns, names(x))] <- NA
    x[columns]
  }))
}

read_phase_parameters <- function(project_dir, phase = c("phase1", "phase2")) {
  phase <- match.arg(phase)
  path <- file.path(pipeline_output_paths(project_dir)$parameters, paste0("p_mis_", phase, "_lhs.csv"))
  parameters <- read.csv(path, stringsAsFactors = FALSE)
  if (!all(c("p_index", "p_mis") %in% names(parameters))) stop("Invalid p_mis table: ", path, call. = FALSE)
  parameters[order(parameters$p_index), , drop = FALSE]
}

p_mis_dir <- function(p_index, p_mis) {
  sprintf("p_mis_%02d_%.8f", as.integer(p_index), as.numeric(p_mis))
}

expected_phase2_grid <- function(phase1_parameters, phase2_parameters, landscape_id,
                                 scenarios = phase2_scenarios, n_replicates = 10L) {
  grid <- expand.grid(
    scenario = scenarios,
    p1_dir = p_mis_dir(phase1_parameters$p_index, phase1_parameters$p_mis),
    replicate_id = sprintf("replicate_%02d", seq_len(n_replicates)),
    p2_dir = p_mis_dir(phase2_parameters$p_index, phase2_parameters$p_mis),
    stringsAsFactors = FALSE
  )
  grid$landscape_id <- landscape_id
  grid <- grid[, c("scenario", "landscape_id", "p1_dir", "replicate_id", "p2_dir")]
  grid$relative <- file.path(grid$scenario, grid$landscape_id, grid$p1_dir, grid$replicate_id, grid$p2_dir)
  grid
}

stop_if_missing_files <- function(paths, label, max_examples = 10L) {
  missing <- paths[!file.exists(paths)]
  if (length(missing)) {
    examples <- paste(utils::head(missing, max_examples), collapse = "\n  ")
    stop(sprintf("Missing %d %s file(s). First missing paths:\n  %s", length(missing), label, examples), call. = FALSE)
  }
  invisible(paths)
}

validate_phase2_grid_rows <- function(data, expected, label) {
  keys <- c("scenario", "landscape_id", "p1_dir", "replicate_id", "p2_dir")
  missing_columns <- setdiff(keys, names(data))
  if (length(missing_columns)) stop(label, " is missing key columns: ", paste(missing_columns, collapse = ", "), call. = FALSE)
  observed_key <- do.call(paste, c(data[keys], sep = "\r"))
  expected_key <- do.call(paste, c(expected[keys], sep = "\r"))
  duplicate_key <- unique(observed_key[duplicated(observed_key)])
  missing_key <- setdiff(expected_key, observed_key)
  extra_key <- setdiff(observed_key, expected_key)
  if (length(duplicate_key) || length(missing_key) || length(extra_key)) {
    stop(sprintf(
      "%s does not match the expected phase-2 grid: %d duplicates, %d missing, %d unexpected rows.",
      label, length(duplicate_key), length(missing_key), length(extra_key)
    ), call. = FALSE)
  }
  invisible(TRUE)
}

total_variation_distance <- function(a, b) {
  tags <- union(names(a), names(b))
  left <- stats::setNames(numeric(length(tags)), tags); left[names(a)] <- a
  right <- stats::setNames(numeric(length(tags)), tags); right[names(b)] <- b
  if (sum(left) <= 0 || sum(right) <= 0) return(NA_real_)
  0.5 * sum(abs(left / sum(left) - right / sum(right)))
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

effective_diversity <- function(counts) {
  counts <- as.numeric(counts)
  counts <- counts[is.finite(counts) & counts > 0]
  if (!length(counts)) return(c(shannon = NA_real_, inverse_simpson = NA_real_))
  p <- counts / sum(counts)
  c(shannon = exp(-sum(p * log(p))), inverse_simpson = 1 / sum(p^2))
}

trapezoid_auc <- function(time, value) {
  keep <- is.finite(time) & is.finite(value)
  time <- as.numeric(time[keep]); value <- as.numeric(value[keep])
  if (length(time) < 2L) return(0)
  ord <- order(time)
  time <- time[ord]; value <- value[ord]
  sum(diff(time) * (head(value, -1L) + tail(value, -1L)) / 2)
}

partial_r_squared <- function(reduced, full) {
  reduced_error <- sum(stats::residuals(reduced)^2)
  full_error <- sum(stats::residuals(full)^2)
  if (!is.finite(reduced_error) || reduced_error <= 0) return(0)
  max(0, min(1, (reduced_error - full_error) / reduced_error))
}

history_distribution_signal <- function(distributions, groups) {
  if (length(distributions) != length(groups) || length(distributions) < 2L) {
    stop("Distributions and history groups must have the same length of at least two.", call. = FALSE)
  }
  tags <- sort(unique(unlist(lapply(distributions, names), use.names = FALSE)))
  probability <- matrix(0, nrow = length(distributions), ncol = length(tags), dimnames = list(NULL, tags))
  for (i in seq_along(distributions)) {
    x <- distributions[[i]]
    if (sum(x) > 0) probability[i, names(x)] <- x / sum(x)
  }
  group <- factor(groups)
  centroids <- rowsum(probability, group, reorder = TRUE) / as.numeric(table(group))
  within <- mean(rowSums(abs(probability - centroids[as.integer(group), , drop = FALSE])) / 2)
  between <- if (nrow(centroids) > 1L) mean(stats::dist(centroids, method = "manhattan")) / 2 else 0
  c(within_history_total_variation = within,
    between_history_total_variation = between,
    excess_history_signal = max(0, between - within))
}

run_alfak_fit_batch <- function(project_dir, phase, args) {
  if (!identical(phase, "phase1")) stop("Only phase-1 ALFA-K fitting is part of this pipeline.", call. = FALSE)
  paths <- pipeline_output_paths(project_dir)
  config <- list(
    abm_root = paths$phase1_abm,
    out_root = paths$phase1_alfak,
    status_root = paths$phase1_status,
    pattern = c("landscape_*", "p_mis_*", "replicate_*", "abm_observations.rds"),
    missing = "No phase-1 ABM observation files found. Run step 03 first.", digits = 5L
  )
  workers <- if (length(args) >= 2L) as.integer(args[[2L]]) else 1L
  nboot <- if (length(args) >= 3L) as.integer(args[[3L]]) else 45L
  fit_start <- if (length(args) >= 4L) as.integer(args[[4L]]) else NA_integer_
  fit_count <- if (length(args) >= 5L) as.integer(args[[5L]]) else 1L
  manifest_path <- if (length(args) >= 6L && nzchar(args[[6L]])) normalizePath(args[[6L]], mustWork = FALSE) else NA_character_
  if (!is.finite(workers) || workers < 1L) stop("`workers` must be a positive integer.", call. = FALSE)
  if (!is.finite(nboot) || nboot < 1L) stop("`nboot` must be a positive integer.", call. = FALSE)
  if (!is.na(fit_start) && (!is.finite(fit_start) || fit_start < 1L)) stop("`fit_start` must be a positive integer.", call. = FALSE)
  if (!is.finite(fit_count) || fit_count < 1L) stop("`fit_count` must be a positive integer.", call. = FALSE)
  if (!is.na(manifest_path) && !file.exists(manifest_path)) stop("ALFAK manifest does not exist: ", manifest_path, call. = FALSE)

  load_project_alfak(project_dir)
  dir.create(config$out_root, recursive = TRUE, showWarnings = FALSE)
  observation_paths <- sort(Sys.glob(do.call(file.path, c(list(config$abm_root), as.list(config$pattern)))))
  if (!length(observation_paths)) stop(config$missing, call. = FALSE)
  if (!is.na(manifest_path)) {
    manifest <- read.csv(manifest_path, stringsAsFactors = FALSE)
    if (!all(c("observation_path", "relative") %in% names(manifest))) stop("Invalid ALFAK manifest: ", manifest_path, call. = FALSE)
    if (!nrow(manifest)) stop("ALFAK manifest has no pending fits: ", manifest_path, call. = FALSE)
    observation_paths <- manifest$observation_path
    missing <- observation_paths[!file.exists(observation_paths)]
    if (length(missing)) stop("ALFAK manifest references missing observation file(s); first missing: ", missing[[1L]], call. = FALSE)
    if (is.na(fit_start)) fit_start <- 1L
  }
  if (!is.na(fit_start)) {
    label <- if (is.na(manifest_path)) "ABM observations" else "manifest rows"
    if (fit_start > length(observation_paths)) stop("`fit_start` exceeds the number of ", label, ".", call. = FALSE)
    observation_paths <- observation_paths[seq.int(fit_start, min(length(observation_paths), fit_start + fit_count - 1L))]
  }

  fit_one <- function(path) {
    relative <- sub(paste0("^", config$abm_root, "/"), "", dirname(path))
    out_dir <- file.path(config$out_root, relative)
    pm <- read_abm_missegregation_rate(path)
    fit_seed <- alfak_fit_seed(phase, relative)
    expected <- alfak_expected_provenance(path, nboot, fit_seed)
    completion <- alfak_fit_completion_status(path, config$abm_root, config$out_root, nboot, phase)
    if (isTRUE(completion$complete)) {
      previous <- readRDS(completion$metadata_path)
      attempted <- previous$attempted_minobs %||% previous$minobs
      selected <- previous$selected_minobs %||% previous$minobs
      return(data.frame(status = "skipped", observation = relative, selected_minobs = selected,
                        attempted_minobs = collapse_minobs_attempts(attempted), fallback_used = isTRUE(previous$fallback_used)))
    }
    prepared <- prepare_observed_input(path)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    set.seed(fit_seed)
    result <- fit_alfak_with_minobs_fallback(
      prepared$yi, outdir = out_dir, passage_times = prepared$passage_times,
      minobs_candidates = alfak_minobs_candidates, nboot = nboot, n0 = 1e4,
      nb = 1e4, pm = pm, landscape_data_output = FALSE
    )
    if (!result$success) {
      return(data.frame(status = "failed", observation = relative, selected_minobs = NA_integer_,
                        attempted_minobs = collapse_minobs_attempts(result$attempted_minobs),
                        fallback_used = result$fallback_used, message = result$message))
    }
    saveRDS(list(
      observation_path = path, fit_mode = prepared$fit_mode,
      n_observed_karyotypes = length(prepared$observed_karyotypes), observed_karyotypes = prepared$observed_karyotypes,
      nboot = nboot, observation_steps = prepared$observation_steps, karyotype_selection = prepared$karyotype_selection,
      passage_times = prepared$passage_times, minobs = result$selected_minobs, selected_minobs = result$selected_minobs,
      default_minobs = alfak_minobs, attempted_minobs = result$attempted_minobs,
      minobs_candidates = alfak_minobs_candidates, minobs_strategy = alfak_minobs_strategy,
      minobs_fallback_policy = alfak_minobs_fallback_policy, fallback_used = result$fallback_used,
      fallback_attempts = result$attempts, n0 = 1e4, nb = 1e4, pm = pm,
      fit_seed = fit_seed, rng_kind = expected$rng_kind, provenance = expected
    ), file.path(out_dir, "fit_metadata.rds"))
    data.frame(status = "completed", observation = relative, selected_minobs = result$selected_minobs,
               attempted_minobs = collapse_minobs_attempts(result$attempted_minobs), fallback_used = result$fallback_used)
  }
  safe_fit <- function(path) tryCatch(fit_one(path), error = function(e) data.frame(
    status = "failed", observation = sub(paste0("^", config$abm_root, "/"), "", dirname(path)), message = conditionMessage(e)
  ))
  status <- bind_status(parallel_lapply(observation_paths, safe_fit, workers))
  end <- fit_start + length(observation_paths) - 1L
  format_range <- function(prefix) sprintf(paste0(prefix, "_%0", config$digits, "d_%0", config$digits, "d.csv"), fit_start, end)
  name <- if (!is.na(manifest_path)) format_range("fit_status_manifest") else if (is.na(fit_start)) "fit_status.csv" else format_range("fit_status")
  dir.create(config$status_root, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(status, file.path(config$status_root, paste0("alfak_", name)), row.names = FALSE)
  if (any(status$status == "failed")) quit(status = 1L)
  invisible(status)
}

`%||%` <- function(x, y) if (is.null(x)) y else x
