#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args)) normalizePath(args[[1L]]) else getwd()
source(file.path(project_dir, "R", "project_helpers.R"))
run_alfak_fit_batch(project_dir, "phase2", args)
