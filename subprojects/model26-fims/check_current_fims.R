#!/usr/bin/env Rscript
# Exercise the same pollock inputs on another FIMS version, leaving the pinned
# benchmark and saved outputs unchanged.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(normalizePath(script, mustWork = TRUE))
lib <- Sys.getenv("FIMS_LOCAL_LIBRARY", file.path(root, ".r-library", "main"))
if (!dir.exists(lib)) stop("Set FIMS_LOCAL_LIBRARY to the tested FIMS library.")
.libPaths(c(lib, file.path(root, ".r-library", "deps"), .libPaths()))
stopifnot(requireNamespace("FIMS", quietly = TRUE))
source(file.path(root, "benchmark_model26_fims.R"))
source(file.path(root, "vector_helpers.R"))
args <- commandArgs(TRUE)
if (length(args) > 1L || (length(args) && args[[1L]] != "--fit")) {
  stop("Usage: Rscript --vanilla check_current_fims.R [--fit]")
}
do_fit <- length(args) == 1L
fixtures <- file.path(root, "local-fixtures")
base <- read_snapshot(file.path(fixtures, "base.tsv"))
scratch <- tempfile("local-fims-")
dir.create(scratch)
setwd(scratch)
cat("FIMS", as.character(packageVersion("FIMS")),
    "revision", utils::packageDescription("FIMS", fields = "RemoteSha"),
    "TMB", as.character(packageVersion("TMB")), "\n")
d <- prepare_inputs(base, base)
obj <- initialize_fims(d, set_real, set_variables)
stopifnot(is.finite(obj$fn(obj$par)), all(is.finite(obj$gr(obj$par))))
print(check_aligned_start(obj$report(obj$par), d, base), row.names = FALSE)
cat("PASS: aligned Model 26.0 FIMS replay\n")
if (do_fit) {
  perturbed <- read_snapshot(file.path(fixtures, "perturbed.tsv"))
  d <- prepare_inputs(base, perturbed)
  obj <- initialize_fims(d, set_real, set_variables)
  fit <- fit_fims_trial(obj)
  print(fit$stats, row.names = FALSE)
  series <- population_series(obj$report(fit$par), d)
  out <- file.path(root, "results", "model26_fims_current_series.csv")
  dir.create(dirname(out), showWarnings = FALSE)
  utils::write.csv(series, out, row.names = FALSE)
  cat("PASS: conditional fit; wrote", out, "\n")
}
