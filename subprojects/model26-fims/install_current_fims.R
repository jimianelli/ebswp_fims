#!/usr/bin/env Rscript
# Install to project-local libraries without upgrading user-wide packages.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(normalizePath(script, mustWork = TRUE))
channel <- commandArgs(TRUE)
if (length(channel) == 0L) channel <- "main"
pins <- c(main = "b1beb49b2c4e911f2a3f0c83dfb8a11a27a5d2fb",
          release = "b8c02834df503103cbbff928aa0368a7a33f34ee",
          `reference-points` = "1003b0beb2802937da2d216ece23df0ebe8ca203")
if (length(channel) != 1L || !channel %in% names(pins)) {
  stop("Use main (default), release, or reference-points.")
}
lib <- file.path(root, ".r-library", channel)
deps <- file.path(root, ".r-library", "deps")
for (path in c(lib, deps)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, deps, .libPaths()))
options(repos = c(NOAA = "https://noaa-fisheries-integrated-toolbox.r-universe.dev",
                  CRAN = "https://cloud.r-project.org"))
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes", lib = deps)
}
missing <- Filter(function(x) !requireNamespace(x, quietly = TRUE), c("stockplotr", "yardstick"))
if (length(missing)) install.packages(missing, lib = deps, type = "source")
repo <- if (channel == "reference-points") "jimianelli/FIMS" else "NOAA-FIMS/FIMS"
remotes::install_github(paste0(repo, "@", pins[[channel]]), lib = lib,
                        upgrade = "never", dependencies = NA, force = TRUE)
stopifnot(identical(utils::packageDescription("FIMS", lib.loc = lib, fields = "RemoteSha"),
                    pins[[channel]]))
