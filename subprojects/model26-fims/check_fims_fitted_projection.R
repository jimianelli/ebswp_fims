#!/usr/bin/env Rscript
# 2027 pollock projection from the FIMS conditional fit's own terminal state.
# Only the historical bridge fixtures are required; no Rceattle projection CSVs.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(normalizePath(script, mustWork = TRUE))
lib <- Sys.getenv("FIMS_RP_LIBRARY", file.path(root, ".r-library", "reference-points"))
if (!dir.exists(lib)) stop("Install the pinned FIMS reference-point build first.")
.libPaths(c(lib, file.path(root, ".r-library", "deps"), .libPaths()))
source(file.path(root, "benchmark_model26_fims.R"))
source(file.path(root, "vector_helpers.R"))

run_projection <- function() {
  fixture <- Sys.getenv("FIMS_HISTORICAL_FIXTURES", file.path(root, "local-fixtures"))
  base <- read_snapshot(file.path(fixture, "base.tsv"))
  d <- prepare_inputs(base, read_snapshot(file.path(fixture, "perturbed.tsv")))
  scratch <- tempfile("fims-fitted-projection-")
  dir.create(scratch)
  old <- setwd(scratch)
  on.exit({setwd(old); unlink(scratch, recursive = TRUE)}, add = TRUE)
  obj <- initialize_fims(d, set_real, set_variables)
  fit <- fit_fims_trial(obj)
  rep <- obj$report(fit$par)
  terminal <- d$ny
  stopifnot(tail(d$years, 1L) == 2026L, d$na >= 2L,
            length(rep$numbers_at_age[[1L]]) == d$na * (terminal + 1L),
            length(rep$mortality_Z[[1L]]) == d$na * terminal,
            length(rep$mortality_M[[1L]]) == d$na * terminal)
  n <- matrix(rep$numbers_at_age[[1L]], d$na)
  z <- matrix(rep$mortality_Z[[1L]], d$na)[, terminal]
  m <- matrix(rep$mortality_M[[1L]], d$na)[, terminal]
  stopifnot(all(is.finite(n)), all(n >= 0), all(is.finite(z)), all(z > 0),
            all(is.finite(m)), all(m > 0))
  # Confirm year and age indexing, including the oldest plus group, independently.
  carried <- n[, terminal] * exp(-z)
  expected <- carried[-d$na]
  expected[length(expected)] <- tail(expected, 1L) + tail(carried, 1L)
  engine_start <- n[, terminal + 1L]
  error <- max(abs(engine_start[-1L] - expected))
  stopifnot(isTRUE(all.equal(engine_start[-1L], expected, tolerance = 1e-10)))

  years <- 1978:2024
  i <- match(years, d$years)
  stopifnot(!anyNA(i))
  rbar <- mean(n[1L, i])
  # Scenario recruitment replaces the engine's default terminal age-1 value.
  start <- engine_start
  start[1L] <- rbar
  case <- function(years) {
    i <- match(years, d$years)
    stopifnot(!anyNA(i))
    x <- FIMS::reference_point_inputs(
      M = m, selectivity = rowMeans(d$fishery_selectivity[, i, drop = FALSE]),
      maturity = d$maturity,
      spawning_weight = rowMeans(d$spawning_weights[, i, drop = FALSE]),
      catch_weight = rowMeans(d$catch_weights[, i, drop = FALSE]),
      female_fraction = d$female, spawn_fraction = d$spawn_fraction, scale = "mean_one"
    )
    rp <- FIMS::calculate_reference_points(x, mean_recruitment = rbar)
    f35 <- rp$spr$F[rp$spr$target == 0.35]
    f40 <- rp$spr$F[rp$spr$target == 0.40]
    b40 <- rp$spr$B[rp$spr$target == 0.40]
    out <- FIMS::project_tier3_catch(x, start, b40, f35, f40)
    # Independent catch and March SSB checks at the solved rates; weight is kg.
    check <- lapply(out$F, function(f) {
      fa <- f * as.vector(x$selectivity)
      za <- m + fa
      c(catch = sum(start * fa * (-expm1(-za)) / za * x$catch_weight),
        ssb = sum(start * exp(-d$spawn_fraction * za) * x$mature_weight))
    })
    check <- do.call(rbind, check)
    stopifnot(isTRUE(all.equal(out$catch_biomass, unname(check[, "catch"]), tolerance = 1e-10)),
              isTRUE(all.equal(out$spawning_biomass, unname(check[, "ssb"]), tolerance = 1e-10)))
    abc <- match("max_ABC", out$rule)
    ofl <- match("OFL", out$rule)
    data.frame(window = paste(range(years), collapse = "-"),
               F35 = f35, F40 = f40, B40_kt = b40,
               ABC_t = out$catch_biomass[abc] * 1000,
               OFL_t = out$catch_biomass[ofl] * 1000,
               SSB_at_ABC_kt = out$spawning_biomass[abc], tier = out$tier[abc])
  }
  cat("FIMS version:", as.character(packageVersion("FIMS")),
      "commit:", utils::packageDescription("FIMS", fields = "RemoteSha"), "\n")
  cat(sprintf("Terminal ages 2+ match the independent survival check (max difference %.3g million fish).\n", error))
  cat(sprintf("1978–2024 mean age-1 recruitment: %.6f million fish.\n", rbar))
  results <- rbind(case(2022:2026), case(2021:2025))
  stopifnot(all(results$tier == "3a"),
            max(abs(results$ABC_t - c(1949486.656, 1900733.140))) < 0.5,
            max(abs(results$OFL_t - c(2410490.166, 2343395.204))) < 0.5)
  print(results, row.names = FALSE, digits = 10)
}
run_projection()
