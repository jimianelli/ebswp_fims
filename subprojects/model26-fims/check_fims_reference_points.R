#!/usr/bin/env Rscript
# Validate the upstream FIMS reference-point branch on local EBS pollock inputs.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(normalizePath(script, mustWork = TRUE))
lib <- Sys.getenv("FIMS_RP_LIBRARY", file.path(root, ".r-library", "reference-points"))
if (!dir.exists(lib)) stop("Set FIMS_RP_LIBRARY to the installed reference-point branch.")
.libPaths(c(lib, file.path(root, ".r-library", "deps"),
            path.expand("~/Library/R/arm64/4.6/library"), .libPaths()))
source(file.path(root, "benchmark_model26_fims.R"))
fixture <- file.path(root, "local-fixtures")
proj <- Sys.getenv("EBS_MODEL26_PROJECTIONS", fixture)
s <- read_snapshot(file.path(fixture, "base.tsv"))
d <- prepare_inputs(s, s)
a <- subset(read.csv(file.path(proj, "age_schedules.csv")), model == "26_0" & case_id == "primary")
state <- subset(read.csv(file.path(proj, "initial_states.csv")), model == "26_0")
stopifnot(identical(a$age, d$ages), identical(state$age, d$ages))
history <- 1978:2023
stopifnot(all(history %in% d$years))
rbar0 <- mean(s[["report.N_at_age"]][1, 1, 1, match(history, d$years)])
path <- Sys.getenv("FIMS_RECRUITMENT_CSV", file.path(root, "results", "model26_fims_current_series.csv"))
native <- read.csv(path)
window <- 1978:2024
stopifnot(!anyDuplicated(native$year), all(window %in% native$year))
rbar <- mean(native$recruitment[match(window, native$year)])
case <- function(label, sel, ws, wc, recruitment) {
  inputs <- FIMS::reference_point_inputs(
    M = a$M, selectivity = sel, maturity = d$maturity,
    spawning_weight = ws, catch_weight = wc, female_fraction = d$female,
    spawn_fraction = d$spawn_fraction, scale = "mean_one"
  )
  refs <- FIMS::calculate_reference_points(inputs, mean_recruitment = recruitment)
  N <- state$N2027
  N[1L] <- recruitment
  f35 <- refs$spr$F[refs$spr$target == 0.35]
  f40 <- refs$spr$F[refs$spr$target == 0.40]
  b40 <- refs$spr$B[refs$spr$target == 0.40]
  ct <- FIMS::project_tier3_catch(inputs, N, b40, f35, f40)
  data.frame(case = label, mean_R_million = recruitment, F35 = f35, F40 = f40,
             B100_kt = refs$B100, B35_kt = refs$spr$B[refs$spr$target == 0.35],
             B40_kt = b40, ABC_t = 1000 * ct$catch_biomass[ct$rule == "max_ABC"],
             OFL_t = 1000 * ct$catch_biomass[ct$rule == "OFL"],
             tier_ABC = ct$tier[ct$rule == "max_ABC"], tier_OFL = ct$tier[ct$rule == "OFL"])
}
avg <- function(years) {
  i <- match(years, d$years)
  stopifnot(!anyNA(i))
  case(paste(range(years), collapse = "-"), rowMeans(d$fishery_selectivity[, i]),
       rowMeans(d$spawning_weights[, i]), rowMeans(d$catch_weights[, i]), rbar)
}
out <- rbind(case("SAFE Model 26.0", a$selectivity_raw_mean, a$spawning_weight,
                  a$fishery_weight, rbar0),
             avg(2022:2026), avg(2021:2025))
stopifnot(max(abs(out$ABC_t - c(1896471.3671, 1936901.8164, 1888053.7907))) < 0.5,
          abs(out$F35[1] - 0.428884916252) < 1e-10,
          abs(out$F40[1] - 0.334728320002) < 1e-10,
          abs(out$OFL_t[1] - 2328446.950) < 0.5,
          all(out$tier_ABC == "3a"), all(out$tier_OFL == "3a"))
print(out, row.names = FALSE, digits = 10)
