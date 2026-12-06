#!/usr/bin/env Rscript
# Pollock-specific input mapping; the shareable code is in reference-points/.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(normalizePath(script, mustWork = TRUE))
source(file.path(root, "../../reference-points/R/spr.R"))
source(file.path(root, "benchmark_model26_fims.R"))
fixture <- file.path(root, "local-fixtures")
proj <- Sys.getenv("EBS_MODEL26_PROJECTIONS", fixture)
recruit_path <- Sys.getenv("FIMS_RECRUITMENT_CSV", file.path(root, "results", "model26_fims_series.csv"))
s <- read_snapshot(file.path(fixture, "base.tsv"))
d <- prepare_inputs(s, s)
native <- read.csv(recruit_path)
window <- 1978:2024
stopifnot(!anyDuplicated(native$year), all(window %in% native$year),
          all(is.finite(native$recruitment)), all(native$recruitment > 0))
rbar <- mean(native$recruitment[match(window, native$year)])
a <- subset(read.csv(file.path(proj, "age_schedules.csv")), model == "26_0" & case_id == "primary")
state <- subset(read.csv(file.path(proj, "initial_states.csv")), model == "26_0")
stopifnot(identical(a$age, d$ages), identical(state$age, d$ages),
          max(abs(a$M - d$mortality[,d$ny])) < 1e-12)
case <- function(label, sel, ws, wc, recruitment) {
  N <- state$N2027
  N[1] <- recruitment
  input <- spr_inputs(a$M, sel, d$maturity, ws, wc, d$female, d$spawn_fraction,
                      plus_group = TRUE, scale = "mean_one")
  r <- spr_reference_points(input, c(0.35, 0.40), recruitment)
  p <- spr_project_catch(input, N, r$F[2])
  if (p$spawning_biomass < r$B_target[2]) stop("Full F40% does not apply below B40%.")
  data.frame(case = label, mean_rec_million = recruitment, F35 = r$F[1], F40 = r$F[2],
             B35_kt = r$B_target[1], B40_kt = r$B_target[2],
             spawning_kt_at_F40 = p$spawning_biomass, catch_kt_at_F40 = p$catch_biomass)
}
historical <- s[["report.N_at_age"]][1,1,1,match(1978:2023,d$years)]
baseline <- case("SAFE Model 26.0", a$selectivity_raw_mean, a$spawning_weight, a$fishery_weight, mean(historical))
averaged <- function(y) {
  i <- match(y, d$years)
  stopifnot(!anyNA(i))
  case(paste(range(y), collapse = "-"), rowMeans(d$fishery_selectivity[,i]),
       rowMeans(d$spawning_weights[,i]), rowMeans(d$catch_weights[,i]), rbar)
}
out <- rbind(baseline, averaged(2022:2026), averaged(2021:2025))
stopifnot(abs(baseline$F35 - 0.428884916252) < 1e-10,
          abs(baseline$F40 - 0.334728320002) < 1e-10,
          abs(baseline$catch_kt_at_F40 - 1896.4713671) < 1e-6)
if (!nzchar(Sys.getenv("FIMS_RECRUITMENT_CSV"))) {
  stopifnot(max(abs(out$catch_kt_at_F40 - c(1896.4713671,1936.9018164,1888.0537907))) < 1e-6)
}
print(out, row.names = FALSE, digits = 10)
