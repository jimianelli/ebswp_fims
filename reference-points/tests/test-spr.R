# Run from the repository root: Rscript --vanilla reference-points/tests/test-spr.R
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source(file.path(dirname(normalizePath(script, mustWork = TRUE)), "../R/spr.R"))
near <- function(x, y, tol = 1e-9) stopifnot(isTRUE(all.equal(x, y, tolerance = tol)))
fails <- function(expr, pattern) {
  err <- tryCatch({force(expr); NULL}, error = identity)
  stopifnot(inherits(err, "error"), grepl(pattern, conditionMessage(err), fixed = TRUE))
}
# Constant M and unit selection at all ages with a plus group is an infinite
# geometric series: phi(F)=w*female*exp(-t*Z)/(1-exp(-Z)).
M <- rep(0.2, 6)
g <- spr_inputs(M, rep(1, 6), rep(1, 6), rep(2, 6), rep(1.5, 6),
                spawn_fraction = 0.25)
closed <- function(F) exp(-0.25 * (0.2 + F)) / -expm1(-(0.2 + F))
near(spr_per_recruit(g, 0.37)$spawning_biomass, closed(0.37))
a <- spr_reference_points(g, c(0.35, 0.40), 20)
near(a$spr, c(0.35, 0.40))
near(a$B_target, a$target * a$B_unfished)
near(a$F, spr_reference_points(g, c(0.35, 0.40), 100)$F)
stopifnot(a$F[1] > a$F[2])
N <- c(30, 25, 10, 8, 7, 6)
near(spr_project_catch(g, N, 0.37)$catch_biomass,
     sum(N) * 1.5 * (0.37 / 0.57) * -expm1(-0.57))
# Vary M at each age so a destination-age indexing error cannot pass.
v <- spr_inputs(c(0.1, 0.2, 0.3), c(0.1,0.5,1), rep(1,3), rep(2,3))
expected <- c(1, exp(-0.1), exp(-0.3) / -expm1(-0.3))
near(spr_per_recruit(v,0)$numbers_at_age, expected)
near(spr_per_recruit(v,0)$spawning_biomass, sum(expected))
s <- c(0.1, 0.2, 0.5, 0.8, 0.9, 1.2)
x <- spr_reference_points(spr_inputs(M,s,rep(1,6),rep(2,6),scale="mean_one"))
y <- spr_reference_points(spr_inputs(M,s,rep(1,6),rep(2,6),scale="peak_one"))
near(x$peak_F, y$peak_F)
h <- spr_inputs(c(0,0.2),c(0,1),c(1,0),c(1,1),c(1,1),plus_group=FALSE)
near(spr_project_catch(h,c(5,5),0)$catch_biomass, 0)
near(spr_per_recruit(h,0)$spawning_biomass, 0.5)
fails(spr_reference_points(h), "not bracketed")
fails(spr_inputs(c(0.2,0),c(1,1),c(1,1),c(1,1)), "terminal M")
fails(spr_reference_points(g, 35), "proportions")
cat("PASS: SPR analytical and edge-case checks\n")
