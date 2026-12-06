# Deterministic age-structured reference points. No model or package dependency.
# Inputs are ordered by consecutive annual ages from recruitment age onward.
spr_inputs <- function(M, selectivity, maturity, spawning_weight, catch_weight = NULL,
                       female_fraction = 0.5, spawn_fraction = 0,
                       plus_group = TRUE, scale = c("as_supplied", "mean_one", "peak_one")) {
  scale <- match.arg(scale)
  n <- length(M)
  vector <- function(x, name, allowed = n, upper = Inf) {
    if (!is.numeric(x) || !is.null(dim(x)) || !(length(x) %in% allowed) ||
        any(!is.finite(x)) || any(x < 0 | x > upper)) {
      stop(name, " must be finite and nonnegative, with the required length and bounds.")
    }
    x
  }
  if (n < 2L) stop("At least two annual ages are required.")
  M <- vector(M, "M")
  sel <- vector(selectivity, "selectivity")
  maturity <- vector(maturity, "maturity", upper = 1)
  spawning_weight <- vector(spawning_weight, "spawning_weight")
  if (!is.null(catch_weight)) catch_weight <- vector(catch_weight, "catch_weight")
  female_fraction <- rep_len(vector(female_fraction, "female_fraction", c(1L, n), 1), n)
  spawn_fraction <- vector(spawn_fraction, "spawn_fraction", 1L, 1)
  if (!is.logical(plus_group) || length(plus_group) != 1L || is.na(plus_group)) {
    stop("plus_group must be TRUE or FALSE.")
  }
  if (plus_group && M[n] <= 0) stop("Unfished plus group requires positive terminal M.")
  if (!any(sel > 0)) stop("Selectivity must be positive at one or more ages.")
  mature_weight <- female_fraction * maturity * spawning_weight
  if (!any(mature_weight > 0)) stop("At least one age needs positive mature spawning weight.")
  scale_factor <- switch(scale, as_supplied = 1, mean_one = mean(sel), peak_one = max(sel))
  structure(list(M = M, selectivity = sel / scale_factor, mature_weight = mature_weight,
                 catch_weight = catch_weight, spawn_fraction = spawn_fraction,
                 plus_group = plus_group, scale = scale, scale_factor = scale_factor),
            class = "spr_inputs")
}

spr_per_recruit <- function(inputs, F) {
  stopifnot(inherits(inputs, "spr_inputs"), is.numeric(F), length(F) == 1L,
            is.finite(F), F >= 0)
  Fa <- F * inputs$selectivity
  Z <- inputs$M + Fa
  n <- length(Z)
  N <- exp(-c(0, cumsum(Z[-n])))
  if (inputs$plus_group) N[n] <- N[n] / -expm1(-Z[n])
  spawning <- N * exp(-inputs$spawn_fraction * Z) * inputs$mature_weight
  yield <- if (is.null(inputs$catch_weight)) NA_real_ else
    sum(spr_catch_numbers(N, Fa, Z) * inputs$catch_weight)
  list(spawning_biomass = sum(spawning), yield = yield, numbers_at_age = N)
}

spr_catch_numbers <- function(N, Fa, Z) {
  # Baranov limit as Z -> 0 is 1 for the annual removal multiplier.
  multiplier <- rep(1, length(Z))
  positive <- Z > 0
  multiplier[positive] <- -expm1(-Z[positive]) / Z[positive]
  N * Fa * multiplier
}

spr_reference_points <- function(inputs, targets = c(0.35, 0.40), recruitment = NULL,
                                 max_F = 1e4, tolerance = 1e-12) {
  if (!is.numeric(targets) || any(!is.finite(targets)) ||
      !length(targets) || any(targets <= 0 | targets >= 1)) {
    stop("targets must be proportions strictly between zero and one.")
  }
  if (!is.null(recruitment) && (!is.numeric(recruitment) || length(recruitment) != 1L ||
      !is.finite(recruitment) || recruitment < 0)) stop("Supply a nonnegative mean recruitment.")
  stopifnot(length(max_F) == 1L, is.finite(max_F), max_F > 0,
            length(tolerance) == 1L, is.finite(tolerance), tolerance > 0)
  phi0 <- spr_per_recruit(inputs, 0)$spawning_biomass
  if (!is.finite(phi0) || phi0 <= 0) stop("Unfished spawning biomass per recruit must be positive.")
  root <- function(target) {
    gap <- function(f) spr_per_recruit(inputs, f)$spawning_biomass / phi0 - target
    hi <- min(1, max_F)
    while (gap(hi) > 0 && hi < max_F) hi <- min(2 * hi, max_F)
    if (gap(hi) > 0) stop("SPR target ", target, " is not bracketed by max_F.")
    stats::uniroot(gap, c(0, hi), tol = tolerance, check.conv = TRUE)$root
  }
  F <- vapply(targets, root, numeric(1))
  phi <- vapply(F, function(f) spr_per_recruit(inputs, f)$spawning_biomass, numeric(1))
  ypr <- vapply(F, function(f) spr_per_recruit(inputs, f)$yield, numeric(1))
  data.frame(target = targets, F = F, peak_F = F * max(inputs$selectivity),
             spr = phi / phi0, spawning_per_recruit = phi, yield_per_recruit = ypr,
             B_unfished = if (is.null(recruitment)) NA_real_ else recruitment * phi0,
             B_target = if (is.null(recruitment)) NA_real_ else recruitment * phi,
             selectivity_scale = inputs$scale)
}

spr_project_catch <- function(inputs, N, F) {
  stopifnot(inherits(inputs, "spr_inputs"), is.numeric(N), is.null(dim(N)),
            length(N) == length(inputs$M), all(is.finite(N)), all(N >= 0),
            is.numeric(F), length(F) == 1L, is.finite(F), F >= 0)
  if (is.null(inputs$catch_weight)) stop("Projected catch requires catch_weight.")
  Fa <- F * inputs$selectivity
  Z <- inputs$M + Fa
  catch <- spr_catch_numbers(N, Fa, Z)
  list(catch_biomass = sum(catch * inputs$catch_weight), catch_numbers_at_age = catch,
       spawning_biomass = sum(N * exp(-inputs$spawn_fraction * Z) * inputs$mature_weight))
}
