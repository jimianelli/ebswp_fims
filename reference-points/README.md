# Shared SPR reference points: local review copy

This directory is the handoff unit for [FIMS issue #574](https://github.com/NOAA-FIMS/FIMS/issues/574).
It is base R, with synthetic tests, no pollock inputs or outputs, and no FIMS,
TMB or RTMB dependency. The input/output contract can be carried into FIMS
or used to cross-check its C++ implementation. No external submission made.

## Example

Run from the repository root:

```r
source("reference-points/R/spr.R")
stock <- spr_inputs(
  M = c(0.6, 0.3, 0.2, 0.2),
  selectivity = c(0.05, 0.25, 0.8, 1),
  maturity = c(0, 0.2, 0.7, 1),
  spawning_weight = c(0.1, 0.3, 0.7, 1.0),
  catch_weight = c(0.1, 0.3, 0.7, 1.0),
  spawn_fraction = 0.25, plus_group = TRUE, scale = "mean_one"
)
ref <- spr_reference_points(stock, targets = c(0.35, 0.40), recruitment = 1000)
ref
spr_project_catch(stock, N = c(1000, 800, 600, 500), F = ref$F[2])
```

Use one vector per consecutive annual age from age at recruitment. Rates are
instantaneous per year. Supply sex fraction and spawning time explicitly when
they differ from the defaults. The code keeps spawning and catch weights
separate; output biomass units are weight units multiplied by numbers units
(e.g., millions of fish times kg gives thousands of tonnes).
The F scale is explicit: the scalar may change across selectivity
normalizations, but the fishing mortality at age and SPR remain invariant.
`peak_F` is returned on each scale as a check.

At age a, survival to the next age uses mortality **at age a**, not at the
destination age. For a terminal plus group, its incoming survivors are divided
by the one-year removal fraction at terminal age. The age-varying mortality
test independently checks both steps (see [FIMS #1836](https://github.com/NOAA-FIMS/FIMS/issues/1836)).
Spawning biomass per recruit discounts survival to the specified fraction of
the year. The root solve uses spawning biomass per recruit relative to its
unfished value. Multiplying by a supplied mean recruitment scales biomass
reference points but leaves the F roots unchanged.

Scope: deterministic, single stock, one fleet or a fixed combined selectivity
curve, common survival across sexes, plus group optional. This supplies F/SPR,
B reference points, yield per recruit and one-year Baranov catch. It does not
implement stock-recruit MSY, uncertainty, varying fleet allocation, or an ABC
policy ramp. A caller must apply the appropriate harvest policy separately.

## Tests

```sh
Rscript --vanilla reference-points/tests/test-spr.R
Rscript --vanilla subprojects/model26-fims/check_common_spr.R
```

The first uses synthetic analytical tests and is the shareable test. The
second is a local, pollock-only acceptance check: it maps already approved
projection inputs and archived fit output into the same functions, then
checks Model 26.0 and both five-year sensitivities. See the subproject README
for the version-specific runtime checks. Do not include local snapshots,
detailed model output, or the installed libraries in an upstream handoff.
