# EBS pollock Model 26.0 FIMS benchmark

This is the 2026-input conditional benchmark from the pRUStAM pollock project
(commit `7e47bfb`), not a replacement for the parent project's FIMS
application based on 2024 inputs. The broader Rust implementation and the
three-engine benchmarks remain in [pRUStAM](https://github.com/jimianelli/pRUStAM).

## Run the local analyses

From the repository root:

```sh
cd subprojects/model26-fims
Rscript --vanilla reference_points.R
Rscript --vanilla benchmark_model26_fims.R --check
Rscript --vanilla benchmark_model26_fims.R
```

- The first command uses base R and the saved FIMS series. It does not launch a
  FIMS fit. It checks the SAFE baseline and repeats the two five-year ABC runs.
- The second command replays the Rceattle state in FIMS to check aligned
  predictions. It only needs the base snapshot.
- The third command estimates a conditional FIMS fit from the perturbed
  snapshot and writes predictions and diagnostics to `results/`.
  `conditional_model26_fims.R` provides the shared-parameter wrappers for the
  conditional and recruitment-integrated fits.

The model benchmark pins FIMS 0.11.0 at
`b8c02834df503103cbbff928aa0368a7a33f34ee` and TMB 1.9.21.
Set `EBS_MODEL26_FIMS_LIBRARY` to a library with these versions if they are
not on the standard R library path. The version check expects FIMS installed
from the exact GitHub revision, with its RemoteSha metadata.

The git-ignored directories keep assessment snapshots and detailed benchmark
outputs local. Restore the following files from the accompanying assessment
and pRUStAM checkouts:

| Local path | Source |
| --- | --- |
| `local-fixtures/base.tsv`, `local-fixtures/perturbed.tsv` | pRUStAM `local-fixtures/`, or regenerate below |
| `local-fixtures/age_schedules.csv`, `local-fixtures/initial_states.csv` | Rceattle `results/omit_bts2026_adopted_projections_20261109/deterministic/` |
| `results/model26_fims_series.csv` | pRUStAM `results/`, or generate with the pinned FIMS fit |

Use `EBS_MODEL26_PROJECTIONS` to read the two projection CSVs at their source
instead of copying them. Keep the snapshots and detailed outputs out of git and
GitHub Pages.

The snapshot exporter checks the pinned Model 26.0 fit hash and package versions.
To regenerate the snapshots from the scientific workspace:

```sh
Rscript --vanilla export_model26.R /path/to/ebswp_rceattle local-fixtures/base.tsv 0
Rscript --vanilla export_model26.R /path/to/ebswp_rceattle local-fixtures/perturbed.tsv 0.01
```

## Try newer FIMS locally

The official package uses C++ and TMB. FIMSRTMB is a separate development
repository. Keep these checks and installs separate from the original pinned
benchmark and the existing 2024-input application.

```sh
# From the repository root:
Rscript --vanilla subprojects/model26-fims/install_current_fims.R main
Rscript --vanilla subprojects/model26-fims/check_current_fims.R --fit
FIMS_RECRUITMENT_CSV="$PWD/subprojects/model26-fims/results/model26_fims_current_series.csv" \
  Rscript --vanilla subprojects/model26-fims/check_common_spr.R
```

The installer pins GitHub main to `b1beb49b2c4e911f2a3f0c83dfb8a11a27a5d2fb`
(FIMS 0.11.0.9000). To test the v0.11.0 release, use `release` for installation
and set `FIMS_LOCAL_LIBRARY` to the corresponding `.r-library/release` path.
The current-build check first requires the aligned forward replay to pass; use
`--fit` for the conditional refit. Only `--fit` writes the current-series
CSV. The API changes on main do not justify treating the 2024 and 2026 models
as a single fit. This check is confined to the 2026 Model 26.0 bridge.

The [shareable SPR core](../../reference-points/README.md) includes synthetic
tests. The pollock adapter uses the separately provided spawning and catch
weights, selection and 2027 survivors. Leave `FIMS_RECRUITMENT_CSV` unset to
reproduce the archived snapshot checks.

### Verified locally on December 6, 2026

With R 4.6.1 and TMB 1.9.21, both the v0.11.0 release and the pinned
0.11.0.9000 main build passed the aligned Model 26.0 replay. The largest
scaled error was 3.74e-11 (survey indices) for both. The main build also
completed the 131-parameter conditional fit (optimizer code 0, maximum
absolute gradient 1.51e-10). Its annual recruitment and March spawning
biomass agreed with the archived conditional fit, and the shared SPR core
reproduced the baseline and both five-year ABC sensitivities. This verifies
the conditional bridge and projection adapter, not a new operational SAFE fit
or a port of the legacy 2024 application.

## Test the proposed FIMS reference-point contribution

[Read the rendered walkthrough](https://jimianelli.github.io/ebswp_fims/subprojects/model26-fims/reference-points.html)
for the equations and aggregate comparison results.

The [fork's main branch](https://github.com/jimianelli/FIMS/tree/main) was
fast-forwarded to NOAA's `b1beb49` on December 6, 2026 (Alaska time). The
[feature branch](https://github.com/jimianelli/FIMS/tree/feature/standard-reference-points)
adds an R post-fit interface to the C++/TMB package at `1003b0b`. The feature
leaves the likelihood and C++ model unchanged. Keep the fork's main branch
aligned with NOAA and develop the reference-point changes on the feature
branch. For each future upstream update, test the feature on the new baseline
before changing the pollock pin. To refresh the fork next time, use GitHub’s
**Sync fork** on `main`, or run `gh repo sync jimianelli/FIMS --branch main`.
If GitHub reports divergence, inspect the comparison rather than forcing the
sync. Bring the new upstream commit into the feature branch, rerun the package
tests and pollock checks below, and update the installer pin to the tested
feature commit. For eventual NOAA review, open a PR from the feature branch,
with the package vignette and tests as the reproducible example.

### Preferred example: start from the FIMS fit

From the pollock repo root, with just the two historical snapshot TSVs:

```sh
Rscript --vanilla subprojects/model26-fims/install_current_fims.R reference-points
Rscript --vanilla subprojects/model26-fims/check_fims_fitted_projection.R
```

The runner refits the conditional FIMS bridge and checks FIMS's own
start-of-2027 survivors against the 2026 survival equation, including the
plus group. It sets age-1 recruitment to the FIMS 1978–2024 mean and
calculates 2027 ABC and OFL using the FIMS reference-point functions.
This path does not need Rceattle projection CSVs or a saved recruitment
series. It retains the historical bridge's fixed Model 26.0 assumptions.

### Cross-check: reproduce the SAFE from Rceattle survivors

With the assessment fixtures described above, run from the pollock repo root:

```sh
Rscript --vanilla subprojects/model26-fims/install_current_fims.R reference-points
FIMS_LOCAL_LIBRARY="$PWD/subprojects/model26-fims/.r-library/reference-points" \
  Rscript --vanilla subprojects/model26-fims/check_current_fims.R --fit
Rscript --vanilla subprojects/model26-fims/check_fims_reference_points.R
cd subprojects/model26-fims
render_dir=$(mktemp -d)
cp reference-points.qmd "$render_dir/"
FIMS_RP_POLLOCK_RUNNER="$PWD/check_fims_reference_points.R" \
  quarto render "$render_dir/reference-points.qmd"
mv "$render_dir/reference-points.html" results/reference-points.html
```

The installer uses the exact fork commit and a project-local R library.
`FIMS_RP_LIBRARY` accepts another feature installation for comparison. The
validation used R 4.6.1 and TMB 1.9.21. These commands render the standalone review copy to
`results/reference-points.html`. The [walkthrough](reference-points.qmd) explains
the equations and three numerical regression cases.
The stock-specific inputs, local R libraries, and detailed fit and projection
outputs stay out of git. The new FIMS code recomputes Tier 3 rates and 2027 catch from fixed Rceattle
Model 26.0 survivors (ages 2+). Only age-1 recruitment is replaced, using the
Rceattle mean for the SAFE replay or the conditional FIMS mean for the two
sensitivities. A native FIMS projection and a full operational FIMS fit are
separate validation tasks.
