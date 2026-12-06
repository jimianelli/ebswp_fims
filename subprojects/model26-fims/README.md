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

The contribution is on the local `feature/standard-reference-points` branch
in the sibling checkout `../fims-reference-points` (relative to the pollock
`fims` repository root). It adds an R post-fit interface to the C++/TMB package,
with no changes to likelihoods or the C++ model. See the
[Quarto walkthrough](reference-points.qmd) for the fit-to-catch steps.
An isolated install is available in `.r-library/reference-points` under this
subproject. From the pollock `fims` repository root, run:

```sh
Rscript --vanilla subprojects/model26-fims/check_fims_reference_points.R
```

Use `FIMS_RP_LIBRARY` to point to another install of the feature branch. None
of the pollock snapshots, schedules, or fit outputs are part of the upstream
branch. The upstream proposal can be reviewed independently.
