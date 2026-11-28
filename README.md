# Minimal reproducibility archive: climate-conditioned temperature risk

Repository: https://github.com/darcklaw/temperature-risk-taylor

This archive provides a small, executable demonstration of the analysis chain
used in the revised manuscript. It contains the four complete frozen surfaces
(Models 1.1, 1.2, 2, and 3), including a point estimate and pointwise 95%
interval at every temperature-by-climate grid point, a deterministic synthetic
temperature example, the numerical QDM-BCSD core used in production, and
standalone R code for nonlinear risk integration and Taylor diagnostics.

## What this archive reproduces

Running `Rscript run_demo.R` performs the following steps:

1. validates and loads all four climate-conditioned exposure-response surfaces
   and their pointwise 95% intervals;
2. fits monthly additive quantile delta mapping to a small synthetic native-grid
   example and applies bias-correction spatial disaggregation with an exact
   native-grid mean constraint;
3. evaluates complete nonlinear expected excess relative risk (ERR) and
   attributable fraction (AF) under Historical and Hist-Nat conditions;
4. calculates the thermal-state component, thermal-variability component,
   Taylor subtotal, and signed residual;
5. writes source-data tables, numerical QA checks, session information, and a
   compact two-panel demonstration figure.

The example output is a software and estimand check. It is **not** a
reproduction of the manuscript's global numerical estimates because the
archive intentionally excludes full ERA5/CMIP6 fields, restricted mortality
microdata, and the complete bootstrap ensemble.

## Requirements

- R 4.3 or later (tested with the version recorded in `output/sessionInfo.txt`)
- no contributed R packages are required for the executable demonstration

## Quick start

From the archive root:

```sh
Rscript tests/run_tests.R
Rscript run_demo.R
Rscript tests/compare_expected_outputs.R
```

The `output/` directory is regenerated on every run. The main files are:

- `risk_by_surface_and_scenario.csv`
- `historical_minus_hist_nat_contrasts.csv`
- `qdm_bcsd_qa.csv`
- `run_checks.csv`
- `minimal_workflow_demo.pdf` and `.png`

`expected_output/` contains the frozen deterministic results against which a
fresh run can be checked. `metadata/WORKFLOW_MAP.md` states precisely how each
manuscript stage is represented and which large or restricted inputs are not
redistributed.

## Data boundaries

The four surfaces are derived model products and contain no individual-level
records. The daily example is synthetic and deterministic. Restricted daily
mortality data are not redistributed. Full ERA5, CMIP6, and LandScan files are
also omitted because they are large third-party inputs governed by their own
access and citation conditions.

## Directory map

```text
R/                    standalone surface, risk, Taylor, and plotting code
data/surfaces/        four complete frozen point surfaces
data/example/         small deterministic synthetic input data
production_modules/   frozen numerical QDM-BCSD core used in production
metadata/             manifest, data dictionary, provenance, checksums
tests/                executable smoke tests
output/               regenerated demonstration results
expected_output/      frozen deterministic outputs for comparison
```

## Interpretation limits

- The frozen surfaces permit exact reproduction of point-surface evaluation
  and pointwise interval display on the published temperature and climate
  grid.
- The archive does not refit epidemiological models because the underlying
  mortality records are restricted.
- For Models 1.1, 1.2, and 2, the included bounds are pointwise 95% Wald
  confidence intervals propagated from the final coefficient covariance
  matrices. For Model 3, they are pointwise 95% cluster-bootstrap uncertainty
  intervals from 500 frozen ERF draws, each referenced to the point-estimate
  MMT of its climate slice.
- The full 500-draw ERF object and its cross-grid covariance are not included.
  Therefore, the marginal bounds support interval display but not new joint
  ERF simulations. The ten-GCM global ensemble is also omitted.
- The Taylor expansion is a structural diagnostic of expected ERR, not an
  alternative ERF and not a decomposition of AF.

## Citation and licences

Citation metadata are provided in `CITATION.cff`. Software and code are
licensed under the MIT License (`LICENSE`). Author-generated derived data are
licensed under CC BY 4.0 (`DATA_LICENSE.md`). No third-party raw data are
redistributed here; see `LICENSES.md` for the scope of each licence.
