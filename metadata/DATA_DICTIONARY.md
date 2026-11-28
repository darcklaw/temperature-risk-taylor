# Data dictionary

## `data/surfaces/four_complete_surfaces.csv.gz`

One row per model, long-term mean-temperature grid value, and daily-temperature
grid value.

| Variable | Meaning |
|---|---|
| `model` | Frozen surface identifier: Model 1.1 (MCC), Model 1.2 (LA), Model 2, or Model 3 |
| `ave_temp` | Long-term mean-temperature coordinate in degrees Celsius |
| `temp` | Daily mean temperature in degrees Celsius |
| `mmt` | Point-estimate minimum-mortality temperature for the climate slice |
| `log_rr` | Log relative risk, referenced to the slice-specific MMT |
| `rr` | Relative risk, `exp(log_rr)` |
| `log_rr_low`, `log_rr_high` | Lower and upper bounds of the pointwise 95% interval on the log-relative-risk scale |
| `rr_low`, `rr_high` | Lower and upper pointwise 95% interval bounds on the relative-risk scale |
| `joint_frequency`, `conditional_frequency` | ERA5 support weights used for diagnostics |
| `p01`, `p05`, `p95`, `p99` | Temperature-support quantiles for the climate slice |
| `inside_p1_p99` | Indicator for the central support domain |

The interval is defined at every grid point. Models 1.1, 1.2, and 2 use
log-scale Wald confidence intervals from their final coefficient covariance
matrices. Model 3 uses the 2.5th and 97.5th percentiles across 500 frozen
cluster-bootstrap ERF draws, after each draw is referenced to the
point-estimate MMT of that climate slice. These are pointwise, not simultaneous,
intervals. Model-specific definitions are also recorded in
`metadata/surface_interval_registry.csv`.

## Synthetic example files

`synthetic_native_daily_temperature.csv` contains daily ERA5, Historical, and
Hist-Nat temperatures for two toy native-grid cells. It is used to demonstrate
monthly additive QDM.

`synthetic_era5_fine_daily_temperature.csv` contains four toy fine-grid ERA5
series whose pairs aggregate exactly to the two native cells. It is used to
demonstrate BCSD and the native-grid closure constraint.

`synthetic_cells.csv` contains synthetic population weights and coordinates for
the four toy cells. Coordinates and populations are illustrative and do not
identify study locations.
