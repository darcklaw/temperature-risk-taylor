# Provenance and scope

The point-estimate surface table is frozen from the final revision analysis
registry after the terminology harmonization that renamed `Model 2-R` to
`Model 2` and `Final fused surface` to `Model 3`. The component-surface bounds
are the final log-scale Wald intervals. The complete Model 3 bounds were
derived from the frozen 500-draw production object using the same
point-estimate-MMT reference and percentile procedure used for the manuscript
figures. No model was refitted for this archive.

The QDM-BCSD module is a byte-for-byte snapshot of the production numerical
core. File adapters for NetCDF, GeoTIFF, server paths, and batch scheduling are
not included because the public demonstration reads compact CSV inputs.

The example temperature data were generated deterministically for this archive
and are not ERA5 or CMIP6 extracts. They are designed to exercise all numerical
stages, including quantile mapping, spatial disaggregation, risk evaluation,
and Taylor closure diagnostics.

This archive contains no mortality microdata, no personal information, and no
redistributed third-party gridded climate or population products.
