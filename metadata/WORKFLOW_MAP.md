# Full workflow and minimal public implementation

| Manuscript stage | Minimal archive implementation | Included input | Public boundary |
|---|---|---|---|
| Evidence harmonization and surface estimation | Four final surfaces and their pointwise 95% intervals are loaded and validated | Complete 126 x 301 point and interval grids for Models 1.1, 1.2, 2, and 3 | Restricted mortality records, source-specific fitting inputs, and the full draw covariance are not distributed |
| Climate bias adjustment | Frozen production `fit_monthly_additive_qdm()` and `apply_monthly_additive_qdm()` functions | Synthetic ERA5, Historical, and Hist-Nat native-grid series | Full ERA5 and CMIP6 archives are not redistributed |
| Statistical spatial disaggregation | Frozen production `downscale_bcsd()` with native-grid closure | Four synthetic fine cells and two synthetic native cells | Global mapping matrices and gridded fields are omitted |
| Nonlinear risk estimation | Surface interpolation followed by daily integration of ERR and AF | Bias-adjusted, downscaled synthetic daily temperatures | Outputs are demonstration estimates, not manuscript estimates |
| Taylor structural diagnostics | Mean-state, curvature-times-variance, subtotal, and signed residual | The same daily series and frozen surfaces | Taylor terms are not used as substitutes for nonlinear ERR or AF |
| Attribution contrast | Historical minus Hist-Nat for each surface and component | One compact synthetic scenario pair | The ten-GCM ensemble and full 500-draw ERF object are omitted; its pointwise Model 3 interval summaries are retained |
| Output and QA | CSV source data, PDF/PNG figure, closure tests, run checks, session info | All files generated locally | Expected outputs permit deterministic comparison |

The minimal implementation is intentionally narrow: it exercises the same
numerical interfaces and estimands while keeping the archive small enough for a
public code repository. Reproducing every number in the manuscript requires
the controlled-access mortality inputs and the large third-party climate and
population archives described in the manuscript and Supplementary Information.
