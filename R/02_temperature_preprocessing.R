run_temperature_preprocessing <- function(package_root) {
  source(file.path(package_root, "production_modules",
                   "native_grid_qdm_bcsd_core.R"), local = environment())
  example_root <- file.path(package_root, "data", "example")
  native <- read.csv(file.path(example_root,
                               "synthetic_native_daily_temperature.csv"),
                     stringsAsFactors = FALSE)
  fine <- read.csv(file.path(example_root,
                             "synthetic_era5_fine_daily_temperature.csv"),
                   stringsAsFactors = FALSE)
  cells <- read.csv(file.path(example_root, "synthetic_cells.csv"),
                    stringsAsFactors = FALSE)
  month <- as.integer(native$month)
  era5_native <- as.matrix(native[c("era5_native_1", "era5_native_2")])
  historical_native <- as.matrix(native[c("historical_native_1",
                                           "historical_native_2")])
  hist_nat_native <- as.matrix(native[c("hist_nat_native_1",
                                        "hist_nat_native_2")])
  era5_fine <- as.matrix(fine[c("cell_1", "cell_2", "cell_3", "cell_4")])

  fit <- fit_monthly_additive_qdm(
    era5_native, month, historical_native, month, hist_nat_native, month,
    probs = seq(0.02, 0.98, length.out = 49L), min_valid_fraction = 0.95
  )
  historical_adjusted <- apply_monthly_additive_qdm(
    historical_native, month, fit, scenario = "historical"
  )
  hist_nat_adjusted <- apply_monthly_additive_qdm(
    hist_nat_native, month, fit, scenario = "hist-nat"
  )

  native_to_target <- rbind(
    c(1, 0), c(1, 0), c(0, 1), c(0, 1)
  )
  target_to_native <- rbind(
    c(0.5, 0.5, 0, 0), c(0, 0, 0.5, 0.5)
  )
  membership <- native_to_target
  historical_fine <- downscale_bcsd(
    historical_adjusted, month, era5_fine, month,
    native_to_target, target_to_native, membership,
    enforce_native_mean = TRUE
  )
  hist_nat_fine <- downscale_bcsd(
    hist_nat_adjusted, month, era5_fine, month,
    native_to_target, target_to_native, membership,
    enforce_native_mean = TRUE
  )

  colnames(historical_fine$temperature) <- cells$cell_id
  colnames(hist_nat_fine$temperature) <- cells$cell_id

  long_term_mean <- colMeans(era5_fine)
  cells$long_term_mean_c <- long_term_mean[match(cells$cell_id,
                                                 colnames(era5_fine))]
  make_long <- function(values, scenario) {
    data.frame(
      date = rep(as.Date(native$date), times = ncol(values)),
      month = rep(month, times = ncol(values)),
      cell_id = rep(colnames(values), each = nrow(values)),
      scenario = scenario,
      temperature_c = as.vector(values),
      stringsAsFactors = FALSE
    )
  }
  temperature <- rbind(
    make_long(historical_fine$temperature, "Historical"),
    make_long(hist_nat_fine$temperature, "Hist-Nat")
  )
  qa <- data.frame(
    check = c("historical_native_grid_closure_c",
              "hist_nat_native_grid_closure_c",
              "all_temperatures_finite"),
    value = c(
      historical_fine$qc$maximum_absolute_reaggregation_error,
      hist_nat_fine$qc$maximum_absolute_reaggregation_error,
      as.numeric(all(is.finite(temperature$temperature_c)))
    ),
    threshold = c(1e-8, 1e-8, 1),
    pass = c(
      historical_fine$qc$maximum_absolute_reaggregation_error <= 1e-8,
      hist_nat_fine$qc$maximum_absolute_reaggregation_error <= 1e-8,
      all(is.finite(temperature$temperature_c))
    ),
    stringsAsFactors = FALSE
  )
  list(temperature = temperature, cells = cells, qa = qa)
}
