# Core numerical module for the Native-grid additive QDM-BCSD workflow.
#
# The public interface is deliberately independent of NetCDF and terra. Values
# enter as vectors/matrices and spatial mappings enter as normalized matrices,
# so the same behavior can be tested locally and used by server-side adapters.

.qbc_validate_probs <- function(probs) {
  if (!is.numeric(probs) || length(probs) < 2L ||
      any(!is.finite(probs)) || any(probs <= 0 | probs >= 1) ||
      is.unsorted(probs, strictly = TRUE)) {
    stop("'probs' must be strictly increasing finite probabilities in (0, 1).",
         call. = FALSE)
  }
  invisible(TRUE)
}

.qbc_valid_fraction <- function(x) {
  if (!length(x)) return(0)
  sum(is.finite(x)) / length(x)
}

fit_additive_qdm <- function(era5, historical, hist_nat, probs,
                             min_valid_fraction = 0.8,
                             quantile_type = 8L) {
  .qbc_validate_probs(probs)
  if (!is.numeric(era5) || !is.numeric(historical) || !is.numeric(hist_nat)) {
    stop("QDM training inputs must be numeric vectors.", call. = FALSE)
  }
  if (!is.numeric(min_valid_fraction) || length(min_valid_fraction) != 1L ||
      !is.finite(min_valid_fraction) || min_valid_fraction <= 0 ||
      min_valid_fraction > 1) {
    stop("'min_valid_fraction' must be in (0, 1].", call. = FALSE)
  }
  fractions <- c(
    era5 = .qbc_valid_fraction(era5),
    historical = .qbc_valid_fraction(historical),
    hist_nat = .qbc_valid_fraction(hist_nat)
  )
  if (any(fractions < min_valid_fraction)) {
    stop("QDM training coverage below threshold: ",
         paste(names(fractions), format(fractions, digits = 4),
               sep = "=", collapse = ", "), call. = FALSE)
  }
  q <- function(x) {
    unname(stats::quantile(x[is.finite(x)], probs = probs,
                           type = quantile_type, names = FALSE))
  }
  structure(
    list(
      probs = probs,
      era5_quantiles = q(era5),
      historical_quantiles = q(historical),
      hist_nat_quantiles = q(hist_nat),
      valid_fraction = fractions,
      min_valid_fraction = min_valid_fraction,
      quantile_type = as.integer(quantile_type)
    ),
    class = "additive_qdm_fit"
  )
}

.qbc_collapse_knots <- function(x, y) {
  ordering <- order(x, y)
  x <- x[ordering]
  y <- y[ordering]
  groups <- split(seq_along(x), x)
  list(
    x = vapply(groups, function(i) x[i[1L]], numeric(1)),
    y = vapply(groups, function(i) mean(y[i]), numeric(1))
  )
}

.qbc_map_with_endpoint_delta <- function(values, source_quantiles,
                                         target_quantiles) {
  output <- rep(NA_real_, length(values))
  valid <- is.finite(values)
  if (!any(valid)) return(output)
  knots <- .qbc_collapse_knots(source_quantiles, target_quantiles)
  if (length(knots$x) < 2L) {
    stop("QDM source distribution has fewer than two distinct quantile knots.",
         call. = FALSE)
  }
  x <- values[valid]
  mapped <- stats::approx(knots$x, knots$y, xout = x,
                          method = "linear", ties = "ordered", rule = 2)$y
  below <- x < knots$x[1L]
  above <- x > knots$x[length(knots$x)]
  mapped[below] <- x[below] + knots$y[1L] - knots$x[1L]
  mapped[above] <- x[above] + tail(knots$y, 1L) - tail(knots$x, 1L)
  output[valid] <- mapped
  output
}

apply_additive_qdm <- function(values, fit,
                               scenario = c("historical", "hist-nat")) {
  scenario <- match.arg(scenario)
  if (!inherits(fit, "additive_qdm_fit")) {
    stop("'fit' must be produced by fit_additive_qdm().", call. = FALSE)
  }
  if (!is.numeric(values)) stop("'values' must be numeric.", call. = FALSE)
  if (scenario == "historical") {
    return(.qbc_map_with_endpoint_delta(
      values, fit$historical_quantiles, fit$era5_quantiles
    ))
  }

  # For Hist-Nat, infer percentile from its own distribution, anchor that
  # percentile to ERA5, then add the model-simulated Hist-Nat minus Historical
  # quantile delta. The endpoint rule is the same fixed additive extension used
  # for Historical and therefore does not create endpoint piles.
  target_quantiles <- fit$era5_quantiles +
    fit$hist_nat_quantiles - fit$historical_quantiles
  .qbc_map_with_endpoint_delta(
    values, fit$hist_nat_quantiles, target_quantiles
  )
}

.qbc_as_numeric_matrix <- function(x, name) {
  if (inherits(x, "Matrix")) {
    if (!is.numeric(x@x)) {
      stop("'", name, "' must be a numeric matrix.", call. = FALSE)
    }
    return(x)
  }
  if (!is.matrix(x) || !is.numeric(x)) {
    stop("'", name, "' must be a numeric matrix.", call. = FALSE)
  }
  x
}

.qbc_validate_weights <- function(weights, n_source, name,
                                  tolerance = 1e-10) {
  weights <- .qbc_as_numeric_matrix(weights, name)
  entries <- if (inherits(weights, "Matrix")) weights@x else as.vector(weights)
  if (ncol(weights) != n_source || any(!is.finite(entries)) ||
      any(entries < 0)) {
    stop("'", name, "' has invalid dimensions or entries.", call. = FALSE)
  }
  row_sums <- if (inherits(weights, "Matrix")) {
    Matrix::rowSums(weights)
  } else rowSums(weights)
  if (any(row_sums <= 0) || any(abs(row_sums - 1) > tolerance)) {
    stop("Rows of '", name, "' must be normalized to one.", call. = FALSE)
  }
  weights
}

.qbc_transpose <- function(x) {
  if (inherits(x, "Matrix")) Matrix::t(x) else t(x)
}

apply_spatial_weights <- function(values, weights,
                                  min_weight_coverage = 0.8) {
  values <- .qbc_as_numeric_matrix(values, "values")
  weights <- .qbc_validate_weights(weights, ncol(values), "weights")
  if (!is.numeric(min_weight_coverage) ||
      length(min_weight_coverage) != 1L ||
      !is.finite(min_weight_coverage) || min_weight_coverage <= 0 ||
      min_weight_coverage > 1) {
    stop("'min_weight_coverage' must be in (0, 1].", call. = FALSE)
  }
  valid <- is.finite(values)
  numerator <- as.matrix(replace(values, !valid, 0) %*%
                           .qbc_transpose(weights))
  coverage <- as.matrix((valid * 1) %*% .qbc_transpose(weights))
  output <- numerator / coverage
  output[coverage + 1e-12 < min_weight_coverage] <- NA_real_
  output
}

enforce_native_mean_constraint <- function(fine_values, native_values,
                                           back_weights,
                                           target_native_membership,
                                           tolerance = 1e-10) {
  fine_values <- .qbc_as_numeric_matrix(fine_values, "fine_values")
  native_values <- .qbc_as_numeric_matrix(native_values, "native_values")
  if (nrow(fine_values) != nrow(native_values)) {
    stop("Fine and native values must have the same number of observations.",
         call. = FALSE)
  }
  back_weights <- .qbc_validate_weights(
    back_weights, ncol(fine_values), "back_weights"
  )
  if (nrow(back_weights) != ncol(native_values)) {
    stop("Back-weight destinations must match native cells.", call. = FALSE)
  }
  membership <- .qbc_as_numeric_matrix(
    target_native_membership, "target_native_membership"
  )
  membership_entries <- if (inherits(membership, "Matrix")) {
    membership@x
  } else as.vector(membership)
  membership_row_sums <- if (inherits(membership, "Matrix")) {
    Matrix::rowSums(membership)
  } else rowSums(membership)
  if (nrow(membership) != ncol(fine_values) ||
      ncol(membership) != ncol(native_values) ||
      any(!is.finite(membership_entries)) ||
      any(membership_entries < 0) ||
      any(abs(membership_row_sums - 1) > tolerance)) {
    stop("Target/native membership is invalid.", call. = FALSE)
  }
  before <- apply_spatial_weights(fine_values, back_weights,
                                  min_weight_coverage = 1)
  if (any(!is.finite(before)) || any(!is.finite(native_values))) {
    stop("Mean constraint requires complete finite values.", call. = FALSE)
  }
  error <- native_values - before
  transfer <- as.matrix(back_weights %*% membership)
  if (nrow(transfer) != ncol(transfer) ||
      abs(det(transfer)) <= .Machine$double.eps) {
    stop("Target/native mapping cannot support an exact mean constraint.",
         call. = FALSE)
  }
  correction_native <- error %*% solve(t(transfer))
  adjusted <- as.matrix(
    fine_values + correction_native %*% .qbc_transpose(membership)
  )
  after <- apply_spatial_weights(adjusted, back_weights,
                                 min_weight_coverage = 1)
  after_error <- after - native_values
  max_after <- max(abs(after_error))
  if (max_after > tolerance * max(1, max(abs(native_values)))) {
    stop("Native-grid mean constraint failed numerical closure.",
         call. = FALSE)
  }
  list(
    values = adjusted,
    error_before = before - native_values,
    error_after = after_error,
    maximum_absolute_error_before = max(abs(before - native_values)),
    maximum_absolute_error_after = max_after
  )
}

.qbc_validate_month_vector <- function(month, n, name) {
  if (length(month) != n || any(!is.finite(month)) ||
      any(month != as.integer(month)) || any(month < 1L | month > 12L)) {
    stop("'", name, "' must contain one integer month (1-12) per row.",
         call. = FALSE)
  }
  as.integer(month)
}

fit_monthly_additive_qdm <- function(era5_native, era5_month,
                                     historical_native, historical_month,
                                     hist_nat_native, hist_nat_month,
                                     probs = seq(0.001, 0.999,
                                                 length.out = 101L),
                                     min_valid_fraction = 0.8,
                                     quantile_type = 8L) {
  era5_native <- .qbc_as_numeric_matrix(era5_native, "era5_native")
  historical_native <- .qbc_as_numeric_matrix(
    historical_native, "historical_native"
  )
  hist_nat_native <- .qbc_as_numeric_matrix(hist_nat_native,
                                             "hist_nat_native")
  n_cells <- ncol(era5_native)
  if (ncol(historical_native) != n_cells || ncol(hist_nat_native) != n_cells) {
    stop("ERA5, Historical, and Hist-Nat must share native cells.",
         call. = FALSE)
  }
  era5_month <- .qbc_validate_month_vector(
    era5_month, nrow(era5_native), "era5_month"
  )
  historical_month <- .qbc_validate_month_vector(
    historical_month, nrow(historical_native), "historical_month"
  )
  hist_nat_month <- .qbc_validate_month_vector(
    hist_nat_month, nrow(hist_nat_native), "hist_nat_month"
  )
  .qbc_validate_probs(probs)

  quantile_dims <- c(length(probs), n_cells, 12L)
  era5_q <- array(NA_real_, dim = quantile_dims)
  historical_q <- array(NA_real_, dim = quantile_dims)
  hist_nat_q <- array(NA_real_, dim = quantile_dims)
  valid_fraction <- array(
    NA_real_, dim = c(3L, n_cells, 12L),
    dimnames = list(c("era5", "historical", "hist_nat"), NULL,
                    as.character(1:12))
  )
  available_month <- logical(12L)
  months <- sort(unique(c(era5_month, historical_month, hist_nat_month)))
  for (month in months) {
    i_e <- which(era5_month == month)
    i_h <- which(historical_month == month)
    i_n <- which(hist_nat_month == month)
    if (!length(i_e) || !length(i_h) || !length(i_n)) {
      stop("Month ", month,
           " is absent from one or more QDM training datasets.",
           call. = FALSE)
    }
    for (cell in seq_len(n_cells)) {
      fit <- fit_additive_qdm(
        era5 = era5_native[i_e, cell],
        historical = historical_native[i_h, cell],
        hist_nat = hist_nat_native[i_n, cell],
        probs = probs,
        min_valid_fraction = min_valid_fraction,
        quantile_type = quantile_type
      )
      era5_q[, cell, month] <- fit$era5_quantiles
      historical_q[, cell, month] <- fit$historical_quantiles
      hist_nat_q[, cell, month] <- fit$hist_nat_quantiles
      valid_fraction[, cell, month] <- fit$valid_fraction
    }
    available_month[month] <- TRUE
  }
  structure(
    list(
      probs = probs,
      era5_quantiles = era5_q,
      historical_quantiles = historical_q,
      hist_nat_quantiles = hist_nat_q,
      valid_fraction = valid_fraction,
      available_month = available_month,
      n_native_cells = n_cells,
      min_valid_fraction = min_valid_fraction,
      quantile_type = as.integer(quantile_type)
    ),
    class = "monthly_additive_qdm_fit"
  )
}

apply_monthly_additive_qdm <- function(values, month, fit,
                                       scenario = c("historical", "hist-nat")) {
  scenario <- match.arg(scenario)
  values <- .qbc_as_numeric_matrix(values, "values")
  if (!inherits(fit, "monthly_additive_qdm_fit")) {
    stop("'fit' must be produced by fit_monthly_additive_qdm().",
         call. = FALSE)
  }
  if (ncol(values) != fit$n_native_cells) {
    stop("QDM application cells do not match the fitted native grid.",
         call. = FALSE)
  }
  month <- .qbc_validate_month_vector(month, nrow(values), "month")
  if (any(!fit$available_month[unique(month)])) {
    stop("Application includes a month without fitted QDM parameters.",
         call. = FALSE)
  }
  output <- matrix(NA_real_, nrow(values), ncol(values))
  for (m in unique(month)) {
    rows <- which(month == m)
    for (cell in seq_len(ncol(values))) {
      cell_fit <- structure(
        list(
          probs = fit$probs,
          era5_quantiles = fit$era5_quantiles[, cell, m],
          historical_quantiles = fit$historical_quantiles[, cell, m],
          hist_nat_quantiles = fit$hist_nat_quantiles[, cell, m],
          valid_fraction = fit$valid_fraction[, cell, m],
          min_valid_fraction = fit$min_valid_fraction,
          quantile_type = fit$quantile_type
        ),
        class = "additive_qdm_fit"
      )
      output[rows, cell] <- apply_additive_qdm(
        values[rows, cell], cell_fit, scenario = scenario
      )
    }
  }
  output
}

monthly_climatology <- function(values, month, min_valid_fraction = 0.8) {
  values <- .qbc_as_numeric_matrix(values, "values")
  month <- .qbc_validate_month_vector(month, nrow(values), "month")
  if (!is.numeric(min_valid_fraction) || length(min_valid_fraction) != 1L ||
      !is.finite(min_valid_fraction) || min_valid_fraction <= 0 ||
      min_valid_fraction > 1) {
    stop("'min_valid_fraction' must be in (0, 1].", call. = FALSE)
  }
  output <- matrix(NA_real_, 12L, ncol(values))
  for (m in unique(month)) {
    rows <- which(month == m)
    coverage <- colMeans(is.finite(values[rows, , drop = FALSE]))
    bad <- coverage < min_valid_fraction
    if (any(bad)) {
      stop("Monthly climatology coverage below threshold for month ", m,
           " in ", sum(bad), " cells.", call. = FALSE)
    }
    output[m, ] <- colMeans(values[rows, , drop = FALSE], na.rm = TRUE)
  }
  output
}

downscale_bcsd <- function(bias_adjusted_native, scenario_month,
                           era5_fine, era5_month,
                           native_to_target_weights,
                           target_to_native_weights,
                           target_native_membership,
                           enforce_native_mean = TRUE,
                           min_valid_fraction = 0.8,
                           closure_tolerance = 1e-10) {
  bias_adjusted_native <- .qbc_as_numeric_matrix(
    bias_adjusted_native, "bias_adjusted_native"
  )
  era5_fine <- .qbc_as_numeric_matrix(era5_fine, "era5_fine")
  scenario_month <- .qbc_validate_month_vector(
    scenario_month, nrow(bias_adjusted_native), "scenario_month"
  )
  era5_month <- .qbc_validate_month_vector(
    era5_month, nrow(era5_fine), "era5_month"
  )
  native_to_target_weights <- .qbc_validate_weights(
    native_to_target_weights, ncol(bias_adjusted_native),
    "native_to_target_weights"
  )
  if (nrow(native_to_target_weights) != ncol(era5_fine)) {
    stop("Native-to-target destinations must match ERA5 fine cells.",
         call. = FALSE)
  }
  target_to_native_weights <- .qbc_validate_weights(
    target_to_native_weights, ncol(era5_fine),
    "target_to_native_weights"
  )
  if (nrow(target_to_native_weights) != ncol(bias_adjusted_native)) {
    stop("Target-to-native destinations must match native cells.",
         call. = FALSE)
  }

  era5_native <- apply_spatial_weights(
    era5_fine, target_to_native_weights,
    min_weight_coverage = min_valid_fraction
  )
  fine_climatology <- monthly_climatology(
    era5_fine, era5_month, min_valid_fraction
  )
  native_climatology <- monthly_climatology(
    era5_native, era5_month, min_valid_fraction
  )
  missing_months <- unique(scenario_month)[
    !unique(scenario_month) %in% unique(era5_month)
  ]
  if (length(missing_months)) {
    stop("ERA5 reference lacks scenario months: ",
         paste(missing_months, collapse = ", "), call. = FALSE)
  }
  native_anomaly <- bias_adjusted_native -
    native_climatology[scenario_month, , drop = FALSE]
  fine_anomaly <- apply_spatial_weights(
    native_anomaly, native_to_target_weights, min_weight_coverage = 1
  )
  constraint <- NULL
  if (isTRUE(enforce_native_mean)) {
    constraint <- enforce_native_mean_constraint(
      fine_values = fine_anomaly,
      native_values = native_anomaly,
      back_weights = target_to_native_weights,
      target_native_membership = target_native_membership,
      tolerance = closure_tolerance
    )
    fine_anomaly <- constraint$values
  }
  temperature <- as.matrix(
    fine_climatology[scenario_month, , drop = FALSE] + fine_anomaly
  )
  reaggregated <- apply_spatial_weights(
    temperature, target_to_native_weights, min_weight_coverage = 1
  )
  reaggregation_error <- reaggregated - bias_adjusted_native
  maximum_error <- max(abs(reaggregation_error), na.rm = TRUE)
  if (isTRUE(enforce_native_mean) &&
      maximum_error > closure_tolerance *
        max(1, max(abs(bias_adjusted_native), na.rm = TRUE))) {
    stop("BCSD daily temperature failed native-grid closure.",
         call. = FALSE)
  }
  list(
    temperature = temperature,
    anomaly = fine_anomaly,
    fine_monthly_climatology = fine_climatology,
    native_monthly_climatology = native_climatology,
    era5_native = era5_native,
    qc = list(
      reaggregation_error = reaggregation_error,
      daily_mean_reaggregation_error = rowMeans(reaggregation_error,
                                                 na.rm = TRUE),
      daily_maximum_absolute_reaggregation_error = apply(
        abs(reaggregation_error), 1L, max, na.rm = TRUE
      ),
      maximum_absolute_reaggregation_error = maximum_error,
      constraint = constraint
    )
  )
}

new_online_risk_accumulator <- function(n_cells, years,
                                        risk_function = NULL) {
  if (length(n_cells) != 1L || !is.finite(n_cells) || n_cells < 1L ||
      n_cells != as.integer(n_cells)) {
    stop("'n_cells' must be a positive integer.", call. = FALSE)
  }
  years <- sort(unique(as.integer(years)))
  if (!length(years) || any(!is.finite(years))) {
    stop("'years' must contain finite integer years.", call. = FALSE)
  }
  if (!is.null(risk_function) && !is.function(risk_function)) {
    stop("'risk_function' must be NULL or a function.", call. = FALSE)
  }
  dims <- c(length(years), as.integer(n_cells))
  structure(
    list(
      years = years,
      n_cells = as.integer(n_cells),
      n = matrix(0L, dims[1], dims[2]),
      sum_temperature = matrix(0, dims[1], dims[2]),
      sum_temperature_squared = matrix(0, dims[1], dims[2]),
      sum_err = matrix(0, dims[1], dims[2]),
      sum_af = matrix(0, dims[1], dims[2]),
      risk_function = risk_function,
      risk_available = !is.null(risk_function)
    ),
    class = "online_risk_accumulator"
  )
}

update_online_risk_accumulator <- function(state, temperature, year) {
  if (!inherits(state, "online_risk_accumulator")) {
    stop("'state' must be produced by new_online_risk_accumulator().",
         call. = FALSE)
  }
  temperature <- .qbc_as_numeric_matrix(temperature, "temperature")
  if (ncol(temperature) != state$n_cells || length(year) != nrow(temperature) ||
      any(!is.finite(year)) || any(year != as.integer(year))) {
    stop("Temperature dimensions or year labels do not match the accumulator.",
         call. = FALSE)
  }
  year <- as.integer(year)
  if (any(!year %in% state$years)) {
    stop("A chunk contains a year outside the accumulator contract.",
         call. = FALSE)
  }

  valid_temperature <- is.finite(temperature)
  err <- af <- matrix(NA_real_, nrow(temperature), ncol(temperature))
  if (state$risk_available) {
    rr <- state$risk_function(temperature, seq_len(state$n_cells))
    if (is.vector(rr) && length(rr) == length(temperature)) {
      rr <- matrix(rr, nrow(temperature), ncol(temperature))
    }
    if (!is.matrix(rr) || !all(dim(rr) == dim(temperature)) ||
        any(!is.finite(rr[valid_temperature])) ||
        any(rr[valid_temperature] <= 0)) {
      stop("risk_function must return a positive finite RR matrix aligned with temperature.",
           call. = FALSE)
    }
    err[valid_temperature] <- rr[valid_temperature] - 1
    af[valid_temperature] <- 1 - 1 / rr[valid_temperature]
  }

  for (y in unique(year)) {
    destination <- match(y, state$years)
    rows <- which(year == y)
    x <- temperature[rows, , drop = FALSE]
    valid <- is.finite(x)
    state$n[destination, ] <- state$n[destination, ] + colSums(valid)
    state$sum_temperature[destination, ] <-
      state$sum_temperature[destination, ] +
      colSums(replace(x, !valid, 0))
    state$sum_temperature_squared[destination, ] <-
      state$sum_temperature_squared[destination, ] +
      colSums(replace(x^2, !valid, 0))
    if (state$risk_available) {
      state$sum_err[destination, ] <- state$sum_err[destination, ] +
        colSums(replace(err[rows, , drop = FALSE], !valid, 0))
      state$sum_af[destination, ] <- state$sum_af[destination, ] +
        colSums(replace(af[rows, , drop = FALSE], !valid, 0))
    }
  }
  state
}

finalize_online_risk_accumulator <- function(state, baseline_deaths = NULL,
                                             closure_tolerance = 1e-10) {
  if (!inherits(state, "online_risk_accumulator")) {
    stop("'state' must be produced by new_online_risk_accumulator().",
         call. = FALSE)
  }
  n <- state$n
  mean_temperature <- state$sum_temperature / n
  annual_variance <- state$sum_temperature_squared / n - mean_temperature^2
  annual_variance <- pmax(annual_variance, 0)
  mean_temperature[n <= 0] <- NA_real_
  annual_variance[n <= 0] <- NA_real_
  mean_err <- mean_af <- matrix(NA_real_, nrow(n), ncol(n))
  if (state$risk_available) {
    mean_err <- state$sum_err / n
    mean_af <- state$sum_af / n
    mean_err[n <= 0] <- NA_real_
    mean_af[n <= 0] <- NA_real_
  }

  attributable_deaths <- matrix(NA_real_, nrow(n), ncol(n))
  if (!is.null(baseline_deaths)) {
    baseline_deaths <- .qbc_as_numeric_matrix(baseline_deaths,
                                               "baseline_deaths")
    if (!all(dim(baseline_deaths) == dim(n)) ||
        any(!is.finite(baseline_deaths)) || any(baseline_deaths < 0)) {
      stop("Baseline deaths must be a finite non-negative year-by-cell matrix.",
           call. = FALSE)
    }
    if (!state$risk_available) {
      stop("Attributable deaths require a risk function.", call. = FALSE)
    }
    attributable_deaths <- baseline_deaths * mean_af
  }

  annual <- expand.grid(
    year = state$years,
    cell = seq_len(state$n_cells),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  annual$n_valid_days <- as.vector(n)
  annual$mean_temperature <- as.vector(mean_temperature)
  annual$within_year_variance <- as.vector(annual_variance)
  annual$mean_err <- as.vector(mean_err)
  annual$mean_af <- as.vector(mean_af)
  annual$attributable_deaths <- as.vector(attributable_deaths)

  total_n <- colSums(n)
  total_sum <- colSums(state$sum_temperature)
  total_sum_squared <- colSums(state$sum_temperature_squared)
  period_mean <- total_sum / total_n
  total_variance <- total_sum_squared / total_n - period_mean^2
  total_variance <- pmax(total_variance, 0)
  within <- between <- rep(NA_real_, state$n_cells)
  for (cell in seq_len(state$n_cells)) {
    valid_year <- n[, cell] > 0
    if (!any(valid_year)) next
    shares <- n[valid_year, cell] / total_n[cell]
    within[cell] <- sum(shares * annual_variance[valid_year, cell])
    between[cell] <- sum(
      shares * (mean_temperature[valid_year, cell] - period_mean[cell])^2
    )
  }
  closure_error <- total_variance - within - between
  valid_closure <- is.finite(closure_error)
  if (any(abs(closure_error[valid_closure]) >
          closure_tolerance * pmax(1, abs(total_variance[valid_closure])))) {
    stop("Online total-variance decomposition failed closure.",
         call. = FALSE)
  }
  period <- data.frame(
    cell = seq_len(state$n_cells),
    n_valid_days = total_n,
    mean_temperature = period_mean,
    total_variance = total_variance,
    within_year_variance = within,
    between_year_variance = between,
    variance_closure_error = closure_error,
    mean_err = if (state$risk_available) colSums(state$sum_err) / total_n else NA_real_,
    mean_af = if (state$risk_available) colSums(state$sum_af) / total_n else NA_real_,
    attributable_deaths = if (!is.null(baseline_deaths)) {
      colSums(attributable_deaths)
    } else NA_real_,
    stringsAsFactors = FALSE
  )
  period$mean_temperature[total_n <= 0] <- NA_real_
  period$total_variance[total_n <= 0] <- NA_real_
  period$mean_err[total_n <= 0] <- NA_real_
  period$mean_af[total_n <= 0] <- NA_real_
  list(annual = annual, period = period, state = state)
}

.qbc_column_quantile <- function(x, probability) {
  apply(x, 2L, function(v) {
    v <- v[is.finite(v)]
    if (!length(v)) return(NA_real_)
    unname(stats::quantile(v, probability, type = 8L, names = FALSE))
  })
}

.qbc_column_sd <- function(x) {
  apply(x, 2L, function(v) {
    v <- v[is.finite(v)]
    if (length(v) < 2L) return(NA_real_)
    stats::sd(v)
  })
}

summarize_native_distribution_qc <- function(era5_native, historical_raw,
                                             historical_corrected) {
  era5_native <- .qbc_as_numeric_matrix(era5_native, "era5_native")
  historical_raw <- .qbc_as_numeric_matrix(historical_raw,
                                            "historical_raw")
  historical_corrected <- .qbc_as_numeric_matrix(
    historical_corrected, "historical_corrected"
  )
  if (ncol(era5_native) != ncol(historical_raw) ||
      ncol(era5_native) != ncol(historical_corrected)) {
    stop("Distribution-QC inputs must share native cells.", call. = FALSE)
  }
  era5_mean <- colMeans(era5_native, na.rm = TRUE)
  raw_mean <- colMeans(historical_raw, na.rm = TRUE)
  corrected_mean <- colMeans(historical_corrected, na.rm = TRUE)
  era5_sd <- .qbc_column_sd(era5_native)
  raw_sd <- .qbc_column_sd(historical_raw)
  corrected_sd <- .qbc_column_sd(historical_corrected)
  data.frame(
    native_cell = seq_len(ncol(era5_native)),
    era5_mean = era5_mean,
    historical_raw_mean = raw_mean,
    historical_corrected_mean = corrected_mean,
    raw_mean_bias = raw_mean - era5_mean,
    corrected_mean_bias = corrected_mean - era5_mean,
    era5_sd = era5_sd,
    historical_raw_sd = raw_sd,
    historical_corrected_sd = corrected_sd,
    raw_sd_relative_bias = (raw_sd - era5_sd) / era5_sd,
    corrected_sd_relative_bias = (corrected_sd - era5_sd) / era5_sd,
    raw_p05_bias = .qbc_column_quantile(historical_raw, 0.05) -
      .qbc_column_quantile(era5_native, 0.05),
    corrected_p05_bias = .qbc_column_quantile(historical_corrected, 0.05) -
      .qbc_column_quantile(era5_native, 0.05),
    raw_p95_bias = .qbc_column_quantile(historical_raw, 0.95) -
      .qbc_column_quantile(era5_native, 0.95),
    corrected_p95_bias = .qbc_column_quantile(historical_corrected, 0.95) -
      .qbc_column_quantile(era5_native, 0.95),
    stringsAsFactors = FALSE
  )
}

summarize_forcing_signal_qc <- function(historical_raw, hist_nat_raw,
                                        historical_corrected,
                                        hist_nat_corrected,
                                        zero_tolerance = 0.05) {
  inputs <- lapply(
    list(historical_raw, hist_nat_raw, historical_corrected,
         hist_nat_corrected),
    .qbc_as_numeric_matrix, name = "forcing_signal_input"
  )
  n_cells <- unique(vapply(inputs, ncol, integer(1)))
  if (length(n_cells) != 1L) {
    stop("Forcing-signal inputs must share native cells.", call. = FALSE)
  }
  raw_delta <- colMeans(inputs[[1L]], na.rm = TRUE) -
    colMeans(inputs[[2L]], na.rm = TRUE)
  corrected_delta <- colMeans(inputs[[3L]], na.rm = TRUE) -
    colMeans(inputs[[4L]], na.rm = TRUE)
  algebraic_sign_change <- abs(raw_delta) > 1e-10 &
    abs(corrected_delta) > 1e-10 &
    sign(raw_delta) != sign(corrected_delta)
  baseline_eligible <- abs(raw_delta) >= zero_tolerance
  corrected_non_negligible <- abs(corrected_delta) >= zero_tolerance
  sign_flip <- baseline_eligible & corrected_non_negligible &
    sign(raw_delta) != sign(corrected_delta)
  attenuated_to_negligible <- baseline_eligible & !corrected_non_negligible
  denominator <- sum(baseline_eligible)
  list(
    raw_mean_delta = raw_delta,
    corrected_mean_delta = corrected_delta,
    minimum_signal_c = zero_tolerance,
    algebraic_sign_change = algebraic_sign_change,
    algebraic_sign_change_fraction = mean(algebraic_sign_change),
    baseline_eligible = baseline_eligible,
    attenuated_to_negligible = attenuated_to_negligible,
    sign_flip = sign_flip,
    n_sign_flips = sum(sign_flip),
    n_baseline_eligible = denominator,
    sign_flip_fraction = if (denominator) {
      sum(sign_flip) / denominator
    } else NA_real_,
    attenuated_fraction = if (denominator) {
      sum(attenuated_to_negligible) / denominator
    } else NA_real_
  )
}

summarize_fine_variance_qc <- function(era5_fine, historical_downscaled) {
  era5_fine <- .qbc_as_numeric_matrix(era5_fine, "era5_fine")
  historical_downscaled <- .qbc_as_numeric_matrix(
    historical_downscaled, "historical_downscaled"
  )
  if (ncol(era5_fine) != ncol(historical_downscaled)) {
    stop("Fine-grid variance-QC inputs must share target cells.",
         call. = FALSE)
  }
  era5_sd <- .qbc_column_sd(era5_fine)
  downscaled_sd <- .qbc_column_sd(historical_downscaled)
  data.frame(
    target_cell = seq_len(ncol(era5_fine)),
    era5_sd = era5_sd,
    historical_downscaled_sd = downscaled_sd,
    sd_relative_bias = (downscaled_sd - era5_sd) / era5_sd,
    stringsAsFactors = FALSE
  )
}

summarize_qdm_tail_extrapolation <- function(
    values, month, fit, scenario = c("historical", "hist-nat")) {
  scenario <- match.arg(scenario)
  values <- .qbc_as_numeric_matrix(values, "values")
  month <- .qbc_validate_month_vector(month, nrow(values), "month")
  if (!inherits(fit, "monthly_additive_qdm_fit") ||
      ncol(values) != fit$n_native_cells) {
    stop("Tail-QC inputs do not match monthly QDM parameters.",
         call. = FALSE)
  }
  source_quantiles <- if (scenario == "historical") {
    fit$historical_quantiles
  } else fit$hist_nat_quantiles
  records <- vector("list", length(unique(month)) * ncol(values))
  cursor <- 1L
  for (m in sort(unique(month))) {
    rows <- which(month == m)
    for (cell in seq_len(ncol(values))) {
      x <- values[rows, cell]
      x <- x[is.finite(x)]
      lower <- source_quantiles[1L, cell, m]
      upper <- source_quantiles[dim(source_quantiles)[1L], cell, m]
      n_lower <- sum(x < lower)
      n_upper <- sum(x > upper)
      records[[cursor]] <- data.frame(
        scenario = scenario,
        month = m,
        native_cell = cell,
        n_valid = length(x),
        lower_endpoint = lower,
        upper_endpoint = upper,
        n_below_endpoint = n_lower,
        n_above_endpoint = n_upper,
        extrapolated_fraction = if (length(x)) {
          (n_lower + n_upper) / length(x)
        } else NA_real_,
        stringsAsFactors = FALSE
      )
      cursor <- cursor + 1L
    }
  }
  do.call(rbind, records)
}

run_native_grid_qdm_bcsd <- function(
    era5_fine, era5_month, era5_year,
    historical_native, historical_month, historical_year,
    hist_nat_native, hist_nat_month, hist_nat_year,
    native_to_target_weights, target_to_native_weights,
    target_native_membership,
    probs = seq(0.001, 0.999, length.out = 101L),
    min_valid_fraction = 0.8,
    risk_function = NULL,
    baseline_deaths_historical = NULL,
    baseline_deaths_hist_nat = NULL,
    enforce_native_mean = TRUE,
    maximum_sign_flip_fraction = 0.10,
    minimum_forcing_signal_c = 0.05,
    closure_tolerance = 1e-10,
    retain_daily = FALSE) {
  era5_fine <- .qbc_as_numeric_matrix(era5_fine, "era5_fine")
  historical_native <- .qbc_as_numeric_matrix(
    historical_native, "historical_native"
  )
  hist_nat_native <- .qbc_as_numeric_matrix(hist_nat_native,
                                             "hist_nat_native")
  era5_year <- as.integer(era5_year)
  historical_year <- as.integer(historical_year)
  hist_nat_year <- as.integer(hist_nat_year)
  if (length(era5_year) != nrow(era5_fine) ||
      length(historical_year) != nrow(historical_native) ||
      length(hist_nat_year) != nrow(hist_nat_native) ||
      any(!is.finite(c(era5_year, historical_year, hist_nat_year)))) {
    stop("Each temperature row requires a finite year label.",
         call. = FALSE)
  }
  if (!is.numeric(maximum_sign_flip_fraction) ||
      length(maximum_sign_flip_fraction) != 1L ||
      !is.finite(maximum_sign_flip_fraction) ||
      maximum_sign_flip_fraction < 0 || maximum_sign_flip_fraction > 1) {
    stop("'maximum_sign_flip_fraction' must be in [0, 1].",
         call. = FALSE)
  }
  if (!is.numeric(minimum_forcing_signal_c) ||
      length(minimum_forcing_signal_c) != 1L ||
      !is.finite(minimum_forcing_signal_c) ||
      minimum_forcing_signal_c < 0) {
    stop("'minimum_forcing_signal_c' must be one non-negative value.",
         call. = FALSE)
  }

  era5_native <- apply_spatial_weights(
    era5_fine, target_to_native_weights,
    min_weight_coverage = min_valid_fraction
  )
  qdm_fit <- fit_monthly_additive_qdm(
    era5_native = era5_native,
    era5_month = era5_month,
    historical_native = historical_native,
    historical_month = historical_month,
    hist_nat_native = hist_nat_native,
    hist_nat_month = hist_nat_month,
    probs = probs,
    min_valid_fraction = min_valid_fraction
  )
  historical_adjusted <- apply_monthly_additive_qdm(
    historical_native, historical_month, qdm_fit,
    scenario = "historical"
  )
  hist_nat_adjusted <- apply_monthly_additive_qdm(
    hist_nat_native, hist_nat_month, qdm_fit,
    scenario = "hist-nat"
  )
  historical_bcsd <- downscale_bcsd(
    historical_adjusted, historical_month,
    era5_fine, era5_month,
    native_to_target_weights, target_to_native_weights,
    target_native_membership,
    enforce_native_mean = enforce_native_mean,
    min_valid_fraction = min_valid_fraction,
    closure_tolerance = closure_tolerance
  )
  hist_nat_bcsd <- downscale_bcsd(
    hist_nat_adjusted, hist_nat_month,
    era5_fine, era5_month,
    native_to_target_weights, target_to_native_weights,
    target_native_membership,
    enforce_native_mean = enforce_native_mean,
    min_valid_fraction = min_valid_fraction,
    closure_tolerance = closure_tolerance
  )

  historical_state <- new_online_risk_accumulator(
    ncol(era5_fine), unique(historical_year), risk_function
  )
  historical_state <- update_online_risk_accumulator(
    historical_state, historical_bcsd$temperature, historical_year
  )
  hist_nat_state <- new_online_risk_accumulator(
    ncol(era5_fine), unique(hist_nat_year), risk_function
  )
  hist_nat_state <- update_online_risk_accumulator(
    hist_nat_state, hist_nat_bcsd$temperature, hist_nat_year
  )
  historical_summary <- finalize_online_risk_accumulator(
    historical_state, baseline_deaths_historical,
    closure_tolerance = closure_tolerance
  )
  hist_nat_summary <- finalize_online_risk_accumulator(
    hist_nat_state, baseline_deaths_hist_nat,
    closure_tolerance = closure_tolerance
  )

  native_distribution <- summarize_native_distribution_qc(
    era5_native, historical_native, historical_adjusted
  )
  forcing_signal <- summarize_forcing_signal_qc(
    historical_native, hist_nat_native,
    historical_adjusted, hist_nat_adjusted,
    zero_tolerance = minimum_forcing_signal_c
  )
  fine_variance <- summarize_fine_variance_qc(
    era5_fine, historical_bcsd$temperature
  )
  qdm_tail_extrapolation <- rbind(
    summarize_qdm_tail_extrapolation(
      historical_native, historical_month, qdm_fit, "historical"
    ),
    summarize_qdm_tail_extrapolation(
      hist_nat_native, hist_nat_month, qdm_fit, "hist-nat"
    )
  )
  stop_reasons <- character()
  if (!is.finite(forcing_signal$sign_flip_fraction)) {
    stop_reasons <- c(
      stop_reasons,
      sprintf(
        paste0("no baseline cells exceed the %.3f C minimum forcing-signal ",
               "margin; sign preservation is not evaluable"),
        minimum_forcing_signal_c
      )
    )
  } else if (forcing_signal$sign_flip_fraction > maximum_sign_flip_fraction) {
    stop_reasons <- c(
      stop_reasons,
      sprintf("forcing-signal sign-flip fraction %.4f exceeds %.4f",
              forcing_signal$sign_flip_fraction,
              maximum_sign_flip_fraction)
    )
  }
  if (historical_bcsd$qc$maximum_absolute_reaggregation_error >
      closure_tolerance ||
      hist_nat_bcsd$qc$maximum_absolute_reaggregation_error >
        closure_tolerance) {
    stop_reasons <- c(stop_reasons,
                      "BCSD native-grid reaggregation closure failed")
  }

  historical_output <- list(summary = historical_summary)
  hist_nat_output <- list(summary = hist_nat_summary)
  if (isTRUE(retain_daily)) {
    historical_output$daily_native_adjusted <- historical_adjusted
    historical_output$daily_temperature <- historical_bcsd$temperature
    hist_nat_output$daily_native_adjusted <- hist_nat_adjusted
    hist_nat_output$daily_temperature <- hist_nat_bcsd$temperature
  }
  list(
    status = if (length(stop_reasons)) "STOP" else "PASS",
    stop_reasons = stop_reasons,
    qdm_fit = qdm_fit,
    historical = historical_output,
    hist_nat = hist_nat_output,
    qc = list(
      native_distribution = native_distribution,
      forcing_signal = forcing_signal,
      fine_variance = fine_variance,
      qdm_tail_extrapolation = qdm_tail_extrapolation,
      historical_reaggregation = historical_bcsd$qc,
      hist_nat_reaggregation = hist_nat_bcsd$qc
    )
  )
}

evaluate_sop_qc <- function(
    result,
    thresholds = list(
      median_absolute_mean_bias_c = 0.5,
      median_absolute_sd_relative_bias = 0.15,
      median_absolute_tail_bias_c = 1.0,
      maximum_reaggregation_error_c = 0.05,
      maximum_forcing_sign_flip_fraction = 0.10,
      fine_variance_gate_absolute_relative_bias = 0.15
    )) {
  required <- c(
    "median_absolute_mean_bias_c",
    "median_absolute_sd_relative_bias",
    "median_absolute_tail_bias_c",
    "maximum_reaggregation_error_c",
    "maximum_forcing_sign_flip_fraction",
    "fine_variance_gate_absolute_relative_bias"
  )
  if (!all(required %in% names(thresholds))) {
    stop("SOP QC thresholds are incomplete.", call. = FALSE)
  }
  values <- unlist(thresholds[required], use.names = FALSE)
  if (any(!is.finite(values)) || any(values < 0)) {
    stop("SOP QC thresholds must be finite and non-negative.",
         call. = FALSE)
  }
  q <- result$qc
  finite_median <- function(x) {
    x <- x[is.finite(x)]
    if (!length(x)) return(Inf)
    stats::median(x)
  }
  raw_mean <- finite_median(abs(q$native_distribution$raw_mean_bias))
  corrected_mean <- finite_median(
    abs(q$native_distribution$corrected_mean_bias)
  )
  corrected_sd <- finite_median(
    abs(q$native_distribution$corrected_sd_relative_bias)
  )
  corrected_tail <- max(
    finite_median(abs(q$native_distribution$corrected_p05_bias)),
    finite_median(abs(q$native_distribution$corrected_p95_bias))
  )
  reaggregation <- max(
    q$historical_reaggregation$maximum_absolute_reaggregation_error,
    q$hist_nat_reaggregation$maximum_absolute_reaggregation_error
  )
  sign_flips <- q$forcing_signal$sign_flip_fraction
  fine_variance <- finite_median(abs(q$fine_variance$sd_relative_bias))

  checks <- data.frame(
    metric = c(
      "historical_mean_bias_improved",
      "median_absolute_corrected_mean_bias_c",
      "median_absolute_corrected_sd_relative_bias",
      "median_absolute_corrected_p05_p95_bias_c",
      "maximum_native_reaggregation_error_c",
      "forcing_signal_sign_flip_fraction"
    ),
    value = c(
      as.numeric(corrected_mean <= raw_mean), corrected_mean, corrected_sd,
      corrected_tail, reaggregation, sign_flips
    ),
    threshold = c(
      1, thresholds$median_absolute_mean_bias_c,
      thresholds$median_absolute_sd_relative_bias,
      thresholds$median_absolute_tail_bias_c,
      thresholds$maximum_reaggregation_error_c,
      thresholds$maximum_forcing_sign_flip_fraction
    ),
    comparator = c(">=", rep("<=", 5L)),
    stringsAsFactors = FALSE
  )
  checks$passed <- c(
    checks$value[1L] >= checks$threshold[1L],
    checks$value[-1L] <= checks$threshold[-1L]
  )
  variance_scaling_required <- fine_variance >
    thresholds$fine_variance_gate_absolute_relative_bias
  variance_gate <- data.frame(
    metric = "median_absolute_fine_sd_relative_bias",
    value = fine_variance,
    threshold = thresholds$fine_variance_gate_absolute_relative_bias,
    comparator = "<=",
    passed = !variance_scaling_required,
    stringsAsFactors = FALSE
  )
  hard_stop <- !all(checks$passed) || identical(result$status, "STOP")
  list(
    status = if (hard_stop) "STOP" else if (variance_scaling_required) {
      "PASS_WITH_S4_REQUIRED"
    } else "PASS",
    hard_stop = hard_stop,
    variance_scaling_required = variance_scaling_required,
    checks = checks,
    variance_gate = variance_gate,
    thresholds = thresholds
  )
}
