required_surface_models <- c(
  "Model 1.1 (MCC)", "Model 1.2 (LA)", "Model 2", "Model 3"
)

load_four_surfaces <- function(path) {
  if (!file.exists(path)) stop("Surface file not found: ", path, call. = FALSE)
  surface <- read.csv(gzfile(path), stringsAsFactors = FALSE)
  required <- c(
    "model", "ave_temp", "temp", "mmt", "log_rr", "rr",
    "log_rr_low", "log_rr_high", "rr_low", "rr_high"
  )
  missing <- setdiff(required, names(surface))
  if (length(missing)) {
    stop("Surface file is missing columns: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  if (!setequal(unique(surface$model), required_surface_models)) {
    stop("Surface file must contain exactly four frozen models.", call. = FALSE)
  }
  climate_grid <- sort(unique(surface$ave_temp))
  temperature_grid <- sort(unique(surface$temp))
  expected_n <- length(climate_grid) * length(temperature_grid)
  model_objects <- setNames(vector("list", length(required_surface_models)),
                            required_surface_models)
  for (model in required_surface_models) {
    item <- surface[surface$model == model, ]
    if (nrow(item) != expected_n || anyDuplicated(item[c("ave_temp", "temp")])) {
      stop("Incomplete or duplicated grid for ", model, call. = FALSE)
    }
    climate_index <- match(item$ave_temp, climate_grid)
    temperature_index <- match(item$temp, temperature_grid)
    log_rr <- matrix(NA_real_, length(climate_grid), length(temperature_grid))
    log_rr_low <- log_rr_high <- log_rr
    log_rr[cbind(climate_index, temperature_index)] <- item$log_rr
    log_rr_low[cbind(climate_index, temperature_index)] <- item$log_rr_low
    log_rr_high[cbind(climate_index, temperature_index)] <- item$log_rr_high
    if (any(!is.finite(log_rr)) || any(!is.finite(log_rr_low)) ||
        any(!is.finite(log_rr_high))) {
      stop("Non-finite point estimate or interval values for ", model)
    }
    if (any(log_rr_low > log_rr_high) || any(item$rr_low > item$rr_high)) {
      stop("Reversed interval bounds for ", model, call. = FALSE)
    }
    if (!isTRUE(all.equal(exp(log_rr_low), matrix(
      item$rr_low[order(climate_index, temperature_index)],
      nrow = length(climate_grid), byrow = TRUE
    ), tolerance = 1e-7)) || !isTRUE(all.equal(exp(log_rr_high), matrix(
      item$rr_high[order(climate_index, temperature_index)],
      nrow = length(climate_grid), byrow = TRUE
    ), tolerance = 1e-7))) {
      stop("Log- and RR-scale interval bounds disagree for ", model,
           call. = FALSE)
    }
    mmt <- tapply(item$mmt, item$ave_temp, function(x) unique(x)[1L])
    model_objects[[model]] <- list(
      log_rr = log_rr,
      log_rr_low = log_rr_low,
      log_rr_high = log_rr_high,
      mmt = as.numeric(mmt[as.character(climate_grid)])
    )
  }
  structure(list(
    climate_grid = climate_grid,
    temperature_grid = temperature_grid,
    models = model_objects
  ), class = "four_surface_bundle")
}

.grid_bracket <- function(x, grid) {
  bounded <- pmin(max(grid), pmax(min(grid), x))
  left <- findInterval(bounded, grid, all.inside = TRUE)
  left <- pmin(left, length(grid) - 1L)
  right <- left + 1L
  weight <- (bounded - grid[left]) / (grid[right] - grid[left])
  list(left = left, right = right, weight = weight, bounded = bounded)
}

.evaluate_surface_matrix <- function(bundle, model, temperature,
                                     long_term_mean, matrix_name) {
  if (!inherits(bundle, "four_surface_bundle")) stop("Invalid surface bundle.")
  if (!model %in% names(bundle$models)) stop("Unknown model: ", model)
  if (length(long_term_mean) == 1L) {
    long_term_mean <- rep(long_term_mean, length(temperature))
  }
  if (length(temperature) != length(long_term_mean) ||
      any(!is.finite(temperature)) || any(!is.finite(long_term_mean))) {
    stop("Temperature and long-term mean must be finite, compatible vectors.")
  }
  cb <- .grid_bracket(long_term_mean, bundle$climate_grid)
  tb <- .grid_bracket(temperature, bundle$temperature_grid)
  z <- bundle$models[[model]][[matrix_name]]
  z00 <- z[cbind(cb$left, tb$left)]
  z01 <- z[cbind(cb$left, tb$right)]
  z10 <- z[cbind(cb$right, tb$left)]
  z11 <- z[cbind(cb$right, tb$right)]
  low <- z00 * (1 - tb$weight) + z01 * tb$weight
  high <- z10 * (1 - tb$weight) + z11 * tb$weight
  value <- low * (1 - cb$weight) + high * cb$weight
  attr(value, "clamped_temperature") <- temperature != tb$bounded
  attr(value, "clamped_climate") <- long_term_mean != cb$bounded
  value
}

evaluate_surface_logrr <- function(bundle, model, temperature,
                                   long_term_mean) {
  .evaluate_surface_matrix(
    bundle, model, temperature, long_term_mean, "log_rr"
  )
}

evaluate_surface_rr <- function(bundle, model, temperature, long_term_mean) {
  exp(evaluate_surface_logrr(bundle, model, temperature, long_term_mean))
}

evaluate_surface_interval <- function(bundle, model, temperature,
                                      long_term_mean) {
  point <- evaluate_surface_logrr(
    bundle, model, temperature, long_term_mean
  )
  lower <- .evaluate_surface_matrix(
    bundle, model, temperature, long_term_mean, "log_rr_low"
  )
  upper <- .evaluate_surface_matrix(
    bundle, model, temperature, long_term_mean, "log_rr_high"
  )
  data.frame(
    rr = exp(point), rr_low = exp(lower), rr_high = exp(upper),
    stringsAsFactors = FALSE
  )
}

surface_curve <- function(bundle, model, long_term_mean) {
  temperature <- bundle$temperature_grid
  interval <- evaluate_surface_interval(
    bundle, model, temperature, long_term_mean
  )
  data.frame(
    model = model,
    long_term_mean = long_term_mean,
    temperature = temperature,
    interval,
    stringsAsFactors = FALSE
  )
}
