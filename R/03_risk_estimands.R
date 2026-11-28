weighted_mean_safe <- function(x, w) {
  valid <- is.finite(x) & is.finite(w) & w > 0
  if (!any(valid)) return(NA_real_)
  sum(x[valid] * w[valid]) / sum(w[valid])
}

finite_second_derivative <- function(bundle, model, temperature,
                                     long_term_mean, step = 0.2) {
  centre <- evaluate_surface_rr(bundle, model, temperature, long_term_mean) - 1
  low <- evaluate_surface_rr(bundle, model, temperature - step,
                             long_term_mean) - 1
  high <- evaluate_surface_rr(bundle, model, temperature + step,
                              long_term_mean) - 1
  (high - 2 * centre + low) / step^2
}

calculate_scenario_metrics <- function(bundle, temperature, cells) {
  merged <- merge(temperature, cells, by = "cell_id", all.x = TRUE,
                  sort = FALSE)
  if (anyNA(merged$population) || anyNA(merged$long_term_mean_c)) {
    stop("Cell metadata did not merge completely.")
  }
  output <- list()
  position <- 1L
  for (model in required_surface_models) {
    for (scenario in unique(merged$scenario)) {
      x <- merged[merged$scenario == scenario, ]
      rr <- evaluate_surface_rr(bundle, model, x$temperature_c,
                                x$long_term_mean_c)
      full_err <- 100 * weighted_mean_safe(rr - 1, x$population)
      af <- 100 * weighted_mean_safe(1 - 1 / rr, x$population)

      by_cell <- split(x, x$cell_id)
      cell_terms <- lapply(by_cell, function(cell) {
        mean_temperature <- mean(cell$temperature_c)
        variance <- mean((cell$temperature_c - mean_temperature)^2)
        mean_state <- evaluate_surface_rr(
          bundle, model, mean_temperature, cell$long_term_mean_c[1L]
        ) - 1
        curvature <- finite_second_derivative(
          bundle, model, mean_temperature, cell$long_term_mean_c[1L]
        )
        data.frame(
          cell_id = cell$cell_id[1L], population = cell$population[1L],
          mean_state = mean_state,
          second_order = 0.5 * curvature * variance,
          stringsAsFactors = FALSE
        )
      })
      cell_terms <- do.call(rbind, cell_terms)
      thermal_state <- 100 * weighted_mean_safe(cell_terms$mean_state,
                                                 cell_terms$population)
      thermal_variability <- 100 * weighted_mean_safe(
        cell_terms$second_order, cell_terms$population
      )
      taylor_subtotal <- thermal_state + thermal_variability
      output[[position]] <- data.frame(
        model = model, scenario = scenario,
        full_err_pct = full_err, af_pct = af,
        thermal_state_pct = thermal_state,
        thermal_variability_pct = thermal_variability,
        taylor_subtotal_pct = taylor_subtotal,
        signed_residual_pct = full_err - taylor_subtotal,
        stringsAsFactors = FALSE
      )
      position <- position + 1L
    }
  }
  do.call(rbind, output)
}

calculate_historical_minus_hist_nat <- function(metrics) {
  historical <- metrics[metrics$scenario == "Historical", ]
  hist_nat <- metrics[metrics$scenario == "Hist-Nat", ]
  paired <- merge(historical, hist_nat, by = "model",
                  suffixes = c("_historical", "_hist_nat"))
  numeric_stems <- c("full_err_pct", "af_pct", "thermal_state_pct",
                     "thermal_variability_pct", "taylor_subtotal_pct",
                     "signed_residual_pct")
  output <- data.frame(model = paired$model, stringsAsFactors = FALSE)
  for (stem in numeric_stems) {
    output[[paste0(stem, "_contrast")]] <-
      paired[[paste0(stem, "_historical")]] -
      paired[[paste0(stem, "_hist_nat")]]
  }
  output
}
