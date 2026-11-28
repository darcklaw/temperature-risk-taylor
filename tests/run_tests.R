command <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", command, value = TRUE)
test_root <- normalizePath(dirname(sub("^--file=", "", file_arg[1L])),
                           winslash = "/", mustWork = TRUE)
package_root <- dirname(test_root)
source(file.path(package_root, "R", "01_surface_engine.R"))
bundle <- load_four_surfaces(file.path(
  package_root, "data", "surfaces", "four_complete_surfaces.csv.gz"
))
stopifnot(identical(names(bundle$models), required_surface_models))
stopifnot(length(bundle$climate_grid) == 126L)
stopifnot(length(bundle$temperature_grid) == 301L)
for (model in required_surface_models) {
  rr <- evaluate_surface_rr(bundle, model, c(10, 20, 30), c(10, 20, 30))
  stopifnot(length(rr) == 3L, all(is.finite(rr)), all(rr > 0))
  interval <- evaluate_surface_interval(
    bundle, model, c(10, 20, 30), c(10, 20, 30)
  )
  stopifnot(
    identical(names(interval), c("rr", "rr_low", "rr_high")),
    nrow(interval) == 3L,
    all(is.finite(as.matrix(interval))),
    all(interval$rr_low <= interval$rr_high)
  )
  object <- bundle$models[[model]]
  stopifnot(
    all(dim(object$log_rr_low) == c(126L, 301L)),
    all(dim(object$log_rr_high) == c(126L, 301L)),
    all(object$log_rr_low <= object$log_rr_high)
  )
}
source(file.path(package_root, "R", "02_temperature_preprocessing.R"))
x <- run_temperature_preprocessing(package_root)
stopifnot(all(x$qa$pass), nrow(x$temperature) > 0L)
cat("All tests passed.\n")
