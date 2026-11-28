command <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", command, value = TRUE)
test_root <- normalizePath(dirname(sub("^--file=", "", file_arg[1L])),
                           winslash = "/", mustWork = TRUE)
package_root <- dirname(test_root)
output_root <- file.path(package_root, "output")
expected_root <- file.path(package_root, "expected_output")

files <- c(
  "qdm_bcsd_qa.csv",
  "risk_by_surface_and_scenario.csv",
  "historical_minus_hist_nat_contrasts.csv",
  "minimal_workflow_demo_panel_A_source.csv",
  "minimal_workflow_demo_panel_B_source.csv",
  "run_checks.csv"
)
for (file in files) {
  observed <- read.csv(file.path(output_root, file), stringsAsFactors = FALSE)
  expected <- read.csv(file.path(expected_root, file), stringsAsFactors = FALSE)
  if (!identical(names(observed), names(expected)) || nrow(observed) != nrow(expected)) {
    stop("Schema mismatch for ", file, call. = FALSE)
  }
  numeric <- vapply(observed, is.numeric, logical(1))
  if (any(numeric)) {
    difference <- abs(as.matrix(observed[numeric]) - as.matrix(expected[numeric]))
    if (max(difference, na.rm = TRUE) > 1e-10) {
      stop("Numeric mismatch for ", file, call. = FALSE)
    }
  }
  nonnumeric <- !numeric
  if (any(nonnumeric) && !identical(observed[nonnumeric], expected[nonnumeric])) {
    stop("Text or logical mismatch for ", file, call. = FALSE)
  }
}
cat("Current outputs match the frozen expected outputs.\n")
