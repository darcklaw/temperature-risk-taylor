command <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", command, value = TRUE)
if (!length(file_arg)) stop("Run this file with Rscript.", call. = FALSE)
package_root <- normalizePath(dirname(sub("^--file=", "", file_arg[1L])),
                              winslash = "/", mustWork = TRUE)
output_root <- file.path(package_root, "output")
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

source(file.path(package_root, "R", "01_surface_engine.R"))
source(file.path(package_root, "R", "02_temperature_preprocessing.R"))
source(file.path(package_root, "R", "03_risk_estimands.R"))
source(file.path(package_root, "R", "04_plot_demo.R"))

surface_path <- file.path(package_root, "data", "surfaces",
                          "four_complete_surfaces.csv.gz")
bundle <- load_four_surfaces(surface_path)
preprocessed <- run_temperature_preprocessing(package_root)
metrics <- calculate_scenario_metrics(
  bundle, preprocessed$temperature, preprocessed$cells
)
contrast <- calculate_historical_minus_hist_nat(metrics)

write.csv(preprocessed$temperature,
          file.path(output_root, "bias_corrected_downscaled_temperature.csv"),
          row.names = FALSE)
write.csv(preprocessed$cells,
          file.path(output_root, "example_cell_metadata.csv"), row.names = FALSE)
write.csv(preprocessed$qa,
          file.path(output_root, "qdm_bcsd_qa.csv"), row.names = FALSE)
write.csv(metrics, file.path(output_root, "risk_by_surface_and_scenario.csv"),
          row.names = FALSE)
write.csv(contrast, file.path(output_root,
                              "historical_minus_hist_nat_contrasts.csv"),
          row.names = FALSE)
plot_data <- plot_demo_output(bundle, contrast, output_root)
write.csv(plot_data$curves,
          file.path(output_root, "minimal_workflow_demo_panel_A_source.csv"),
          row.names = FALSE)
write.csv(data.frame(component = names(plot_data$bars),
                     contrast_pct = as.numeric(plot_data$bars)),
          file.path(output_root, "minimal_workflow_demo_panel_B_source.csv"),
          row.names = FALSE)
capture.output(sessionInfo(), file = file.path(output_root, "sessionInfo.txt"))

surface_counts <- vapply(bundle$models, function(x) length(x$log_rr), integer(1))
checks <- data.frame(
  check = c("four_surface_models_present", "all_surface_grids_complete",
            "temperature_preprocessing_checks_pass", "all_metrics_finite",
            "all_expected_outputs_created"),
  pass = c(
    identical(names(bundle$models), required_surface_models),
    length(unique(surface_counts)) == 1L && all(surface_counts > 0),
    all(preprocessed$qa$pass),
    all(is.finite(unlist(metrics[-c(1, 2)]))) &&
      all(is.finite(unlist(contrast[-1]))),
    all(file.exists(file.path(output_root, c(
      "qdm_bcsd_qa.csv", "risk_by_surface_and_scenario.csv",
      "historical_minus_hist_nat_contrasts.csv",
      "minimal_workflow_demo.pdf", "minimal_workflow_demo.png"
    ))))
  ),
  stringsAsFactors = FALSE
)
write.csv(checks, file.path(output_root, "run_checks.csv"), row.names = FALSE)
if (!all(checks$pass)) stop("One or more reproducibility checks failed.")
cat("Minimal workflow complete. Outputs written to:\n", output_root, "\n",
    sep = "")
