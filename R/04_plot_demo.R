plot_demo_output <- function(bundle, contrast, output_root) {
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  colours <- c(
    "Model 1.1 (MCC)" = "#4C78A8", "Model 1.2 (LA)" = "#3A8D8D",
    "Model 2" = "#D18B32", "Model 3" = "#76559A"
  )
  component_colours <- c(
    thermal_state = "#5F86A6", thermal_variability = "#C97970",
    taylor_subtotal = "#8A76A3", full_err = "#444A52"
  )
  curves <- do.call(rbind, lapply(required_surface_models, function(model) {
    surface_curve(bundle, model, long_term_mean = 20)
  }))
  curves <- curves[curves$temperature >= 0 & curves$temperature <= 38, ]
  model3 <- contrast[contrast$model == "Model 3", ]
  bars <- c(
    `Thermal-state` = model3$thermal_state_pct_contrast,
    `Thermal-variability` = model3$thermal_variability_pct_contrast,
    `Taylor subtotal` = model3$taylor_subtotal_pct_contrast,
    `Full nonlinear ERR` = model3$full_err_pct_contrast
  )

  draw <- function() {
    old <- par(no.readonly = TRUE)
    on.exit(par(old), add = TRUE)
    par(mfrow = c(2, 1), oma = c(0, 0, 0, 0), family = "sans", las = 1)
    par(mar = c(3.5, 4.4, 1.2, 0.8))
    plot(NA, xlim = range(curves$temperature),
         ylim = range(c(curves$rr_low, curves$rr_high)),
         xlab = "Daily mean temperature (degrees C)", ylab = "Relative risk",
         bty = "l", cex.axis = 0.8, cex.lab = 0.9)
    abline(h = 1, col = "#9097A1", lty = 2)
    for (model in required_surface_models) {
      x <- curves[curves$model == model, ]
      polygon(
        c(x$temperature, rev(x$temperature)),
        c(x$rr_low, rev(x$rr_high)),
        col = grDevices::adjustcolor(colours[[model]], alpha.f = 0.11),
        border = NA
      )
    }
    for (model in required_surface_models) {
      x <- curves[curves$model == model, ]
      lines(x$temperature, x$rr, col = colours[[model]], lwd = 2)
    }
    legend("topleft", legend = required_surface_models,
           col = colours[required_surface_models], lwd = 2, bty = "n",
           cex = 0.68)
    mtext("Shading: pointwise 95% interval", side = 3, adj = 1,
          line = 0.2, cex = 0.62, col = "#5F6670")
    mtext("A", side = 3, adj = 0, line = 0.1, font = 2, cex = 1.05)

    bar_colours <- unname(component_colours[c(
      "thermal_state", "thermal_variability", "taylor_subtotal", "full_err"
    )])
    x_lim <- range(c(0, bars))
    padding <- max(0.05, diff(x_lim) * 0.18)
    par(mar = c(3.8, 7.6, 1.2, 0.8))
    mids <- barplot(bars, col = bar_colours, border = NA, horiz = TRUE,
                    xlim = x_lim + c(-padding, padding),
                    xlab = "Historical - Hist-Nat (percentage points)",
                    las = 1, cex.names = 0.70, cex.axis = 0.8,
                    cex.lab = 0.9)
    abline(v = 0, col = "#626A73", lty = 2)
    text(bars, mids, labels = sprintf("%+.2f", bars),
         pos = ifelse(bars >= 0, 4, 2), cex = 0.72, col = "#33383E")
    mtext("B", side = 3, adj = 0, line = 0.1, font = 2, cex = 1.05)
  }

  grDevices::pdf(file.path(output_root, "minimal_workflow_demo.pdf"),
                 width = 180 / 25.4, height = 140 / 25.4,
                 family = "Helvetica", useDingbats = FALSE)
  draw()
  grDevices::dev.off()
  grDevices::png(file.path(output_root, "minimal_workflow_demo.png"),
                 width = 180 / 25.4, height = 140 / 25.4,
                 units = "in", res = 300, bg = "white", type = "cairo")
  draw()
  grDevices::dev.off()
  invisible(list(curves = curves, bars = bars))
}
