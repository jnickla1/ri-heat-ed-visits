# SENS: SENSITIVITY VERSION of plot_combined_dlnm_vertical.R (Figure 1). Only called from
# SENS: ridoh_dlnm_shared_core1combined_sens.R via source(..., local = TRUE); it uses the objects of the
# SENS: private environment (never the global combined_models_one_knot / df_warm_season).
# Vertical four-panel combined DLNM summary figure.
#
# Required objects:
#   combined_models_one_knot
#   df_warm_season
#
# Optional: source ridoh_zip_crosswalk_palette_helper.R first. If its color
# helpers are unavailable, the identical palette is defined below.

library(data.table)

required_objects <- c("combined_models_one_knot", "df_warm_season")
missing_objects <- required_objects[!vapply(
  required_objects, function(n) exists(n, envir = sens_E), logical(1)   # SENS: private environment
)]
if (length(missing_objects)) {
  stop("Missing object(s): ", paste(missing_objects, collapse = ", "))
}

if (!exists("ridoh_outcome_colors")) {
  ridoh_outcome_colors <- c(
    all_cause = "#888888",
    renal = "#D18F00",
    intmed = "#D18F00",
    fluid = "#4C78A8",
    heat = "#B44E52"
  )
}

outcome_order <- c("all_cause", "intmed", "fluid", "heat")
outcome_labels <- c(
  all_cause = "All ED Visits",
  intmed = "Renal Diagnoses",
  fluid = "Fluid / Electrolyte Diagnoses",
  heat = "Explicit Heat-Related Diagnoses"
)
outcome_count_columns <- c(
  all_cause = "n_all_cause",
  intmed = "n_intmed",
  fluid = "n_fluid",
  heat = "n_heat"
)

# EDIT THESE VALUES TO CONTROL EACH PANEL. Use NULL for automatic limits.
# The heat panel is logarithmic; its limits must therefore be positive.
panel_y_limits <- list(
  all_cause = NULL,
  intmed = NULL,
  fluid = NULL,
  heat = NULL
)
panel_log_y <- c(
  all_cause = FALSE,
  intmed = FALSE,
  fluid = FALSE,
  heat = TRUE
)

# Restrict display to the empirically supported range through p99.
x_lower <- sens_from   # SENS: was 15
x_upper <- unname(quantile(df_warm_season$b0, .99, na.rm = TRUE))

missing_models <- setdiff(outcome_order, names(combined_models_one_knot))
missing_counts <- setdiff(
  unname(outcome_count_columns), names(df_warm_season)
)
if (length(missing_models)) {
  stop("Missing combined model(s): ", paste(missing_models, collapse = ", "))
}
if (length(missing_counts)) {
  stop("Missing outcome count column(s): ", paste(missing_counts, collapse = ", "))
}

# Convert RR=1 on the left axis to the observed seasonal mean number of
# statewide presentations/day on the right axis. This is a descriptive scale,
# not a second fitted outcome series.
seasonal_mean_daily <- setNames(vapply(outcome_order, function(outcome) {
  column <- outcome_count_columns[[outcome]]
  daily <- df_warm_season[, .(
    daily_count = sum(get(column), na.rm = TRUE)
  ), by = Date]
  mean(daily$daily_count)
}, numeric(1)), outcome_order)

format_visit_axis <- function(x) {
  ifelse(
    x >= 100,
    format(round(x), big.mark = ",", trim = TRUE, scientific = FALSE),
    format(round(x, 1), trim = TRUE, scientific = FALSE)
  )
}

automatic_y_limits <- function(low, high, log_y) {
  values <- c(low, high, 1)
  values <- values[is.finite(values)]
  if (log_y) {
    values <- values[values > 0]
    limits <- range(values)
    padding <- exp(diff(log(limits)) * 0.08)
    if (!is.finite(padding) || padding <= 1) padding <- 1.15
    c(limits[1] / padding, limits[2] * padding)
  } else {
    limits <- range(values)
    padding <- max(diff(limits) * 0.10, 0.01)
    c(limits[1] - padding, limits[2] + padding)
  }
}

draw_one_panel <- function(outcome, panel_index) {
  reduced <- combined_models_one_knot[[outcome]]$reduced
  keep <- is.finite(reduced$predvar) &
    reduced$predvar >= x_lower & reduced$predvar <= x_upper &
    is.finite(reduced$RRfit) & is.finite(reduced$RRlow) &
    is.finite(reduced$RRhigh)
  x <- reduced$predvar[keep]
  fit <- reduced$RRfit[keep]
  low <- reduced$RRlow[keep]
  high <- reduced$RRhigh[keep]
  if (!length(x)) stop("No plottable values for ", outcome)

  log_y <- isTRUE(panel_log_y[[outcome]])
  if (log_y && any(c(low, fit, high) <= 0)) {
    stop("Nonpositive RR encountered in log-scale panel ", outcome)
  }
  ylim <- panel_y_limits[[outcome]]
  if (is.null(ylim)) ylim <- automatic_y_limits(low, high, log_y)
  color <- unname(ridoh_outcome_colors[[outcome]])
  shade <- adjustcolor(color, alpha.f = 0.18)

  # Only the bottom panel shows x ticks and the shared x-axis title.
  bottom <- panel_index == length(outcome_order)
  par(mar = c(1.5, 5.2, 2.6, 7.8))
  plot(
    x, fit,
    type = "n",
    xlim = c(x_lower, x_upper),
    ylim = ylim,
    log = if (log_y) "y" else "",
    xaxt = "s" , #if (bottom) "s" else "n",
    xlab = "",
    ylab = if (log_y) {
      "Cumulative relative risk (LOG SCALE)"
    } else {
      "Cumulative relative risk"
    },
    font.lab = if (log_y) 2 else 1,
    main = "",
    las = 1,
    bty = "l"
  )
  polygon(c(x, rev(x)), c(low, rev(high)), col = shade, border = NA)
  lines(x, fit, col = color, lwd = 2.2)
  abline(h = 1, col = "gray35", lty = 2, lwd = 1)

  # Selected percentile guides make the common exposure range explicit.
  percentile_x <- unname(quantile(
    df_warm_season$b0, c(.85, .95, .99), na.rm = TRUE
  ))
  abline(v = percentile_x, col = adjustcolor("gray50", .35), lty = 3)

  if (log_y) {
    mtext("(log scale)", side = 3, adj = 1, font = 4, cex = 0.85)
  }
  title(
    main = paste0(letters[panel_index], ") ", outcome_labels[[outcome]]),
    adj = 0,
    font.main = 2,
    cex.main = 1.05
  )

  rr_ticks <- axTicks(2, log = log_y)
  rr_ticks <- rr_ticks[rr_ticks >= ylim[1] & rr_ticks <= ylim[2]]
  visit_ticks <- rr_ticks * seasonal_mean_daily[[outcome]]
  axis(4, at = rr_ticks, labels = format_visit_axis(visit_ticks), las = 1)
  mtext(
    "Statewide presentations / day\n(RR × seasonal mean)",
    side = 4,
    line = 5.0,
    cex = 0.72
  )
}


draw_combined_dlnm_vertical <- function() {
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  layout(matrix(seq_along(outcome_order), ncol = 1))
  par(cex = 1.1)
  par(oma = c(1.6, 0.2, 0.2, 0.2), mgp = c(2.5, 0.7, 0), tcl = -0.25)
  for (index in seq_along(outcome_order)) {
    draw_one_panel(outcome_order[index], index)
  }
  mtext(if (SENS_METRIC == "mean_temp") "Mean temperature (°C)" else   # SENS: metric-specific axis label
          sprintf("%s (°C); reference = %.1f °C", sens_xlab, sens_center),
        side = 1, outer = TRUE, line = 0.8, cex = 0.95)
  invisible(NULL)
}

# 1. Draw in the active RStudio graphics device.


# 2. Save the identical layout as a high-resolution PNG.
png(
  file.path(sens_out_dir, paste0("combined_dlnm_vertical_one_knot_", SENS_METRIC, ".png")),   # SENS: sensitivity folder (was .../AnnalsED_figures/...one_knot.png)
  width = 1800,
  height = 2500,
  res = 250,
  pointsize = 11
)
draw_combined_dlnm_vertical()
dev.off()

# 3. Save the identical layout as a vector PDF.
pdf(
  file.path(sens_out_dir, paste0("combined_dlnm_vertical_one_knot_", SENS_METRIC, ".pdf")),   # SENS: sensitivity folder (was .../AnnalsED_figures/...one_knot.pdf)
  width = 7.2,
  height = 10,
  pointsize = 11,
  useDingbats = FALSE
)
draw_combined_dlnm_vertical()
dev.off()

draw_combined_dlnm_vertical()

