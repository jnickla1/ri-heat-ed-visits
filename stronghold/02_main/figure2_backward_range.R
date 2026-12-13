## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
# Figure 2 (backward perspective, exposure-range version).
#
# Reads fig2_attributable_backward_range_by_1C.csv, written by
# attrib_backward_range.R. Needs no model objects, so it runs on Stronghold or
# locally. The forward Figure 2 (figure2_temperature_attributable_visits.R) is
# untouched; this writes to new file names.
#
# Bars: attributable ED presentations per average warm season caused by
# exposure in each 1 C bin [k, k+1) at any of lags 0-10 (all other lagged
# temperatures set to 18 C). Dashed line = median, dotted line = 85% point of
# the backward-range distribution (from the bar heights). Pale bars = fewer
# than 11 observed visits behind the bin.

library(data.table)

FIG2B_DIR <- file.path(ROOT, "AnnalsED_figures")   # local use: change this line
in_csv    <- file.path(FIG2B_DIR, "fig2_attributable_backward_range_by_1C.csv")
out_stub  <- file.path(FIG2B_DIR, "figure2_attributable_backward_range_v2")

outcome_order  <- c("all_cause", "intmed", "fluid", "heat")
outcome_labels <- c(
  all_cause = "All ED Visits",
  intmed    = "Renal Diagnoses",
  fluid     = "Fluid / Electrolyte Diagnoses",
  heat      = "Explicit Heat-Related Diagnoses"
)
outcome_colors <- c(
  all_cause = "#888888", heat = "#B44E52", intmed = "#D18F00", fluid = "#4C78A8"
)
reference_temperature_C <- 18

bins <- fread(in_csv)
if (!all(outcome_order %in% bins$outcome)) stop("Missing outcome(s) in ", in_csv)
bins[!is.finite(T_to), T_to := T_from + 1]   # pooled 30+ bin: drawn one bin wide, labelled 30+*
x_upper <- max(bins$T_to)
open_bin <- max(bins$T_from)

# Temperature at which the cumulative non-negative burden reaches `fraction`
# (linear inside the bin).
temperature_at_fraction <- function(lower, burden, fraction, width = rep(1, length(lower))) {
  burden <- pmax(burden, 0); total <- sum(burden)
  if (!is.finite(total) || total <= 0) return(NA_real_)
  cs <- cumsum(burden) / total
  i  <- which(cs >= fraction - 1e-12)[1L]
  before <- if (i == 1L) 0 else cs[i - 1L]
  lower[i] + width[i] * (fraction - before) / (burden[i] / total)
}

draw_panel <- function(outcome, panel_index) {
  target <- outcome                       # a column is also called `outcome`
  d <- bins[bins$outcome == target][order(T_from)]
  color <- outcome_colors[[outcome]]
  y_range <- range(c(d$lo, d$hi, 0), na.rm = TRUE)
  padding <- max(diff(y_range) * .10, .05)
  ylim <- c(y_range[1] - padding, y_range[2] + padding)

  par(mar = c(1.8, 7.8, 2.0, 0.6))
  plot(NA, xlim = c(reference_temperature_C, x_upper), ylim = ylim,
       xlab = "", ylab = "",
       main = "", las = 1, bty = "l", cex.axis = 1.3, xaxt = "n")
  ticks <- seq(reference_temperature_C, open_bin, by = 2)
  axis(1, at = ticks, labels = ifelse(ticks == open_bin, "30+*", ticks), cex.axis = 1.3)
  #abline(h = 0, col = "gray35", lwd = 1)
  segments(min(d$T_from),0,max(d$T_to),0,col="grey35",lwd=1)
  pale <- isTRUE(any(d$flag_lt11))
  rect(d$T_from, 0, d$T_to, d$AN_per_season,
       col = ifelse(d$flag_lt11, adjustcolor(color, alpha.f = .25), adjustcolor(color, alpha.f = .72)),
       border = "white", lwd = .8)
  mid <- (d$T_from + d$T_to) / 2
  arrows(mid, d$lo, mid, d$hi, angle = 90, code = 3, length = 0.03,
         col = adjustcolor(color, alpha.f = .85), lwd = 1.1)

  t50 <- temperature_at_fraction(d$T_from, d$AN_per_season, .50, width = ifelse(d$T_from == open_bin, 3, 1))
  t85 <- temperature_at_fraction(d$T_from, d$AN_per_season, .85, width = ifelse(d$T_from == open_bin, 3, 1))
  if (is.finite(t50)) abline(v = t50, col = "gray25", lty = 2, lwd = 1.4)
  if (is.finite(t85)) abline(v = t85, col = "gray50", lty = 3, lwd = 1.4)

  mtext("Attributable visits\nper warm season", side = 2, line = 3.6, cex = 1.3)
  title(main = paste0(letters[panel_index], ") ", outcome_labels[[outcome]]),
        adj = 0, font.main = 2, cex.main = 1.45)
  if (pale) mtext("pale bars: < 11 observed visits", side = 3, adj = 1,
                  cex = 0.95, col = "gray30")
}

draw_figure <- function() {
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  layout(matrix(seq_along(outcome_order), ncol = 1))
  par(cex = 1.25)
  par(oma = c(4.6, .2, .2, .2), mgp = c(3.0, .8, 0), tcl = -.25)
  for (index in seq_along(outcome_order)) draw_panel(outcome_order[index], index)
  mtext(expression("Exposure temperature, 1 "*degree*"C bins (mean temperature)"),
        side = 1, outer = TRUE, line = 0.9, cex = 1.3)
  mtext(expression("* all exposure at or above 30 "*degree*"C pooled"),
        side = 1, outer = TRUE, line = 2.4, cex = 1.05)
  mtext(expression("Observed minus modeled at 18 "*degree*"C; any of lags 0-10"),
        side = 1, outer = TRUE, line = 3.5, cex = 1.05)
  invisible(NULL)
}

png(paste0(out_stub, ".png"), width = 1800, height = 2500, res = 250, pointsize = 11)
draw_figure()
dev.off()

pdf(paste0(out_stub, ".pdf"), width = 7.2, height = 10, pointsize = 11, useDingbats = FALSE)
draw_figure()
dev.off()

draw_figure()
message("Saved ", basename(out_stub), ".png/.pdf (backward-range Figure 2).")
