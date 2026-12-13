## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
# Figure 3 add-on, text about 30% larger, canvas unchanged. Saves TWO versions:
#   *_v2           main figure: modelled curves only
#   *_v2_observed  supplement: plus observed admitted share per 1 C bin (hollow)
# Then checks whether age/sex mix explains the gap between the points and curves.
# Run in the pipeline session AFTER figure3_conditional_admission_continuous_sparse_ci.R,
# which creates `figure3`. Your script is not modified; this writes *_v2 files.

library(data.table)
library(ggplot2)

if (!exists("figure3")) stop("Run figure3_conditional_admission_continuous_sparse_ci.R first.")
FIG3_DIR <- file.path(ROOT, "AnnalsED_figures")

curves <- as.data.table(figure3$data)          # the modelled curves
x_lo <- 18
x_hi <- max(curves$temperature_C)              # 99th percentile

obs <- fread(file.path(FIG3_DIR, "fig3_observed_admission_by_1C.csv"))
obs[outcome == "intmed", outcome := "renal"]
obs <- obs[outcome %in% c("all_cause", "renal", "fluid") & T_from >= x_lo & T_from < x_hi]
setorder(obs, outcome, T_from)

# Small-cell rule: a bin needs >= 11 admitted and >= 11 not admitted.
too_small <- function(d) d$n_admitted < 11 | (d$n_presentations - d$n_admitted) < 11
merge_edges <- function(d) {
  d <- copy(d)[, T_to := T_from + 1]
  if ("small_cell" %in% names(d)) d[small_cell == TRUE & !too_small(d), n_admitted := 0L]
  while (nrow(d) > 1 && any(too_small(d))) {
    i <- which(too_small(d))[1]
    j <- if (i == 1) 2 else i - 1
    message("Merged ", d$outcome[1], " bin ", d$T_from[i], " C into bin ", d$T_from[j], " C")
    d[j, `:=`(n_presentations = n_presentations + d$n_presentations[i],
              n_admitted = n_admitted + d$n_admitted[i],
              T_from = min(T_from, d$T_from[i]), T_to = max(T_to, d$T_to[i]))]
    d <- d[-i]
  }
  if (any(too_small(d))) message("Dropped small-cell bin(s) for ", d$outcome[1])
  d[!too_small(d)]
}
message("Bins failing the small-cell rule in the plotted range: ", sum(too_small(obs)))
obs <- rbindlist(lapply(split(obs, obs$outcome), merge_edges))
obs[, `:=`(x = (T_from + T_to) / 2, y = 100 * n_admitted / n_presentations)]
key <- unique(curves[, .(outcome, outcome_label)])
obs <- merge(obs, key, by = "outcome")
if (any(obs$y > 40.5)) warning("Observed point(s) above the y limit are not drawn.")

obs_layer <- geom_point(
  data = obs, aes(x = x, y = y, color = outcome_label),
  inherit.aes = FALSE, shape = 1, size = 1.8, stroke = .7, show.legend = FALSE
)

fig3_v2 <- figure3

# Percentile labels: larger, and shortened so neighbours do not collide.
for (i in seq_along(fig3_v2$layers)) {
  l <- fig3_v2$layers[[i]]
  if (inherits(l$geom, "GeomText")) {
    l2 <- ggproto(NULL, l)
    l2$aes_params$size  <- 1.3 * l$aes_params$size
    l2$aes_params$label <- gsub("percentile", "pct.", gsub("Reference", "Ref.", l$aes_params$label))
    fig3_v2$layers[[i]] <- l2
  }
}

# Scale each text element from whatever size your version currently uses.
full_theme <- theme_get() + figure3$theme
bigger <- function(element) element_text(size = 1.3 * calc_element(element, full_theme)$size)
fig3_v2 <- fig3_v2 + theme(
  axis.text.x = bigger("axis.text.x"), axis.text.y = bigger("axis.text.y"),
  axis.title.x = bigger("axis.title.x"), axis.title.y = bigger("axis.title.y"),
  legend.text = bigger("legend.text")
)

fig3_obs <- fig3_v2
fig3_obs$layers <- c(list(obs_layer), fig3_v2$layers)   # points behind the curves

stub <- file.path(FIG3_DIR, "figure3_conditional_admission_continuous_sparse_ci_v2")
for (v in list(list(fig3_v2, stub), list(fig3_obs, paste0(stub, "_observed")))) {
  ggsave(paste0(v[[2]], ".png"), v[[1]], width = 8.2, height = 5.4, units = "in",
         dpi = 400, bg = "white")
  ggsave(paste0(v[[2]], ".pdf"), v[[1]], width = 8.2, height = 5.4, units = "in",
         device = cairo_pdf)
}
print(fig3_v2)
message("Saved Figure 3 v2 (main) and v2_observed (supplement) PNG/PDF")

## ---- Adjustment check: why do the points differ from the curve? -------------
# Per 1 C bin of same-day temperature, over the rows each model was fitted to:
#   observed  raw admitted share (the hollow points)
#   fitted    model's own prediction for those same visits (actual lags, mix)
#   mix_only  share expected from their age/sex mix alone (no temperature model)
#   curve     the plotted standardised curve at the bin midpoint
# fitted close to observed: the model fits, and curve - observed is standardisation.
# mix_only flat across bins: age/sex mix is NOT what separates them.
check_one <- function(nm) {
  res <- conditional_models[[nm]]
  used <- as.integer(rownames(res$model$model))
  d <- as.data.table(res$data)[used]
  d[, n := admitted + treat_release]
  d[, fit := as.numeric(res$model$fitted.values)]
  d[, cell := sum(admitted) / sum(n), by = .(agegrp, sex)]
  disp <- summary(res$model)$dispersion
  d <- d[b0 >= x_lo & b0 < x_hi]
  out <- d[, .(n_visits = sum(n), admitted = sum(admitted),
               fitted = 100 * sum(n * fit) / sum(n),
               mix_only = 100 * sum(n * cell) / sum(n),
               se = 100 * sqrt(disp * sum(n * fit * (1 - fit))) / sum(n)),
           by = .(T_from = floor(b0))][order(T_from)]
  out <- out[admitted >= 11 & n_visits - admitted >= 11]     # small-cell rule
  cv <- curves[outcome == nm]
  out[, `:=`(outcome = nm, observed = 100 * admitted / n_visits,
             curve = approx(cv$temperature_C, cv$predicted_probability_percent,
                            xout = pmin(T_from + 0.5, x_hi), rule = 2)$y)]
  out[, z_obs_fit := (observed - fitted) / se]
  out[, .(outcome, T_from, n_visits, observed, fitted, mix_only, curve, z_obs_fit)]
}
adj <- rbindlist(lapply(c("all_cause", "renal", "fluid"), check_one))
print(adj[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 1) else v)], nrows = 100)
cat("\nSummary (percentage points, visit-weighted over bins):\n")
print(adj[, .(
  mean_abs_observed_minus_curve  = round(weighted.mean(abs(observed - curve), n_visits), 2),
  mean_abs_observed_minus_fitted = round(weighted.mean(abs(observed - fitted), n_visits), 2),
  mix_only_range = round(diff(range(mix_only)), 2),
  bins_beyond_2SE = sum(abs(z_obs_fit) > 2), bins = .N
), by = outcome])
fwrite(adj, file.path(FIG3_DIR, "fig3_adjustment_check.csv"))
