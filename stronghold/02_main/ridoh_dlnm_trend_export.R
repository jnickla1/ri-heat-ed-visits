## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
## =====================================================================
## ridoh_dlnm_trend_export.R   (Stronghold)
##
## Refits ALL four outcomes with the SAME low-df long-term trend and exports
## them under a tag, so the df=5 results used elsewhere are untouched.
## Question this version answers: how well does temperature alone explain the
## ANNUAL warm-season count, with the trend only absorbing a slow level drift.
##
## Run in the SAME R session, AFTER ridoh_dlnm_shared_core1combined.R and its
## export loop (it reuses fit_ridoh_dlnm, df_warm_season, export_one, ...).
## Nothing else about the specification changes: quasi-Poisson, 1-knot bs,
## 10-day lag, ZIP factor, offset, holiday terms, dow, ns(yday, 6).
## =====================================================================
TREND_DF <- 1                                    # 1 = linear; try 2 or 3 if wanted
TAG      <- paste0("_trend", TREND_DF)
OUT_DIR  <- file.path(ROOT, "AnnalsED_figures")
outcomes <- c("all_cause", "fluid", "intmed", "heat")
HOLD_YEARS <- 2020:2023

need <- c("fit_ridoh_dlnm", "df_warm_season", "export_one", "combined_models_one_knot",
          "combined_outcomes")
stopifnot(all(vapply(need, exists, logical(1))))

models_df5 <- combined_models_one_knot           # keep the original fits
models_lin <- setNames(lapply(outcomes, function(nm) {
  message("Refitting ", nm, " with trend_df = ", TREND_DF)
  fit_ridoh_dlnm(df_warm_season, paste0("n_", nm),
                 knot_percentiles = 50, trend_df = TREND_DF)
}), outcomes)

## ---- how well does temperature explain the annual count? df5 vs low-df ----
annual_stats <- function(models, label) {
  combined_models_one_knot <<- models
  rbindlist(lapply(outcomes, function(nm) {
    ex <- export_one(nm)
    a  <- merge(ex$fitted_annual, ex$annual_ED_visits, by = "Year")
    data.table(spec = label, outcome = nm,
               annual_R2 = round(cor(a$fitted_total, a$total_ED_visits)^2, 3),
               resid_SD_pct_of_mean = round(100 * sqrt(ex$ED_RESID_VAR) / mean(a$total_ED_visits), 1),
               drift_pct_per_yr = round(100 * (exp(ex$drift_rate) - 1), 2))
  }))
}
st <- tryCatch(rbind(annual_stats(models_df5, "df5"),
                     annual_stats(models_lin, paste0("df", TREND_DF))),
               finally = { combined_models_one_knot <- models_df5 })
print(st[order(outcome, spec)])

## ---- does the temperature curve move? RR at a few temperatures ----
grid <- c(20, 25, 28, 30, 32)
rr_at <- function(res) approx(res$reduced$predvar, res$reduced$RRfit, xout = grid)$y
print(rbindlist(lapply(outcomes, function(nm)
  data.table(outcome = nm, T = grid,
             RR_df5 = round(rr_at(models_df5[[nm]]), 3),
             RR_lin = round(rr_at(models_lin[[nm]]), 3)))))

## ---- exports (same structure as dlnm_export_<nm>.rds) ----
combined_models_one_knot <- models_lin
tryCatch({
  for (nm in outcomes)
    saveRDS(export_one(nm), file.path(OUT_DIR, sprintf("dlnm_export_%s%s.rds", nm, TAG)))
}, finally = { combined_models_one_knot <- models_df5 })

## ---- hold-out export: observed weather/counts + trend CONTINUED past 2019 ----
df_hold <- combined_outcomes[Month %in% 5:9 & Year %in% HOLD_YEARS]
df_hold[, Date := as.Date(Date)]
stopifnot(setequal(unique(df_hold$Year), HOLD_YEARS),
          all(is.finite(df_hold$b0)), all(is.finite(df_hold$expected_ed)))
counts_hold <- df_hold[, lapply(.SD, sum, na.rm = TRUE), by = Year,
                       .SDcols = paste0("n_", outcomes)][order(Year)]
temp_hold <- df_hold[, .(T_state = sum(b0 * expected_ed) / sum(expected_ed)),
                     by = Date][order(Date)]
hold_dates <- sort(unique(df_hold$Date))

trend_extender <- function(mdl) {
  cols <- grep("^ns\\(Date", names(coef(mdl)))
  pv   <- as.list(attr(mdl$terms, "predvars"))
  idx  <- which(vapply(pv, function(e) is.call(e) &&
                         grepl("^ns\\(Date", paste(deparse(e), collapse = "")), logical(1)))
  stopifnot(length(cols) > 0, length(idx) == 1L)
  avx <- colMeans(model.matrix(mdl)[, cols, drop = FALSE])
  b   <- coef(mdl)[cols]
  V   <- vcov(mdl)[cols, cols, drop = FALSE]
  function(dates) {
    X  <- eval(pv[[idx]], list(Date = dates), globalenv())
    Xc <- sweep(matrix(as.numeric(X), nrow = length(dates)), 2, avx)
    data.table(Date = dates, tr = as.vector(Xc %*% b),
               se = sqrt(rowSums((Xc %*% V) * Xc)))
  }
}

trend_hold <- lapply(setNames(outcomes, outcomes), function(nm) {
  mdl <- models_lin[[nm]]$model
  f   <- trend_extender(mdl)
  tp  <- predict(mdl, type = "terms", se.fit = TRUE)
  tc  <- grep("^ns\\(Date", colnames(tp$fit), value = TRUE)
  ref <- data.table(Date = df_warm_season$Date, tr = tp$fit[, tc], se = tp$se.fit[, tc]
  )[is.finite(tr), .(tr = mean(tr), se = mean(se)), by = Date][order(Date)]
  mine <- f(ref$Date)
  cat(sprintf("%s: max |tr diff| %.2e | max |se diff| %.2e (fit window)\n", nm,
              max(abs(mine$tr - ref$tr)), max(abs(mine$se - ref$se))))
  stopifnot(max(abs(mine$tr - ref$tr)) < 1e-6, max(abs(mine$se - ref$se)) < 1e-6)
  f(hold_dates)
})
print(trend_hold$fluid[, .(tr = round(mean(tr), 4), se = round(mean(se), 4)),
                       by = .(Year = year(Date))])

saveRDS(list(temp = temp_hold, counts = counts_hold, trend = trend_hold,
             hold_years = HOLD_YEARS),
        file.path(OUT_DIR, sprintf("holdout_export%s.rds", TAG)))
## copy dlnm_export_*_trend1.rds and holdout_export_trend1.rds into
## <RI_HEAT_PROJECT>/stronghold_export0926/s