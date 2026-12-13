## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
# icd_era_sensitivity.R  (Stronghold; run AFTER ridoh_dlnm_shared_core1combined.R
# in the same R session, so df_warm_season and fit_ridoh_dlnm() exist)
#
# ICD-9 -> ICD-10 transition sensitivity analysis.
# The US switched on 1 Oct 2015, after the May-Sep 2015 season, so seasons split
# cleanly: ICD-9 era = 2005-2015 (11 seasons), ICD-10 era = 2016-2019 (4 seasons).
# Same model spec as the main analysis (one knot at the era's own median, lag 0-10,
# 18 C reference). Only change: ns(Date) df scaled to era length
# (main 5 df / 15 yr -> 4 df for 11 yr, 1 df for 4 yr). Change TREND_DF below if you prefer.
# Output: RR at the MAIN-analysis p85/p95/p99 temperatures, per era, plus a
# ratio-of-RR z-test (eras are disjoint, so treated as independent).
# Writes only icd_era_sensitivity.csv (era totals are large counts; check the
# heat ICD-10 era total against the small-cell rule before export).
SENS_DIR <- file.path(ROOT, "AnnalsED_figures/sensitivity/")   # the combined script sources the plot script from here

local({
  stopifnot(exists("df_warm_season"), exists("fit_ridoh_dlnm"))
  library(data.table); library(dlnm)

  eras <- list(icd9 = 2005:2015, icd10 = 2016:2019)
  TREND_DF <- c(icd9 = 4, icd10 = 1)
  outcomes <- c(all_cause = "n_all_cause", renal = "n_intmed",
                fluid = "n_fluid", heat = "n_heat")
  pct  <- c(0.85, 0.95, 0.99)
  temps <- unname(quantile(df_warm_season$b0, pct, na.rm = TRUE))  # main-analysis temps

  res <- rbindlist(lapply(names(eras), function(era) {
    d <- df_warm_season[Year %in% eras[[era]]]
    d[, ZCTAA := droplevels(ZCTAA)]
    rbindlist(lapply(names(outcomes), function(o) {
      fit <- tryCatch(
        fit_ridoh_dlnm(d, outcomes[[o]], knot_percentiles = 50,
                       trend_df = TREND_DF[[era]]),
        error = function(e) { message(era, " ", o, ": ", conditionMessage(e)); NULL })
      if (is.null(fit)) return(NULL)
      basis <- fit$basis; model<- fit$model
      r <- crossreduce(basis,model, type = "overall", cen = 18,
                       at = temps, lag = c(0, 10))
      data.table(era = era, outcome = o, n_total = fit$n_encounters,
                 percentile = paste0("p", pct * 100), temperature_C = temps,
                 logRR = log(r$RRfit),
                 se = (log(r$RRhigh) - log(r$RRlow)) / (2 * qnorm(0.975)),
                 RR = r$RRfit, lower_95_CI = r$RRlow, upper_95_CI = r$RRhigh)
    }))
  }))

  w <- dcast(res, outcome + percentile + temperature_C ~ era,
             value.var = c("logRR", "se", "RR", "lower_95_CI", "upper_95_CI", "n_total"))
  w[, ratio_icd10_vs_icd9 := exp(logRR_icd10 - logRR_icd9)]
  w[, p_difference := 2 * pnorm(-abs(logRR_icd10 - logRR_icd9) /
                                  sqrt(se_icd10^2 + se_icd9^2))]
  w[, c("logRR_icd9", "logRR_icd10", "se_icd9", "se_icd10") := NULL]
  print(w[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
  fwrite(w, paste0(SENS_DIR,"/icd_era_sensitivity.csv"))
  assign("icd_era_results", w, envir = .GlobalEnv)
})
