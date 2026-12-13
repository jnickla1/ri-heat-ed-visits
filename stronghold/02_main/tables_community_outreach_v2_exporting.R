## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
## ---------------------------------------------------------------------
## ridoh_county_tables_export.R
##
## Run at the end of ridoh_dlnm_shared_core1combined.R, with
## `combined_outcomes` and `df_warm_season` in the workspace.
##
## Produces, inside Stronghold:
##   1. QAIC comparison of one- vs two-knot statewide models (all outcomes)
##   2. County-stratified DLNMs for all four outcomes
##   3. Per-day excess-visit tables at 20-30 C  <- finished, no local step
##   4. RR tables by county and outcome
## Exports for the local projection work:
##   dlnm_county_export.rds  (crossreduce objects + baselines + shares)
##
## NOTE: the per-day tables need no LOCA2 or demographic data - they are
## RR x county baseline. Only the FUTURE projection table needs those.
## ---------------------------------------------------------------------

library(data.table)
library(dlnm)
library(splines)

OUTDIR <- file.path(ROOT, "AnnalsED_figures")
OUTCOMES <- c("all_cause", "intmed", "fluid", "heat")
OUTCOME_LABEL <- c(all_cause = "All-cause", intmed = "Renal",
                   fluid = "Fluid/electrolyte", heat = "Explicit heat illness")

MERGE_BRISTOL_NEWPORT <- TRUE
TEMPS_EXCESS <- seq(20, 30, by = 2)     # per-day excess table
TEMPS_RR     <- seq(19,32,by = 1)       # RR table (inside predvar: 15-32)
CI_RATIO_THRESH <- 3.5
POWER_TMAX <- 30                        # assess power only where data is dense

## ---------------------------------------------------------------------
## 1. One knot or two? Gasparrini's QAIC for quasi-Poisson
## ---------------------------------------------------------------------
QAIC <- function(model) {
  phi <- summary(model)$dispersion
  loglik <- sum(dpois(model$y, model$fitted.values, log = TRUE))
  -2 * loglik + 2 * summary(model)$df[3] * phi
}

qaic_tbl <- rbindlist(lapply(OUTCOMES, function(nm) {
  data.table(outcome = nm,
             QAIC_1knot = QAIC(combined_models_one_knot[[nm]]$model),
             QAIC_2knot = QAIC(combined_models_two_knots[[nm]]$model))
}))
qaic_tbl[, delta := round(QAIC_2knot - QAIC_1knot, 1)]
qaic_tbl[, prefer := fifelse(delta < -2, "two knots",
                             fifelse(delta >  2, "one knot", "equivalent"))]
cat("\n=== knot comparison (lower QAIC is better) ===\n"); print(qaic_tbl)

## ---------------------------------------------------------------------
## 2. County labels on the warm-season data
## ---------------------------------------------------------------------
library(readxl); library(dplyr)
hud <- read_excel(file.path(ROOT, "RIDOH_data/ZIP_COUNTY_032010.xlsx"))
ri_zip_to_county <- hud |>
  dplyr::filter(substr(ZIP, 1, 3) %in% c("028", "029")) |>
  dplyr::group_by(ZIP) |>
  dplyr::slice_max(order_by = TOT_RATIO, n = 1, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::select(ZIP, COUNTY, TOT_RATIO)
zc <- as.data.table(ri_zip_to_county)[, .(ZCTAA = sprintf("%05d", as.integer(ZIP)),
                                          COUNTY = as.character(COUNTY))]
cmap <- c("44001" = "Bristol", "44003" = "Kent", "44005" = "Newport",
          "44007" = "Providence", "44009" = "Washington")
zc[, county_name := cmap[COUNTY]]
if (MERGE_BRISTOL_NEWPORT)
  zc[county_name %in% c("Bristol", "Newport"), county_name := "Bristol/Newport"]
stopifnot(!anyNA(zc$county_name))

dfw <- copy(df_warm_season)
dfw[, ZCTAA := sprintf("%05d", as.integer(as.character(ZCTAA)))]
dfw <- merge(dfw, zc[, .(ZCTAA, county_name)], by = "ZCTAA")
dfw[, ZCTAA := factor(ZCTAA)]
counties <- sort(unique(dfw$county_name))
cat("\ncounties:", paste(counties, collapse = ", "), "\n")

n_days  <- uniqueN(dfw$Date)
n_years <- uniqueN(dfw$Year)

## ---------------------------------------------------------------------
## 3. Statewide + county baselines and shares, PER OUTCOME
## ---------------------------------------------------------------------
base_daily <- sapply(OUTCOMES, function(nm)
  dfw[, .(s = sum(get(paste0("n_", nm)), na.rm = TRUE)), by = Date][, mean(s)])

visit_share <- sapply(OUTCOMES, function(nm) {
  v <- dfw[, .(n = sum(get(paste0("n_", nm)), na.rm = TRUE)), by = county_name]
  setNames(v$n / sum(v$n), v$county_name)[counties]
})
cat("\nmean daily statewide visits (MJJAS):\n"); print(round(base_daily, 2))
cat("\ncounty share of visits, by outcome:\n"); print(round(visit_share, 4))

## ---------------------------------------------------------------------
## 4. County-stratified DLNMs (uses fit_ridoh_dlnm from the core script)
## ---------------------------------------------------------------------
cr_county <- setNames(vector("list", length(OUTCOMES)), OUTCOMES)
for (nm in OUTCOMES) {
  cr_county[[nm]] <- setNames(lapply(counties, function(cty) {
    sub <- dfw[county_name == cty]
    sub[, ZCTAA := droplevels(ZCTAA)]
    out <- tryCatch(
      fit_ridoh_dlnm(sub, paste0("n_", nm), knot_percentiles = 50)$reduced,
      error = function(e) { message("  FAILED ", nm, " / ", cty, ": ", e$message); NA })
    message("fitted ", nm, " / ", cty)
    out
  }), counties)
}
cr_state <- lapply(setNames(OUTCOMES, OUTCOMES),
                   function(nm) combined_models_one_knot[[nm]]$reduced)

## ---------------------------------------------------------------------
## 5. Power flags, per county per outcome
## ---------------------------------------------------------------------
is_underpowered <- function(cr, temps, thresh = CI_RATIO_THRESH, tmax = POWER_TMAX) {
  if (!inherits(cr, "crossreduce")) return(TRUE)
  temps <- temps[temps <= tmax]
  idx <- match(temps, cr$predvar)
  if (any(is.na(idx))) return(TRUE)
  r <- cr$RRhigh[idx] / cr$RRlow[idx]
  any(!is.finite(r) | r > thresh)
}
flags <- sapply(OUTCOMES, function(nm)
  sapply(cr_county[[nm]], is_underpowered, temps = TEMPS_EXCESS))
cat("\nunderpowered (TRUE = fall back to statewide curve):\n"); print(flags)

## ---------------------------------------------------------------------
## 6. Per-day excess tables  (FINISHED HERE - nothing local needed)
## ---------------------------------------------------------------------
for (nm in OUTCOMES) {
  cb <- base_daily[nm] * visit_share[, nm]
  tbl <- data.frame(County = ifelse(flags[, nm], paste0(counties, "**"), counties),
                    stringsAsFactors = FALSE)
  for (t in TEMPS_EXCESS) {
    fit <- low <- high <- numeric(length(counties))
    for (k in seq_along(counties)) {
      cr <- if (flags[k, nm]) cr_state[[nm]] else cr_county[[nm]][[counties[k]]]
      i  <- match(t, cr$predvar)
      B  <- unname(cb[counties[k]])
      fit[k]  <- B * (cr$RRfit[i]  - 1)
      low[k]  <- B * (cr$RRlow[i]  - 1)
      high[k] <- B * (cr$RRhigh[i] - 1)
    }
    tbl[[sprintf("Excess_%dC",  t)]] <- round(fit,  2)
    tbl[[sprintf("CI_low_%dC",  t)]] <- round(low,  2)
    tbl[[sprintf("CI_high_%dC", t)]] <- round(high, 2)
  }
  write.csv(tbl, file.path(OUTDIR, sprintf("county_excess_perday_%s.csv", nm)),
            row.names = FALSE)
  cat("\n---", OUTCOME_LABEL[nm], "- excess visits per DAY vs an 18 C day ---\n")
  print(tbl[, c(1, 2, 8, 14)])
}

## ---------------------------------------------------------------------
## 7. RR tables by county and outcome
## ---------------------------------------------------------------------
fmt_rr <- function(cr, Tv) {
  out <- rep(NA_character_, length(Tv))
  if (!inherits(cr,"crossreduce")) return(out)
  i <- match(round(Tv,1), round(cr$predvar, 1))
  ok <- !is.na(i)
  out[ok] <- sprintf("%.2f (%.2f, %.2f)", cr$RRfit[i[ok]], cr$RRlow[i[ok]], cr$RRhigh[i[ok]])
  out
}
rr_rows <- list()
for (nm in OUTCOMES) {
  rr_rows[[length(rr_rows) + 1L]] <- data.frame(
    Outcome = OUTCOME_LABEL[nm], Region = "Rhode Island",
    setNames(as.list(fmt_rr(cr_state[[nm]], TEMPS_RR)),
             sprintf("RR_%dC", TEMPS_RR)), stringsAsFactors = FALSE)
  for (k in seq_along(counties)) {
    rr_rows[[length(rr_rows) + 1L]] <- data.frame(
      Outcome = OUTCOME_LABEL[nm],
      Region = ifelse(flags[k, nm], paste0(counties[k], "**"), counties[k]),
      setNames(as.list(fmt_rr(cr_county[[nm]][[counties[k]]], TEMPS_RR)),
               sprintf("RR_%dC", TEMPS_RR)), stringsAsFactors = FALSE)
  }
}
tbl_rr <- do.call(rbind, rr_rows)
write.csv(tbl_rr, file.path(OUTDIR, "rr_by_county_outcome.csv"), row.names = FALSE, na = "")
cat("\n=== RR by county and outcome ===\n"); print(tbl_rr)

## ---------------------------------------------------------------------
## 8. Export bundle for the LOCAL projection work
## ---------------------------------------------------------------------
obs_ref <- dfw[Year %in% 2005:2014 & is.finite(b0) & is.finite(expected_ed),
               .(T = sum(b0 * expected_ed) / sum(expected_ed)),
               by = .(county_name, Date)][, .(T_obs = mean(T)), by = county_name]

saveRDS(list(
  counties       = counties,
  cr_county      = cr_county,          # [[outcome]][[county]] crossreduce
  cr_state       = cr_state,           # [[outcome]] crossreduce
  flags          = flags,              # county x outcome
  base_daily     = base_daily,         # per outcome, statewide mean daily
  visit_share    = visit_share,        # county x outcome
  obs_ref        = obs_ref,            # county mean MJJAS temp, 2005-2014
  n_days         = n_days,
  n_years        = n_years,
  qaic           = qaic_tbl,
  season         = "MJJAS",
  merged_bristol_newport = MERGE_BRISTOL_NEWPORT
), file.path(OUTDIR, "dlnm_county_export.rds"))

cat("\nwrote dlnm_county_export.rds and the per-day CSVs to", OUTDIR, "\n")

obs_county_daily <- dfw[is.finite(b0) & is.finite(expected_ed),
                        .(T_day = sum(b0 * expected_ed) / sum(expected_ed)),
                        by = .(county_name, Date)]
fwrite(obs_county_daily,file.path(ROOT, "AnnalsED_figures/obs_county_daily.csv"))