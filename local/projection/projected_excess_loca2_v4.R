## ---------------------------------------------------------------------
## projected_excess_loca2_v4.R        (run LOCALLY)
##
## Community-outreach tables, all four outcomes (all-cause, renal,
## fluid/electrolyte, explicit heat illness), adults 18+, May-Sep:
##   A. excess ED visits PER DAY at a given temperature (20-30 C)
##   B. excess ED visits PER SEASON in each future climate window,
##      from LOCA2 daily temperatures, three SSPs
##
## !! CLIMATE-ONLY SCENARIO ANALYSIS. Population size, age structure,
## !! utilization and adaptation are held at their 2005-2019 levels.
## !! This is stated in the console and in the header of every CSV.
##
## Inputs
##   dlnm_county_export.rds   from ridoh_county_tables_export.R (Stronghold)
##   obs_county_daily.csv     NEW - small export, see snippet below
##   loca2_county_mjjas.parquet   from loca2_to_county.py
##
## Run this in Stronghold FIRST to create obs_county_daily.csv, then move
## it next to the .rds (9,180 rows: 4 counties x 2,295 days). `dfw` is the
## county-labelled warm-season table built in ridoh_county_tables_export.R:
##
##   obs_county_daily <- dfw[is.finite(b0) & is.finite(expected_ed),
##        .(T_day = sum(b0 * expected_ed) / sum(expected_ed)),
##        by = .(county_name, Date)]
##   fwrite(obs_county_daily,
##     "<ROOT>/AnnalsED_figures/obs_county_daily.csv")
##
## Why that file is needed: the earlier per-day tables multiplied
## (RR - 1) by the OBSERVED mean daily visits. Observed visits already
## contain the heat effect, so that overstates the excess (about +14% for
## fluid/electrolyte, more for heat illness). The correct baseline is the
## expected visits on an 18 C day = observed mean / mean RR over the
## observed days. This script calibrates that baseline separately for
## every coefficient draw, so risk-curve uncertainty is carried through.
##
## Do NOT library(MASS) in this session: it masks dplyr::select.
## ---------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
})

## ---- 0. settings ----------------------------------------------------
ROOT       <- path.expand(Sys.getenv("RI_HEAT_PROJECT", "."))   # Zenodo release: local working folder
EXPORT_RDS <- file.path(ROOT, "dlnm_county_export.rds")
OBS_CSV    <- file.path(ROOT, "obs_county_daily.csv")
PROJ       <- file.path(ROOT, "loca2_county_mjjas.parquet")
OUTDIR     <- file.path(ROOT, "outreach_tables")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

OUTCOMES  <- c("all_cause", "intmed", "fluid", "heat")
OUT_LABEL <- c(all_cause = "All-cause", intmed = "Renal",
               fluid = "Fluid/electrolyte", heat = "Explicit heat illness")
SCENARIOS <- c("ssp245", "ssp370", "ssp585")
SCN_LABEL <- c(ssp245 = "SSP2-4.5", ssp370 = "SSP3-7.0", ssp585 = "SSP5-8.5")

## window label -> years. The label is the approximate centre year.
WINDOWS <- list("2000" = 1991:2010,
                "2020" = 2011:2030,
                "2040" = 2031:2050,
                "2060" = 2051:2070,
                "2080" = 2071:2090,
                "2100" = 2091:2100)   # only 10 years: LOCA2 ends in 2100
REF_WIN   <- "2000"
REF_YEARS <- 2005:2014                # bias-correction window (obs and model)
TEMPS_DAY <- seq(20, 30, by = 2)      # part A

N_DRAW       <- 500
EXTRAP_SPAN  <- 2      # slope for hotter-than-fitted days: last 2 C of curve
SLOPE_FLOOR  <- 0      # extrapolated risk is never allowed to decline
set.seed(20261014)

## ---- 1. disclaimers (printed and written into every CSV) ----------------
NOTES_COMMON <- c(
  "CLIMATE-ONLY SCENARIO ANALYSIS. THIS IS NOT A FORECAST OF FUTURE ED VISIT COUNTS.",
  "Population size, age structure, ED utilization, health-care access and heat adaptation are held fixed at 2005-2019 levels. Only the daily temperature distribution changes. Real future counts will also depend on population growth and aging, which are NOT included here.",
  "Cohort: adults 18+, May-September, all ED presentations (treat-and-release plus inpatient). Excess = visits above the number expected if the day were 18 deg C.",
  "Scenarios (SSP2-4.5, SSP3-7.0, SSP5-8.5) are alternative what-if futures, not predictions. None is weighted or given a probability. SSP4-6.0 is not available in LOCA2.",
  "Intervals are the 2.5th to 97.5th percentile across LOCA2 climate models (each model counted once) and statistical uncertainty in the temperature-risk curve. They do NOT include year-to-year weather variability, demographic change, utilization trends, or the method assumptions below.",
  "Counties marked ** (curve_used = statewide) had too little data for a stable county-specific temperature-risk curve. The statewide curve is used, so differences among these counties reflect only local temperature and each county's share of visits. Bristol and Newport are combined.",
  "Temperature-risk curves were fitted to 2005-2019 temperatures. Hotter days are extrapolated log-linearly from the last 2 deg C of the curve (never allowed to decline). See pct_days_beyond_curve: late-century and high-emission results depend heavily on this assumption.",
  "Climate-model temperatures were bias-corrected by a mean shift to 2005-2014 observed county temperatures. Variability and extremes are not corrected.",
  "Each day is assigned the cumulative 0-10 day relative risk for a sustained temperature, as estimated by the fitted model. Heat waves, humidity and air quality are not modeled separately.",
  "Baseline = expected visits on an 18 deg C day, calibrated so that observed 2005-2019 temperatures reproduce observed mean daily visits."
)
NOTE_DAY <- paste("TABLE: expected additional ED visits PER DAY in that county on days when the",
  "temperature has been at the stated value across the whole 0-10 day exposure window (a sustained",
  "spell), versus the same county at 18 deg C. This is the cumulative 0-10 day effect, not the",
  "same-day effect alone. One isolated hot day adds roughly this total across the following days",
  "when effects are small (all-cause, renal) and fewer when effects are large (fluid/electrolyte, heat illness).",
  "Baseline_visits_per_day_18C is the expected total visits per day in that county at 18 deg C.")
NOTE_WINDOWS <- paste("Windows are 20 years centred on the label (2000 = 1991-2010 ... 2080 = 2071-2090);",
  "the final window, labelled 2100, is only 2091-2100 because LOCA2 ends in 2100.")
NOTE_ROUND <- paste("Seasonal counts are shown to one decimal place so that rounding differences are visible;",
  "the estimates themselves are not that precise.")
NOTE_SEASON_CHANGE <- paste("TABLE: CHANGE in excess visits per May-Sep season versus the",
  "1991-2010 climate (window median minus the 1991-2010 median; the interval is for the paired change).",
  "Baseline_excess_1991_2010 is the total excess visits per season in the 1991-2010 climate; add a Change",
  "value to it to get that window's total.",
  "Baseline_total_visits_1991_2010 is the expected TOTAL ED visits per season in this category (all visits,",
  "not just excess) if the 2005-2019 population, age structure and utilization experienced the 1991-2010 climate.",
  NOTE_WINDOWS, NOTE_ROUND)
NOTE_SEASON_ABS <- paste("TABLE: TOTAL excess visits per May-Sep season versus an all-18-deg-C",
  "counterfactual.", NOTE_WINDOWS, NOTE_ROUND)
STAMP <- paste("Generated by projected_excess_loca2_v4.R on", format(Sys.Date()))

cat("\n", paste0("NOTE: ", NOTES_COMMON, collapse = "\n"), "\n\n", sep = "")

write_with_notes <- function(df, path, notes) {
  con <- file(path, open = "w", encoding = "UTF-8")
  on.exit(close(con))
  writeLines(paste("#", c(notes, STAMP)), con)
  write.table(df, con, sep = ",", row.names = FALSE, qmethod = "double", na = "")
}

## ---- 2. load DLNM export and observed temperatures ---------------------
ex <- readRDS(EXPORT_RDS)
counties <- ex$counties
flags    <- ex$flags
share    <- ex$visit_share
bdaily   <- ex$base_daily
stopifnot(all(OUTCOMES %in% colnames(flags)),  all(counties %in% rownames(flags)),
          all(OUTCOMES %in% colnames(share)),  all(counties %in% rownames(share)),
          all(OUTCOMES %in% names(bdaily)))
SEASON_DAYS <- as.numeric(ex$n_days) / as.numeric(ex$n_years)     # 153
cat(sprintf("Season length: %.0f days. County fits flagged underpowered:\n", SEASON_DAYS))
print(flags)

if (!file.exists(OBS_CSV)) stop("Missing ", OBS_CSV, " - see the Stronghold snippet at the top of this script.")
obs <- fread(OBS_CSV)
obs[, Date := as.Date(Date)]
stopifnot(all(counties %in% obs$county_name))
obs_ref <- obs[year(Date) %in% REF_YEARS, .(T_obs = mean(T_day)), by = county_name]
chk <- merge(as.data.frame(obs_ref), as.data.frame(ex$obs_ref),
             by = "county_name", suffixes = c("", ".export"))
if (max(abs(chk$T_obs - chk$T_obs.export)) > 0.01)
  warning("obs_county_daily.csv does not reproduce obs_ref in the export; check they came from the same run.")

## ---- 3. temperature grid, curve draws, extrapolation -------------------
GRID <- seq(0, 50, by = 0.1)                 # 501 points
NG   <- length(GRID)
gi   <- function(T) pmin(pmax(round(T * 10), 0), NG - 1) + 1     # temp -> grid index

draw_coefs <- function(mu, V, n) {
  p  <- length(mu)
  Lc <- chol(V + diag(1e-12, p))             # upper triangle, t(Lc) %*% Lc = V
  Z  <- matrix(rnorm(n * p), n, p)
  sweep(Z %*% Lc, 2, mu, "+")
}

## log-RR on GRID for every draw. Flat below the fitted range (cool days
## carry little risk and mostly cancel when changes are taken), log-linear
## above it using the slope over the last EXTRAP_SPAN degrees.
extend_lrr <- function(pv, L) {
  nd <- ncol(L); n <- length(pv)
  out <- matrix(NA_real_, NG, nd)
  lo  <- GRID <= pv[1]
  hi  <- GRID >= pv[n]
  mid <- !lo & !hi
  if (any(lo)) out[lo, ] <- rep(L[1, ], each = sum(lo))
  if (any(mid)) {
    g <- GRID[mid]
    j <- findInterval(g, pv, all.inside = TRUE)
    w <- (g - pv[j]) / (pv[j + 1] - pv[j])
    out[mid, ] <- L[j, , drop = FALSE] * (1 - w) + L[j + 1, , drop = FALSE] * w
  }
  if (any(hi)) {
    k <- which.min(abs(pv - (pv[n] - EXTRAP_SPAN)))
    slope <- pmax((L[n, ] - L[k, ]) / (pv[n] - pv[k]), SLOPE_FLOOR)
    out[hi, ] <- rep(L[n, ], each = sum(hi)) + outer(GRID[hi] - pv[n], slope)
  }
  out
}

## Curve and draws for one outcome x county. Draws are generated ONCE per
## curve and reused for every model, window and scenario, so risk-curve
## uncertainty is shared (and cancels correctly when taking changes).
## Flagged counties share the statewide draws.
draw_cache <- new.env()
get_rr <- function(outcome, cty) {
  cr   <- ex$cr_county[[outcome]][[cty]]
  used <- if (isTRUE(as.logical(flags[cty, outcome])) || !inherits(cr, "crossreduce"))
            "statewide" else "county"
  if (used == "statewide") cr <- ex$cr_state[[outcome]]
  key <- if (used == "statewide") paste(outcome, "STATE") else paste(outcome, cty)
  if (!exists(key, envir = draw_cache, inherits = FALSE)) {
    pv <- cr$predvar
    B  <- matrix(as.numeric(cr$basis), nrow = length(pv))   # already centred at 18 C
    stopifnot(max(abs(drop(B %*% cr$coefficients) - as.numeric(cr$fit))) < 1e-8)
    cf <- draw_coefs(cr$coefficients, cr$vcov, N_DRAW)
    L  <- B %*% t(cf)
    assign(key, list(RR = exp(extend_lrr(pv, L)), tmax = max(pv)), envir = draw_cache)
  }
  c(get(key, envir = draw_cache), list(used = used))
}

obs_idx <- lapply(setNames(counties, counties),
                  function(cty) gi(obs[county_name == cty, T_day]))
## per-draw mean RR over the observed county-days -> 18 C baseline per draw
calib   <- function(RR, cty) colMeans(RR[obs_idx[[cty]], , drop = FALSE])
base_B  <- function(oc, cty) unname(bdaily[oc] * share[cty, oc])   # observed mean visits/day

## ---- 4. PART A: per-day excess at 20-30 C --------------------------------
pa <- list()
for (oc in OUTCOMES) for (cty in counties) {
  r   <- get_rr(oc, cty)
  B18 <- base_B(oc, cty) / calib(r$RR, cty)
  e   <- sapply(TEMPS_DAY, function(t) B18 * (r$RR[gi(t), ] - 1))   # draws x temps
  q   <- apply(e, 2, quantile, probs = c(.025, .5, .975), names = FALSE)
  pa[[length(pa) + 1L]] <- data.table(
    outcome = oc, county = cty, curve_used = r$used, temp_C = TEMPS_DAY,
    excess_per_day = q[2, ], lo95 = q[1, ], hi95 = q[3, ],
    baseline_visits_per_day_18C = median(B18),
    observed_mean_visits_per_day = base_B(oc, cty))
}
pa <- rbindlist(pa)

for (oc in OUTCOMES) {
  d   <- pa[outcome == oc]
  tbl <- data.frame(County = ifelse(d[temp_C == TEMPS_DAY[1]][match(counties, county), curve_used] == "statewide",
                                    paste0(counties, "**"), counties))
  tbl$Baseline_visits_per_day_18C <-
    round(d[temp_C == TEMPS_DAY[1]][match(counties, county), baseline_visits_per_day_18C], 2)
  for (t in TEMPS_DAY) {
    g <- d[temp_C == t][match(counties, county)]
    tbl[[sprintf("Excess_%dC", t)]]  <- round(g$excess_per_day, 2)
    tbl[[sprintf("CI_low_%dC", t)]]  <- round(g$lo95, 2)
    tbl[[sprintf("CI_high_%dC", t)]] <- round(g$hi95, 2)
  }
  write_with_notes(tbl, file.path(OUTDIR, sprintf("excess_per_day_%s.csv", oc)),
                   c(NOTES_COMMON, NOTE_DAY, paste("OUTCOME:", OUT_LABEL[oc])))
}
write_with_notes(pa, file.path(OUTDIR, "excess_per_day_long.csv"), c(NOTES_COMMON, NOTE_DAY))
cat("\nPART A written. Example, fluid/electrolyte, per-day excess:\n")
print(dcast(pa[outcome == "fluid" & temp_C %in% c(24, 28)], county + curve_used ~ temp_C,
            value.var = "excess_per_day"))

## ---- 5. PART B: LOCA2 seasons --------------------------------------------
cat("\nReading LOCA2 parquet ...\n")
proj <- as.data.table(read_parquet(PROJ))

for (old in c("county_group", "county"))
  if (old %in% names(proj)) setnames(proj, old, "county_name")
print(names(proj))  
proj[, `:=`(model = as.character(model), member = as.character(member),
            scenario = as.character(scenario), county_name = as.character(county_name),
            Year = year(as.IDate(date)))]
## Parquet has five counties; the DLNM export merged Bristol + Newport.
proj[, county_name := sub(" County$", "", county_name)]
need_years <- sort(unique(c(unlist(WINDOWS), REF_YEARS)))
proj <- proj[Year %in% need_years & scenario %in% c("historical", SCENARIOS),
             .(model, member, scenario, county_name, date, Year, tmean_C)]

if ("Bristol/Newport" %in% counties) {
  ## Population-weighted merge of the two daily series. Weights are approximate
  ## 2020 census totals; swap in your own ZIP-based adult weights if you prefer
  ## (the effect on a daily mean of two adjacent coastal counties is tiny).
  BN_W <- c(Bristol = 50793, Newport = 85643)
  bn <- proj[county_name %in% names(BN_W)]
  bn[, w := BN_W[county_name]]
  bn <- bn[, .(tmean_C = sum(tmean_C * w) / sum(w), n = .N),
           by = .(model, member, scenario, date, Year)]
  stopifnot(all(bn$n == 2L))            # both counties present on every date
  bn[, `:=`(county_name = "Bristol/Newport", n = NULL)]
  proj <- rbind(proj[!county_name %in% names(BN_W)], bn, use.names = TRUE)
}
if (!all(counties %in% unique(proj$county_name)))
  stop("County labels differ. Parquet has: ", paste(unique(proj$county_name), collapse = ", "),
       " | export has: ", paste(counties, collapse = ", "))
proj <- proj[county_name %in% counties, .(model, member, scenario, county_name, Year, tmean_C)]
cat(sprintf("  %s rows kept; %d models\n", format(nrow(proj), big.mark = ","), uniqueN(proj$model)))

## additive bias correction per model x member x county, to 2005-2014 obs
mod_ref <- proj[scenario == "historical" & Year %in% REF_YEARS,
                .(T_mod = mean(tmean_C)), by = .(model, member, county_name)]
mod_ref <- merge(mod_ref, as.data.table(as.data.frame(obs_ref)), by = "county_name")
mod_ref[, delta := T_obs - T_mod]
offs <- merge(unique(proj[, .(model, member, county_name)]),
              mod_ref[, .(model, member, county_name, delta)],
              by = c("model", "member", "county_name"), all.x = TRUE)
offs[, infilled := is.na(delta)]
offs[, mm := mean(delta, na.rm = TRUE), by = .(model, county_name)]        # same model, other members
offs[is.na(delta) & is.finite(mm), delta := mm]
offs[, cm := median(delta, na.rm = TRUE), by = county_name]                # last resort
offs[is.na(delta), delta := cm]
cat(sprintf("  bias correction infilled for %d of %d runs-by-county\n",
            sum(offs$infilled), nrow(offs)))
print(offs[, .(n_runs = .N, infilled = sum(infilled),
               median_shift_C = round(median(delta), 2)), by = county_name])

proj <- merge(proj, offs[, .(model, member, county_name, delta)],
              by = c("model", "member", "county_name"))
proj[, bin := gi(tmean_C + delta)]
proj[, tmean_C := NULL]

## ---- helpers for the seasonal calculation ---------------------------------
make_counts <- function(w, yrs) {
  w <- w[Year %in% yrs]
  if (!nrow(w)) return(NULL)
  w[, run := paste(model, member, sep = "|")]
  ok <- w[, .(ny = uniqueN(Year)), by = run][ny == length(yrs), run]   # full-window runs only
  w <- w[run %in% ok]
  if (!nrow(w)) return(NULL)
  cnt  <- w[, .N, by = .(run, bin)]
  runs <- unique(cnt$run)
  C <- matrix(0, length(runs), NG, dimnames = list(runs, NULL))
  C[cbind(match(cnt$run, runs), cnt$bin)] <- cnt$N
  list(C = C, model = sub("\\|.*$", "", runs))
}

## season excess per run x draw (visits per May-Sep season).
## Uses mean daily (RR - 1) x season length, so calendars with 150 or 153
## May-Sep days (360-day vs standard) give comparable seasons.
run_excess <- function(C, RR, B18) {
  md <- (C %*% (RR - 1)) / rowSums(C)
  sweep(md, 2, B18 * SEASON_DAYS, "*")
}
by_model <- function(E, model) {            # one model, one vote
  s <- rowsum(E, model)
  s / as.vector(table(factor(model, levels = rownames(s))))
}
qs <- function(x) quantile(x, c(.025, .5, .975), names = FALSE)
summarise_cell <- function(M) {            # M: models x draws
  list(tot = qs(as.vector(M)),             # models and curve together
       mod = qs(apply(M, 1, median)),      # across models only
       er  = qs(apply(M, 2, median)))      # across curve draws only
}

rows <- list(); k <- 0L
for (cty in counties) {
  cat("County:", cty, "\n")
  cd       <- proj[county_name == cty]
  hist_cd  <- cd[scenario == "historical" & Year <= 2014]
  ref_cnt  <- make_counts(hist_cd, WINDOWS[[REF_WIN]])
  stopifnot(!is.null(ref_cnt))
  inputs <- lapply(setNames(OUTCOMES, OUTCOMES), function(oc) {
    r <- get_rr(oc, cty)
    B18 <- base_B(oc, cty) / calib(r$RR, cty)
    list(r = r, B18 = B18, ref = by_model(run_excess(ref_cnt$C, r$RR, B18), ref_cnt$model))
  })
  for (scn in SCENARIOS) {
    ser  <- rbind(hist_cd, cd[scenario == scn & Year >= 2015])
    cnts <- setNames(lapply(names(WINDOWS), function(wn)
              if (wn == REF_WIN) ref_cnt else make_counts(ser, WINDOWS[[wn]])), names(WINDOWS))
    cnts <- cnts[!vapply(cnts, is.null, logical(1))]
    ## ONE model set per county x scenario, shared by every window, so changes
    ## between windows are not contaminated by models dropping in or out
    cm_all <- Reduce(intersect, lapply(cnts, function(x) unique(x$model)))
    if (length(cm_all) < 2L) next
    for (oc in OUTCOMES) {
      inp     <- inputs[[oc]]
      Ref     <- inp$ref[cm_all, , drop = FALSE]
      ref_med <- median(Ref)
      for (wn in names(cnts)) {
        cn <- cnts[[wn]]
        Ea <- by_model(run_excess(cn$C, inp$r$RR, inp$B18), cn$model)[cm_all, , drop = FALSE]
        Ed <- Ea - Ref
        sa <- summarise_cell(Ea); sc <- summarise_cell(Ed)
        ## TOTAL expected visits in this category (not just excess) = visits on an
        ## 18 C day x season length + excess, per curve draw
        st <- summarise_cell(sweep(Ea, 2, inp$B18 * SEASON_DAYS, "+"))
        Ck <- cn$C[cn$model %in% cm_all, , drop = FALSE]
        k <- k + 1L
        rows[[k]] <- data.table(
          outcome = oc, scenario = scn, county = cty, curve_used = inp$r$used,
          window = wn, window_years = paste(range(WINDOWS[[wn]]), collapse = "-"),
          n_models = length(cm_all),
          abs_med = sa$tot[2], abs_lo95 = sa$tot[1], abs_hi95 = sa$tot[3],
          change_med = sa$tot[2] - ref_med,          # difference of medians: tables add exactly
          change_lo95 = sc$tot[1], change_hi95 = sc$tot[3],
          change_lo95_models_only = sc$mod[1], change_hi95_models_only = sc$mod[3],
          change_lo95_curve_only  = sc$er[1],  change_hi95_curve_only  = sc$er[3],
          total_visits_med = st$tot[2], total_visits_lo95 = st$tot[1], total_visits_hi95 = st$tot[3],
          observed_season_visits_2005_2019 = base_B(oc, cty) * SEASON_DAYS,   # sanity check
          pct_days_beyond_curve = 100 * sum(Ck[, GRID > inp$r$tmax, drop = FALSE]) / sum(Ck),
          pct_days_above_32C    = 100 * sum(Ck[, GRID > 32, drop = FALSE]) / sum(Ck))
      }
    }
  }
}
long <- rbindlist(rows)
long[, `:=`(outcome_label = OUT_LABEL[outcome], scenario_label = SCN_LABEL[scenario])]
num <- setdiff(names(long)[vapply(long, is.numeric, logical(1))], c("n_models"))
long[, (num) := lapply(.SD, function(x) round(x, 3)), .SDcols = num]
write_with_notes(long, file.path(OUTDIR, "projected_excess_long.csv"),
                 c(NOTES_COMMON, "TABLE: all outcomes, scenarios, windows, with absolute and change values."))

## ---- 6. wide tables for the outreach team ---------------------------------
wins <- setdiff(names(WINDOWS), REF_WIN)
for (oc in OUTCOMES) for (scn in SCENARIOS) {
  d <- long[outcome == oc & scenario == scn]
  if (!nrow(d)) next
  star <- d[window == wins[1]][match(counties, county), curve_used] == "statewide"
  star[is.na(star)] <- TRUE
  for (what in c("change", "absolute")) {
    tbl <- data.frame(County = ifelse(star, paste0(counties, "**"), counties))
    if (what == "change") {                       # reference-climate total, so Baseline + Change = window total
      g0 <- d[window == REF_WIN][match(counties, county)]
      tbl$Baseline_excess_1991_2010 <- round(g0$abs_med, 1)
      tbl$Baseline_lo_1991_2010     <- round(g0$abs_lo95, 1)
      tbl$Baseline_hi_1991_2010     <- round(g0$abs_hi95, 1)
      tbl$Baseline_total_visits_1991_2010    <- round(g0$total_visits_med, 1)
      tbl$Baseline_total_visits_lo_1991_2010 <- round(g0$total_visits_lo95, 1)
      tbl$Baseline_total_visits_hi_1991_2010 <- round(g0$total_visits_hi95, 1)
    }
    use <- if (what == "change") wins else names(WINDOWS)
    for (wn in use) {
      g <- d[window == wn][match(counties, county)]
      p <- if (what == "change") c("change_med", "change_lo95", "change_hi95")
           else c("abs_med", "abs_lo95", "abs_hi95")
      tbl[[paste0(if (what == "change") "Change_" else "Excess_", wn)]] <- round(g[[p[1]]], 1)
      tbl[[paste0("Lo_", wn)]] <- round(g[[p[2]]], 1)
      tbl[[paste0("Hi_", wn)]] <- round(g[[p[3]]], 1)
    }
    note <- c(NOTES_COMMON,
              if (what == "change") NOTE_SEASON_CHANGE else NOTE_SEASON_ABS,
              paste0("OUTCOME: ", OUT_LABEL[oc], " | SCENARIO: ", SCN_LABEL[scn]))
    write_with_notes(tbl, file.path(OUTDIR, sprintf("season_%s_%s_%s.csv", what, oc, scn)), note)
  }
}

## ---- 7. diagnostics -----------------------------------------------------
cat("\nModels contributing (min / max across cells):\n")
print(long[, .(min = min(n_models), max = max(n_models)), by = scenario])
cat("\nShare of county-days hotter than the fitted curve, 2091-2100, by scenario (max over counties):\n")
print(long[window == "2100", .(pct_beyond_curve = max(pct_days_beyond_curve),
                               pct_above_32C = max(pct_days_above_32C)),
           by = .(outcome, scenario)])
cat("\nWrote tables to", OUTDIR, "\n")
