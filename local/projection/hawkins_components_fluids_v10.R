## ---------------------------------------------------------------------
## hawkins_components_fluids.R   (statewide, MJJAS, per 1,000 adults)
##
## Seven-component variance decomposition of projected warm-season
## fluid/electrolyte ED visits in Rhode Island.
##
## Everything is on ONE scale: warm-season TOTAL visits per 1,000 adults.
##   BASE18 = daily visits per 1,000 adults at the 18 C reference
##   season total = BASE18 * sum(RR over the season's days) * D
##
## Inputs:  dlnm_export_fluid.rds       (Stronghold)
##          dlnm_export.rds             (Stronghold; obs_daily_temp only)
##          loca2_county_mjjas.parquet  (loca2_to_county.py)
##          ri_zip_geo.csv              (build_ri_zip_geo.R)
##          demography_multiplier_percaptia.csv, pop_anchor.txt
## Output:  hawkins_components_all.csv, hawkins_historical.csv,
##          observed_summer_totals_all.csv
## ---------------------------------------------------------------------

library(data.table)
library(arrow)
library(MASS)
library(dlnm)
library(splines)

ROOT   <- path.expand(Sys.getenv("RI_HEAT_PROJECT", "."))   # Zenodo release: local working folder
TAG    <- "_trend1"      # "" = the df=5 files; "_trend1" = low-df trend version (Stronghold trend export)
## Utilization trend after 2019:
##   "taper"  : the fitted decline continues to TREND_HOLD_YEAR, ramps to zero by TREND_ZERO_YEAR (block 7b);
##              the hold-out fit continues the fitted trend
##   "frozen" : utilization stops declining at its 2019 end-of-window level. The projection has no
##              drift and the hold-out FIT (2020-2023) is held at that level too (its util band
##              then follows the projection's random walk). Plot with HAWKINS_BLEND=1.
TREND_SCENARIO <- "frozen" #taper

## Outcome to project.  "fluid" keeps the existing filenames (no suffix added).
## Other options: "allcause", "renal", "heat".
OUTCOME <- Sys.getenv("HAWKINS_R_OUTCOME", "fluid")   # v8: env override ("fluid", "allcause", "renal", "heat")
## v8: demography multiplier file (default = fluid-specific file, as in v7)
DEMO_FILE <- Sys.getenv("HAWKINS_DEMO", "demography_multiplier_percapita.csv")
## v8: optional output directory (default = ROOT, as in v7); used for sensitivity runs
OUT_DIR   <- Sys.getenv("HAWKINS_OUTDIR", "")

## Map OUTCOME to:
##   EXPORT_NAME : suffix of the Stronghold RDS (check ridoh_dlnm_trend_export.R)
##   CR_FIELD    : name of the cross-basis result object inside the RDS
##   COUNT_COL   : column used for observed counts in the hold-out export (H$counts)
##   OUT_SUFFIX  : appended to output CSV names ("" for fluid keeps existing names)
EXPORT_NAME <- switch(OUTCOME,
  fluid    = "fluid",
  allcause = "all_cause",   # v8 fix: file is dlnm_export_all_cause_trend1.rds; also the key in H$trend
  renal    = "intmed",
  heat     = "heat"
)
CR_FIELD <- switch(OUTCOME,
  fluid    = "cr_allcause",   # verify: this is what the fluid RDS uses today
  allcause = "cr_allcause",
  renal    = "cr_allcause",   # verify with ridoh_dlnm_trend_export.R
  heat     = "cr_allcause"    # verify with ridoh_dlnm_trend_export.R
)
COUNT_COL <- switch(OUTCOME,
  fluid    = "n_fluid",
  allcause = "n_all_cause",
  renal    = "n_intmed",
  heat     = "n_heat"
)
OUT_SUFFIX <- if (OUTCOME == "fluid") "" else paste0("_", OUTCOME)

PROJ   <- file.path(ROOT, "loca2_county_mjjas.parquet")
ZGEO   <- file.path(ROOT, "ri_zip_geo.csv")
DEMO   <- file.path(ROOT, DEMO_FILE)
OUTD   <- if (nzchar(OUT_DIR)) OUT_DIR else ROOT      # v8: output folder
OUT    <- file.path(OUTD, paste0("hawkins_components_all", OUT_SUFFIX, TAG, ".csv"))
cat(sprintf("OUTCOME = %s | export = %s | demography = %s | out = %s\n", OUTCOME, EXPORT_NAME, DEMO_FILE, OUTD))

N_DRAW  <- 200
POLY_DF <- 4
YRS     <- 2015:2100
SCEN    <- c("ssp245", "ssp370", "ssp585")
N_SEASON_DAYS <- 153                  # May 1 - Sep 30
XV_MAX  <- 45
T0      <- 32.0                       # last well-supported temperature
EXTRAP  <- "loglin"                   # "loglin" or "flat" (sensitivity)
SCEN_WT <- c(ssp245 = 0.80, ssp370 = 0.15, ssp585 = 0.05)
set.seed(20260909)

## ---------------------------------------------------------------------
## 0. Load, and put every ED quantity on the per-1,000-adults scale
## ---------------------------------------------------------------------
HAWKINS_EXPORT_DIR <- Sys.getenv("HAWKINS_EXPORT_DIR", "stronghold_export1013")   # v9: export folder (default = paper 10/13 run)
E     <- readRDS(file.path(ROOT, HAWKINS_EXPORT_DIR, paste0("dlnm_export_", EXPORT_NAME, TAG, ".rds")))
if (is.null(E$obs_daily_temp)) {   # v10: take it from the non-trend export in the SAME folder (12/14 exports on)
  E$obs_daily_temp <- readRDS(file.path(ROOT, HAWKINS_EXPORT_DIR, paste0("dlnm_export_", EXPORT_NAME, ".rds")))$obs_daily_temp
  stopifnot(!is.null(E$obs_daily_temp))
}

## end-of-window utilization level and its uncertainty (from ns(Date, df=5) trend)
TS_RAW <- E$trend_se[order(Date)]
stopifnot(all(c("Date", "tr", "se") %in% names(TS_RAW)))
TR_END <- TS_RAW[.N, tr]                       # log shift: end-of-window level vs window mean
SMOOTH_SE <- FALSE    # TRUE: 3-yr trailing mean of annual SE (damps spline edge inflation)
ts <- TS_RAW[, .(se = mean(se), tr = mean(tr)), by = .(Year = year(Date))][order(Year)]
ts[, se_s := se]
if (SMOOTH_SE) ts[, se_s := frollmean(se, 3, align = "right", fill = NA)][is.na(se_s), se_s := se]
SE_END <- if (SMOOTH_SE) ts[Year == max(Year), se_s] else TS_RAW[.N, se]   # endpoint SE, matches TR_END
cat(sprintf("trend at end of window: %+.4f (x%.3f) | SE_END: %.4f (smoothed=%s)\n",
            TR_END, exp(TR_END), SE_END, SMOOTH_SE))

POP_ANCHOR <- as.numeric(readLines(file.path(ROOT, "pop_anchor.txt")))
PSCALE     <- POP_ANCHOR / 1000       # divide counts by this -> per 1,000 adults

cr           <- E[[CR_FIELD]]
REF_YEARS    <- E$ref_years
OBS_STATE    <- E$obs_state
DRIFT_RATE   <- E$drift_rate

## scaled once, here, and never re-scaled downstream
ED_RESID_VAR <- E$ED_RESID_VAR / PSCALE^2
fit_a        <- copy(E$fitted_annual)[,    fitted_total    := fitted_total    / PSCALE]
obs_a        <- copy(E$annual_ED_visits)[, total_ED_visits := total_ED_visits / PSCALE]

BASE_MEAN <- mean(obs_a$total_ED_visits) / N_SEASON_DAYS   # mean daily, per 1,000
cat(sprintf("population anchor: %.0f adults | mean daily visits/1,000: %.4f\n",
            POP_ANCHOR, BASE_MEAN))

## ---------------------------------------------------------------------
## 1. Statewide daily temperature series from the county parquet
## ---------------------------------------------------------------------
proj <- as.data.table(read_parquet(PROJ))
setnames(proj, "county", "county_name")
proj[, `:=`(Year = year(date),
            model = as.character(model), member = as.character(member),
            scenario = as.character(scenario),
            county_name = as.character(county_name))]

zgeo <- fread(ZGEO)
cpop <- zgeo[, .(pop = sum(pop)), by = .(county_name = county)]
stopifnot(all(unique(proj$county_name) %in% cpop$county_name))

state <- merge(proj, cpop, by = "county_name")[
  , .(tmean_C = sum(tmean_C * pop) / sum(pop)),
  by = .(model, member, scenario, date, Year)]
rm(proj); gc()

cat("models per scenario:\n"); print(state[, uniqueN(model), by = scenario])

## ---------------------------------------------------------------------
## 2. Additive bias correction, per model/member
## ---------------------------------------------------------------------
mod_ref <- state[scenario == "historical" & Year %in% REF_YEARS,
                 .(T_mod = mean(tmean_C)), by = .(model, member)]
mod_ref[, delta := OBS_STATE - T_mod]

runs <- unique(state[scenario %in% SCEN, .(model, member)])
off  <- merge(runs, mod_ref[, .(model, member, delta)],
              by = c("model", "member"), all.x = TRUE)
off[, infilled := is.na(delta)]
off[infilled == TRUE, delta := median(off$delta, na.rm = TRUE)]
cat(sprintf("bias correction infilled for %d of %d models\n",
            off[infilled == TRUE, uniqueN(model)], off[, uniqueN(model)]))

fut <- merge(state[scenario %in% SCEN], off, by = c("model", "member"))
fut[, T_bc := tmean_C + delta]
rm(state); gc()

## ---------------------------------------------------------------------
## 3. Exposure-response basis, extrapolated above T0
## ---------------------------------------------------------------------
spec  <- E$model_specification
KNOTS <- spec$internal_knot_C
BK    <- spec$boundary_knots_C

XV <- seq(-15, XV_MAX, by = 0.1)
X  <- onebasis(XV, fun = "bs", degree = 2, knots = KNOTS, Boundary.knots = BK)

cf <- cr$coefficients
V  <- cr$vcov
if (ncol(X) != length(cf)) X <- cbind(1, X)
stopifnot(ncol(X) == length(cf))

cen_i <- which.min(abs(XV - 18))
lp    <- as.vector(X %*% cf)

chk <- approx(XV, exp(lp - lp[cen_i]), xout = cr$predvar)$y
cat(sprintf("max |rebuilt - exported| RR: %.2e\n",
            max(abs(chk - cr$RRfit), na.rm = TRUE)))
stopifnot(max(abs(chk - cr$RRfit), na.rm = TRUE) < 1e-6)

i0    <- which.min(abs(XV - T0))
i1    <- which.min(abs(XV - (T0 - 2)))
above <- which(XV > T0)

CF  <- MASS::mvrnorm(N_DRAW, cf, V)
LRR <- sweep(CF %*% t(X), 1, as.vector(CF %*% X[cen_i, ]))
lpc <- lp - lp[cen_i]

if (EXTRAP == "loglin") {
  slp <- (LRR[, i0] - LRR[, i1]) / (XV[i0] - XV[i1])
  LRR[, above] <- LRR[, i0] + outer(slp, XV[above] - T0)
  s0  <- (lpc[i0] - lpc[i1]) / (XV[i0] - XV[i1])
  lpc[above] <- lpc[i0] + s0 * (XV[above] - T0)
} else {
  LRR[, above] <- LRR[, i0]
  lpc[above]   <- lpc[i0]
}
RRD   <- exp(LRR)
RRfit <- exp(lpc)

rr_fit <- function(Tv) approx(XV, RRfit, xout = Tv)$y

## BASE18: daily visits per 1,000 adults AT 18 C, so that
## BASE18 * sum(RR over observed days) reproduces the observed seasonal mean
mean_rr_obs <- mean(rr_fit(E$obs_daily_temp$T_state))
BASE18 <- BASE_MEAN / mean_rr_obs
## RE-ANCHOR: the calibration above reproduces the 2005-2019 MEAN level. Shift to
## the END-of-window (2019) utilization level so the projection and the random-walk
## util term start from the same place.
BASE18_0 <- BASE18                    # window-mean calibration (tr = 0), used by the hold-out
BASE18   <- BASE18 * exp(TR_END)
cat(sprintf("mean RR over observed days: %.3f | BASE18: %.5f\n",
            mean_rr_obs, BASE18))

season_total <- function(Tv) BASE18 * sum(rr_fit(Tv))

total_draws <- function(Tv) {
  j <- findInterval(Tv, XV, all.inside = TRUE)
  w <- (Tv - XV[j]) / (XV[j + 1] - XV[j])
  d <- RRD[, j, drop = FALSE] * (1 - w) + RRD[, j + 1, drop = FALSE] * w
  BASE18 * rowSums(d)
}

print(data.table(T = c(30, 32, 35, 38, 41), RR = round(rr_fit(c(30,32,35,38,41)), 2)))

## ---------------------------------------------------------------------
## 4. Demography (per-capita, age structure only) and utilization drift
## ---------------------------------------------------------------------
ea    <- E$expected_annual
E2020 <- as.numeric(predict(lm(expected_total ~ Year, data = ea),
                            newdata = data.frame(Year = 2020)))
## v9: HAWKINS_ANCHOR_FIX=1 inverts the factor (E2020 / window mean). POP_ANCHOR is the 2020 adult
## population and BASE18 is calibrated to the window-mean level, so 2020 needs x E2020/mean, not x mean/E2020.
## Default 0 reproduces v8 / the paper figure.
ANCHOR_FIX <- Sys.getenv("HAWKINS_ANCHOR_FIX", "0") == "1"
anchor_adj <- if (ANCHOR_FIX) E2020 / mean(ea$expected_total) else mean(ea$expected_total) / E2020
cat(sprintf("demographic anchor adjustment: %.4f\n", anchor_adj))

dm <- fread(DEMO)[scenario == "ssp245", .(Year, D = D_pc, D_sd = D_pc_sd)]
demo <- CJ(Year = YRS, scenario = SCEN)[dm, on = "Year"]
demo[, `:=`(D = D * anchor_adj, D_sd = D_sd * anchor_adj)]
demo[, demog_sd := D_sd]
demo[, util_sd  := D * sqrt(SE_END^2 + DRIFT_RATE^2 * pmax(Year - 2019, 0))]

cat("\nper-capita demographic envelope (2*sd):\n")
print(demo[scenario == "ssp245" & Year %in% c(2030, 2060, 2100),
           .(Year, D = round(D, 3), envelope = round(2 * demog_sd, 3),
             util = round(2 * util_sd, 3))])

## ---------------------------------------------------------------------
## 5. Annual warm-season totals
## ---------------------------------------------------------------------
ann <- fut[Year %in% YRS, .(tot = season_total(T_bc)),
           by = .(model, member, scenario, Year)]
ann <- merge(ann, demo[, .(Year, scenario, D)], by = c("Year", "scenario"))
ann[, tot := tot * D]

lead <- fut[, .SD[member == min(member)], by = .(model, scenario)]
annd <- lead[Year %in% YRS, {
  v <- total_draws(T_bc); .(draw = seq_along(v), tot = v)
}, by = .(model, scenario, Year)]
annd <- merge(annd, demo[, .(Year, scenario, D)], by = c("Year", "scenario"))
annd[, tot := tot * D]

cat("NA rows:", ann[!is.finite(tot), .N], "\n")
stopifnot(ann[!is.finite(tot), .N] == 0)

## ---------------------------------------------------------------------
## 6. Signal / noise split
## ---------------------------------------------------------------------
ann[, tt := Year - mean(YRS)]
ann[, signal := {
  f <- lm(tot ~ poly(tt, POLY_DF, raw = TRUE), na.action = na.exclude)
  as.numeric(fitted(f))
}, by = .(model, member, scenario)]
ann[, resid := tot - signal]
ci_yr <- ann[, .(v = var(resid)), by = Year][order(Year)]
ci_yr[, clim_int := fitted(loess(v ~ Year, span = 0.5))]   # smooth year-to-year noise

mod_sig <- ann[, .(signal = mean(signal)), by = .(model, scenario, Year)]

## ---------------------------------------------------------------------
## 7. Variance components  (common-model subset for scenario terms)
## ---------------------------------------------------------------------
common <- Reduce(intersect, fut[, .(m = list(sort(unique(model)))), by = scenario]$m)
cat("models common to all scenarios:", length(common), "\n"); print(common)

scen_common <- mod_sig[model %in% common, .(signal = mean(signal)),
                       by = .(scenario, Year)]
scen_var  <- scen_common[, .(scenario = var(signal)), by = Year]
grand     <- scen_common[, .(centre = sum(signal * SCEN_WT[scenario]) /
                                       sum(SCEN_WT[scenario])), by = Year]
scen_wide <- dcast(scen_common, Year ~ scenario, value.var = "signal")

clim_mod <- mod_sig[, .(v = var(signal)), by = .(scenario, Year)
                    ][, .(clim_mod = mean(v, na.rm = TRUE)), by = Year]
epi      <- annd[, .(v = mean(tot)), by = .(draw, Year)
                 ][, .(epi = var(v)), by = Year]
demo_v   <- demo[, .(demog = mean((demog_sd / D)^2),
                     util  = mean((util_sd  / D)^2)), by = Year]

comp <- Reduce(function(a, b) merge(a, b, by = "Year"),
               list(grand, epi, clim_mod, scen_var, demo_v, scen_wide))
comp <- merge(comp, ci_yr[, .(Year, clim_int)], by = "Year")
comp[, ed_noise := ED_RESID_VAR]
comp[, `:=`(demog = demog * centre^2, util = util * centre^2)]
comp[, total := ed_noise + epi + clim_int + clim_mod + scenario + demog + util]

OBS_SD <- sd(obs_a$total_ED_visits)      # observed interannual SD, per 1,000
cat(sprintf("observed interannual SD: %.4f | residual SD: %.4f\n",
            OBS_SD, sqrt(ED_RESID_VAR)))

## random-walk volatility k such that util + ed_noise reaches OBS_SD^2 by 2100
C2100  <- comp[Year == 2100, centre]
k_need <- sqrt(max(0, (sqrt(max(0, OBS_SD^2 - ED_RESID_VAR)) / C2100)^2 - SE_END^2)) /
          sqrt(2100 - 2019)
cat(sprintf("DRIFT_RATE %.5f vs implied floor %.5f\n", abs(DRIFT_RATE), k_need))

K <- max(abs(DRIFT_RATE), k_need)
demo[, util_sd := D * sqrt(SE_END^2 + K^2 * pmax(Year - 2019, 0))]
#recompute stuff
demo_v   <- demo[, .(demog = mean((demog_sd / D)^2),
                     util  = mean((util_sd  / D)^2)), by = Year]

comp <- Reduce(function(a, b) merge(a, b, by = "Year"),
               list(grand, epi, clim_mod, scen_var, demo_v, scen_wide))
comp <- merge(comp, ci_yr[, .(Year, clim_int)], by = "Year")
comp[, ed_noise := ED_RESID_VAR]
comp[, `:=`(demog = demog * centre^2, util = util * centre^2)]
comp[, total := ed_noise + epi + clim_int + clim_mod + scenario + demog + util]

## ---------------------------------------------------------------------
## 7b. TAPERED UTILIZATION TREND  (projection assumption; TAPER <- FALSE reproduces v5)
## The fitted utilization trend (annual log-slope S_END, about -0.6%/yr) is carried on
## from the 2019 anchor at its full rate through TREND_HOLD_YEAR, then its RATE ramps
## linearly to zero at TREND_ZERO_YEAR and the level stays flat afterwards. Applied to the
## finished table, after the signal/noise split, so the polynomial smoothing cannot blur it.
## Level quantities (centre, ssp lines) scale by f; every variance that is proportional to
## the level (all but ed_noise, which is an absolute residual) scales by f^2.
## ---------------------------------------------------------------------
stopifnot(TREND_SCENARIO %in% c("taper", "frozen"))
TAPER           <- (TREND_SCENARIO == "taper")
TREND_HOLD_YEAR <- 2024
TREND_ZERO_YEAR <- 2030
S_END <- ts[.N, tr] - ts[.N - 1, tr]       # annual log-slope of the trend at the end of the window
cat(sprintf("trend slope at end of window: %+.5f /yr (DRIFT_RATE %.5f)\n", S_END, DRIFT_RATE))
taper_shift <- function(y, s = S_END, t0 = 2019, t1 = TREND_HOLD_YEAR, t2 = TREND_ZERO_YEAR) {
  a <- pmin(pmax(y - t0, 0), t1 - t0)      # years at the full rate
  b <- pmin(pmax(y - t1, 0), t2 - t1)      # years inside the ramp
  s * (a + b - b^2 / (2 * (t2 - t1)))      # cumulative log-shift vs the 2019 anchor
}
if (TAPER) {
  fv <- exp(taper_shift(comp$Year))
  lvl <- c("centre", "ssp245", "ssp370", "ssp585")
  vcols <- c("scenario", "clim_mod", "demog", "util", "clim_int", "epi")
  for (cc in lvl)   set(comp, j = cc, value = comp[[cc]] * fv)
  for (cc in vcols) set(comp, j = cc, value = comp[[cc]] * fv^2)
  comp[, total := ed_noise + epi + clim_int + clim_mod + scenario + demog + util]
  print(data.table(Year = c(2019, 2020, 2024, 2027, 2030, 2100),
                   level_factor = round(exp(taper_shift(c(2019, 2020, 2024, 2027, 2030, 2100))), 4)))
}

cat(sprintf("2020: weather SD %.4f | total SD %.4f | observed SD %.4f\n",
            sqrt(comp[Year == 2020, clim_int]), sqrt(comp[Year == 2020, total]), OBS_SD))  # v8: was hard-coded 0.0946 (fluid)



## the weighted mean must sit among the scenario lines
stopifnot(abs(comp[Year == 2030, centre] -
              comp[Year == 2030, 0.80*ssp245 + 0.15*ssp370 + 0.05*ssp585]) < 1e-6)

setcolorder(comp, c("Year", "centre", "scenario", "clim_mod", "demog", "util",
                    "clim_int", "epi", "ed_noise", "total"))
fwrite(comp, OUT)
cat("\nwrote", nrow(comp), "years ->", OUT, "\n")
print(comp[Year %in% c(2030, 2060, 2100),
           .(Year, centre = round(centre, 2),
             scen = round(100*scenario/total), mod = round(100*clim_mod/total),
             demo = round(100*demog/total),    util = round(100*util/total),
             int  = round(100*clim_int/total), epi = round(100*epi/total),
             ed   = round(100*ed_noise/total))])

## ---------------------------------------------------------------------
## 8. Historical segment, 2005-2019
## ---------------------------------------------------------------------
obs_t <- E$obs_daily_temp[, .(Date, T_state)][, Year := year(Date)]

hist_epi <- obs_t[, {
  v <- total_draws(T_state); .(draw = seq_along(v), tt = v)
}, by = Year][, .(epi = var(tt)), by = Year]

hist <- merge(fit_a, hist_epi, by = "Year")
hist <- merge(hist, ts[, .(Year, se = se_s, tr_ann = tr)], by = "Year", all.x = TRUE)
hist[is.na(se), se := 0]
hist[, `:=`(util = (fitted_total * se)^2, ed_noise = ED_RESID_VAR)]
hist[, total := ed_noise + epi + util]

## Centre of the weather-driven range for the figure: the trend term at AVERAGE
## weather. fitted_total / exp(tr) is the weather-only season sum; its mean over
## the fit window is the climatological level, which the trend then scales.
RATIO0 <- hist[, mean(fitted_total / exp(tr_ann))]
hist[, trend_level := RATIO0 * exp(tr_ann)]

fwrite(hist, file.path(OUTD, paste0("hawkins_historical", OUT_SUFFIX, TAG, ".csv")))
fwrite(obs_a[, .(Year, total = total_ED_visits)],
       file.path(OUTD, paste0("observed_summer_totals_all", OUT_SUFFIX, TAG, ".csv")))

## continuity: 2019 fitted vs 2020 projected should be close
cat(sprintf("\n2019 fitted: %.2f | 2020 projected centre: %.2f\n",
            hist[Year == 2019, fitted_total], comp[Year == 2020, centre]))


## ---------------------------------------------------------------------
## 8b. Hold-out window 2020-2023: DLNM prediction with OBSERVED weather and the
##     fitted trend CONTINUED past 2019 (ns() extends linearly beyond its boundary
##     knot), compared with observed seasonal totals. Not used in any fit.
##     Trend SE is the model's own extrapolation SE, so util grows with horizon.
##     (TREND_SCENARIO = "frozen": tr is held at TR_END and util uses the random-walk SE instead.)
##     Daily prediction = BASE18_0 * RR(T_d) * exp(tr_d), summed over the season,
##     times the demographic multiplier D (same as the projection).
## ---------------------------------------------------------------------
HOLD <- 2020:2023
HX   <- file.path(ROOT, HAWKINS_EXPORT_DIR, paste0("holdout_export", TAG, ".rds"))   # from Stronghold

total_draws_tr <- function(Tv, tr) {
  j <- findInterval(Tv, XV, all.inside = TRUE)
  w <- (Tv - XV[j]) / (XV[j + 1] - XV[j])
  d <- RRD[, j, drop = FALSE] * (1 - w) + RRD[, j + 1, drop = FALSE] * w
  BASE18_0 * as.vector(d %*% exp(tr))
}

if (file.exists(HX)) {
  H    <- readRDS(HX)
  dd   <- merge(H$temp, H$trend[[EXPORT_NAME]][, .(Date, tr, se)], by = "Date")[, Year := year(Date)]
  stopifnot(setequal(unique(dd$Year), HOLD))
  print(dd[, .(days = .N, tr_mean = round(mean(tr), 4), se_mean = round(mean(se), 4)), by = Year])
  if (TREND_SCENARIO == "frozen")      # hold the fit at the 2019 level; util follows the projection's random walk
    dd[, `:=`(tr = TR_END, se = sqrt(SE_END^2 + K^2 * (Year - 2019)))]
  cat("hold-out trend scenario:", TREND_SCENARIO, "\n")
  Dh   <- demo[scenario == "ssp245" & Year %in% HOLD, .(Year, D)]
  hobs <- as.data.table(H$counts)[Year %in% HOLD, .(Year, observed = get(COUNT_COL) / PSCALE)]

  hold <- dd[, .(fitted_total = BASE18_0 * sum(rr_fit(T_state) * exp(tr)),
                 epi  = var(total_draws_tr(T_state, tr)),
                 se   = mean(se), tr = mean(tr)), by = Year]
  hold <- merge(hold, Dh, by = "Year")
  hold[, `:=`(fitted_total = fitted_total * D, epi = epi * D^2)]
  hold[, trend_level := RATIO0 * exp(tr) * D]      # same centre as the fit window, continued
  hold[, `:=`(util = (fitted_total * se)^2, ed_noise = ED_RESID_VAR)]
  hold[, total := epi + util + ed_noise]
  hold <- merge(hold, hobs, by = "Year")
  hold[, z := (observed - fitted_total) / sqrt(total)]
  print(hold[, .(Year, predicted = round(fitted_total, 3), observed = round(observed, 3),
                 pct_diff = round(100 * (observed / fitted_total - 1), 1),
                 sd = round(sqrt(total), 3), z = round(z, 2))])
  fwrite(hold[, .(Year, fitted_total, epi, util, ed_noise, total, observed, trend_level)],
         file.path(OUTD, paste0("hawkins_holdout", OUT_SUFFIX, TAG, ".csv")))
} else {
  message("hold-out skipped: ", HX, " not found (run the Stronghold hold-out export)")
}

## ---------------------------------------------------------------------
## 9. Extrapolation diagnostics
## ---------------------------------------------------------------------
stopifnot(fut[, max(T_bc)] < XV_MAX)
print(fut[Year >= 2091, .(pct_above_32 = round(100*mean(T_bc > 32), 1),
                          max_T = round(max(T_bc), 1)), by = scenario])
print(data.table(T = c(32, 35, 38, 41),
                 RR = round(rr_fit(c(32, 35, 38, 41)), 2),
                 CI_ratio = round(apply(RRD[, findInterval(c(32,35,38,41), XV)], 2,
                                        function(z) quantile(z,.975)/quantile(z,.025)), 1)))


h <- hist[, .(Year, fitted_total)]
cat(sprintf("fitted range %.2f-%.2f | max swing %.0f%% of mean | max yr-to-yr %.0f%%\n",
            min(h$fitted_total), max(h$fitted_total),
            100 * (max(h$fitted_total) - min(h$fitted_total)) / mean(h$fitted_total),
            100 * max(abs(diff(h$fitted_total))) / mean(h$fitted_total)))


## ---- exact figures for the manuscript ----
pct <- comp[, .(Year,
                clim_mod = 100*clim_mod/total, scenario = 100*scenario/total,
                clim_int = 100*clim_int/total, demog = 100*demog/total,
                util = 100*util/total, epi = 100*epi/total,
                ed_noise = 100*ed_noise/total)]

dg <- comp[, .(Year, pct = 100 * demog / total)]
cat(sprintf("age structure: max %.3f%% of variance (in %d); %.3f%% at 2100\n",
              +             max(dg$pct), dg[which.max(pct), Year], dg[Year == 2100, pct]))


cat("\n--- variance shares (%) ---\n")
print(pct[Year %in% c(2030, 2060, 2100),
          lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])

cat(sprintf("\nweather variability: %.1f%% (2030) -> %.1f%% (2060) -> %.1f%% (2100)\n",
            pct[Year==2030, clim_int], pct[Year==2060, clim_int],
            pct[Year==2100, clim_int]))
cat(sprintf("climate total (model + scenario) at 2100: %.1f%%\n",
            pct[Year==2100, clim_mod + scenario]))
cat(sprintf("age structure: max %.3f%% (%d), %.3f%% at 2100\n",
            max(pct$demog), pct[which.max(demog), Year], pct[Year==2100, demog]))
cat(sprintf("utilization drift: max %.1f%% (%d)\n",
            max(pct$util), pct[which.max(util), Year]))
cat(sprintf("exposure-response: %.1f%% (2030), %.1f%% (2100)\n",
            pct[Year==2030, epi], pct[Year==2100, epi]))
cat(sprintf("unexplained ED variation: %.1f%% (2030), %.1f%% (2100)\n",
            pct[Year==2030, ed_noise], pct[Year==2100, ed_noise]))

## crossover: when climate (model + scenario) overtakes weather variability
cx <- pct[clim_mod + scenario > clim_int, min(Year)]
