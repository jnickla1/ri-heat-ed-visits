## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
library(data.table)
library(dlnm)
library(lubridate)
library(splines)

# Required handoff objects:
#   ed_release_component  <- copy(expanded_outcomes) from core1.R
#   ed_admit_component <- copy(expanded_outcomes) from core1inpt.R



required_objects <- c("ed_release_component", "ed_admit_component")
missing_objects <- required_objects[!vapply(required_objects, exists, logical(1),
                                             inherits = TRUE)]
if (length(missing_objects)) {
  ed_release_component <- readRDS("ed_release_component.rds")
  ed_admit_component <- readRDS("ed_admit_component.rds")
  print(file.mtime("ed_release_component.rds"))
  print(file.mtime("ed_admit_component.rds"))
}

missing_objects <- required_objects[!vapply(required_objects, exists, logical(1),
                                            inherits = TRUE)]

if (length(missing_objects)) {
  stop("Missing handoff object(s): ", paste(missing_objects, collapse = ", "))
}

release_dt <- copy(as.data.table(ed_release_component))
inpatient_dt <- copy(as.data.table(ed_admit_component))

norm_zip <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("\\.0+$", "", x)
  numeric_zip <- suppressWarnings(as.integer(x))
  result <- rep(NA_character_, length(x))
  valid <- !is.na(numeric_zip) & numeric_zip >= 0 & numeric_zip <= 99999
  result[valid] <- sprintf("%05d", numeric_zip[valid])
  result
}

for (dt in list(release_dt, inpatient_dt)) {
  dt[, Date := as.Date(Date)]
  dt[, ZCTAA := norm_zip(ZCTAA)]
}

if (anyDuplicated(release_dt, by = c("Date", "ZCTAA"))) {
  stop("ed_release_component contains duplicate Date-ZCTAA rows.")
}
if (anyDuplicated(inpatient_dt, by = c("Date", "ZCTAA"))) {
  stop("ed_admit_component contains duplicate Date-ZCTAA rows.")
}

outcome_list <- c(
  "all_cause", "heat", "intmed", "intmed_admit",
  "fluid", "fluid_heat", "fluid_noheat", "intmed_heat"
)
outcome_columns <- paste0("n_", outcome_list)

required_component_columns <- c(
  "Date", "ZCTAA", "expected_ed", "log_expected_ed", outcome_columns
)

for (object_name in c("release_dt", "inpatient_dt")) {
  object <- get(object_name)
  missing_columns <- setdiff(required_component_columns, names(object))
  if (length(missing_columns)) {
    stop(object_name, " is missing: ", paste(missing_columns, collapse = ", "))
  }
}

# Recover the expected count from log_expected_ed only when expected_ed is
# missing. The two offsets must be added on the count scale, never the log scale.
make_component <- function(dt, source_name) {
  dt <- copy(dt)
  dt[, expected_component := fifelse(
    is.finite(expected_ed) & expected_ed > 0,
    expected_ed,
    exp(log_expected_ed)
  )]

  result <- dt[, c(
    list(
      Date = Date,
      ZCTAA = ZCTAA,
      source = source_name,
      expected_component = expected_component
    ),
    mget(outcome_columns)
  )]
  result
}

component_rows <- rbindlist(list(
  make_component(release_dt, "treat_and_release"),
  make_component(inpatient_dt, "inpatient")
), use.names = TRUE)

combined_counts <- component_rows[, c(
  list(expected_ed = sum(expected_component, na.rm = TRUE)),
  lapply(.SD, sum, na.rm = TRUE)
), by = .(Date, ZCTAA), .SDcols = outcome_columns]

combined_counts[, log_expected_ed := log(expected_ed)]

# Use the release object for common temperature and calendar fields. Remove its
# cohort-specific outcomes and offset before attaching combined values.
drop_columns <- c(
  "expected_ed", "log_expected_ed", "expected_component", outcome_columns,
  grep("^outcome_.*_(early|late)$", names(release_dt), value = TRUE)
)
base_columns <- setdiff(names(release_dt), drop_columns)
combined_outcomes <- merge(
  release_dt[, ..base_columns],
  combined_counts,
  by = c("Date", "ZCTAA"),
  all.x = TRUE
)

setnafill(combined_outcomes, type = "const", fill = 0, cols = outcome_columns)

# Validate that summing the two mutually exclusive components preserved totals.
component_totals <- component_rows[, lapply(.SD, sum, na.rm = TRUE),
                                   .SDcols = outcome_columns]
combined_totals <- combined_outcomes[, lapply(.SD, sum, na.rm = TRUE),
                                     .SDcols = outcome_columns]
stopifnot(isTRUE(all.equal(component_totals, combined_totals,
                           check.attributes = FALSE)))

source_totals <- component_rows[, lapply(.SD, sum, na.rm = TRUE),
                                by = source, .SDcols = outcome_columns]
combined_total_row <- combined_outcomes[, c(
  list(source = "combined"),
  lapply(.SD, sum, na.rm = TRUE)
), .SDcols = outcome_columns]
print(rbindlist(list(source_totals, combined_total_row), use.names = TRUE))

# -----------------------------------------------------------------------------
# Warm-season cohort and holiday indicators
# -----------------------------------------------------------------------------

df_warm_season <- combined_outcomes[Month %in% 5:9 & Year %in% 2005:2019]
df_warm_season[, ZCTAA := factor(ZCTAA)]

last_weekday <- function(year, month, weekday) {
  dates <- seq(as.Date(sprintf("%d-%02d-01", year, month)),
               by = "day", length.out = 31)
  dates <- dates[lubridate::month(dates) == month]
  tail(dates[lubridate::wday(dates, week_start = 1) == weekday], 1)
}

nth_weekday <- function(year, month, weekday, n) {
  dates <- seq(as.Date(sprintf("%d-%02d-01", year, month)),
               by = "day", length.out = 31)
  dates <- dates[lubridate::month(dates) == month]
  dates[lubridate::wday(dates, week_start = 1) == weekday][n]
}

make_holiday_table <- function(years) {
  rbindlist(lapply(years, function(year) {
    data.table(
      Year = year,
      memorial_day = last_weekday(year, 5, 1),
      july4 = as.Date(sprintf("%d-07-04", year)),
      labor_day = nth_weekday(year, 9, 1, 1)
    )
  }))
}

df_warm_season <- merge(
  df_warm_season,
  make_holiday_table(sort(unique(df_warm_season$Year))),
  by = "Year",
  all.x = TRUE
)

df_warm_season[, memorial_m1 := as.integer(Date == memorial_day - 1)]
df_warm_season[, memorial_0  := as.integer(Date == memorial_day)]
df_warm_season[, memorial_p1 := as.integer(Date == memorial_day + 1)]
df_warm_season[, july4_m1 := as.integer(Date == july4 - 1)]
df_warm_season[, july4_0  := as.integer(Date == july4)]
df_warm_season[, july4_p1 := as.integer(Date == july4 + 1)]
df_warm_season[, labor_m1 := as.integer(Date == labor_day - 1)]
df_warm_season[, labor_0  := as.integer(Date == labor_day)]
df_warm_season[, labor_p1 := as.integer(Date == labor_day + 1)]

holiday_terms <- c(
  "memorial_m1", "memorial_0", "memorial_p1",
  "july4_m1", "july4_0", "july4_p1",
  "labor_m1", "labor_0", "labor_p1"
)
holiday_part <- paste(holiday_terms, collapse = " + ")

# -----------------------------------------------------------------------------
# Shared DLNM fitter
# -----------------------------------------------------------------------------

fit_ridoh_dlnm <- function(data, outcome,
                           knot_percentiles = 50,
                           lag_days = 10,
                           lag_knots = 2,
                           trend_df = 5,
                           center = 18,
                           prediction_from = 15,
                           prediction_to = 32,
                           cumulative_lag = c(0, 10)) {
  lag_columns <- paste0("b", 0:lag_days)
  temperature_history <- as.matrix(data[, ..lag_columns])
  basis_range <- range(temperature_history, na.rm = TRUE)
  observed_range <- range(data$b0, na.rm = TRUE)

  prediction_from <- max(prediction_from, observed_range[1])
  prediction_to <- min(prediction_to, observed_range[2])
  prediction_grid <- seq(ceiling(prediction_from * 10) / 10,
                         floor(prediction_to * 10) / 10,
                         by = 0.1)

  if (any(!is.finite(c(basis_range, prediction_grid, center))) ||
      !length(prediction_grid)) {
    stop("Invalid temperature range for ", outcome)
  }

  argvar <- list(
    fun = "bs",
    degree = 2,
    knots = unname(quantile(data$b0, knot_percentiles / 100,
                            na.rm = TRUE)),
    Boundary.knots = basis_range
  )

  basis <- crossbasis(
    temperature_history,
    lag = lag_days,
    argvar = argvar,
    arglag = list(knots = logknots(lag_days, lag_knots))
  )

  model_formula <- as.formula(paste0(
    outcome,
    " ~ basis + dow + ns(yday, df = 6) + ns(Date, df = ", trend_df,
    ") + ZCTAA + offset(log_expected_ed) + ", holiday_part
  ))

  model <- glm(model_formula, family = quasipoisson, data = data,
               na.action = "na.exclude")
  prediction <- crosspred(basis, model, cen = center, at = prediction_grid,
                          lag = cumulative_lag)
  reduced <- crossreduce(basis, model, type = "overall", cen = center,
                         at = prediction_grid, lag = cumulative_lag)

  list(
    outcome = outcome,
    n_encounters = sum(data[[outcome]], na.rm = TRUE),
    basis = basis,
    model = model,
    prediction = prediction,
    reduced = reduced
  )
}

primary_outcomes <- c("n_all_cause", "n_intmed", "n_fluid", "n_heat")

combined_models_one_knot <- setNames(lapply(primary_outcomes, function(outcome) {
  message("Fitting combined one-knot model for ", outcome)
  fit_ridoh_dlnm(df_warm_season, outcome, knot_percentiles = 50)
}), sub("^n_", "", primary_outcomes))

combined_models_two_knots <- setNames(lapply(primary_outcomes, function(outcome) {
  message("Fitting combined two-knot model for ", outcome)
  fit_ridoh_dlnm(df_warm_season, outcome, knot_percentiles = c(50, 90))
}), sub("^n_", "", primary_outcomes))

extract_exact_percentile_estimates <- function(
    model_list, exposure_data,
    percentiles = c(0.85, 0.90, 0.95, 0.99)) {
  temperatures <- unname(quantile(exposure_data$b0, percentiles,
                                  na.rm = TRUE))

  rbindlist(lapply(names(model_list), function(outcome) {
    result <- model_list[[outcome]]
    basis <- result$basis
    model <- result$model
    exact <- crossreduce(basis, model, type = "overall", cen = 18,
                         at = temperatures, lag = c(0, 10))

    data.table(
      outcome = outcome,
      total_N = result$n_encounters,
      percentile = paste0("p", percentiles * 100),
      temperature_C = temperatures,
      RR = exact$RRfit,
      lower_95_CI = exact$RRlow,
      upper_95_CI = exact$RRhigh
    )
  }))
}

combined_one_knot_estimates <- extract_exact_percentile_estimates(
  combined_models_one_knot, df_warm_season
)
combined_two_knot_estimates <- extract_exact_percentile_estimates(
  combined_models_two_knots, df_warm_season
)

print(combined_one_knot_estimates)
print(combined_two_knot_estimates)
fwrite(combined_one_knot_estimates, "combined_one_knot_estimates.csv")
fwrite(combined_two_knot_estimates, "combined_two_knot_estimates.csv")

outcome_labels <- c(
  all_cause = "All ED Visits",
  intmed = "Renal Dx",
  fluid = "Fluid/Electrolyte Dx",
  heat = "Explicit Heat-Related Dx"
)

source(file.path(ROOT, "RIDOH_scripts_current/plot_combined_dlnm_vertical.R"))
# 
# png(file.path(ROOT, "AnnalsED_figures/combined_dlnm_curves_adults18_may_september.png"),
#     width = 2400, height = 650, res = 280)
# old_par <- par(mfrow = c(1, 4), mar = c(4.5, 4.5, 3, 1))
# for (outcome in names(combined_models_one_knot)) {
#   plot(combined_models_one_knot[[outcome]]$reduced,
#        xlab = "Mean temperature (°C)",
#        ylab = "Cumulative relative risk",
#        main = outcome_labels[[outcome]],
#        col = ridoh_curve_color(outcome),
#        ci.arg = ridoh_curve_ci(outcome)
#   )
#   abline(h = 1, col = "gray50", lty = 2)
# }
# par(old_par)

# dev.off()

library(data.table)

# ---- Primary-model effect estimates ----
est <- copy(as.data.table(combined_one_knot_estimates))

# remove this line once outcome is named renal upstream
est[outcome == "intmed", outcome := "renal"]

est <- est[
  percentile %in% c("p85", "p95", "p99"),
  .(outcome, percentile, RR, lower_95_CI, upper_95_CI)
]

est[, RR_CI := sprintf(
  "%.2f (%.2f–%.2f)",
  RR, lower_95_CI, upper_95_CI
)]

est_wide <- dcast(
  est,
  outcome ~ percentile,
  value.var = "RR_CI"
)

setnames(
  est_wide,
  c("p85", "p95", "p99"),
  c("RR at p85", "RR at p95", "RR at p99")
)


# ---- Encounter counts, computed from this run ----
cnt_cols <- c(all_cause = "n_all_cause", renal = "n_intmed", fluid = "n_fluid", heat = "n_heat")
ws_keys  <- unique(df_warm_season[, .(Date, ZCTAA = as.character(ZCTAA))])
ws_rows  <- component_rows[ws_keys, on = .(Date, ZCTAA), nomatch = 0L]
by_src   <- ws_rows[, lapply(.SD, sum, na.rm = TRUE), by = source, .SDcols = unname(cnt_cols)]

counts <- data.table(
  outcome       = names(cnt_cols),
  total         = sapply(cnt_cols, function(cl) sum(df_warm_season[[cl]], na.rm = TRUE)),
  treat_release = unlist(by_src[source == "treat_and_release", ..cnt_cols]),
  hospitalized  = unlist(by_src[source == "inpatient", ..cnt_cols])
)
stopifnot(isTRUE(all.equal(counts$total, counts$treat_release + counts$hospitalized)))
print(counts)

counts[, hosp_pct := 100 * hospitalized / total]

counts[, `:=`(
  `Total ED presentations` =
    format(total, big.mark = ",", scientific = FALSE),
  
  `Treat/release, n` =
    format(treat_release, big.mark = ",", scientific = FALSE),
  
  `Hospitalized, n (%)` =
    sprintf(
      "%s (%.1f%%)",
      format(hospitalized, big.mark = ",", scientific = FALSE),
      hosp_pct
    )
)]


# ---- Assemble table ----
table1 <- merge(
  counts[, .(
    outcome,
    `Total ED presentations`,
    `Treat/release, n`,
    `Hospitalized, n (%)`
  )],
  est_wide,
  by = "outcome"
)

# Desired row order and display labels
table1[, order := match(
  outcome,
  c("all_cause", "renal", "fluid", "heat")
)]
setorder(table1, order)

table1[, Outcome := fifelse(
  outcome == "all_cause", "All-cause",
  fifelse(outcome == "renal", "Renal",
          fifelse(outcome == "fluid", "Fluid/electrolyte",
                  "Explicit heat illness"))
)]

table1[, c("outcome", "order") := NULL]

setcolorder(table1, c(
  "Outcome",
  "Total ED presentations",
  "Treat/release, n",
  "Hospitalized, n (%)",
  "RR at p85",
  "RR at p95",
  "RR at p99"
))

print(table1)

# Easy export for Word/Excel
fwrite(table1, file.path(ROOT, "AnnalsED_figures/Table1_main_results.csv"))

###EXPORTING MODEL FROM STRONGHOLD FOR 4th FIGURE

library(data.table)

allcause_result <- combined_models_one_knot$all_cause
allcause_model  <- allcause_result$model
cr_allcause     <- allcause_result$reduced

# ------------------------------------------------------------------
# Long-term trend contribution
# ------------------------------------------------------------------

term_predictions <- predict(
  allcause_model,
  type = "terms"
)

trend_column <- grep(
  "^ns\\(Date",
  colnames(term_predictions),
  value = TRUE
)

stopifnot(length(trend_column) == 1L)
stopifnot(nrow(term_predictions) == nrow(df_warm_season))

dr <- data.table(
  Date = df_warm_season$Date,
  tr = term_predictions[, trend_column]
)[
  is.finite(tr),
  .(tr = mean(tr)),
  by = Date
][order(Date)]

# Endpoint change is more accurately called total drift than diff(range()).
drift_total <- dr[.N, tr] - dr[1, tr]

drift_rate <- unname(
  coef(lm(tr ~ as.numeric(Date), data = dr))[2] * 365.25
)

cat(sprintf(
  "In-sample log drift: %.3f total (%.2f%%/year equivalent)\n",
  drift_total,
  100 * (exp(drift_rate) - 1)
))

DRIFT_RATE <- drift_rate

# ------------------------------------------------------------------
# Objects the local Hawkins scripts need but this script doesn't build
# ------------------------------------------------------------------

REF_YEARS <- 2005:2014   # bias-correction reference window

## 1. base_daily: mean daily all-cause visits over the MJJAS season
#base_daily_allcause <- mean(daily_ED_visits$total_ED_visits, na.rm = TRUE)
daily_ED_visits <- df_warm_season[, .(total_ED_visits = sum(n_all_cause, na.rm = TRUE)),
                                  by = Date]
base_daily_allcause <- mean(daily_ED_visits$total_ED_visits, na.rm = TRUE)

## 2. obs_state: statewide mean MJJAS temperature over the reference window,
##    weighted by expected_ed so it reflects where visits actually originate
obs_state <- df_warm_season[
  Year %in% REF_YEARS & is.finite(b0) & is.finite(expected_ed),
  .(T = sum(b0 * expected_ed) / sum(expected_ed)), by = Date
][, mean(T)]

## 3. ED_RESID_VAR: year-to-year variance the temperature model does not explain
fitted_counts <- predict(allcause_model, type = "response")
resid_dt <- data.table(
  Year = df_warm_season$Year,
  obs  = df_warm_season$n_all_cause,
  fit  = as.numeric(fitted_counts)
)[is.finite(fit), .(obs = sum(obs), fit = sum(fit)), by = Year]

ED_RESID_VAR <- var(resid_dt$obs - resid_dt$fit)
cat(sprintf("ED residual SD: %.0f visits/season (%.1f%% of mean)\n",
            sqrt(ED_RESID_VAR),
            100 * sqrt(ED_RESID_VAR) / mean(resid_dt$obs)))

## statewide daily observed temperature (temperature only, no ED data)
obs_daily_temp <- df_warm_season[
  is.finite(b0) & is.finite(expected_ed),
  .(T_state = sum(b0 * expected_ed) / sum(expected_ed)), by = Date][order(Date)]

## fitted seasonal totals from the DLNM
fitted_annual <- data.table(
  Year = df_warm_season$Year,
  fit  = as.numeric(predict(allcause_model, type = "response"))
)[is.finite(fit), .(fitted_total = sum(fit)), by = Year][order(Year)]

## (a) SE of the long-term trend, for the retrospective utilization band
tp <- predict(allcause_model, type = "terms", se.fit = TRUE)
trend_col <- grep("^ns\\(Date", colnames(tp$fit), value = TRUE)
trend_se <- data.table(
  Date = df_warm_season$Date,
  tr   = tp$fit[, trend_col],
  se   = tp$se.fit[, trend_col]
)[is.finite(tr), .(tr = mean(tr), se = mean(se)), by = Date][order(Date)]

## (b) annual expected_ed totals, to anchor D to the fitting window
expected_annual <- df_warm_season[, .(expected_total = sum(expected_ed, na.rm = TRUE)),
                                  by = Year][order(Year)]

export_one <- function(nm) {
  res <- combined_models_one_knot[[nm]]
  mdl <- res$model
  tp <- predict(mdl, type = "terms", se.fit = TRUE)
  tc <- grep("^ns\\(Date", colnames(tp$fit), value = TRUE)
  dr <- data.table(Date = df_warm_season$Date,
                   tr = tp$fit[, tc], se = tp$se.fit[, tc]
  )[is.finite(tr), .(tr = mean(tr), se = mean(se)), by = Date][order(Date)]
  
  ycol <- paste0("n_", nm)
  fa <- data.table(Year = df_warm_season$Year,
                   obs = df_warm_season[[ycol]],
                   fit = as.numeric(predict(mdl, type = "response"))
  )[is.finite(fit), .(fitted_total = sum(fit), obs_total = sum(obs)), by = Year][order(Year)]
  
  list(cr_allcause  = res$reduced,
       base_daily   = mean(fa$obs_total) / uniqueN(df_warm_season$Date) *
         uniqueN(df_warm_season$Date) / uniqueN(df_warm_season$Year),
       fitted_annual = fa[, .(Year, fitted_total)],
       annual_ED_visits = fa[, .(Year, total_ED_visits = obs_total)],
       ED_RESID_VAR = var(fa$obs_total - fa$fitted_total),
       trend_se     = dr,
       drift_rate   = unname(coef(lm(tr ~ as.numeric(Date), data = dr))[2] * 365.25),
       model_specification = list(center_C = 18, lag = c(0, 10), season = "MJJAS",
                                  internal_knot_C  = attr(res$basis, "argvar")$knots,
                                  boundary_knots_C = attr(res$basis, "argvar")$Boundary.knots),
       obs_state = obs_state, ref_years = REF_YEARS,
       obs_daily_temp = obs_daily_temp,   # 2026-12-13: statewide daily temperature (no ED counts); used by hawkins_components_fluids_v9.R
       expected_annual = expected_annual)
}

for (nm in c("all_cause", "fluid", "intmed", "heat"))
  saveRDS(export_one(nm),
          sprintf(file.path(ROOT, "AnnalsED_figures/dlnm_export_%s.rds"), nm))

## ---- combined age-sex ED rates, for the demographic projection ----------
r_rel <- fread(file.path(ROOT, "SB-DLNM/ed_rates_release.csv"))
r_inp <- fread(file.path(ROOT, "SB-DLNM/ed_rates_inpatient.csv"))

setnames(r_rel, "rate_per_person_day", "rate_release")
setnames(r_inp, "rate_per_person_day", "rate_inpatient")

ed_rates <- merge(r_rel, r_inp, by = c("sex", "agegrp"), all = TRUE)
stopifnot(!anyNA(ed_rates))

## sum on the RATE scale, matching how make_component() sums the offsets
ed_rates[, rate := rate_release + rate_inpatient]

## check against the offset actually used in the model
implied <- combined_outcomes[, mean(expected_ed, na.rm = TRUE)] *
  uniqueN(combined_outcomes$ZCTAA)
cat(sprintf("mean statewide daily expected (from offset): %.1f\n",
            combined_outcomes[, .(s = sum(expected_ed, na.rm = TRUE)),
                              by = Date][, mean(s)]))

print(ed_rates[order(agegrp, sex), .(sex, agegrp,
                                     rate = signif(rate, 3),
                                     pct_inpt = round(100 * rate_inpatient / rate, 1))])

fwrite(ed_rates[, .(sex, agegrp, rate)],
       file.path(ROOT, "AnnalsED_figures/ed_rates_by_agesex.csv"))

## ---- combined age-sex ED rates, for the demographic projection ----------
r_rel <- fread(file.path(ROOT, "SB-DLNM/ed_rates_release_fluid.csv"))
r_inp <- fread(file.path(ROOT, "SB-DLNM/ed_rates_inpatient_fluid.csv"))

setnames(r_rel, "rate_per_person_day", "rate_release")
setnames(r_inp, "rate_per_person_day", "rate_inpatient")

ed_rates <- merge(r_rel, r_inp, by = c("sex", "agegrp"), all = TRUE)
stopifnot(!anyNA(ed_rates))

## sum on the RATE scale, matching how make_component() sums the offsets
ed_rates[, rate := rate_release + rate_inpatient]

## check against the offset actually used in the model
implied <- combined_outcomes[, mean(expected_ed, na.rm = TRUE)] *
  uniqueN(combined_outcomes$ZCTAA)
cat(sprintf("mean statewide daily expected (from offset): %.1f\n",
            combined_outcomes[, .(s = sum(expected_ed, na.rm = TRUE)),
                              by = Date][, mean(s)]))

print(ed_rates[order(agegrp, sex), .(sex, agegrp,
                                     rate = signif(rate, 3),
                                     pct_inpt = round(100 * rate_inpatient / rate, 1))])

fwrite(ed_rates[, .(sex, agegrp, rate)],
       file.path(ROOT, "AnnalsED_figures/ed_rates_by_agesex_fluid.csv"))



HOLD_YEARS    <- 2020:2023
OUT_DIR       <- file.path(ROOT, "AnnalsED_figures")
hold_outcomes <- c("all_cause", "fluid", "intmed", "heat")

df_hold <- combined_outcomes[Month %in% 5:9 & Year %in% HOLD_YEARS]
df_hold[, Date := as.Date(Date)]
stopifnot(setequal(unique(df_hold$Year), HOLD_YEARS))
stopifnot(all(is.finite(df_hold$b0)), all(is.finite(df_hold$expected_ed)))

## observed seasonal counts (compare with 2019 to catch a silently empty year)
counts_hold <- df_hold[, lapply(.SD, sum, na.rm = TRUE), by = Year,
                       .SDcols = paste0("n_", hold_outcomes)][order(Year)]
print(counts_hold)
print(df_warm_season[Year == 2019, lapply(.SD, sum), .SDcols = paste0("n_", hold_outcomes)])
stopifnot(all(counts_hold$n_all_cause > 0))

## statewide daily temperature, same weighting as obs_daily_temp
temp_hold <- df_hold[, .(T_state = sum(b0 * expected_ed) / sum(expected_ed)),
                     by = Date][order(Date)]

## Continue the fitted ns(Date) trend past 2019 and get its extrapolation SE.
## Rebuilds the basis from the model's own stored knots (predvars), so it matches
## predict(type = "terms") exactly; the check below proves it on the fit window.
trend_extender <- function(mdl) {
  cols <- grep("^ns\\(Date", names(coef(mdl)))
  pv   <- as.list(attr(mdl$terms, "predvars"))
  idx  <- which(vapply(pv, function(e) is.call(e) &&
                         grepl("^ns\\(Date", paste(deparse(e), collapse = "")), logical(1)))
  stopifnot(length(cols) > 0, length(idx) == 1L)
  avx <- colMeans(model.matrix(mdl)[, cols, drop = FALSE])
  b   <- coef(mdl)[cols]
  V   <- vcov(mdl)[cols, cols]
  function(dates) {
    X  <- eval(pv[[idx]], list(Date = dates), globalenv())
    Xc <- sweep(matrix(as.numeric(X), nrow = length(dates)), 2, avx)
    data.table(Date = dates, tr = as.vector(Xc %*% b),
               se = sqrt(rowSums((Xc %*% V) * Xc)))
  }
}

hold_dates <- sort(unique(df_hold$Date))
trend_hold <- lapply(setNames(hold_outcomes, hold_outcomes), function(nm) {
  mdl <- combined_models_one_knot[[nm]]$model
  f   <- trend_extender(mdl)
  tp  <- predict(mdl, type = "terms", se.fit = TRUE)
  tc  <- grep("^ns\\(Date", colnames(tp$fit), value = TRUE)
  ref <- data.table(Date = df_warm_season$Date, tr = tp$fit[, tc], se = tp$se.fit[, tc]
  )[is.finite(tr), .(tr = mean(tr), se = mean(se)), by = Date][order(Date)]
  mine <- f(ref$Date)
  cat(sprintf("%s: max |tr diff| %.2e | max |se diff| %.2e (fit window)\n", nm,
              max(abs(mine$tr - ref$tr)), max(abs(mine$se - ref$se))))
  stopifnot(max(abs(mine$tr - ref$tr)) < 1e-6, max(abs(mine$se - ref$se)) < 1e-6)
  out <- f(hold_dates)
  print(out[, .(tr = round(mean(tr), 4), se = round(mean(se), 4)), by = .(Year = year(Date))])
  out
})

saveRDS(list(temp = temp_hold, counts = counts_hold, trend = trend_hold,
             hold_years = HOLD_YEARS),
        file.path(OUT_DIR, "holdout_export.rds"))



###TEST if trend fit DOF matters
if(FALSE){
fits <- lapply(c(1, 2, 3, 5), function(k)
  fit_ridoh_dlnm(df_warm_season, "n_heat", knot_percentiles = 50, trend_df = k))
names(fits) <- paste0("df", c(1, 2, 3, 5))

phi <- summary(fits$df5$model)$dispersion        # same phi for every model

qaic <- function(m) {
  ll <- suppressWarnings(sum(dpois(m$y, m$fitted.values, log = TRUE)))
  -2 * ll / phi + 2 * sum(!is.na(coef(m)))
}

grid <- c(20, 25, 28, 30, 32)    # your prediction grid stops at 32 C
for (nm in names(fits)) {
  r  <- fits[[nm]]$reduced
  rr <- approx(r$predvar, r$RRfit, xout = grid)$y
  cat(sprintf("%s  QAIC=%.1f  RR@%s: %s\n", nm, qaic(fits[[nm]]$model),
              paste(grid, collapse = "/"), paste(round(rr, 3), collapse = " / ")))
}}

#DIAGNOSTIC BLOCK
if(FALSE){
ed_census <- function(dt, date_col) {
  d  <- as.data.table(dt); nm <- names(d)
  pick <- function(v) { h <- nm[tolower(nm) == tolower(v)]; if (length(h)) h[1] else NA_character_ }
  pfx <- substr(date_col, 1, 1)
  pc <- pick(paste0(pfx, "provider")); cc <- pick(paste0(pfx, "campus"))
  if (is.na(pc)) stop("no provider column in ", deparse(substitute(dt)))
  d[month(get(date_col)) %in% 5:9,
    .(n = .N),
    by = .(year     = year(get(date_col)),
           provider = as.character(get(pc)),
           campus   = if (is.na(cc)) NA_character_ else as.character(get(cc)))]
}
cen <- rbind(ed_census(early, "Hasasdate"), ed_census(late, "Hasasdate"))
cen <- cen[, .(n = sum(n)), by = .(year, provider, campus)]

# 1) which hospital/campus reported ED visits in which warm seasons (counts <11 masked)
wide <- dcast(cen[year %in% 2005:2019], provider + campus ~ year, value.var = "n", fill = 0)
yrs  <- setdiff(names(wide), c("provider", "campus"))
wide[, (yrs) := lapply(.SD, function(v) fifelse(v == 0, "-", fifelse(v < 11, "<11", "x"))), .SDcols = yrs]
print(wide)

# 2) summary: first/last year and number of seasons present
print(cen[year %in% 2005:2019 & n > 0,
          .(first = min(year), last = max(year), seasons = uniqueN(year)),
          by = .(provider, campus)][order(provider, campus)])
cat("Distinct provider-campus units with ED visits 2005-2019:",
    uniqueN(cen[year %in% 2005:2019 & n > 0, .(provider, campus)]), "\n")

# --- Sankey cache rebuild ---
all_tmp <- rbindlist(list(tmp_ed, tmp_ip), fill=TRUE)
n_all      <- nrow(all_tmp)
n_summer   <- all_tmp[mo %in% 5:9, .N]
n_precovid <- all_tmp[mo %in% 5:9 & yr %in% 2005:2019, .N]
n_adult    <- all_tmp[mo %in% 5:9 & yr %in% 2005:2019 & !is.na(age) & age >= 18, .N]
cat(sprintf("n_all=%d  n_summer=%d  n_precovid=%d  n_adult=%d\n",
            n_all, n_summer, n_precovid, n_adult))
# n_adult: compare with Table 1

saveRDS(
  list(shared_n      = c(n_all, n_summer, n_precovid, n_adult),
       n_unknown     = 0L,
       county_counts = data.frame(
         county = c("Bristol","Kent","Newport","Providence","Washington"),
         n      = c(0L, 0L, 0L, 0L, 0L))),
  file.path(OUT_DIR, "sankey_counts_cache.rds")
)
message("Saved sankey_counts_cache.rds")}