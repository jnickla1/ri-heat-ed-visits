## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
# XDX: copy of ridoh_dlnm_shared_core1combined_sens.R fitting 7 outcomes (adds cardio, resp, mental); outputs to sensitivity/extra_dx/.
# SENS: SENSITIVITY VERSION of ridoh_dlnm_shared_core1combined.R. Fig 1 + Table 1 only.
# SENS: Run AFTER core1_sens and core1inpt_sens with the same SENS_METRIC. Everything runs in the
# SENS: private environment sens_envs[[SENS_METRIC]]; results are kept in the global list
# SENS: sens_results[[SENS_METRIC]]; files go only to .../AnnalsED_figures/sensitivity/<metric>/.
# SENS: Omitted vs. the original: two-knot models, Figure-4 export (dlnm_export_*.rds, holdout_export.rds,
# SENS: ed_rates*.csv). Nothing here writes to the main output paths.
# SENS: ---- sensitivity preamble (same lines in core1/core1inpt/combined) ----
if (!exists("SENS_METRIC")) SENS_METRIC <- "mean_temp"   # SENS: set once per R session, BEFORE sourcing
stopifnot(length(SENS_METRIC) == 1,
          SENS_METRIC %in% c("mean_temp", "tmin", "tmax", "hi_mean", "hi_min", "hi_max"))
if (!exists("sens_envs")) sens_envs <- list()            # SENS: one private environment per metric
stopifnot("run core1_sens.R and core1inpt_sens.R first with this SENS_METRIC" =
          !is.null(sens_envs[[SENS_METRIC]]))            # SENS
if (!exists("sens_results")) sens_results <- list()      # SENS
local({                                                  # SENS: body runs inside that environment
sens_E <- environment()                                  # SENS
stopifnot(identical(sens_metric_used, SENS_METRIC))      # SENS
sens_out_dir <- file.path(file.path(ROOT, "AnnalsED_figures/sensitivity"), "extra_dx")  # XDX: separate folder  # SENS
stopifnot(grepl("/sensitivity/", sens_out_dir, fixed = TRUE))  # SENS: never the main output folder
dir.create(sens_out_dir, recursive = TRUE, showWarnings = FALSE)  # SENS

library(data.table)
library(dlnm)
library(lubridate)
library(splines)

# Required handoff objects:
#   ed_release_component  <- copy(expanded_outcomes) from core1.R
#   ed_admit_component <- copy(expanded_outcomes) from core1inpt.R

required_objects <- c("ed_release_component", "ed_admit_component")
missing_objects <- required_objects[!vapply(required_objects, function(n) exists(n, envir = sens_E),
                                             logical(1))]   # SENS: look in the private environment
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
  "fluid", "fluid_heat", "fluid_noheat", "intmed_heat", "cardio", "resp", "mental"   # XDX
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

# SENS: ---- metric-specific reference / display range  ----
# SENS: Main analysis: reference 18 C, plotting/prediction floor 15 C, grid cap 32 C (daily MEAN temperature).
# SENS: 18 C = p34.6 and 15 C = p18.2 of the warm-season ZCTA-day mean-temperature distribution.
# SENS: Other metrics use the same percentiles of their OWN distribution. mean_temp keeps the exact values.
SENS_CEN_PCTL  <- 0.3461   # SENS: percentile rank of 18 C in daily mean temperature
SENS_FROM_PCTL <- 0.1819   # SENS: percentile rank of 15 C in daily mean temperature
if (SENS_METRIC == "mean_temp") {
  sens_center <- 18; sens_from <- 15; sens_to <- 32
} else {
  sens_center <- unname(quantile(df_warm_season$b0, SENS_CEN_PCTL,  na.rm = TRUE))
  sens_from   <- unname(quantile(df_warm_season$b0, SENS_FROM_PCTL, na.rm = TRUE))
  sens_to     <- Inf         # SENS: grid runs to the observed maximum (fit_ridoh_dlnm caps it); plot stops at p99
}
if (exists("SENS_CENTER_OVERRIDE")) sens_center <- SENS_CENTER_OVERRIDE   # SENS: optional manual override
if (exists("SENS_FROM_OVERRIDE"))   sens_from   <- SENS_FROM_OVERRIDE     # SENS: optional manual override
sens_labels <- c(mean_temp = "Mean temperature", tmin = "Daily minimum temperature",
                 tmax = "Daily maximum temperature", hi_mean = "Daily mean heat index",
                 hi_min = "Daily minimum heat index", hi_max = "Daily maximum heat index")
sens_xlab <- sens_labels[[SENS_METRIC]]                  # SENS: x-axis label used by the plot script
message(sprintf("SENS: %s | reference %.2f | floor %.2f | median (knot) %.2f | p85/p95/p99 %s | range %.2f to %.2f",
                SENS_METRIC, sens_center, sens_from, median(df_warm_season$b0, na.rm = TRUE),
                paste(round(quantile(df_warm_season$b0, c(.85, .95, .99), na.rm = TRUE), 2), collapse = "/"),
                min(df_warm_season$b0, na.rm = TRUE), max(df_warm_season$b0, na.rm = TRUE)))

# -----------------------------------------------------------------------------
# Shared DLNM fitter
# -----------------------------------------------------------------------------

fit_ridoh_dlnm <- function(data, outcome,
                           knot_percentiles = 50,
                           lag_days = 10,
                           lag_knots = 2,
                           trend_df = 5,
                           center = sens_center,        # SENS: was 18
                           prediction_from = sens_from, # SENS: was 15
                           prediction_to = sens_to,     # SENS: was 32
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

primary_outcomes <- c("n_all_cause", "n_intmed", "n_fluid", "n_heat", "n_cardio", "n_resp", "n_mental")  # XDX

combined_models_one_knot <- setNames(lapply(primary_outcomes, function(outcome) {
  message("Fitting combined one-knot model for ", outcome)
  fit_ridoh_dlnm(df_warm_season, outcome, knot_percentiles = 50)
}), sub("^n_", "", primary_outcomes))

# SENS: two-knot models omitted (not needed for Figure 1 / Table 1)

extract_exact_percentile_estimates <- function(
    model_list, exposure_data,
    percentiles = c(0.85, 0.90, 0.95, 0.99)) {
  temperatures <- unname(quantile(exposure_data$b0, percentiles,
                                  na.rm = TRUE))

  rbindlist(lapply(names(model_list), function(outcome) {
    result <- model_list[[outcome]]
    basis <- result$basis
    model <- result$model
    exact <- crossreduce(basis, model, type = "overall", cen = sens_center,   # SENS: was 18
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
# SENS: combined_two_knot_estimates omitted

print(combined_one_knot_estimates)
fwrite(combined_one_knot_estimates,   # SENS: was written to the working directory
       file.path(sens_out_dir, paste0("combined_one_knot_estimates_", SENS_METRIC, ".csv")))

outcome_labels <- c(
  all_cause = "All ED Visits",
  intmed = "Renal Dx",
  fluid = "Fluid/Electrolyte Dx",
  heat = "Explicit Heat-Related Dx"
)

# XDX: Figure 1 plot skipped (it expects 4 outcomes)
# source(file.path(ROOT, "RIDOH_scripts_sensitivity/plot_combined_dlnm_vertical_sens.R"), local = TRUE)  # SENS: sens plot script, local = TRUE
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
cnt_cols <- c(all_cause = "n_all_cause", renal = "n_intmed", fluid = "n_fluid", heat = "n_heat", cardio = "n_cardio", resp = "n_resp", mental = "n_mental")  # XDX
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
fwrite(table1, file.path(sens_out_dir, paste0("Table1_", SENS_METRIC, ".csv")))   # SENS: was .../AnnalsED_figures/Table1_main_results.csv

# SENS: ---- save lightweight results (curves, estimates, table, settings) in a metric-keyed record ----
sens_curves <- rbindlist(lapply(names(combined_models_one_knot), function(nm) {
  r <- combined_models_one_knot[[nm]]$reduced
  data.table(outcome = nm, temperature = r$predvar, RR = r$RRfit, RR_low = r$RRlow, RR_high = r$RRhigh)
}))
fwrite(sens_curves, file.path(sens_out_dir, paste0("fig1_rr_curves_", SENS_METRIC, ".csv")))
sens_meta <- data.table(metric = SENS_METRIC, reference = sens_center, floor = sens_from,
                        median_knot = median(df_warm_season$b0, na.rm = TRUE),
                        min = min(df_warm_season$b0, na.rm = TRUE),
                        max = max(df_warm_season$b0, na.rm = TRUE),
                        cen_pctl = SENS_CEN_PCTL, from_pctl = SENS_FROM_PCTL)
fwrite(sens_meta, file.path(sens_out_dir, paste0("sens_settings_", SENS_METRIC, ".csv")))
sens_summary <- list(metric = SENS_METRIC, table1 = copy(table1),
                     estimates = copy(combined_one_knot_estimates),
                     curves = sens_curves, settings = sens_meta)

}, envir = sens_envs[[SENS_METRIC]])                      # SENS: end of private-environment block
sens_results[[SENS_METRIC]] <- sens_envs[[SENS_METRIC]]$sens_summary   # SENS: only global write (new name)
sens_envs[[SENS_METRIC]] <- NULL                         # SENS: free the private environment's memory
invisible(gc())
message("SENS: finished ", SENS_METRIC, " -> sens_results[[\"", SENS_METRIC, "\"]]")
