## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
# Adjusted probability of admission among complete ED presentations.
# Required objects: ed_admit_component_age_sex,
# ed_release_component_age_sex, and expanded_dt (ZIP-day exposure/calendar).


library(data.table)
library(dlnm)
library(lubridate)
library(splines)

ed_admit_component_age_sex <- readRDS("ed_admit_age_sex.rds")
ed_release_component_age_sex <- readRDS("ed_release_age_sex.rds")

source(file.path(ROOT, "RIDOH_scripts_current/apply_hrsa_zip_zcta_crosswalk.R"))

ed_admit_component_age_sex <- ed_admit_component_age_sex_mapped
ed_release_component_age_sex <- ed_release_component_age_sex_mapped

expected_disposition_totals <- data.table(
  outcome = c("all_cause", "renal", "fluid"),
  # Zenodo release: run-specific counts removed (small-cell rule). Paste the block the pipeline prints (run_main_pipeline.R with PRINT_TOTALS_ONLY <- TRUE).
  admitted = c(0L, 0L, 0L),
  treat_release = c(0L, 0L, 0L),
  complete_ed = c(0L, 0L, 0L)
)

required_objects <- c(
  "ed_admit_component_age_sex",
  "ed_release_component_age_sex",
  "expanded_dt"
)
missing_objects <- required_objects[!vapply(
  required_objects, exists, logical(1), inherits = TRUE
)]
if (length(missing_objects)) {
  stop("Missing object(s): ", paste(missing_objects, collapse = ", "))
}

admit <- copy(as.data.table(ed_admit_component_age_sex))
release <- copy(as.data.table(ed_release_component_age_sex))
exposure <- copy(as.data.table(expanded_dt))
outcome_map <- c(all_cause = "n_all_cause", renal = "n_intmed", fluid = "n_fluid")
keys <- c("Date", "ZCTAA", "agegrp", "sex")

for (dt in list(admit, release)) {
  dt[, Date := as.Date(Date)]
  dt[, ZCTAA := sprintf("%05d", suppressWarnings(as.integer(as.character(ZCTAA))))]
  dt[, agegrp := factor(agegrp, levels = c(
    "18_24", "25_34", "35_44", "45_54",
    "55_64", "65_74", "75_84", "85p"
  ))]
  dt[, sex := factor(sex, levels = c("F", "M", "Unknown"))]
}
exposure[, Date := as.Date(Date)]
exposure[, ZCTAA := sprintf("%05d", suppressWarnings(as.integer(as.character(ZCTAA))))]

if (anyDuplicated(admit, by = keys) || anyDuplicated(release, by = keys)) {
  stop("A disposition component contains duplicate ZIP-day-age-sex rows.")
}
if (exposure[, anyDuplicated(.SD), .SDcols = c("Date", "ZCTAA")]) {
  stop("expanded_dt contains duplicate ZIP-day rows.")
}

conditional_counts <- rbindlist(lapply(names(outcome_map), function(outcome) {
  column <- outcome_map[[outcome]]
  z <- merge(
    admit[, c(mget(keys), list(admitted = get(column)))],
    release[, c(mget(keys), list(treat_release = get(column)))],
    by = keys, all = TRUE
  )
  setnafill(z, type = "const", fill = 0,
            cols = c("admitted", "treat_release"))
  z[, outcome := outcome]
  z
}), use.names = TRUE)

# Reconciliation is against the established warm-season 2005-2019 cohort.
conditional_counts <- conditional_counts[
  year(Date) %in% 2005:2019 & month(Date) %in% 5:9
]

audit <- conditional_counts[, .(
  admitted = sum(admitted),
  treat_release = sum(treat_release)
), by = outcome]
audit[, complete_ed := admitted + treat_release]
audit[, admission_proportion := admitted / complete_ed]
audit <- merge(expected_disposition_totals, audit, by = "outcome",
               suffixes = c("_expected", "_observed"))
audit[, reconciled :=
        admitted_expected == admitted_observed &
        treat_release_expected == treat_release_observed &
        complete_ed_expected == complete_ed_observed]
print(audit)
if (!all(audit$reconciled)) {
  stop("Counts do not reconcile; conditional models were not fitted.")
}




exposure_columns <- c(
  "Date", "ZCTAA", "dow", "yday", "Year", "Month", paste0("b", 0:10)
)
missing_exposure <- setdiff(exposure_columns, names(exposure))
if (length(missing_exposure)) {
  stop("expanded_dt is missing: ", paste(missing_exposure, collapse = ", "))
}
conditional_counts <- exposure[, ..exposure_columns][
  conditional_counts, on = .(Date, ZCTAA)
]
if (anyNA(conditional_counts$b0)) stop("Some outcome cells lack temperature data.")
conditional_counts <- conditional_counts[Month %in% 5:9 & Year %in% 2005:2019]
temperature_reference <- unique(
  exposure[Month %in% 5:9 & Year %in% 2005:2019,
           c("Date", "ZCTAA", paste0("b", 0:10)), with = FALSE],
  by = c("Date", "ZCTAA")
)

last_weekday <- function(year, month, weekday) {
  dates <- seq(as.Date(sprintf("%d-%02d-01", year, month)), by = "day", length.out = 31)
  dates <- dates[lubridate::month(dates) == month]
  tail(dates[lubridate::wday(dates, week_start = 1) == weekday], 1)
}
nth_weekday <- function(year, month, weekday, n = 1L) {
  dates <- seq(as.Date(sprintf("%d-%02d-01", year, month)), by = "day", length.out = 31)
  dates <- dates[lubridate::month(dates) == month]
  dates[lubridate::wday(dates, week_start = 1) == weekday][n]
}
holiday_table <- rbindlist(lapply(2005:2019, function(year) data.table(
  Year = year,
  memorial_day = last_weekday(year, 5, 1),
  july4 = as.Date(sprintf("%d-07-04", year)),
  labor_day = nth_weekday(year, 9, 1)
)))
conditional_counts <- holiday_table[conditional_counts, on = "Year"]
for (event in c("memorial", "july4", "labor")) {
  date_column <- paste0(event, if (event == "july4") "" else "_day")
  conditional_counts[, (paste0(event, "_m1")) :=
                       as.integer(Date == get(date_column) - 1)]
  conditional_counts[, (paste0(event, "_0")) :=
                       as.integer(Date == get(date_column))]
  conditional_counts[, (paste0(event, "_p1")) :=
                       as.integer(Date == get(date_column) + 1)]
}
holiday_terms <- paste(c(
  "memorial_m1", "memorial_0", "memorial_p1",
  "july4_m1", "july4_0", "july4_p1",
  "labor_m1", "labor_0", "labor_p1"
), collapse = " + ")

fit_conditional_model <- function(outcome_name) {
  d <- conditional_counts[
    outcome == outcome_name & admitted + treat_release > 0
  ]
  temperature_history <- as.matrix(d[, paste0("b", 0:10), with = FALSE])
  temperature_knot <- unname(quantile(temperature_reference$b0, .50, na.rm = TRUE))
  basis <- crossbasis(
    temperature_history,
    lag = 10,
    argvar = list(
      fun = "bs", degree = 2, knots = temperature_knot,
      Boundary.knots = range(temperature_history, na.rm = TRUE)
    ),
    arglag = list(knots = logknots(10, 2))
  )
  formula <- as.formula(paste0(
    "cbind(admitted, treat_release) ~ basis + dow + ",
    "ns(yday, df = 6) + ns(Date, df = 5) + factor(ZCTAA) + ",
    "factor(agegrp) + factor(sex) + ", holiday_terms
  ))
  model <- glm(formula, family = quasibinomial(), data = d,
               na.action = "na.exclude")
  list(outcome = outcome_name, model = model, basis = basis, data = d)
}

extract_percentiles <- function(result, percentiles = c(.85, .90, .95, .99)) {
  temperatures <- unname(quantile(temperature_reference$b0, percentiles, na.rm = TRUE))
  term_numbers <- grep("^basis", names(coef(result$model)))
  reduced <- crossreduce(
    result$basis,
    type = "overall",
    coef = coef(result$model)[term_numbers],
    vcov = vcov(result$model)[term_numbers, term_numbers, drop = FALSE],
    model.link = "logit", cen = 18, at = temperatures, lag = c(0, 10)
  )
  data.table(
    outcome = result$outcome,
    percentile = paste0("p", percentiles * 100),
    temperature_C = temperatures,
    admission_OR = unname(reduced$RRfit),
    lower_95_CI = unname(reduced$RRlow),
    upper_95_CI = unname(reduced$RRhigh)
  )
}

conditional_models <- setNames(lapply(
  c("all_cause", "renal", "fluid"), fit_conditional_model
), c("all_cause", "renal", "fluid"))
conditional_admission_estimates <- rbindlist(lapply(
  conditional_models, extract_percentiles
))
print(conditional_admission_estimates)

fwrite(audit, "conditional_admission_count_audit.csv")
fwrite(conditional_admission_estimates,
       "conditional_admission_age_sex_estimates.csv")
saveRDS(conditional_models, "conditional_admission_age_sex_models.rds")
