# Build sparse ZIP-day-age-sex outcome counts for the conditional disposition
# analysis. Source this file after `early` and `late` have outcome flags and have
# been restricted to adults, but before running the next disposition script.

library(data.table)

adult_age_groups <- c(
  "18_24", "25_34", "35_44", "45_54",
  "55_64", "65_74", "75_84", "85p"
)

first_existing_column <- function(dt, candidates, label) {
  found <- candidates[candidates %in% names(dt)]
  if (!length(found)) {
    stop("Could not find ", label, "; tried: ",
         paste(candidates, collapse = ", "), call. = FALSE)
  }
  found[1L]
}

normalize_zip <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("\\.0+$", "", x)
  numeric_zip <- suppressWarnings(as.integer(x))
  result <- rep(NA_character_, length(x))
  valid <- !is.na(numeric_zip) & between(numeric_zip, 0L, 99999L)
  result[valid] <- sprintf("%05d", numeric_zip[valid])
  result
}

add_age_sex_strata <- function(dt, age_candidates, sex_candidates) {
  dt <- copy(as.data.table(dt))
  age_column <- first_existing_column(dt, age_candidates, "exact age column")
  sex_column <- first_existing_column(dt, sex_candidates, "sex column")
  dt[, age_years_disposition := suppressWarnings(as.numeric(sub("90[+]", "90", as.character(get(age_column)))))]  # 2026-12-10: keep 90+
  dt[, sex_disposition := toupper(trimws(as.character(get(sex_column))))]
  dt[, agegrp_disposition := fcase(
    between(age_years_disposition, 18, 24), "18_24",
    between(age_years_disposition, 25, 34), "25_34",
    between(age_years_disposition, 35, 44), "35_44",
    between(age_years_disposition, 45, 54), "45_54",
    between(age_years_disposition, 55, 64), "55_64",
    between(age_years_disposition, 65, 74), "65_74",
    between(age_years_disposition, 75, 84), "75_84",
    age_years_disposition >= 85, "85p",
    default = NA_character_
  )]
  # Retain the full established cohort. A small missing/other-sex category can
  # be adjusted as its own level rather than silently changing outcome totals.
  dt[!sex_disposition %chin% c("M", "F"), sex_disposition := "Unknown"]
  if (dt[is.na(agegrp_disposition), .N]) {
    stop("An adult encounter could not be assigned to an age group.", call. = FALSE)
  }
  dt[, agegrp_disposition := factor(
    agegrp_disposition, levels = adult_age_groups
  )]
  dt
}

build_age_sex_component <- function(
    early,
    late,
    early_date,
    late_date,
    early_zip,
    late_zip,
    early_age_candidates,
    late_age_candidates,
    early_sex_candidates,
    late_sex_candidates,
    disposition,
    outcome_names = c("all_cause", "intmed", "fluid")
) {
  early <- add_age_sex_strata(
    early, early_age_candidates, early_sex_candidates
  )
  late <- add_age_sex_strata(
    late, late_age_candidates, late_sex_candidates
  )
  outcome_columns <- paste0("outcome_", outcome_names)
  missing_early <- setdiff(c(early_date, early_zip, outcome_columns), names(early))
  missing_late <- setdiff(c(late_date, late_zip, outcome_columns), names(late))
  if (length(missing_early) || length(missing_late)) {
    stop("Missing outcome/key columns. Early: ", paste(missing_early, collapse = ", "),
         "; late: ", paste(missing_late, collapse = ", "), call. = FALSE)
  }

  count_era <- function(dt, date_column, zip_column) {
    standardized <- dt[, c(list(
      Date = as.Date(get(date_column)),
      ZCTAA = normalize_zip(get(zip_column)),
      agegrp = agegrp_disposition,
      sex = sex_disposition
    ), mget(outcome_columns))]
    standardized[, lapply(.SD, sum, na.rm = TRUE),
                 by = .(Date, ZCTAA, agegrp, sex),
                 .SDcols = outcome_columns]
  }

  # The first aggregation standardizes differently named fields; the second
  # collapses to the required sufficient-statistic cells.
  result <- rbindlist(list(
    count_era(early, early_date, early_zip),
    count_era(late, late_date, late_zip)
  ), use.names = TRUE)[
    , lapply(.SD, sum, na.rm = TRUE),
    by = .(Date, ZCTAA, agegrp, sex),
    .SDcols = outcome_columns
  ]
  setnames(result, outcome_columns, paste0("n_", outcome_names))
  result[, disposition := disposition]
  setorder(result, Date, ZCTAA, agegrp, sex)
  result[]
}

# Run after ridoh_dlnm_shared_core1.R has created adult `early` and `late`:
build_release_age_sex_component <- function(early, late) {
  build_age_sex_component(
    early, late,
    early_date = "Easasdate", late_date = "easasdate",
    early_zip = "EnewZIP", late_zip = "enewZIP",
    early_age_candidates = c("eage2", "Eage2"),
    late_age_candidates = c("eage2", "Eage2"),
    early_sex_candidates = c("Esex_mf", "esex_mf"),
    late_sex_candidates = c("esex_mf", "Esex_mf"),
    disposition = "treat_release"
  )
}

# Run after ridoh_dlnm_shared_core1inpt.R has created adult `early` and `late`:
build_admit_age_sex_component <- function(early, late) {
  build_age_sex_component(
    early, late,
    early_date = "Hasasdate", late_date = "Hasasdate",
    early_zip = "hnewZIP", late_zip = "hnewZIP",
    early_age_candidates = c("hage2", "Hage2"),
    late_age_candidates = c("hage2", "Hage2"),
    early_sex_candidates = c("Hsex_mf", "hsex_mf"),
    late_sex_candidates = c("hsex_mf", "Hsex_mf"),
    disposition = "admitted"
  )
}
