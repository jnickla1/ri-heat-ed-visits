## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
# RENAL version of fancypop_18yoinpt_fluids.R (2026-12-10): same script, renal principal-diagnosis codes. Writes ed_rates_*_renal.csv for the supplement projection only.
library(data.table)
library(haven)

# Expected ZIP-day ED counts for Rhode Island adults age >=18.
# Age strata align with the available NHGIS population bins.

# -----------------------------------------------------------------------------
# 0. USER INPUTS
# -----------------------------------------------------------------------------

renal_icd10 <- c("N10", "N11", "N12", "N17", "N20", "N21", "N23", "N30", "N390")  # same as intmed_icd10 in core1 (2026-12-09 recode)
renal_icd9  <- c("584", "590", "592", "594", "595", "5990", "7880")      # same as intmed_icd9 in core1

normalize_codes <- function(dt, cols) {
  for (column in cols) {
    set(dt, j = column, value = toupper(trimws(as.character(dt[[column]]))))
  }
  invisible(dt)
}

prefix_pattern <- function(prefixes) paste0("^(", paste(prefixes, collapse = "|"), ")")

row_has_prefix <- function(dt, cols, pattern) {
  Reduce(`|`, lapply(cols, function(column) grepl(pattern, dt[[column]])))
}



nhgis_file <- file.path(ROOT, "SB-DLNM/nhgis0038_ts_geog2010_zcta_RI.csv")

ed_2005_2015_file <- paste0(
  file.path(ROOT, "RIDOH_data/"),
  "SEND_05-15_IP/ip_05_15.sas7bdat"
)

ed_2016_2020_file <- paste0(
  file.path(ROOT, "RIDOH_data/"),
  "SEND_EDIP_16-23_rev_doa/ip_16_20.sas7bdat"
)

output_file <- paste0(
  file.path(ROOT, "SB-DLNM/"),
  "expect_inpt_zip_day_age18_sex_offset_2005_2019_renal.rds"
)

study_start <- as.Date("2005-01-01")
study_end   <- as.Date("2019-12-31")

adult_age_groups <- c(
  "18_24", "25_34", "35_44",
  "45_54", "55_64", "65_74", "75_84", "85p"
)

# -----------------------------------------------------------------------------
# 1. READ AND HARMONIZE ED ENCOUNTERS
# -----------------------------------------------------------------------------

# 2026-12-10: copied verbatim from ridoh_dlnm_shared_core1inpt.R so this script runs on its own
# Preserve the existing row-level ICD-9/10 inference. In particular, do not
# substitute a calendar-date transition: E/V codes remain ambiguous until a
# definite code is found elsewhere on the encounter.
infer_early_icd10 <- function(dt) {
  is_definite_icd10 <- function(x) grepl("^[A-DF-UW-Z]", x)
  is_definite_icd9  <- function(x) grepl("^[0-9]", x)

  result <- rep(NA_integer_, nrow(dt))
  result[is_definite_icd10(dt$Hdiag_adm)] <- 1L
  use <- is.na(result) & is_definite_icd9(dt$Hdiag_adm)
  result[use] <- 0L

  for (column in paste0("hdx", 1:25)) {
    use <- is.na(result) & is_definite_icd10(dt[[column]])
    result[use] <- 1L
    use <- is.na(result) & is_definite_icd9(dt[[column]])
    result[use] <- 0L
  }

  result[is.na(result)] <- 0L
  result
}

dt0 <- as.data.table(read_sas(ed_2005_2015_file))
dt1 <- as.data.table(read_sas(ed_2016_2020_file))
dt0 <- dt0[visited == 1]
dt1 <- dt1[visited == 1]
## dt0 <- read_sas(ed_2005_2015_file), before the column subset
normalize_codes(dt0, c("Hdiag_adm", "Hecode", paste0("hdx", 1:25)))
dt0[, icd10_bin := infer_early_icd10(dt0)]
dt0 <- dt0[(icd10_bin == 1L & grepl(prefix_pattern(renal_icd10), hdx1)) |
             (icd10_bin == 0L & grepl(prefix_pattern(renal_icd9),  hdx1))]

## dt1 <- read_sas(ed_2016_2020_file)

normalize_codes(dt1, c("hdiag_adm", "Hecode", paste0("hdx", 1:25)))
dt1 <- dt1[grepl(prefix_pattern(renal_icd10), hdx1)]

dt0 <- dt0[, .(
  Date = as.Date(Hasasdate),
  sex = toupper(trimws(as.character(Hsex_mf))),
  age_years = suppressWarnings(as.numeric(sub("90[+]", "90", as.character(hage2))))  # 2026-12-10: keep 90+
)]

dt1 <- dt1[, .(
  Date = as.Date(Hasasdate),
  sex = toupper(trimws(as.character(hsex_mf))),
  age_years = suppressWarnings(as.numeric(sub("90[+]", "90", as.character(hage2))))  # 2026-12-10: keep 90+
)]

ed_all <- rbindlist(list(dt0, dt1), use.names = TRUE)
rm(dt0, dt1)

# Print implausible/special age codes before excluding them.
invalid_age_values <- ed_all[
  is.na(age_years) | age_years < 0 | age_years > 120,
  .N,
  by = age_years
][order(age_years)]
print(invalid_age_values)

ed_all <- ed_all[
  Date >= study_start & Date <= study_end &
    sex %chin% c("M", "F") &
    !is.na(age_years) & between(age_years, 18, 120)
]

ed_all[, agegrp := fcase(
  between(age_years, 18, 24), "18_24",
  between(age_years, 25, 34), "25_34",
  between(age_years, 35, 44), "35_44",
  between(age_years, 45, 54), "45_54",
  between(age_years, 55, 64), "55_64",
  between(age_years, 65, 74), "65_74",
  between(age_years, 75, 84), "75_84",
  between(age_years, 85, 120), "85p",
  default = NA_character_
)]

if (ed_all[is.na(agegrp), .N] > 0L) {
  stop("Some eligible adult encounters were not assigned to an age stratum.")
}

ed_counts_check <- ed_all[, .N, by = .(agegrp, sex)][order(agegrp, sex)]
print(ed_counts_check)

missing_ed_cells <- CJ(sex = c("M", "F"), agegrp = adult_age_groups)[
  !ed_counts_check,
  on = .(sex, agegrp)
]
if (nrow(missing_ed_cells)) {
  stop(
    "No ED encounters found for: ",
    paste(paste(missing_ed_cells$sex, missing_ed_cells$agegrp),
          collapse = ", ")
  )
}

# -----------------------------------------------------------------------------
# 2. COMPLETE DAILY ED COUNTS BY SEX AND AGE
# -----------------------------------------------------------------------------

ed_day <- ed_all[, .(ed_visits = .N), by = .(Date, sex, agegrp)]

calendar <- CJ(
  Date = seq(study_start, study_end, by = "day"),
  sex = c("M", "F"),
  agegrp = adult_age_groups
)

ed_day <- ed_day[calendar, on = .(Date, sex, agegrp)]
ed_day[is.na(ed_visits), ed_visits := 0L]

# -----------------------------------------------------------------------------
# 3. READ NHGIS POPULATION DATA AND BUILD AGE-SEX STRATA
# -----------------------------------------------------------------------------

nh <- fread(nhgis_file)
nh[, ZCTAA := sprintf("%05d", as.integer(trimws(as.character(ZCTAA))))]

# NHGIS/Census components used below:
#
# Male:
#   AE 18-19, AF 20, AG 21, AH 22-24, AI 25-29, AJ 30-34,
#   AK 35-39, AL 40-44, AM 45-49, AN 50-54,
#   AO 55-59, AP 60-61, AQ 62-64, AR 65-66, AS 67-74,
#   AT 75-79, AU 80-84, AV 85+.
#
# Female:
#   BA 18-19, BB 20, BC 21, BD 22-24, BE 25-29, BF 30-34,
#   BG 35-39, BH 40-44, BI 45-49, BJ 50-54,
#   BK 55-59, BL 60-61, BM 62-64, BN 65-66, BO 67-74,
#   BP 75-79, BQ 80-84, BR 85+.

population_wide <- nh[, .(
  ZCTAA,

  M_18_24_2000 = CW5AE2000 + CW5AF2000 + CW5AG2000 + CW5AH2000,
  M_18_24_2010 = CW5AE2010 + CW5AF2010 + CW5AG2010 + CW5AH2010,
  M_18_24_2020 = CW5AE2020 + CW5AF2020 + CW5AG2020 + CW5AH2020,

  M_25_34_2000 = CW5AI2000 + CW5AJ2000,
  M_25_34_2010 = CW5AI2010 + CW5AJ2010,
  M_25_34_2020 = CW5AI2020 + CW5AJ2020,

  M_35_44_2000 = CW5AK2000 + CW5AL2000,
  M_35_44_2010 = CW5AK2010 + CW5AL2010,
  M_35_44_2020 = CW5AK2020 + CW5AL2020,

  M_45_54_2000 = CW5AM2000 + CW5AN2000,
  M_45_54_2010 = CW5AM2010 + CW5AN2010,
  M_45_54_2020 = CW5AM2020 + CW5AN2020,

  M_55_64_2000 = CW5AO2000 + CW5AP2000 + CW5AQ2000,
  M_55_64_2010 = CW5AO2010 + CW5AP2010 + CW5AQ2010,
  M_55_64_2020 = CW5AO2020 + CW5AP2020 + CW5AQ2020,

  M_65_74_2000 = CW5AR2000 + CW5AS2000,
  M_65_74_2010 = CW5AR2010 + CW5AS2010,
  M_65_74_2020 = CW5AR2020 + CW5AS2020,

  M_75_84_2000 = CW5AT2000 + CW5AU2000,
  M_75_84_2010 = CW5AT2010 + CW5AU2010,
  M_75_84_2020 = CW5AT2020 + CW5AU2020,

  M_85p_2000 = CW5AV2000,
  M_85p_2010 = CW5AV2010,
  M_85p_2020 = CW5AV2020,

  F_18_24_2000 = CW5BA2000 + CW5BB2000 + CW5BC2000 + CW5BD2000,
  F_18_24_2010 = CW5BA2010 + CW5BB2010 + CW5BC2010 + CW5BD2010,
  F_18_24_2020 = CW5BA2020 + CW5BB2020 + CW5BC2020 + CW5BD2020,

  F_25_34_2000 = CW5BE2000 + CW5BF2000,
  F_25_34_2010 = CW5BE2010 + CW5BF2010,
  F_25_34_2020 = CW5BE2020 + CW5BF2020,

  F_35_44_2000 = CW5BG2000 + CW5BH2000,
  F_35_44_2010 = CW5BG2010 + CW5BH2010,
  F_35_44_2020 = CW5BG2020 + CW5BH2020,

  F_45_54_2000 = CW5BI2000 + CW5BJ2000,
  F_45_54_2010 = CW5BI2010 + CW5BJ2010,
  F_45_54_2020 = CW5BI2020 + CW5BJ2020,

  F_55_64_2000 = CW5BK2000 + CW5BL2000 + CW5BM2000,
  F_55_64_2010 = CW5BK2010 + CW5BL2010 + CW5BM2010,
  F_55_64_2020 = CW5BK2020 + CW5BL2020 + CW5BM2020,

  F_65_74_2000 = CW5BN2000 + CW5BO2000,
  F_65_74_2010 = CW5BN2010 + CW5BO2010,
  F_65_74_2020 = CW5BN2020 + CW5BO2020,

  F_75_84_2000 = CW5BP2000 + CW5BQ2000,
  F_75_84_2010 = CW5BP2010 + CW5BQ2010,
  F_75_84_2020 = CW5BP2020 + CW5BQ2020,

  F_85p_2000 = CW5BR2000,
  F_85p_2010 = CW5BR2010,
  F_85p_2020 = CW5BR2020
)]

population_long <- melt(
  population_wide,
  id.vars = "ZCTAA",
  variable.name = "key",
  value.name = "pop"
)

# Keys have the form M_18_24_2010 or F_85p_2010. Extract the sex and year,
# then remove those components to obtain the age-group label robustly.
population_long[, sex := sub("_.*$", "", key)]
population_long[, year := as.integer(sub("^.*_", "", key))]
population_long[, agegrp := sub("^[MF]_", "", key)]
population_long[, agegrp := sub("_[0-9]{4}$", "", agegrp)]
population_long[, key := NULL]

if (!setequal(unique(population_long$agegrp), adult_age_groups)) {
  stop(
    "Unexpected population age groups: ",
    paste(sort(unique(population_long$agegrp)), collapse = ", ")
  )
}

if (population_long[is.na(pop) | pop < 0, .N] > 0L) {
  stop("NHGIS population fields contain missing or negative values.")
}

population_check <- population_long[, .(
  population = sum(pop)
), by = .(year, sex, agegrp)][order(year, agegrp, sex)]
print(population_check)

rm(nh, population_wide)

# -----------------------------------------------------------------------------
# 4. ESTIMATE STATEWIDE ED RATES BY SEX AND AGE
# -----------------------------------------------------------------------------

state_population <- population_long[, .(
  pop = sum(pop)
), by = .(sex, agegrp, year)]

study_years <- 2005:2019
state_population_year <- state_population[, .(
  Year = study_years,
  pop = approx(year, pop, xout = study_years, rule = 2)$y
), by = .(sex, agegrp)]

state_population_average <- state_population_year[, .(
  pop_avg = mean(pop)
), by = .(sex, agegrp)]

rate_fit_dt <- ed_day[, .(
  ED = sum(ed_visits),
  ndays = .N
), by = .(sex, agegrp)]

rate_fit_dt <- state_population_average[
  rate_fit_dt,
  on = .(sex, agegrp)
]

if (rate_fit_dt[is.na(pop_avg) | pop_avg <= 0, .N] > 0L) {
  stop("Missing or nonpositive statewide population for an ED rate cell.")
}

rate_model <- glm(
  ED ~ sex * agegrp,
  offset = log(pop_avg * ndays),
  family = poisson(),
  data = rate_fit_dt
)

rate_fit_dt[, predicted_ed := predict(rate_model, type = "response")]
rate_fit_dt[, rate_per_person_day := predicted_ed / (pop_avg * ndays)]

rates <- rate_fit_dt[, .(
  sex, agegrp, rate_per_person_day
)]
fwrite(rates, file.path(ROOT, "SB-DLNM/ed_rates_inpatient_renal.csv"))
print(rate_fit_dt[order(agegrp, sex)])

# -----------------------------------------------------------------------------
# 5. INTERPOLATE ZIP POPULATIONS AND CREATE ZIP-DAY EXPECTED COUNTS
# -----------------------------------------------------------------------------

all_dates <- seq(study_start, study_end, by = "day")
all_years_decimal <- as.numeric(format(all_dates, "%Y")) +
  (as.numeric(format(all_dates, "%j")) - 1) / 365.25

population_daily <- population_long[, .(
  Date = all_dates,
  pop_interp = approx(
    year,
    pop,
    xout = all_years_decimal,
    rule = 2
  )$y
), by = .(ZCTAA, sex, agegrp)]

population_daily <- rates[
  population_daily,
  on = .(sex, agegrp)
]

if (population_daily[is.na(rate_per_person_day), .N] > 0L) {
  stop("At least one ZIP-day population stratum did not match an ED rate.")
}

population_daily[, expected_ed := pop_interp * rate_per_person_day]

expected_zip_day <- population_daily[, .(
  expected_ed = sum(expected_ed)
), by = .(ZCTAA, Date)]

if (expected_zip_day[is.na(expected_ed) | expected_ed <= 0, .N] > 0L) {
  stop("Expected ZIP-day ED counts contain missing or nonpositive values.")
}

expected_zip_day[, log_expected_ed := log(expected_ed)]
expected_zip_day[, ZCTAA := sprintf(
  "%05d",
  as.integer(trimws(as.character(ZCTAA)))
)]

setorder(expected_zip_day, ZCTAA, Date)

# -----------------------------------------------------------------------------
# 6. VALIDATE AND SAVE
# -----------------------------------------------------------------------------

validation_summary <- expected_zip_day[, .(
  rows = .N,
  zips = uniqueN(ZCTAA),
  first_date = min(Date),
  last_date = max(Date),
  minimum_expected = min(expected_ed),
  maximum_expected = max(expected_ed),
  total_expected = sum(expected_ed)
)]
print(validation_summary)

if (anyDuplicated(expected_zip_day, by = c("ZCTAA", "Date"))) {
  stop("The expected-count table contains duplicate ZIP-date rows.")
}

if (!all(is.finite(expected_zip_day$log_expected_ed))) {
  stop("The expected-count table contains nonfinite log offsets.")
}

saveRDS(expected_zip_day, output_file)
message("Saved adult expected-count offset to: ", output_file)

