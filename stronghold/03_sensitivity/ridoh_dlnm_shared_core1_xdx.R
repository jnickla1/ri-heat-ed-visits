## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
# XDX: copy of ridoh_dlnm_shared_core1_sens.R adding cardiovascular, respiratory, and mental-health outcomes (principal dx). Run with SENS_METRIC <- "mean_temp".
# SENS: SENSITIVITY VERSION of ridoh_dlnm_shared_core1.R (treat-and-release component).
# SENS: Only change vs. the original: the exposure series (SENS_METRIC). All objects are
# SENS: created inside a private environment sens_envs[[SENS_METRIC]], never in the global
# SENS: environment, so the main-analysis objects cannot be overwritten. Stops at
# SENS: ed_release_component (everything after it in the original is not needed for Fig 1 / Table 1).
# SENS: ---- sensitivity preamble (same 3 lines in core1/core1inpt/combined) ----
if (!exists("SENS_METRIC")) SENS_METRIC <- "mean_temp"   # SENS: set once per R session, BEFORE sourcing
stopifnot(length(SENS_METRIC) == 1,
          SENS_METRIC %in% c("mean_temp", "tmin", "tmax", "hi_mean", "hi_min", "hi_max"))
if (!exists("sens_envs")) sens_envs <- list()            # SENS: one private environment per metric
sens_envs[[SENS_METRIC]] <- new.env(parent = globalenv())   # SENS
local({                                                  # SENS: body runs inside that environment
sens_metric_used <- SENS_METRIC                          # SENS: checked by the other two scripts

# Shared outcome construction and DLNM fitting for the RIDOH heat analysis.
#
# This file is deliberately narrow. It replaces the repeated encounter-counting
# and statewide model blocks in the three source scripts. Temperature assembly,
# expected-count construction, county/SVI models, and publication figures remain
# outside this first refactor.
#
# Expected objects before sourcing this file:
#   expanded_dt  ZIP-date data.table with temperature lags and expected counts
#   inpts0       2005-2015 RIDOH encounters
#   inpts1       2016-2020 RIDOH encounters
#   justSenior, jSage, jSagem

library(data.table)
library(dlnm)
library(lubridate)
library(splines)
library(readr)
library(dplyr)

zip_data <- read_csv(file.path(ROOT, "RIDOH_data/RI_zip_temps/ri_zip_pop_2020.csv"))  # Assumes columns: ZCTA, pop

# Create a sequence of dates from 2015-01-01 to 2023-12-31
date_seq <- seq(as.Date("2005-01-01"), as.Date("2023-12-31"), by = "day")
temp_source="XIS"



# Calculate days since 1950
days_since_1950 <- as.integer(date_seq - as.Date("1950-01-01"))

# Extract year, month, and day
date_info <- data.frame(
  Date = date_seq,
  Days_Since_1950 = days_since_1950,
  Year = year(date_seq),
  Month = month(date_seq),
  Day = day(date_seq)
)

# Expand the dataset by combining each ZIP with each date
expanded_df <- expand.grid(ZCTAA = zip_data$ZCTAA, Date = date_seq) %>%
  left_join(zip_data, by = "ZCTAA") %>%  # Add population column
  left_join(date_info, by = "Date") 

#%>% # Add date-related columns
#  select(ZCTAA, pop, Days_Since_1950, Year, Month, Day)  # Reorder columns

# Preview the first rows
head(expanded_df)


if(temp_source=="DAYMET"){
  # Function to process a single year's file
  process_yearly_file <- function(year) {
    file_name <- paste0(file.path(ROOT, "RIDOH_data/RI_zip_temps/ri_zip_tmax_"), year, ".csv")  # Adjust if files have a different extension
    df <- read_csv(file_name)
    
    # Check for leap year and duplicate December 30th if needed
    if (year %% 4 == 0 && year %% 100 != 0 || year %% 400 == 0) {
      message(paste("Leap year detected:", year, "- Adjusting for missing day"))
      df = cbind(df, replicate(1,df$"mean.tmax_365"))
      lpyr=1
    }
    
    colnames(df)[1] ="ZCTAA"
    colnames(df)[2:ncol(df)] = seq(as.Date(paste0(year,"-01-01")), as.Date(paste0(year,"-12-31")), by = "day") - as.Date("1950-01-01")
    return(df)
  }
  
  
  # Load all years and process them
  years <- 2005:2023
  all_data <- lapply(years, process_yearly_file)
  
  # Merge all datasets by ZCTA
  final_tmax_df <- Reduce(function(x, y) merge(x, y, by = "ZCTAA", all = TRUE), all_data)
  
}else if(temp_source=="XIS"){
  zip_daily <- fread(file.path(ROOT, "RIDOH_data/RI_zip_daily_xis_population_weighted.csv"))
  zip_daily[, date := as.Date(date)]
  
  # create days since 1950-01-01
  zip_daily[, days_since_1950 := as.integer(date - as.Date("1950-01-01"))]
  
  # SENS: pick the exposure column. Heat-index columns are stored in centi-Kelvin
  # SENS: (same conversion as alert_thresholds/alert_lookup.py); temp_*_C_pw are already deg C.
  sens_col <- c(mean_temp = "temp_mean_C_pw", tmin = "temp_min_C_pw", tmax = "temp_max_C_pw",
                hi_mean = "heatindex_mean_cK_pw", hi_min = "heatindex_min_cK_pw",
                hi_max = "heatindex_max_cK_pw")[[SENS_METRIC]]
  stopifnot(sens_col %in% names(zip_daily), !anyNA(zip_daily[[sens_col]]))
  if (grepl("_cK_pw$", sens_col)) {
    zip_daily[, sens_exposure := get(sens_col) / 100 - 273.15]
  } else {
    zip_daily[, sens_exposure := get(sens_col)]
  }
  message("SENS: exposure = ", SENS_METRIC, " (", sens_col, ")")
  # keep only the Tmax field you want, and rename ZIP column
  tmax_long <- zip_daily[, .(
    ZCTAA = ZCTA5CE20,
    days_since_1950,
    tmax = sens_exposure      # SENS: was temp_mean_C_pw
  )]
  
  # reshape to wide
  tmax_wide <- dcast(
    tmax_long,
    ZCTAA ~ days_since_1950,
    value.var = "tmax"
  )
  
  # optional: sort ZIPs
  setorder(tmax_wide,ZCTAA)
  tmax_wide_df <- as.data.frame(tmax_wide)
  head(tmax_wide_df)
  dim(tmax_wide_df)
  final_tmax_df <- tmax_wide_df
}
#head(final_tmax_df)
#dim(final_tmax_df)
# Rename the temperature columns based on Days_Since_1950
#colnames(final_df)[-1] <- paste0("mean.tmax_", days_since_1950_labels)

# Save the combined dataset
#write.csv(final_df, "ri_zip_tmax_2015_2023.csv", row.names = FALSE)
colnames(final_tmax_df)[-1] <- as.numeric(colnames(final_tmax_df)[-1])
# Initialize new columns in expanded_df
lags <- 0:27
lag_names <- paste0("b", lags)
expanded_df[, lag_names] <- NA  # Create empty columns

zip_match <- match(expanded_df$ZCTAA, final_tmax_df$ZCTAA)  # Vectorized ZIP match
lagged_days <- outer(expanded_df$Days_Since_1950, lags, FUN = "-")
col_indices <- match(lagged_days, as.numeric(colnames(final_tmax_df))) 
message(sum(is.na(col_indices)))
message(sum(is.na(zip_match)))
# Use cbind to extract values in one go
valid_rows <- !is.na(zip_match)  # Ensure valid ZIP matches
valid_cols <- !is.na(col_indices)  # Ensure valid column matches

# Assign extracted values (only for valid rows/columns)
expanded_df[valid_rows, lag_names] <- (final_tmax_df[cbind(zip_match, col_indices)] )# * 9/5) + 32
#also could convert to F since it's easiest right here

# Assign lagged temperature values
# for (i in seq_len(nrow(expanded_df))) {
#   zip_code <- expanded_df$ZCTAA[i]
#   day_since_1950 <- expanded_df$Days_Since_1950[i]
#   
#   # Find corresponding row in final_df
#   temp_row <- final_tmax_df[final_tmax_df$ZCTAA == zip_code, ]
#   if (i%%1000==0){
#     message(i / (nrow(expanded_df)))
#   }
#   
#   if (nrow(temp_row) == 1) {
# 
#     for (lag in lags) {
#       day_lookup <- day_since_1950 - lag  # Get the correct day
#       expanded_df[i, paste0("b", lag)] <- temp_row[[toString(day_lookup)]]
#     }
#   }
# }
library(haven)
inpts0 =  read_sas(file.path(ROOT, "RIDOH_data/SEND_05-15_ED/ed_05_15.sas7bdat"))
inpts1 =  read_sas(file.path(ROOT, "RIDOH_data/SEND_EDIP_16-23_rev_doa/ed_16_20.sas7bdat"))
inpts2 =  read_sas(file.path(ROOT, "RIDOH_data/SEND_EDIP_16-23_rev_doa/ed_21_23_rev_doa.sas7bdat"))

#inApts0 = read_sas(file.path(ROOT, "RIDOH_data/SEND_05-15_IP/ip_05_15.sas7bdat"))

align_to <- function(new, ref) {
  new <- as.data.table(new); ref_names <- names(ref)
  stopifnot(!anyDuplicated(tolower(ref_names)))
  m   <- match(tolower(names(new)), tolower(ref_names))
  hit <- !is.na(m)
  setnames(new, names(new)[hit], ref_names[m[hit]])
  stopifnot(all(ref_names %in% names(new)))
  new[, ..ref_names]
}

inpts2 <- align_to(inpts2, inpts1)
cls <- rbind(sapply(inpts1, function(x) class(x)[1]), sapply(inpts2, function(x) class(x)[1]))
print(cls[, cls[1, ] != cls[2, ], drop = FALSE])



library(data.table)

# Convert to data.table for faster operations


# Ensure ZIP codes are character format for matching
norm_zip <-function(x){
  x <- trimws(as.character(x))
  x <- sub("\\.0+$", "", x)
  numeric_zip <- suppressWarnings(as.integer(x))
  res <- rep(NA_character_, length(x))
  valid <- !is.na(numeric_zip) & numeric_zip >= 0 & numeric_zip <= 99999
  res[valid] <- sprintf("%05d",numeric_zip[valid])
  res
}
expanded_dt = as.data.table(expanded_df)
expanded_dt[, ZCTAA := norm_zip(ZCTAA)]
expanded_dt[, dow := weekdays(Date)]
expanded_dt[, dow := factor(dow,  levels = c("Sunday", "Monday", "Tuesday", "Wednesday", 
                                             "Thursday", "Friday", "Saturday"))]


expanded_dt$yday <- as.integer( expanded_dt$Days_Since_1950 + as.Date("1950-01-01") - 
                                  as.Date(paste0(expanded_dt$Year,"-01-01")))

expanded_dt$logpop = log(expanded_dt$U7H001)

expected_zip_day <- readRDS(
  file.path(ROOT, "SB-DLNM/expected_zip_day_adult18_sex_offset_2005_2019.rds")
)

expanded_dt <- expected_zip_day[expanded_dt, on = .(ZCTAA, Date)]
tmp_exp <- expected_zip_day[, .(statewide_expected = sum(expected_ed, na.rm = TRUE)), by = Date]
tmp_pop <- expanded_dt[, .(statewide_pop = sum(U7H001, na.rm = TRUE)), by = Date]

tmp_rate <- merge(tmp_exp, tmp_pop, by = "Date")
fallback_rate <- mean(tmp_rate$statewide_expected / tmp_rate$statewide_pop, na.rm = TRUE)


expanded_dt[is.na(log_expected_ed), log_expected_ed := log(pmax(U7H001*fallback_rate,1e-12))]
# Convert ZCTAA to a factor
expanded_dt[, ZCTAA := as.factor(ZCTAA)]

expanded_dt_preCOVID = expanded_dt[expanded_dt$Year <2020]

dx_early_all <- c("ediag_adm", "eecode", paste0("edx", 1:11))
dx_late_all  <- c("Ediag_adm", "Eecode", paste0("Edx", 1:11))

# The combined internal-medicine script searched only the admitting diagnosis
# and external-cause field. Preserve that behavior in the initial refactor.
dx_early_admit <- c("ediag_adm", "eecode")
dx_late_admit  <- c("Ediag_adm", "Eecode")

dx_early_principal <- "edx1"
dx_late_principal  <- "Edx1"

fluid_icd10 <- c("E86", "E87")
fluid_icd9  <- c("276")
# XDX: extra diagnostic categories (principal diagnosis)
cardio_icd10 <- c("I")                                          # XDX: I00-I99 circulatory
cardio_icd9  <- c("39", "40", "41", "42", "43", "44", "45")     # XDX: 390-459
resp_icd10   <- c("J")                                          # XDX: J00-J99 respiratory
resp_icd9    <- c("46", "47", "48", "49", "50", "51")           # XDX: 460-519
mental_icd10 <- c("F")                                          # XDX: F01-F99 mental and behavioral
mental_icd9  <- c("29", "30", "31")                             # XDX: 290-319


heat_icd10 <- c("T67", "V932", "X30", "X32")
heat_icd9  <- c("992", "E9000", "E9009")
#intmed is now JUST RENAL, don't want to change all the things below
intmed_icd10 <- c(   # 2026-12-09: added N11, N12 (matches ICD-9 590)
  "N10", "N11", "N12", "N30", "N17", "N20", "N21", "N23", "N390"
)
renalbroad_icd10 <- c(intmed_icd10,"N18")

intmed_icd9 <- c(    # 2026-12-09: added 594 (matches N21) and 7880 (matches N23)
  "584", "592", "5990", "590", "595", "594", "7880"
)
renalbroad_icd9 <- c(intmed_icd9,"585")

normalize_codes <- function(dt, cols) {
  for (column in cols) {
    set(dt, j = column, value = toupper(trimws(as.character(dt[[column]]))))
  }
  invisible(dt)
}

prefix_pattern <- function(prefixes) {
  paste0("^(", paste(prefixes, collapse = "|"), ")")
}

row_has_prefix <- function(dt, cols, pattern) {
  Reduce(`|`, lapply(cols, function(column) grepl(pattern, dt[[column]])))
}

# Preserve the existing row-level ICD-9/10 inference. In particular, do not
# substitute a calendar-date transition: E/V codes remain ambiguous until a
# definite code is found elsewhere on the encounter.
infer_early_icd10 <- function(dt) {
  is_definite_icd10 <- function(x) grepl("^[A-DF-UW-Z]", x)
  is_definite_icd9  <- function(x) grepl("^[0-9]", x)

  result <- rep(NA_integer_, nrow(dt))
  result[is_definite_icd10(dt$ediag_adm)] <- 1L
  use <- is.na(result) & is_definite_icd9(dt$ediag_adm)
  result[use] <- 0L

  for (column in paste0("edx", 1:11)) {
    use <- is.na(result) & is_definite_icd10(dt[[column]])
    result[use] <- 1L
    use <- is.na(result) & is_definite_icd9(dt[[column]])
    result[use] <- 0L
  }

  result[is.na(result)] <- 0L
  result
}

add_early_outcome_flags <- function(encounters) {
  dt <- copy(as.data.table(encounters))
  normalize_codes(dt, dx_early_all)
  dt[, icd10_bin := infer_early_icd10(dt)]

  heat10 <- prefix_pattern(heat_icd10)
  heat9  <- prefix_pattern(heat_icd9)
  med10  <- prefix_pattern(intmed_icd10)
  med9   <- prefix_pattern(intmed_icd9)
  fluid10  <- prefix_pattern(fluid_icd10)
  fluid9   <- prefix_pattern(fluid_icd9)
  dt[, outcome_all_cause := TRUE]
  dt[, outcome_heat :=
       (icd10_bin == 1L & row_has_prefix(.SD, dx_early_all, heat10)) |
       (icd10_bin == 0L & row_has_prefix(.SD, dx_early_all, heat9))]
  dt[, outcome_intmed_admit :=
       (icd10_bin == 1L & row_has_prefix(.SD, dx_early_admit, med10)) |
       (icd10_bin == 0L & row_has_prefix(.SD, dx_early_admit, med9))]
  dt[, outcome_intmed :=
       (icd10_bin == 1L & row_has_prefix(.SD, dx_early_principal, med10)) |
       (icd10_bin == 0L & row_has_prefix(.SD, dx_early_principal, med9))]
  dt[, outcome_fluid :=
       (icd10_bin == 1L & row_has_prefix(.SD, dx_early_principal, fluid10)) |
       (icd10_bin == 0L & row_has_prefix(.SD, dx_early_principal, fluid9))
  ]
  dt[, outcome_fluid_heat := outcome_fluid & outcome_heat]
  dt[, outcome_fluid_noheat := outcome_fluid & !outcome_heat]
  dt[, outcome_intmed_heat := outcome_intmed & outcome_heat]
  dt[, outcome_cardio :=                                                            # XDX
       (icd10_bin == 1L & row_has_prefix(.SD, dx_early_principal, prefix_pattern(cardio_icd10))) |
       (icd10_bin == 0L & row_has_prefix(.SD, dx_early_principal, prefix_pattern(cardio_icd9)))]
  dt[, outcome_resp :=                                                              # XDX
       (icd10_bin == 1L & row_has_prefix(.SD, dx_early_principal, prefix_pattern(resp_icd10))) |
       (icd10_bin == 0L & row_has_prefix(.SD, dx_early_principal, prefix_pattern(resp_icd9)))]
  dt[, outcome_mental :=                                                            # XDX
       (icd10_bin == 1L & row_has_prefix(.SD, dx_early_principal, prefix_pattern(mental_icd10))) |
       (icd10_bin == 0L & row_has_prefix(.SD, dx_early_principal, prefix_pattern(mental_icd9)))]
  dt
}

add_late_outcome_flags <- function(encounters) {
  dt <- copy(as.data.table(encounters))
  normalize_codes(dt, dx_late_all)

  dt[, outcome_all_cause := TRUE]
  dt[, outcome_heat := row_has_prefix(.SD, dx_late_all,
                                      prefix_pattern(heat_icd10))]
  dt[, outcome_intmed_admit := row_has_prefix(.SD, dx_late_admit,
                                        prefix_pattern(intmed_icd10))]
  dt[, outcome_intmed := row_has_prefix(.SD, dx_late_principal,
                                              prefix_pattern(intmed_icd10))]
  dt[, outcome_fluid := row_has_prefix(.SD, dx_late_principal,
                                              prefix_pattern(fluid_icd10))]
  dt[, outcome_fluid_heat := outcome_fluid & outcome_heat]
  dt[, outcome_fluid_noheat := outcome_fluid & !outcome_heat]
  dt[, outcome_intmed_heat := outcome_intmed & outcome_heat]
  dt[, outcome_cardio := row_has_prefix(.SD, dx_late_principal, prefix_pattern(cardio_icd10))]  # XDX
  dt[, outcome_resp   := row_has_prefix(.SD, dx_late_principal, prefix_pattern(resp_icd10))]    # XDX
  dt[, outcome_mental := row_has_prefix(.SD, dx_late_principal, prefix_pattern(mental_icd10))]  # XDX
  dt
}

apply_age_restriction <- function(dt, enabled, lower_group, upper_group) {
  if (!enabled) return(dt)
  dt[eagegrp8 >= lower_group & eagegrp8 < upper_group]
}
outcome_list = c("all_cause", "heat", "intmed", "intmed_admit", "fluid", "fluid_heat", "fluid_noheat","intmed_heat", "cardio", "resp", "mental")  # XDX
count_outcomes <- function(dt, date_col, zip_col, suffix) {
  outcome_columns <- paste0("outcome_",outcome_list)
  result <- dt[, lapply(.SD, sum, na.rm = TRUE),
               by = c(date_col, zip_col), .SDcols = outcome_columns]
  setnames(result, c(date_col, zip_col), c("Date", "ZCTAA"))
  setnames(result, outcome_columns, paste0(outcome_columns, "_", suffix))
  result
}

early0 <- add_early_outcome_flags(inpts0)
early <- early0 %>% rename(eage2 = Eage2)
late_fit  <- add_late_outcome_flags(inpts1)
late     <- add_late_outcome_flags(rbindlist(list(as.data.table(inpts1), inpts2),
                                             use.names = TRUE))

## (c) after   early <- apply_adult_restriction(early)   /   late <- apply_adult_restriction(late)
##     add the same restriction to late_fit, and hand the builder late_fit, so its
##     input (and ed_release_age_sex.rds) is identical to before:



#early <- apply_age_restriction(early, justSenior, jSage, jSagem)
#late  <- apply_age_restriction(late, justSenior, jSage, jSagem)
apply_adult_restriction <- function(dt) {
  dt[, age_years := suppressWarnings(as.numeric(sub("90[+]", "90", as.character(eage2))))]  # 2026-12-10: keep 90+
  dt[!is.na(age_years) & age_years >= 18]
}

early <- apply_adult_restriction(early)
late  <- apply_adult_restriction(late)
late_fit <- apply_adult_restriction(late_fit)

# SENS: age/sex component build + saveRDS("ed_release_age_sex.rds") removed (not needed; avoids writing to the working directory)

source(file.path(ROOT, "RIDOH_scripts_current/ridoh_zip_crosswalk_palette_helper.R"), local = TRUE)  # SENS: local = TRUE
early <- crosswalk_encounter_zip(early,"EnewZIP",expanded_dt, "release early")
late <- crosswalk_encounter_zip(late,"enewZIP",expanded_dt, "release late")

early_counts <- count_outcomes(early, "Easasdate", "EnewZIP", "early")
late_counts  <- count_outcomes(late, "easasdate", "enewZIP", "late")

expanded_outcomes <- copy(expanded_dt)
expanded_outcomes[, ZCTAA := as.character(ZCTAA)]

early_counts[, ZCTAA := as.character(ZCTAA)]
late_counts[, ZCTAA := as.character(ZCTAA)]

expanded_outcomes <- merge(expanded_outcomes, early_counts, by = c("Date", "ZCTAA"), all.x = TRUE)
expanded_outcomes <- merge(expanded_outcomes, late_counts, by = c("Date", "ZCTAA"), all.x = TRUE)

count_columns <- grep("^outcome_.*_(early|late)$", names(expanded_outcomes), value = TRUE)
expanded_outcomes[, (count_columns) := lapply(
  .SD,
  function(values) fifelse(is.na(values), 0L, values)
), .SDcols = count_columns]

for (outcome in outcome_list) {
  source_columns <- paste0("outcome_", outcome, c("_early", "_late"))
  expanded_outcomes[, paste0("n_", outcome) := rowSums(.SD), .SDcols = source_columns]
}

print(expanded_outcomes[, .(all_cause = sum(n_all_cause), fluid = sum(n_fluid)),
                        by = Year][order(Year)])      # 2021-2023 must be non-zero

ed_release_component <- copy(expanded_outcomes)

}, envir = sens_envs[[SENS_METRIC]])                      # SENS: end of private-environment block
