## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
# Apply the HRSA 2020 ZIP-to-ZCTA crosswalk to the two sparse disposition
# components. Unresolved records remain in separate objects and audit files;
# nothing is silently discarded or assigned by guesswork.

library(data.table)
library(lubridate)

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

normalize_zip <- function(x) {
  numeric_zip <- suppressWarnings(
    as.integer(sub("\\.0+$", "", trimws(as.character(x))))
  )
  result <- rep(NA_character_, length(x))
  valid <- !is.na(numeric_zip) & between(numeric_zip, 0L, 99999L)
  result[valid] <- sprintf("%05d", numeric_zip[valid])
  result
}

crosswalk_file <- file.path(ROOT, "RIDOH_scripts_current/hrsa_zip_to_zcta_2020_ri_unmatched.csv")
if (!file.exists(crosswalk_file)) {
  stop("Place ", crosswalk_file, " in the R working directory.")
}
crosswalk <- fread(crosswalk_file, colClasses = "character")
crosswalk[, `:=`(
  ZIP_CODE = normalize_zip(ZIP_CODE),
  ZCTA = normalize_zip(ZCTA)
)]

exposure_grid <- unique(as.data.table(expanded_dt)[
  Year %in% 2005:2019 & Month %in% 5:9,
  .(Date = as.Date(Date), ZCTAA = normalize_zip(ZCTAA))
])
available_zctas <- unique(exposure_grid$ZCTAA)

map_component <- function(component, disposition_name) {
  dt <- copy(as.data.table(component))
  dt[, `:=`(
    Date = as.Date(Date),
    original_zip = normalize_zip(ZCTAA)
  )]
  dt <- dt[year(Date) %in% 2005:2019 & month(Date) %in% 5:9]
  dt[crosswalk, on = .(original_zip = ZIP_CODE),
     mapped_zcta := i.ZCTA]
  dt[, analysis_zcta := fcase(
    original_zip %chin% available_zctas, original_zip,
    mapped_zcta %chin% available_zctas, mapped_zcta,
    default = NA_character_
  )]
  dt[, mapping_status := fcase(
    original_zip %chin% available_zctas, "original_ZCTA",
    !is.na(analysis_zcta), "HRSA_crosswalk",
    default = "unresolved"
  )]

  audit <- dt[, .(
    all_cause = sum(n_all_cause, na.rm = TRUE),
    renal = sum(n_intmed, na.rm = TRUE),
    fluid = sum(n_fluid, na.rm = TRUE)
  ), by = mapping_status]
  
  audit[,disposition := disposition_name]
  setcolorder(audit, c("disposition","mapping_status","all_cause","renal","fluid"))

  mapped <- dt[!is.na(analysis_zcta), .(
    n_all_cause = sum(n_all_cause, na.rm = TRUE),
    n_intmed = sum(n_intmed, na.rm = TRUE),
    n_fluid = sum(n_fluid, na.rm = TRUE)
  ), by = .(
    Date,
    ZCTAA = analysis_zcta,
    agegrp,
    sex
  )]
  mapped[, disposition := disposition_name]

  unresolved <- dt[mapping_status == "unresolved"]
  list(mapped = mapped, unresolved = unresolved, audit = audit)
}

admit_result <- map_component(
  ed_admit_component_age_sex, "admitted"
)
release_result <- map_component(
  ed_release_component_age_sex, "treat_release"
)

ed_admit_component_age_sex_mapped <- admit_result$mapped
ed_release_component_age_sex_mapped <- release_result$mapped
admit_unresolved_zip <- admit_result$unresolved
release_unresolved_zip <- release_result$unresolved
zip_mapping_audit <- rbindlist(list(
  admit_result$audit,
  release_result$audit
))

print(zip_mapping_audit)
cat("\nUnresolved ZIP counts:\n")
print(rbindlist(list(
  admit_unresolved_zip[, .(
    disposition = "admitted",
    all_cause = sum(n_all_cause),
    renal = sum(n_intmed),
    fluid = sum(n_fluid)
  )],
  release_unresolved_zip[, .(
    disposition = "treat_release",
    all_cause = sum(n_all_cause),
    renal = sum(n_intmed),
    fluid = sum(n_fluid)
  )]
)))

saveRDS(ed_admit_component_age_sex_mapped,
        "ed_admit_component_age_sex_mapped.rds")
saveRDS(ed_release_component_age_sex_mapped,
        "ed_release_component_age_sex_mapped.rds")
saveRDS(admit_unresolved_zip, "admit_unresolved_zip.rds")
saveRDS(release_unresolved_zip, "release_unresolved_zip.rds")
fwrite(zip_mapping_audit, "zip_mapping_audit.csv")
fwrite(admit_unresolved_zip, "admit_unresolved_zip.csv")
fwrite(release_unresolved_zip, "release_unresolved_zip.csv")

cat("\nSaved mapped components and unresolved-record audit files.\n")
