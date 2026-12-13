# Shared ZIP-to-ZCTA correction and outcome colors for RIDOH DLNM scripts.
# Crosswalk source: HRSA 2020 ZIP Code to ZCTA Crosswalk.

library(data.table)

ridoh_normalize_zip <- function(x) {
  numeric_zip <- suppressWarnings(
    as.integer(sub("\\.0+$", "", trimws(as.character(x))))
  )
  result <- rep(NA_character_, length(x))
  valid <- !is.na(numeric_zip) & between(numeric_zip, 0L, 99999L)
  result[valid] <- sprintf("%05d", numeric_zip[valid])
  result
}

# Only mappings found in the official 2020 HRSA crosswalk are included.
ridoh_hrsa_zip_to_zcta <- data.table(
  ZIP_CODE = c(
    "02801", "02862", "02877", "02880", "02883",
    "02887", "02901", "02902", "02940"
  ),
  ZCTA = c(
    "02837", "02860", "02822", "02879", "02879",
    "02886", "02903", "02903", "02904"
  )
)

crosswalk_encounter_zip <- function(
    encounters,
    zip_column,
    exposure_grid,
    label = zip_column
) {
  dt <- copy(as.data.table(encounters))
  if (!zip_column %in% names(dt)) {
    stop("Missing ZIP column ", zip_column, " in ", label)
  }
  if (!"ZCTAA" %in% names(exposure_grid)) {
    stop("exposure_grid must contain ZCTAA")
  }

  original_zip <- ridoh_normalize_zip(dt[[zip_column]])
  available_zctas <- unique(ridoh_normalize_zip(exposure_grid$ZCTAA))
  mapped_zcta <- ridoh_hrsa_zip_to_zcta$ZCTA[
    match(original_zip, ridoh_hrsa_zip_to_zcta$ZIP_CODE)
  ]
  use_crosswalk <- !original_zip %chin% available_zctas &
    mapped_zcta %chin% available_zctas
  unresolved <- !original_zip %chin% available_zctas & !use_crosswalk

  final_zip <- original_zip
  final_zip[use_crosswalk] <- mapped_zcta[use_crosswalk]
  set(dt, j = zip_column, value = final_zip)

  message(
    label, ": original ZCTA = ", sum(original_zip %chin% available_zctas),
    "; HRSA-crosswalked = ", sum(use_crosswalk),
    "; unresolved = ", sum(unresolved)
  )
  attr(dt, "zip_crosswalk_audit") <- data.table(
    source = label,
    original_ZCTA = sum(original_zip %chin% available_zctas),
    HRSA_crosswalked = sum(use_crosswalk),
    unresolved = sum(unresolved)
  )
  dt
}

# Shared, colorblind-conscious outcome identity across paper figures.
ridoh_outcome_colors <- c(
  all_cause = "#888888",
  heat = "#B44E52",
  intmed = "#D18F00",
  fluid = "#4C78A8"
)

ridoh_curve_color <- function(outcome) {
  color <- unname(ridoh_outcome_colors[outcome])
  if (!length(color) || is.na(color)) "#4D4D4D" else color
}

ridoh_curve_ci <- function(outcome, alpha = 0.18) {
  list(
    col = adjustcolor(ridoh_curve_color(outcome), alpha.f = alpha),
    border = NA
  )
}
