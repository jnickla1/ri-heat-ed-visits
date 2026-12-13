## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
# run_daymet_sens.R -- Daymet daily-maximum-temperature sensitivity run (one fresh R process, ~6 min).
# Only Daymet Tmax exists as ZCTA files (RIDOH_data/RI_zip_temps/ri_zip_tmax_<year>.csv); compare with the XIS "tmax" run.
# From the RStudio console:
#   source(file.path(ROOT, "RIDOH_scripts_sensitivity/run_daymet_sens.R"))
stopifnot(file.exists(file.path(ROOT, "RIDOH_data/RI_zip_temps/ri_zip_tmax_2019.csv")))
METRICS <- "daymet_tmax"
source(file.path(ROOT, "RIDOH_scripts_sensitivity/run_all_sens.R"))
# Result: AnnalsED_figures/sensitivity/daymet_tmax/combined_one_knot_estimates_daymet_tmax.csv
