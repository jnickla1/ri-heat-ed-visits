## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
# run_extra_dx.R -- cardiovascular, respiratory, and mental-health outcomes (principal dx), main exposure (daily mean temperature),
# in one fresh R process. From a NEW RStudio session:
#   source(file.path(ROOT, "RIDOH_scripts_sensitivity/run_extra_dx.R"))
# Output: <ROOT>/AnnalsED_figures/sensitivity/extra_dx/
#   combined_one_knot_estimates_mean_temp.csv  (N and RR at p85/p90/p95/p99 vs 18 C, 7 outcomes)
#   Table1_mean_temp.csv
SENS_DIR <- file.path(ROOT, "RIDOH_scripts_sensitivity")
OUT_DIR  <- file.path(ROOT, "AnnalsED_figures/sensitivity/extra_dx")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
scripts <- file.path(SENS_DIR, c("ridoh_dlnm_shared_core1_xdx.R",
                                 "ridoh_dlnm_shared_core1inpt_xdx.R",
                                 "ridoh_dlnm_shared_core1combined_xdx.R"))
stopifnot(all(file.exists(scripts)))
expr <- paste0('SENS_METRIC <- "mean_temp"; ', paste0('source("', scripts, '")', collapse = "; "))
log  <- file.path(OUT_DIR, "extra_dx.log")
t0 <- Sys.time(); message(format(t0, "%H:%M"), "  starting cardio + resp + mental  (log: ", log, ")")
rc <- system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(expr)), stdout = log, stderr = log)
message(format(Sys.time(), "%H:%M"), "  ", if (rc == 0) "OK" else paste("FAILED, exit", rc, "- see log"))
f <- file.path(OUT_DIR, "combined_one_knot_estimates_mean_temp.csv")
if (file.exists(f)) print(data.table::fread(f))
