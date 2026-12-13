## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
# run_all_sens.R  -- run the heat-metric sensitivity models in sequence, each in a FRESH R process
# (the README asks for a fresh session per metric, for memory). Start it from the RStudio console:
#   source(file.path(ROOT, "RIDOH_scripts_sensitivity/run_all_sens.R"))
# or from a terminal:  Rscript <ROOT>/RIDOH_scripts_sensitivity/run_all_sens.R
# One log per metric in LOG_DIR; a failed metric is reported and the loop moves on.

SENS_DIR <- file.path(ROOT, "RIDOH_scripts_sensitivity")   # the combined script sources the plot script from here
LOG_DIR  <- file.path(ROOT, "AnnalsED_figures/sensitivity/logs")
if (!exists("METRICS")) METRICS <- c("mean_temp", "tmin", "tmax", "hi_mean", "hi_min", "hi_max")  # mean_temp first = regression check
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)

scripts <- file.path(SENS_DIR, c("ridoh_dlnm_shared_core1_sens.R",
                                 "ridoh_dlnm_shared_core1inpt_sens.R",
                                 "ridoh_dlnm_shared_core1combined_sens.R"))
stopifnot(all(file.exists(scripts)),
          file.exists(file.path(SENS_DIR, "plot_combined_dlnm_vertical_sens.R")))
rscript <- file.path(R.home("bin"), "Rscript")

status <- character(0)
for (m in METRICS) {
  expr <- paste0('SENS_METRIC <- "', m, '"; ',
                 paste0('source("', scripts, '")', collapse = "; "))
  log  <- file.path(LOG_DIR, paste0("sens_", m, ".log"))
  t0   <- Sys.time()
  message(format(t0, "%H:%M"), "  starting ", m, "  (log: ", log, ")")
  rc <- system2(rscript, c("-e", shQuote(expr)), stdout = log, stderr = log)
  mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  status[m] <- if (rc == 0) paste("OK,", mins, "min") else paste("FAILED (exit", rc, ") - see log")
  message(format(Sys.time(), "%H:%M"), "  ", m, ": ", status[m])
}
print(status)

# Collect the one file needed for the Supplement paragraph (RR at p85-p99 per metric)
est <- data.table::rbindlist(lapply(METRICS, function(m) {
  f <- file.path(file.path(ROOT, "AnnalsED_figures/sensitivity"), m,
                 paste0("combined_one_knot_estimates_", m, ".csv"))
  if (file.exists(f)) cbind(metric = m, data.table::fread(f)) else NULL
}), fill = TRUE)
if (nrow(est)) {
  data.table::fwrite(est, file.path(file.path(ROOT, "AnnalsED_figures/sensitivity"),
                                 if (length(METRICS) == 1) paste0(METRICS, "_estimates.csv") else "all_metrics_estimates.csv"))
  print(est)
}
