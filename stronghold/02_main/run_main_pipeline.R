## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
## =====================================================================
## run_main_pipeline.R   (Stronghold, 2026-12-10)
## Re-run after the renal recode + 90+ fix, steps 1-6, in one go.
##
## Run in the SAME RStudio session where ridoh_dlnm_shared_core1.R and
## ridoh_dlnm_shared_core1inpt.R have just finished:
##   source(file.path(ROOT, "RIDOH_scripts_current/run_main_pipeline.R"))
##
## Optional settings (set BEFORE sourcing):
##   PRINT_TOTALS_ONLY <- TRUE   # only print the step-4 count block, run nothing
##   STEPS <- 3:6                # resume after a failure (objects from earlier
##                               # steps must still be in the session)
##   SCRIPT_PATHS <- c("manuscript_numbers(2).R" = "/full/path/...")  # if a file
##                               # is somewhere the search below does not look
##
##   1 core1combined (Table 1, Figure 1, dlnm_export_*.rds)
##   2 icd_era_sensitivity
##   3 manuscript_numbers(2) Part A -> attrib_backward_range -> figure2_backward_range
##   4 conditional_admission_age_sex_model -> figure3 -> admission_diff
##   5 ridoh_dlnm_trend_export
##   6 tables_community_outreach_v2_exporting (county tables)
## Nothing here changes a model. All outputs go to AnnalsED_figures (the
## 12/10 outputs there get overwritten; they are already copied to the Mac).
## Check the small-cell rule (<11) before exporting anything.
## =====================================================================

library(data.table)

DESK    <- path.expand(Sys.getenv("RI_HEAT_ROOT", "<ROOT>"))   # Zenodo release: enclave root folder
OUT     <- file.path(DESK, "AnnalsED_figures")
SEARCH  <- c(file.path(DESK, c("RIDOH_scripts_current", "RIDOH_scripts_sensitivity")),
             DESK, getwd())
if (!exists("STEPS"))             STEPS <- 1:6
if (!exists("PRINT_TOTALS_ONLY")) PRINT_TOTALS_ONLY <- FALSE
if (!exists("SCRIPT_PATHS"))      SCRIPT_PATHS <- character(0)

files_by_step <- list(
  `1` = "ridoh_dlnm_shared_core1combined.R",
  `2` = "icd_era_sensitivity.R",
  `3` = c("manuscript_numbers(2).R", "attrib_backward_range.R", "figure2_backward_range.R"),
  `4` = c("conditional_admission_age_sex_model.R",
          "figure3_conditional_admission_continuous_sparse_ci.R", "admission_diff.R"),
  `5` = "ridoh_dlnm_trend_export.R",
  `6` = "tables_community_outreach_v2_exporting.R")

## ---------------- 0a. every script exists ----------------------------
find_script <- function(f) {
  if (f %in% names(SCRIPT_PATHS)) return(SCRIPT_PATHS[[f]])
  hits <- file.path(SEARCH, f); hits <- hits[file.exists(hits)]
  if (length(hits)) hits[1] else NA_character_
}
need <- unlist(files_by_step[as.character(STEPS)], use.names = FALSE)
need <- unique(c(need, "ridoh_dlnm_shared_core1.R", "ridoh_dlnm_shared_core1inpt.R",
                 "build_age_sex_disposition_components.R", "plot_combined_dlnm_vertical.R",
                 "apply_hrsa_zip_zcta_crosswalk.R", "hrsa_zip_to_zcta_2020_ri_unmatched.csv"))
paths <- vapply(need, find_script, character(1))
print(data.table(script = need, found_at = paths))
if (anyNA(paths)) stop("Not found: ", paste(need[is.na(paths)], collapse = ", "),
                       "\nSearched: ", paste(SEARCH, collapse = "; "),
                       "\nCopy them over or set SCRIPT_PATHS, then re-source.")
for (f in c(file.path(DESK, "RIDOH_data/ZIP_COUNTY_032010.xlsx"),
            file.path(DESK, "SB-DLNM/ed_rates_release.csv")))
  if (!file.exists(f)) stop("Input missing: ", f)
if (!dir.exists(OUT)) stop("Output folder missing: ", OUT)

## ---------------- 0b. the scripts that already ran carry both patches --
## (core1/core1inpt source build_age_sex_disposition_components.R from
##  RIDOH_scripts_current, so that copy must be the patched one too)
has <- function(f, pat) any(grepl(pat, readLines(paths[[f]], warn = FALSE)))
chk <- data.table(
  script = c("ridoh_dlnm_shared_core1.R", "ridoh_dlnm_shared_core1inpt.R",
             "build_age_sex_disposition_components.R"),
  fix_90plus  = c(has("ridoh_dlnm_shared_core1.R", "90\\[\\+\\]"),
                  has("ridoh_dlnm_shared_core1inpt.R", "90\\[\\+\\]"),
                  has("build_age_sex_disposition_components.R", "90\\[\\+\\]")),
  renal_N11 = c(has("ridoh_dlnm_shared_core1.R", '"N11"'),
                has("ridoh_dlnm_shared_core1inpt.R", '"N11"'), NA))
print(chk)
if (!all(unlist(chk[, .(fix_90plus, renal_N11)]), na.rm = TRUE))
  stop("A script on Stronghold is missing the 90+ fix or the new renal codes. ",
       "If that file was used for the core1/core1inpt run, copy the patched one and rerun those first.")

## ---------------- 0c. session objects + age-sex RDS from core1/core1inpt --
## core1 / core1inpt save ed_release_age_sex.rds / ed_admit_age_sex.rds to the
## working directory they ran in; the conditional-admission script reads them
## back from the working directory. So run this from that same directory.
objs <- c("ed_release_component", "ed_admit_component", "expanded_dt")
miss <- objs[!vapply(objs, exists, logical(1))]
if (length(miss) && 1 %in% STEPS)
  stop("Not in the session (run core1.R and core1inpt.R first): ", paste(miss, collapse = ", "))
rds_as <- c("ed_admit_age_sex.rds", "ed_release_age_sex.rds")
if (4 %in% STEPS || PRINT_TOTALS_ONLY) {
  if (!all(file.exists(rds_as)))
    stop("Not in the working directory (", getwd(), "): ", paste(rds_as[!file.exists(rds_as)], collapse = ", "),
         "\nsetwd() to the folder core1/core1inpt ran in, then re-source.")
  age_h <- round(as.numeric(difftime(Sys.time(), file.mtime(rds_as), units = "hours")), 1)
  print(data.table(file = file.path(getwd(), rds_as), hours_old = age_h))
  if (any(age_h > 24)) stop("These RDS files are older than 24 h, so they are not from today's core1/core1inpt run. ",
                            "setwd() to the folder those scripts wrote to, then re-source.")
}

## ---------------- 0d. step-4 count check (fails fast) -----------------
## Same totals the conditional-admission script reconciles against:
## age-sex components, May-Sep 2005-2019.
## Built exactly as the conditional script does: read the RDS, apply the HRSA
## crosswalk, then sum the mapped components. This has to happen in the global
## environment: the crosswalk script's exists() check only looks there. (Step 4
## repeats these same lines itself, so nothing is left in a different state.)
disp_totals <- function() {
  e <- globalenv()
  assign("ed_admit_component_age_sex",   readRDS("ed_admit_age_sex.rds"),   envir = e)
  assign("ed_release_component_age_sex", readRDS("ed_release_age_sex.rds"), envir = e)
  source(paths[["apply_hrsa_zip_zcta_crosswalk.R"]], local = e, echo = FALSE)
  cols <- c(all_cause = "n_all_cause", renal = "n_intmed", fluid = "n_fluid")
  tot <- function(obj, col) {
    d <- as.data.table(get(obj, envir = e)); d[, Date := as.Date(Date)]
    d[year(Date) %in% 2005:2019 & month(Date) %in% 5:9, sum(get(col))]
  }
  data.table(outcome = names(cols),
             admitted      = vapply(cols, function(cl) tot("ed_admit_component_age_sex_mapped", cl), numeric(1)),
             treat_release = vapply(cols, function(cl) tot("ed_release_component_age_sex_mapped", cl), numeric(1)))[
    , complete_ed := admitted + treat_release][]
}
file_totals <- function(f) {
  e <- new.env()
  for (x in parse(file = f))
    if (is.call(x) && identical(x[[1]], as.name("<-")) &&
        identical(x[[2]], as.name("expected_disposition_totals"))) eval(x, e)
  if (!exists("expected_disposition_totals", e)) stop("No expected_disposition_totals block in ", f)
  e$expected_disposition_totals
}
if (4 %in% STEPS || PRINT_TOTALS_ONLY) {
  obs <- disp_totals()
  cur <- file_totals(paths[["conditional_admission_age_sex_model.R"]])
  cmp <- merge(cur, obs, by = "outcome", suffixes = c("_in_file", "_now"))
  print(cmp)
  block <- sprintf(paste0(
    'expected_disposition_totals <- data.table(\n',
    '  outcome = c("all_cause", "renal", "fluid"),\n',
    '  admitted = c(%dL, %dL, %dL),\n',
    '  treat_release = c(%dL, %dL, %dL),\n',
    '  complete_ed = c(%dL, %dL, %dL)\n)'),
    as.integer(obs$admitted[1]), as.integer(obs$admitted[2]), as.integer(obs$admitted[3]),
    as.integer(obs$treat_release[1]), as.integer(obs$treat_release[2]), as.integer(obs$treat_release[3]),
    as.integer(obs$complete_ed[1]), as.integer(obs$complete_ed[2]), as.integer(obs$complete_ed[3]))
  same <- with(cmp, all(admitted_in_file == admitted_now &
                        treat_release_in_file == treat_release_now &
                        complete_ed_in_file == complete_ed_now))
  if (PRINT_TOTALS_ONLY || !same) {
    cat("\n---- paste this over the expected_disposition_totals block (top of",
        basename(paths[["conditional_admission_age_sex_model.R"]]), ") ----\n", block, "\n\n")
    cat("Expect all three to rise vs the file values (90+ added): roughly +2-4% for all-cause.\n")
    if (PRINT_TOTALS_ONLY) stop("PRINT_TOTALS_ONLY: nothing run (this stop is intentional).", call. = FALSE)
    stop("Step-4 counts in the file are out of date. Paste the block above, save, re-source. ",
         "Nothing has been run yet.", call. = FALSE)
  }
}

## ---------------- runner ------------------------------------------------
run_file <- function(f, text = NULL) {
  t0 <- Sys.time(); cat("\n==== ", f, " (", format(t0, "%H:%M"), ")\n", sep = "")
  if (is.null(text)) source(paths[[f]], local = globalenv(), echo = FALSE)
  else eval(parse(text = text, keep.source = FALSE), envir = globalenv())
  cat("==== done ", f, " in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min\n", sep = "")
}
## No setwd(): step 2 and step 4 write some files with relative paths, so those
## land in the current working directory (where the age-sex RDS files are).
OLD_T1 <- c(all_cause = 2554779, renal = 81295, fluid = 18623, heat = 1785)  # 12/10, before 90+ fix

tryCatch({
  if (1 %in% STEPS) {
    run_file("ridoh_dlnm_shared_core1combined.R")
    t1 <- fread(file.path(OUT, "Table1_main_results.csv"))
    n_new <- as.numeric(gsub("[^0-9]", "", t1[[2]]))
    print(data.table(outcome = names(OLD_T1), before_90fix = OLD_T1, now = n_new,
                     change_pct = round(100 * (n_new / OLD_T1 - 1), 2)))
    if (n_new[1] <= OLD_T1[1]) stop("All-cause N did not increase: the 90+ fix did not take effect.")
  }
  if (2 %in% STEPS) run_file("icd_era_sensitivity.R")
  if (3 %in% STEPS) {
    src <- readLines(paths[["manuscript_numbers(2).R"]], warn = FALSE)
    i <- grep("^\\s*PART\\s*<-", src)
    if (length(i) != 1) stop("Could not find the single PART <- line in manuscript_numbers(2).R")
    src[i] <- 'PART <- "A"'                      # force Part A without editing the file
    run_file("manuscript_numbers(2).R", text = src)
    run_file("attrib_backward_range.R")
    run_file("figure2_backward_range.R")
  }
  if (4 %in% STEPS) {
    run_file("conditional_admission_age_sex_model.R")
    run_file("figure3_conditional_admission_continuous_sparse_ci.R")
    run_file("admission_diff.R")
  }
  if (5 %in% STEPS) run_file("ridoh_dlnm_trend_export.R")
  if (6 %in% STEPS) run_file("tables_community_outreach_v2_exporting.R")
  cat("\nAll requested steps finished. Copy back (after the small-cell check).\n",
      "From", getwd(), ": icd_era_sensitivity.csv, conditional_admission_count_audit.csv,\n",
      "conditional_admission_* csvs if not in AnnalsED_figures.\nFrom", OUT, ":\n",
      "Table1_main_results.csv, combined_dlnm_vertical_one_knot.png/.pdf, fig1 csvs,\n",
      "icd_era_sensitivity.csv, manuscript_numbers_partA.csv, attrib_backward_range_shares.csv,\n",
      "fig2_attributable_backward_range_*.csv + figure2_attributable_backward_range.png/.pdf,\n",
      "conditional_admission_* csvs, conditional_admission_count_audit.csv, fig3_*.csv,\n",
      "figure3_*.png/.pdf, the admission_diff printout, dlnm_export_*.rds, *_trend1.rds,\n",
      "holdout_export*.rds, ed_rates_by_agesex*.csv, county_excess_perday_*.csv,\n",
      "rr_by_county_outcome.csv, dlnm_county_export.rds, obs_county_daily.csv\n")
}, error = function(e) {
  cat("\n!!!! FAILED:", conditionMessage(e), "\n",
      "Fix it, then resume with e.g. STEPS <- <failed step>:6 and re-source.\n")
})
