## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
# sankey_recount.R -- counts for the cohort-flow (Sankey) figure, Supplement Figure 1.
# Standalone: reads the six RIDOH SAS files directly (only date, age and ZIP columns), so it
# does not need the main pipeline. ~5-10 min. From a fresh RStudio session:
#   source(file.path(ROOT, "RIDOH_scripts_sensitivity/sankey_recount.R"))
# Needs ri_zip_county.csv (public HUD 2010 ZIP->county table, every RI ZIP incl. PO boxes) in SCRIPT_DIR.
# Writes two small aggregate files to OUT_DIR (all counts are large; check the small-cell
# rule on the printed county table before export):
#   sankey_funnel_counts.csv, sankey_county_counts.csv

library(data.table); library(haven)
SCRIPT_DIR <- file.path(ROOT, "RIDOH_scripts_sensitivity")
OUT_DIR    <- file.path(ROOT, "AnnalsED_figures/sensitivity")
D <- file.path(ROOT, "RIDOH_data/")
files <- c(ed0 = "SEND_05-15_ED/ed_05_15.sas7bdat",
           ed1 = "SEND_EDIP_16-23_rev_doa/ed_16_20.sas7bdat",
           ed2 = "SEND_EDIP_16-23_rev_doa/ed_21_23_rev_doa.sas7bdat",
           ip0 = "SEND_05-15_IP/ip_05_15.sas7bdat",
           ip1 = "SEND_EDIP_16-23_rev_doa/ip_16_20.sas7bdat",
           ip2 = "SEND_EDIP_16-23_rev_doa/ip_21_23.sas7bdat")

read_min <- function(f) {
  nm   <- names(read_sas(file.path(D, f), n_max = 0))
  pick <- function(pat) { h <- nm[grepl(pat, nm, ignore.case = TRUE)]
                          if (!length(h)) stop("no ", pat, " column in ", f); h[1] }
  cols <- c(date = pick("asasdate$"), age = pick("^[eh]age2$"), zip = pick("newzip$"))
  x <- as.data.table(read_sas(file.path(D, f), col_select = all_of(unname(cols))))
  setnames(x, unname(cols), names(cols))
  x[, .(date = as.Date(date),
        age  = suppressWarnings(as.numeric(sub("90[+]", "90", as.character(age)))),
        zip  = sprintf("%05d", suppressWarnings(as.integer(substr(gsub("\\D", "", as.character(zip)), 1, 5)))))]
}
all_dt <- rbindlist(lapply(files, read_min), idcol = "file")
all_dt[, `:=`(mo = month(date), yr = year(date))]

geo <- fread(file.path(SCRIPT_DIR, "ri_zip_county.csv"), colClasses = c(ZIP = "character"))
xw <- fread(file.path(ROOT, "RIDOH_scripts_current/hrsa_zip_to_zcta_2020_ri_unmatched.csv"), colClasses = "character")
all_dt[!zip %in% geo$ZIP, zip := fcoalesce(xw$ZCTA[match(zip, xw$ZIP_CODE)], zip)]
all_dt <- merge(all_dt, geo[, .(zip = ZIP, county)], by = "zip", all.x = TRUE, sort = FALSE)
all_dt[is.na(county), county := "Unknown"]

ws  <- all_dt[mo %in% 5:9]
yrs <- ws[yr %in% 2005:2019]
funnel <- data.table(
  step = c("all_ed_visits", "may_september", "years_2005_2019",
           "age_missing", "age_under18", "adult_age_known"),
  n    = c(nrow(all_dt), nrow(ws), nrow(yrs),
           yrs[is.na(age), .N], yrs[!is.na(age) & age < 18, .N], yrs[!is.na(age) & age >= 18, .N]))

adult <- yrs[!is.na(age) & age >= 18]
print(head(adult[county == "Unknown", .N, by = zip][order(-N)], 25))
print(adult[, .N, by = county][order(-N)])   # county split of the 2,619,986 adults
cat("Adult-window records with Unknown county:", adult[county == "Unknown", .N], "\n")
fwrite(adult[, .N, by = county][order(-N)], file.path(OUT_DIR, "sankey_county_counts_adult_window.csv"))
county <- all_dt[, .N, by = county][order(-N)]
setnames(county, "N", "n")
print(funnel); print(county)
cat("Check: adult_age_known should be ~2,554,779 (Table 1 cohort). Difference = adult records",
    "dropped by the ZIP crosswalk:", funnel[step == "adult_age_known", n] - 2554779, "\n")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
fwrite(funnel, file.path(OUT_DIR, "sankey_funnel_counts.csv"))
fwrite(county, file.path(OUT_DIR, "sankey_county_counts.csv"))
