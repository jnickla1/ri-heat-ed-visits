## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
## write_renal_rates.R  (Stronghold, 2026-12-10)
## Run after fancypop_18yo_renal.R and fancypop_18yoinpt_renal.R. Needs nothing in the session.
## Combines the release + inpatient renal age-sex rates exactly as core1combined.R does
## for all-cause and fluid, and writes ed_rates_by_agesex_renal.csv (same format) for the
## supplement renal projection. Aggregate rates only: 16 sex x age cells, no counts.
library(data.table)
r_rel <- fread(file.path(ROOT, "SB-DLNM/ed_rates_release_renal.csv"))
r_inp <- fread(file.path(ROOT, "SB-DLNM/ed_rates_inpatient_renal.csv"))
setnames(r_rel, "rate_per_person_day", "rate_release")
setnames(r_inp, "rate_per_person_day", "rate_inpatient")
ed_rates <- merge(r_rel, r_inp, by = c("sex", "agegrp"), all = TRUE)
stopifnot(!anyNA(ed_rates), nrow(ed_rates) == 16)
ed_rates[, rate := rate_release + rate_inpatient]
print(ed_rates[order(agegrp, sex), .(sex, agegrp, rate = signif(rate, 3),
                                     pct_inpt = round(100 * rate_inpatient / rate, 1))])
fwrite(ed_rates[, .(sex, agegrp, rate)],
       file.path(ROOT, "AnnalsED_figures/ed_rates_by_agesex_renal.csv"))
message("Wrote AnnalsED_figures/ed_rates_by_agesex_renal.csv")
