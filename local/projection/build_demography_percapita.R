## Zenodo release: PROJECT_ROOT is the local working folder with the public inputs and the aggregated enclave exports (see README).
PROJECT_ROOT <- path.expand(Sys.getenv("RI_HEAT_PROJECT", "."))
## ---------------------------------------------------------------------
## build_demography.R
##
## Turn Hauer (2019) SSP county population projections into a demographic
## scaling factor D(t) for projected RI ED visits, plus its across-SSP
## spread (the demographic uncertainty component).
##
## Hauer coding: AGE k spans [5(k-1), 5k-1], 18 = 85+
##               SEX 1 = Male, 2 = Female
##               RACE 1 = White NH, 2 = Black NH, 3 = Hispanic, 4 = Other NH
##
## Output: demography_multiplier.csv  (Year, scenario, D, D_sd)
## ---------------------------------------------------------------------

library(data.table)

HAUER <- file.path(PROJECT_ROOT, "DEMOGRAPHIC-DATA/SPLITPROJECTIONS/RI.csv")
OUT   <- file.path(PROJECT_ROOT, Sys.getenv("DEMO_OUT", "demography_multiplier_percapita.csv"))
RATES <- file.path(PROJECT_ROOT, Sys.getenv("DEMO_RATES", "stronghold_export0926/ed_rates_by_agesex_fluid.csv"))

MIN_AGE_BIN <- 4        # AGE 10 = ages 45-49; set to 4 for an 18+ cohort
ANCHOR_YEAR <- 2020      # first Hauer year; D == 1 here
YRS         <- 2015:2100

## Scenario pairing: Hauer SSP <-> LOCA2 forcing pathway
SSP_MAP <- c(SSP2 = "ssp245", SSP3 = "ssp370", SSP5 = "ssp585")
SSP_ALL <- c("SSP1", "SSP2", "SSP3", "SSP4", "SSP5")

## ---------------------------------------------------------------------
## 1. Age-sex ED utilization rates (per person-day)
## ---------------------------------------------------------------------
## Export these 10 numbers from Stronghold, from the fancypop rate model:
##   rates <- as.data.table(expand.grid(sex = c("M","F"),
##              agegrp = c("45_54","55_64","65_74","75_84","85_p")))
##   rates[, rate := predict(m_rate, newdata = ..., type = "response") /
##                    (pop_avg * ndays)]
## If unavailable, set USE_RATES <- FALSE to weight every age group equally
## (a plain 45+ headcount, which understates the shift toward older, higher-
## utilizing groups and therefore understates D's rise).

USE_RATES <- file.exists(RATES)


age_bin_map <- data.table(
  AGE    = 1:18,
  agegrp = c(NA, NA, NA, "18_24", "18_24", "25_34", "25_34", "35_44", "35_44",
             "45_54", "45_54", "55_64", "55_64", "65_74", "65_74",
             "75_84", "75_84", "85p"),
  wt     = c(0, 0, 0, 0.4, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1))

if (USE_RATES) {
  rates <- fread(RATES)
  rates[, SEX := fifelse(sex == "M", 1L, 2L)]
} else {
  message("No rate file found - using unweighted 45+ headcount.")
  rates <- CJ(SEX = 1:2, agegrp = c("45_54","55_64","65_74","75_84","85_p"))
  rates[, rate := 1]
}

## ---------------------------------------------------------------------
## 2. Read Hauer, aggregate statewide over the cohort
## ---------------------------------------------------------------------
h <- fread(HAUER)
h <- h[AGE >= MIN_AGE_BIN]
h <- merge(h, age_bin_map[!is.na(agegrp), .(AGE, agegrp, wt)], by = "AGE")
h <- melt(h, id.vars = c("YEAR", "SEX", "COUNTY", "AGE", "agegrp", "wt", "RACE"),
          measure.vars = SSP_ALL,
          variable.name = "ssp", value.name = "pop")
h[, ssp := as.character(ssp)]
h <- merge(h, rates[, .(SEX, agegrp, rate)], by = c("SEX", "agegrp"))
expected <- h[, .(E = sum(pop * wt * rate, na.rm = TRUE)), by = .(YEAR, ssp)]
stopifnot(nrow(h) > 0, !anyNA(h$rate))
## ---------------------------------------------------------------------
## 3. Per-capita multiplier: age-structure effect only
## ---------------------------------------------------------------------
totpop <- h[, .(P = sum(pop * wt, na.rm = TRUE)), by = .(YEAR, ssp)]
expected <- merge(expected, totpop, by = c("YEAR", "ssp"))

anchor <- expected[YEAR == ANCHOR_YEAR, .(ssp, E0 = E, P0 = P)]
expected <- merge(expected, anchor, by = "ssp")
expected[, D    := E / E0]                    # total visits multiplier
expected[, D_pc := (E / P) / (E0 / P0)]       # per-capita: age structure only

POP_ANCHOR <- expected[YEAR == ANCHOR_YEAR, mean(P)]
cat(sprintf("RI adult population at %d: %.0f\n", ANCHOR_YEAR, POP_ANCHOR))
writeLines(format(POP_ANCHOR, digits = 12),
           file.path(PROJECT_ROOT, "pop_anchor.txt"))

dem <- expected[, .(Year = YRS,
                    D    = approx(YEAR, D,    xout = YRS, rule = 2)$y,
                    D_pc = approx(YEAR, D_pc, xout = YRS, rule = 2)$y), by = ssp]

## ---------------------------------------------------------------------
## 4. SSP1-SSP5 envelope, not a confidence interval
## ---------------------------------------------------------------------
## D_sd defined so that a plotted +/-2 sd band spans exactly the SSP range
spread <- dem[, .(D_sd    = (max(D)    - min(D))    / 4,
                  D_pc_sd = (max(D_pc) - min(D_pc)) / 4), by = Year]

out <- dem[ssp %in% names(SSP_MAP)]
out[, scenario := SSP_MAP[ssp]]
out <- merge(out[, .(Year, scenario, D, D_pc)], spread, by = "Year")

fwrite(out, OUT)
cat("\nD_pc by SSP:\n")
print(dcast(dem[Year %in% c(2020, 2040, 2060, 2080, 2100)], Year ~ ssp,
            value.var = "D_pc")[, lapply(.SD, function(z)
              if (is.numeric(z)) round(z, 3) else z)])
cat("\nenvelope half-widths (2*sd):\n")
print(spread[Year %in% c(2030, 2050, 2075, 2100),
             .(Year, total = round(2*D_sd, 3), per_capita = round(2*D_pc_sd, 3))])
