# Rhode Island heat and emergency department visits: analysis code

## Data access
Rhode Island Hospital Discharge Data, Center for Health Data & Analysis, RIDOH, are held under a data use agreement and cannot be shared. No patient-level data or enclave outputs are included. XIS-Temp, Daymet, LOCA2, NHGIS, HUD, HRSA, Kontur, TIGER/Line, and the Hauer county SSP projections are public; cite as in the paper.

## Getting the NHGIS population file
ZIP-area populations come from IPUMS NHGIS, whose terms do not allow redistribution without permission, so they are not included.
1. Register (free) at https://www.nhgis.org and choose "Get Data".
2. Filter to geographic level "5-Digit ZIP Code Tabulation Area" and year 2020.
3. Select table U7H, "Total Population", from "2020 Census: DHC - P & H Tables [Blocks & Larger Areas]", and request CSV output.
4. Save the downloaded `..._ds258_2020_zcta.csv` as `ri_zip_pop_2020.csv`, unchanged. The script reads the `ZCTAA` and `U7H001` columns and keeps Rhode Island.
5. Put it in the working folder with HUD's `ZIP_COUNTY_032010.xlsx` and run `local/exposure/build_ri_zip_geo.R`. This writes `ri_zip_geo.csv` (77 ZIPs).

Cite: Schroeder J, Van Riper D, Manson S, Knowles K, Kugler T, Roberts F, and Ruggles S. IPUMS National Historical Geographic Information System: Version 20.0 [dataset]. Minneapolis, MN: IPUMS; 2025. http://doi.org/10.18128/D050.V20.0

## Getting the NHGIS census extract for the offsets
The `01_offsets` scripts read `SB-DLNM/nhgis0038_ts_geog2010_zcta_RI.csv`.
1. In NHGIS, choose "Time Series Tables", geographic level "5-Digit ZIP Code Tabulation Area", geographic integration "Standardized to 2010".
2. Select table CW5, "Persons by Sex [2] by Age [22]", for 2000, 2010, and 2020, with time varying by column, and request CSV output.
3. Keep only Rhode Island rows (`ZCTAA` beginning 028 or 029; 77 ZCTAs). This matters: the rates use the sum over all rows as the state population.
4. Save as `SB-DLNM/nhgis0038_ts_geog2010_zcta_RI.csv` under `RI_HEAT_ROOT`, keeping the column names.

## Folders and where they go
| Release folder | Expected location (under `RI_HEAT_ROOT`, default `~/Desktop`) |
|---|---|
| stronghold/01_offsets | SB-DLNM/ |
| stronghold/02_main | RIDOH_scripts_current/ |
| stronghold/03_sensitivity | RIDOH_scripts_sensitivity/ |
| data_public/hrsa_*.csv | RIDOH_scripts_current/ |
| data_public/ri_zip_county.csv | RIDOH_scripts_sensitivity/ |

Other enclave inputs: RIDOH SAS files and `ZIP_COUNTY_032010.xlsx` (HUD) in RIDOH_data/; `RI_zip_daily_xis_population_weighted.csv` in RIDOH_data/; `ri_zip_pop_2020.csv` (NHGIS) and `ri_zip_tmax_<year>.csv` (Daymet) in RIDOH_data/RI_zip_temps/; `nhgis0038_ts_geog2010_zcta_RI.csv` in SB-DLNM/. Outputs go to AnnalsED_figures/.

Local scripts read from one working folder, `RI_HEAT_PROJECT` (default: current directory).

## Run order: enclave
1. The six `fancypop_18yo*.R` scripts, then `write_renal_rates.R`. Then copy `expected_zip_day_age_sex_offset_adult18_2005_2019.rds` to `expected_zip_day_adult18_sex_offset_2005_2019.rds`, the name `core1.R` reads.
2. `ridoh_dlnm_shared_core1.R`, then `ridoh_dlnm_shared_core1inpt.R`.
3. In the same session, `run_main_pipeline.R` (steps 1-6). Then `figure1_larger_labels.R` (after step 1) and `figure3_overlay_and_larger_text.R` (after step 4; also writes Supplemental Figure 2). Step 4 checks a count block in `conditional_admission_age_sex_model.R`, which is blank in this release: run `run_main_pipeline.R` once with `PRINT_TOTALS_ONLY <- TRUE` and paste the printed block over it.
4. Sensitivity: `run_all_sens.R`, `run_daymet_sens.R`, `run_extra_dx.R`, `sankey_recount.R`.

## Run order: local
1. Build `ri_zip_geo.csv` (required; see "Getting the NHGIS population file"). Optional rebuilds of public inputs: `process_parquet.R`, `alert_lookup.py`, `download_daymet.sh` (needs a NASA Earthdata login), and `process_RI_daymet_tmax.R` (Daymet; area mean per ZCTA; needs `shapes/cb_2020_us_zcta520_500k.shp`; its CSVs go to RIDOH_data/RI_zip_temps/).
2. `loca2_to_county.py` (`LOCA2_DIR` = cropped LOCA2 netCDF files; download scripts not included).
3. `build_demography_percapita.R`, once per outcome. Set `DEMO_RATES` to `stronghold_export1214/ed_rates_by_agesex_fluid.csv` (also `...agesex.csv`, `..._renal.csv`) and `DEMO_OUT` to `demography_multiplier_percapita_1213.csv` (also `..._allcause_1213.csv`, `..._renal_1213.csv`). Needs `DEMOGRAPHIC-DATA/SPLITPROJECTIONS/RI.csv` (Hauer). Also writes `pop_anchor.txt`.
4. Copy the enclave exports into `stronghold_export1214/`. The projection reads `dlnm_export_<outcome>.rds`, `dlnm_export_<outcome>_trend1.rds`, and `holdout_export_trend1.rds`.
5. `hawkins_components_fluids_v10.R` with `HAWKINS_ANCHOR_FIX=1`, `HAWKINS_EXPORT_DIR=stronghold_export1214`, `HAWKINS_DEMO=demography_multiplier_percapita_1213.csv`. For other outcomes add `HAWKINS_R_OUTCOME=allcause|renal|heat` and the matching multiplier (heat uses the fluid one).
6. `hawkins_plot_v28.py` with `HAWKINS_TAG=_trend1 HAWKINS_MERGE=1 HAWKINS_LINES=0 HAWKINS_BLEND=1 HAWKINS_SUFFIX=_frozen` (`HAWKINS_SSP=0` drops scenario lines; `HAWKINS_OUTCOME=renal|allcause` for the supplement).
7. Copy `dlnm_county_export.rds` and `obs_county_daily.csv` to the working folder; run `projected_excess_loca2_v4.R`.
8. `build_sankey_v9.R`.

## Software
R (4.5.1 with dlnm 2.4.10, data.table 1.18.0, haven 2.5.5, MASS 7.3.65, and ggplot2 4.0.1), an ancillary copy of R (4.3.1 with dlnm 2.4.7 and data.table 1.14.8), and Python (3.10.15 with numpy 1.26.4, pandas 2.2.3, and matplotlib 3.7.2). Scripts also use further packages (for example arrow, sf, tigris, h3jsr, readxl, and xarray); see the library/import lines.

## Model
We fitted a distributed lag non-linear model (DLNM) to daily ZCTA-level visit counts using quasi-Poisson regression, following Gasparrini et al. The cross-basis combined a quadratic B-spline in temperature, with one internal knot at the median summer temperature, and a natural cubic spline in the lag dimension with 2 internal log-spaced knots over a maximum lag of 10 days. The model additionally included ZCTA fixed effects; natural cubic splines for day of year (6 df, within-summer seasonality) and calendar date (5 df, long-term utilization trends); day of week indicators; and indicators for the day before, of, and after Memorial Day, July 4th, and Labor Day. The fitted surface was reduced to an overall cumulative exposure–response curve over lags 0–10 days, referenced to 18 °C (the nadir of a preliminary generalized additive model). Additional two-knot exposure models (knots at 50th and 90th percentiles) were used for sensitivity tests. Inference was capped at the 99th temperature percentile because few observations lay beyond it.
