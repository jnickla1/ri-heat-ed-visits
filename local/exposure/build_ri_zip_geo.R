## Zenodo release: PROJECT_ROOT is the local working folder with the public inputs and the aggregated enclave exports (see README).
PROJECT_ROOT <- path.expand(Sys.getenv("RI_HEAT_PROJECT", "."))
## build_ri_zip_geo.R — creates ri_zip_geo.csv for loca2_to_county.py
## Run locally (needs internet for tigris). Output: ZIP, lat, lon, pop, county_group

library(tigris); library(sf); library(data.table)
options(tigris_use_cache = TRUE)

OUT <- file.path(PROJECT_ROOT, "ri_zip_geo.csv")

## ZCTA polygons clipped to RI, plus county polygons
z  <- st_transform(zctas(year = 2010, state = "RI"), 4326)

## 2026-12-13: county = HUD 2010 ZIP->county majority by TOT_RATIO, the SAME rule as
## tables_community_outreach_v2_exporting.R on Stronghold, so local LOCA2 county series
## and the Stronghold county DLNMs use identical county labels.
## (The old centroid-in-polygon step used coastline-clipped cb=TRUE counties; a centroid in
## no polygon got index 0, `co$NAMELSAD[idx]` silently dropped it, and data.table recycled
## the shorter vector, shifting the labels of 18 of 77 ZIPs. Kept out on purpose.)
library(readxl)
hud <- as.data.table(read_excel(file.path(PROJECT_ROOT, "ZIP_COUNTY_032010.xlsx")))
hud <- hud[substr(ZIP, 1, 3) %in% c("028", "029")][order(ZIP, -TOT_RATIO)][, .SD[1], by = ZIP]
cmap <- c("44001" = "Bristol County", "44003" = "Kent County", "44005" = "Newport County",
          "44007" = "Providence County", "44009" = "Washington County")
hud[, county := cmap[as.character(COUNTY)]]

ctr <- st_centroid(st_geometry(z))
xy <- st_coordinates(ctr)
geo <- data.table(
  ZIP    = as.character(z$ZCTA5CE10),
  lat    = xy[, "Y"],
  lon    = xy[, "X"]
)
geo <- merge(geo, hud[, .(ZIP = sprintf("%05d", as.integer(ZIP)), county)], by = "ZIP", all.x = TRUE)
if (anyNA(geo$county)) stop("No HUD county for ZCTA(s): ", paste(geo[is.na(county), ZIP], collapse = ", "))

## merge Bristol + Newport
geo[, county_group := fifelse(county %in% c("Bristol County", "Newport County"),
                              "Bristol/Newport", sub(" County$", "", county))]

## population from your NHGIS file (ZIP + U7H001)
pop <- fread(file.path(PROJECT_ROOT, "ri_zip_pop_2020.csv"))
setnames(pop, grep("^U7H001$|^pop$", names(pop), value = TRUE)[1], "pop")
pop[, ZIP := paste0("0",as.character(ZCTAA))]

geo <- merge(geo, pop[, .(ZIP, pop)], by = "ZIP")
geo <- geo[!is.na(pop) & pop > 0]

fwrite(geo[, .(ZIP, lat, lon, pop, county)], OUT)
cat(nrow(geo), "ZIPs written to", OUT, "\n")
print(geo[, .(n = .N, pop = sum(pop)), by = county])