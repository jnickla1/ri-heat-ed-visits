
library(arrow)
library(data.table)
library(sf)
library(dplyr)
library(h3jsr)
library(tigris)

rm(list=ls())
## Zenodo release: PROJECT_ROOT is the local working folder with the public inputs and the aggregated enclave exports (see README).
PROJECT_ROOT <- path.expand(Sys.getenv("RI_HEAT_PROJECT", "."))
gc()

allXIS_preds = arrow::read_parquet(file.path(PROJECT_ROOT, "XIS_RI_05-23predictions.parquet"))
setDT(allXIS_preds)
#rimap = zctas(cb = FALSE, state = "RI", year = 2010) %>% st_transform(4326)
#rimap = st_read(file.path(PROJECT_ROOT, "shapes/BND_ZIP_Code_Tabulation_Areas_spf.shp"), quiet = TRUE)
allzipmap = st_read(file.path(PROJECT_ROOT, "shapes/tl_2020_us_zcta520.shp"), quiet = TRUE)
rimap <- allzipmap[substr(allzipmap$ZCTA5CE20, 1, 3) %in% c("028","029"), ]
#allXIS_sf <- st_as_sf(allXIS_preds, coords = c("lon", "lat"), crs = st_crs(rimap))

pop_density <- st_read(file.path(PROJECT_ROOT, "kontur_population_US_20220630.gpkg"), quiet = TRUE)

# ----------------------------
# 2. Create XIS point sf + Celsius columns
# ----------------------------
allXIS_preds[, `:=`(
  temp_min_C  = temp_min_cK  / 100 - 273.15,
  temp_mean_C = temp_mean_cK / 100 - 273.15,
  temp_max_C  = temp_max_cK  / 100 - 273.15
)]

allXIS_sf <- st_as_sf(allXIS_preds, coords = c("lon", "lat"), crs = 4326,  remove = FALSE)

# ----------------------------
# 3. Build static unique point table
# ----------------------------
# unique spatial points only
xis_pts_dt <- unique(allXIS_preds[, .(lon, lat)])

# give them a new stable point id
xis_pts_dt[, pt_id := .I]

# convert to sf
xis_pts <- st_as_sf(xis_pts_dt, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
# ----------------------------
# 4. Assign each point to ZIP once
# ----------------------------
#xis_pts_zip <- st_join(xis_pts,rimap[, c("ZCTA5CE20")],join = st_within,left = TRUE)

sf::sf_use_s2(FALSE)

rimap2 <- rimap[, "ZCTA5CE20"]
rimap2 <- st_make_valid(rimap2)

xis_pts_prj <- st_transform(xis_pts, 5070)
rimap_prj   <- st_transform(rimap2, 5070)

idx <- st_intersects(xis_pts_prj, rimap_prj, sparse = TRUE)

xis_pts$ZCTA5CE20 <- vapply(
  idx,
  function(x) if (length(x) >= 1) rimap_prj$ZCTA5CE20[x[1]] else NA_character_,
  character(1)
)

table(is.na(xis_pts$ZCTA5CE20))
head(xis_pts)
table(lengths(idx))

inside <- lengths(idx) > 0

xis_pts <- xis_pts[inside, ]

# 5. Build land mask
# placeholder: dissolve RI ZIPs
# later can replace with better land-only coastline mask
# ----------------------------
ri_mask <- rimap %>%
  summarise() %>%
  st_make_valid()


# basic plot
plot(st_geometry(ri_mask), col = "lightgreen", border = "darkgreen",
     main = "RI dissolved ZCTA mask with XIS points")
plot(st_geometry(rimap), border = "gray40", add = TRUE)
plot(st_geometry(xis_pts), pch = 16, cex = 0.3, col = "red", add = TRUE)



# ----------------------------
# 6. Attach pt_id to full XIS table
# ----------------------------

setDT(xis_pts_dt)

setkey(allXIS_preds, lon, lat)
setkey(xis_pts_dt, lon, lat)

allXIS_preds <- xis_pts_dt[allXIS_preds]
stopifnot("pt_id" %in% names(allXIS_preds))

valid_pts <- xis_pts$pt_id
allXIS_preds <- allXIS_preds[pt_id %in% valid_pts]
uniqueN(allXIS_preds$pt_id)


# ----------------------------
# 7. Restrict Kontur to RI for speed.
# ----------------------------
# transform XIS points to match Kontur CRS
xis_pts_3857 <- st_transform(xis_pts, st_crs(pop_density))

# build bounding box polygon
bb_poly <- st_as_sfc(st_bbox(xis_pts_3857))

# expand it by ~5 km
bb_pad <- st_buffer(bb_poly, 5000)

# crop Kontur population
pop_ri <- st_intersection(pop_density, bb_pad)

nrow(pop_ri)

rimap_3857 <- st_transform(rimap, st_crs(pop_density))

# dissolve RI ZIPs just to get a crop extent
ri_union_3857 <- rimap_3857 |>
  summarise() |>
  st_make_valid()

# crop Kontur down to RI vicinity
pop_ri <- st_intersection(pop_density, ri_union_3857)
nrow(pop_ri)
pop_cent <- st_centroid(pop_ri)

inside_ri <- lengths(st_intersects(pop_cent, ri_union_3857)) > 0

pop_cent_ri <- pop_cent[inside_ri, ]

# ----------------------------
# 9. Assign each hex to an XIS point
# ----------------------------
# it's ok if we drop some XIS points with no assigned hexes

xis_pts_3857 <- st_transform(xis_pts, st_crs(pop_density))

nearest_pt_idx <- st_nearest_feature(pop_cent_ri, xis_pts_3857)

pop_cent_ri$pt_id <- xis_pts_3857$pt_id[nearest_pt_idx]

# ----------------------------
# 10. Sum Kontur population onto XIS points
# ----------------------------

pt_weights <- as.data.table(st_drop_geometry(pop_cent_ri))[
  , .(assigned_pop = sum(population, na.rm = TRUE)),
  by = pt_id
]

xis_pts_dt2 <- as.data.table(st_drop_geometry(xis_pts))

setkey(xis_pts_dt2, pt_id)
setkey(pt_weights, pt_id)

xis_point_weights <- pt_weights[xis_pts_dt2]
xis_point_weights[is.na(assigned_pop), assigned_pop := 0]

xis_point_weights <- xis_point_weights[, .(
  pt_id,
  lon,
  lat,
  ZCTA5CE20,
  assigned_pop
)]

xy  <- st_coordinates(st_transform(xis_pts, 5070))
set.seed(1); s <- sample(nrow(xy), min(2000L, nrow(xy)))
nnd <- vapply(s, function(i) {
  d <- sqrt((xy[,1] - xy[i,1])^2 + (xy[,2] - xy[i,2])^2); min(d[-i])
}, numeric(1))

cat("n points:", nrow(xy), "\n")
print(summary(nnd))                                    # nearest-neighbour distance, metres
cat("median lon spacing (deg):", median(diff(sort(unique(xis_pts$lon)))), "\n")
cat("median lat spacing (deg):", median(diff(sort(unique(xis_pts$lat)))), "\n")
cat("pop covered:", sum(xis_point_weights$assigned_pop),
    "of", sum(pop_cent_ri$population), "\n")           # run this part after line 180


#checks:
summary(xis_point_weights$assigned_pop)
sum(xis_point_weights$assigned_pop, na.rm = TRUE)
sum(pop_cent_ri$population, na.rm = TRUE)
table(xis_point_weights$assigned_pop > 0)

#plottin:
xis_pts_plot <- xis_pts
xis_pts_plot$assigned_pop <- xis_point_weights$assigned_pop[
  match(xis_pts_plot$pt_id, xis_point_weights$pt_id)
]

plot(st_geometry(rimap), col = NA, border = "darkgreen",
     main = "Assigned Kontur population on XIS points")

plot(st_geometry(xis_pts_plot[xis_pts_plot$assigned_pop == 0, ]),
     pch = 16, cex = 0.35, col = "gray70", add = TRUE)

plot(st_geometry(xis_pts_plot[xis_pts_plot$assigned_pop > 0, ]),
     pch = 16, cex = 0.55, col = "red", add = TRUE)

# ----------------------------
#13. Join static weights back to daily XIS data
# ----------------------------
setDT(allXIS_preds)
setkey(allXIS_preds, pt_id)
setkey(xis_point_weights, pt_id)

allXIS_weighted <- xis_point_weights[allXIS_preds]
allXIS_weighted[is.na(assigned_pop), assigned_pop := 0]

# ----------------------------
#14. Aggregate to ZIP-by-day
# ----------------------------


zip_daily <- allXIS_weighted[
  !is.na(ZCTA5CE20) & assigned_pop > 0,
  .(
    pop_covered = sum(assigned_pop, na.rm = TRUE),
    n_points = uniqueN(pt_id),
    
    temp_min_C_pw  = weighted.mean(temp_min_C,  assigned_pop, na.rm = TRUE),
    temp_mean_C_pw = weighted.mean(temp_mean_C, assigned_pop, na.rm = TRUE),
    temp_max_C_pw  = weighted.mean(temp_max_C,  assigned_pop, na.rm = TRUE),
    
    humid_min_cK_pw  = weighted.mean(humid_min_cK,  assigned_pop, na.rm = TRUE),
    humid_mean_cK_pw = weighted.mean(humid_mean_cK, assigned_pop, na.rm = TRUE),
    humid_max_cK_pw  = weighted.mean(humid_max_cK,  assigned_pop, na.rm = TRUE),
    
    heatindex_min_cK_pw  = weighted.mean(heatindex_min_cK,  assigned_pop, na.rm = TRUE),
    heatindex_mean_cK_pw = weighted.mean(heatindex_mean_cK, assigned_pop, na.rm = TRUE),
    heatindex_max_cK_pw  = weighted.mean(heatindex_max_cK,  assigned_pop, na.rm = TRUE),
    
    pm25_10ng_m3_pw = weighted.mean(pm25_10ng_m3,  assigned_pop, na.rm = TRUE)
  ),
  by = .(date, ZCTA5CE20)
]


# ----------------------------
#15. Clean up missing ZIPS
# ----------------------------
# missing ZIPs
missing_zips <- setdiff(unique(rimap$ZCTA5CE20), unique(allXIS_weighted$ZCTA5CE20))

# keep just those ZIP polygons
missing_zip_polys <- rimap[rimap$ZCTA5CE20 %in% missing_zips, c("ZCTA5CE20")]

# centroids in same CRS as XIS points
missing_centroids <- st_centroid(st_transform(missing_zip_polys, st_crs(xis_pts)))

# nearest XIS point to each missing ZIP centroid
nearest_idx <- st_nearest_feature(missing_centroids, xis_pts)

# lookup: missing ZIP -> nearest pt_id
missing_lookup <- data.table(
  ZCTA5CE20_missing = missing_centroids$ZCTA5CE20,
  pt_id = xis_pts$pt_id[nearest_idx]
)

missing_lookup
# make sure allXIS_weighted is a data.table
setDT(allXIS_weighted)
setDT(missing_lookup)

# rows for the nearest points, relabeled to the missing ZIP
missing_zip_daily <- allXIS_weighted[missing_lookup, on = "pt_id", allow.cartesian = TRUE][
  , .(
    date,
    ZCTA5CE20 = ZCTA5CE20_missing,
    pop_covered = assigned_pop,
    n_points = 1L,
    temp_min_C_pw = temp_min_C,
    temp_mean_C_pw = temp_mean_C,
    temp_max_C_pw = temp_max_C,
    humid_min_cK_pw = humid_min_cK,
    humid_mean_cK_pw = humid_mean_cK,
    humid_max_cK_pw = humid_max_cK,
    heatindex_min_cK_pw = heatindex_min_cK,
    heatindex_mean_cK_pw = heatindex_mean_cK,
    heatindex_max_cK_pw = heatindex_max_cK
  )
]

setDT(zip_daily)

zip_daily_full <- rbindlist(
  list(zip_daily, missing_zip_daily),
  use.names = TRUE,
  fill = TRUE
)

setorder(zip_daily_full, ZCTA5CE20, date)
setdiff(unique(rimap$ZCTA5CE20), unique(zip_daily_full$ZCTA5CE20))
unique(zip_daily_full[ZCTA5CE20 %in% missing_zips, ZCTA5CE20])


fwrite(
  zip_daily_full,
  file.path(PROJECT_ROOT, "RI_zip_daily_xis_population_weighted.csv")
)