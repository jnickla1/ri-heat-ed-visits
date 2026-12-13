## Zenodo release: PROJECT_ROOT is the local working folder with the public inputs and the aggregated enclave exports (see README).
PROJECT_ROOT <- path.expand(Sys.getenv("RI_HEAT_PROJECT", "."))
## Reconstructed from the original (run on another machine). Its 2019 output matches the original CSV exactly.
#pop_zip = orig_pop_zips[c("ZCTAA","U7H001")]
#filtered_df <- subset(pop_zip, ZCTAA >= 2800 & ZCTAA <= 3000)

library(sf)
library(dplyr)

all_zips = read_sf(file.path(PROJECT_ROOT, "shapes/cb_2020_us_zcta520_500k.shp"))
all_zips$ZCTA5CE20 <- sapply(all_zips$ZCTA5CE20, as.integer)
filtered_zips = subset(all_zips, ZCTA5CE20 >= 2800 & ZCTA5CE20 <= 3000)
#ri_boundary = states[states$STUSPS=='RI','geometry']
#filtered_zips <- st_transform(filtered_zips , st_crs(ri_boundary))
#ri_zip_codes <- filtered_zips[st_within(filtered_zips, ri_boundary, sparse = FALSE), ]
library(ggplot2)
#ggplot() +
#  geom_sf(data = ri_boundary, fill = NA, color = "black", size = 1) +  # RI boundary in black
#  geom_sf(data = filtered_zips, fill = NA, color = "red", size = 0.5) +  # ZIP codes in red
#  ggtitle("ZIP Codes and Rhode Island Boundary") +
#  theme_minimal()

library(terra)
library(exactextractr)

years <- 1989:2023   # the main scripts read 2005-2023

for (year in years) {
  
  # Construct the filename dynamically
  raster_file <- file.path(PROJECT_ROOT, "daymet", paste0("daymet_v4_daily_na_tmax_", year, ".nc"))
  tmax_raster <- rast(raster_file)
  ri_zip_codes <- st_transform(filtered_zips, crs(tmax_raster))
  
  # Extract spatially averaged daily temperature for each ZIP code
  tmax_avg <- exact_extract(tmax_raster, ri_zip_codes, 'mean')

  # Rename columns as Day_1, Day_2, ..., Day_365
  #colnames(tmax_df) <- paste0("Day_", 1:ncol(tmax_df))
  
  # Add ZIP codes and year as columns
  rownames(tmax_avg) <- ri_zip_codes$ZCTA5CE20

  write.csv(tmax_avg, file.path(PROJECT_ROOT, paste0("ri_zip_tmax_", year, ".csv")), row.names = TRUE)
  # Store the result in the list
  #results_list[[as.character(year)]] <- tmax_df
  
  # Print progress
  message(ncol(tmax_avg))
  message("Finished processing year: ", year)
}


