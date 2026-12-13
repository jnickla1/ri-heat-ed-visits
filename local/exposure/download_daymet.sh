#!/bin/bash
# Download Daymet V4 R1 daily maximum temperature (North America grid, about 11 GB per year).
# Needs a NASA Earthdata login saved in ~/.netrc:
#   machine urs.earthdata.nasa.gov login <username> password <password>
# Files go to $RI_HEAT_PROJECT/daymet/, where process_RI_daymet_tmax.R reads them.
# usage: ./download_daymet.sh [first_year] [last_year]
set -euo pipefail
OUT="${RI_HEAT_PROJECT:-.}/daymet"
mkdir -p "$OUT"
BASE=https://data.ornldaac.earthdata.nasa.gov/protected/daymet/Daymet_Daily_V4R1/data
for year in $(seq "${1:-2005}" "${2:-2023}"); do
  f="daymet_v4_daily_na_tmax_${year}.nc"
  [ -s "$OUT/$f" ] && continue
  curl -L -n --fail -b ~/.urs_cookies -c ~/.urs_cookies -o "$OUT/$f.part" "$BASE/$f"
  mv "$OUT/$f.part" "$OUT/$f"
done
