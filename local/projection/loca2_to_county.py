#!/usr/bin/env python3
"""
loca2_to_county.py

Reduce the cropped LOCA2 n_east netCDF archive to a compact county-level
daily JJA temperature series that R can read directly.

Input : $LOCA2_DIR/*.nc   (tasmax + tasmin pairs)
        ri_zip_geo.csv  with columns: ZIP, lat, lon, pop, county
Output: loca2_county_jja.parquet
        columns: model, scenario, member, county, date, tmean_C

Daily mean is computed as (tasmax + tasmin)/2 to approximate the daily
average temperature used as `b0` in the DLNM fitting.
"""

import os
import re
import sys
from pathlib import Path
from collections import defaultdict

import numpy as np
import pandas as pd
import xarray as xr

# ----------------------------------------------------------------------
# Zenodo release: LOCA2_DIR = folder of cropped LOCA2 netCDF files; RI_HEAT_PROJECT = local working folder
ROOT = Path(os.environ.get("LOCA2_DIR", "LOCA2_ne/daily")).expanduser()
PROJECT_ROOT = Path(os.environ.get("RI_HEAT_PROJECT", ".")).expanduser()
ZIPS = PROJECT_ROOT / "ri_zip_geo.csv"
OUT = PROJECT_ROOT / "loca2_county_mjjas.parquet"

# Rhode Island bounding box, padded one grid cell (~0.0625 deg)
LAT_MIN, LAT_MAX = 41.05, 42.10
LON_MIN, LON_MAX = -71.95, -71.05

MONTHS = [5, 6, 7, 8, 9]

FNAME = re.compile(
    r"^(tasmax|tasmin)\."          # variable
    r"(.+?)\."                     # model
    r"(historical|ssp\d{3})\."     # scenario
    r"(r\d+i\d+p\d+f\d+)\."        # member
    r"(\d{4}-\d{4})\."             # year span
)


def parse(path):
    m = FNAME.match(path.name)
    if not m or ".monthly." in path.name:
        return None
    var, model, scenario, member, span = m.groups()
    return dict(var=var, model=model, scenario=scenario,
                member=member, span=span, path=path)


def to_360(lon):
    """LOCA2 stores longitude on 0-360."""
    return lon + 360.0 if lon < 0 else lon


def load_var(path):
    """Open one netCDF, clip to the RI box, return a small in-memory DataArray."""
    ds = xr.open_dataset(
        path,
        decode_times=xr.coders.CFDatetimeCoder(use_cftime=True),
    )
    # some LOCA2 tasmin files (FGOALS-g3, INM-CM5-0) hold tasmin under this other name
    names = ("tasmax", "tasmin", "tasmax_minus_tasmax_minus_tasmin")
    name = [v for v in ds.data_vars if v in names][0]
    da = ds[name]

    # tolerate either ascending or descending lat
    lat_slice = (slice(LAT_MIN, LAT_MAX)
                 if float(da.lat[0]) < float(da.lat[-1])
                 else slice(LAT_MAX, LAT_MIN))
    da = da.sel(lat=lat_slice,
                lon=slice(to_360(LON_MIN), to_360(LON_MAX)))

    da = da.sel(time=da.time.dt.month.isin(MONTHS))
    da = da.load()

    # Kelvin -> Celsius if needed
    units = str(da.attrs.get("units", "")).lower()
    if units.startswith("k") or float(da.max()) > 150:
        da = da - 273.15
    return da


def main():
    zips = pd.read_csv(ZIPS)
    for col in ("ZIP", "lat", "lon", "pop", "county"):
        if col not in zips.columns:
            sys.exit(f"ri_zip_geo.csv is missing required column: {col}")

    zlat = xr.DataArray(zips["lat"].to_numpy(), dims="z")
    zlon = xr.DataArray([to_360(v) for v in zips["lon"]], dims="z")

    # population weights within each county group
    groups = {}
    for grp, sub in zips.groupby("county"):
        idx = sub.index.to_numpy()
        w = sub["pop"].to_numpy(dtype=float)
        groups[grp] = (idx, w / w.sum())

    # pair tasmax with tasmin on (model, scenario, member, span)
    pairs = defaultdict(dict)
    for p in ROOT.glob("*.nc"):
        info = parse(p)
        if info:
            key = (info["model"], info["scenario"],
                   info["member"], info["span"])
            pairs[key][info["var"]] = p

    rows = []
    for n, (key, files) in enumerate(sorted(pairs.items()), 1):
        model, scenario, member, span = key
        if "tasmax" not in files or "tasmin" not in files:
            print(f"  SKIP (unpaired) {model} {scenario} {member} {span}")
            continue

        print(f"[{n}/{len(pairs)}] {model} {scenario} {member} {span}", flush=True)
        try:
            tx = load_var(files["tasmax"])
            tn = load_var(files["tasmin"])
        except Exception as exc:
            print(f"  FAILED to read: {exc}")
            continue

        tmean = (tx + tn) / 2.0
        pts = tmean.sel(lat=zlat, lon=zlon, method="nearest")  # (time, z)
        arr = pts.transpose("time", "z").values
        dates = pd.to_datetime([d.isoformat() for d in pts.time.values])

        for grp, (idx, w) in groups.items():
            rows.append(pd.DataFrame({
                "model": model,
                "scenario": scenario,
                "member": member,
                "county": grp,
                "date": dates,
                "tmean_C": arr[:, idx] @ w,
            }))

    if not rows:
        sys.exit("No data assembled - check ROOT path and file names.")

    out = pd.concat(rows, ignore_index=True)
    out["tmean_C"] = out["tmean_C"].astype("float32")
    for c in ("model", "scenario", "member", "county"):
        out[c] = out[c].astype("category")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    out.to_parquet(OUT, compression="zstd", index=False)
    print(f"\nWrote {len(out):,} rows -> {OUT}")
    print(out.groupby("scenario", observed=True)["model"].nunique())


if __name__ == "__main__":
    main()
