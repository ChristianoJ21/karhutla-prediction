"""Crop CHIRPS v3.0 daily 0.25-deg global GeoTIFFs to Sumatra + Kalimantan and
stack them into a single NetCDF (time, lat, lon).

Input : folder(s) of chirps-v3.0.rnl.YYYY.MM.DD.tif (from src/download_chirps.sh)
Output: data/raw/chirps_v3_p25/chirps_v3_rnl_p25_daily_sumatra_kalimantan.nc
        variable `precip` [mm/day], float32, NaN over sea.

Usage:
  .venv/bin/python src/crop_chirps.py OUT.nc IN_DIR [IN_DIR ...] [--delete-global]
"""
from __future__ import annotations

import argparse
import datetime as dt
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import rasterio.windows
import xarray as xr

# lon_min, lat_min, lon_max, lat_max -- covers Sumatra, Bangka-Belitung,
# Riau Islands and Indonesian Kalimantan, aligned to the 0.25-deg grid.
BBOX = (94.5, -6.5, 119.5, 6.5)
NAME_RE = re.compile(r"chirps-v3\.0\.rnl\.(\d{4})\.(\d{2})\.(\d{2})\.tif$")


def list_files(dirs: list[Path]) -> dict[dt.date, Path]:
    files: dict[dt.date, Path] = {}
    for d in dirs:
        for p in d.glob("*.tif"):
            m = NAME_RE.search(p.name)
            if m:
                files[dt.date(*map(int, m.groups()))] = p
    return dict(sorted(files.items()))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    ap.add_argument("inputs", type=Path, nargs="+")
    ap.add_argument("--delete-global", action="store_true",
                    help="delete global tifs after a successful write")
    args = ap.parse_args()

    files = list_files(args.inputs)
    if not files:
        sys.exit("no CHIRPS tifs found")
    dates = list(files)
    expected = pd.date_range(dates[0], dates[-1], freq="D").date
    missing = sorted(set(expected) - set(dates))
    if missing:
        sys.exit(f"{len(missing)} days missing, e.g. {missing[:5]} -- rerun the download")

    with rasterio.open(files[dates[0]]) as r:
        win = rasterio.windows.from_bounds(*BBOX, r.transform).round_offsets().round_lengths()
        tr = r.window_transform(win)
    ny, nx = int(win.height), int(win.width)
    lon = tr.c + tr.a * (np.arange(nx) + 0.5)
    lat = tr.f + tr.e * (np.arange(ny) + 0.5)

    cube = np.empty((len(dates), ny, nx), dtype="float32")
    for i, d in enumerate(dates):
        with rasterio.open(files[d]) as r:
            if r.res != (0.25, 0.25):
                sys.exit(f"unexpected resolution in {files[d].name}: {r.res}")
            a = r.read(1, window=win).astype("float32")
        a[a < 0] = np.nan  # -9999 = sea / no data
        cube[i] = a
        if i % 500 == 0:
            print(f"  {d} ({i + 1}/{len(dates)})", flush=True)

    # --- quality checks -------------------------------------------------
    land = ~np.isnan(cube).all(axis=0)
    gaps = int(np.isnan(cube[:, land]).sum())
    if gaps:
        sys.exit(f"{gaps} NaN values on land pixels -- some files are incomplete")
    vmax = float(np.nanmax(cube))
    if vmax > 1000:
        sys.exit(f"implausible daily rain {vmax} mm")

    ds = xr.Dataset(
        {"precip": (("time", "lat", "lon"), cube,
                    {"units": "mm/day", "long_name": "CHIRPS v3.0 daily precipitation (rnl)"})},
        coords={"time": pd.to_datetime(dates), "lat": lat, "lon": lon},
        attrs={
            "source": "https://data.chc.ucsb.edu/products/CHIRPS/v3.0/daily/final/rnl/p25/",
            "bbox_lon_min_lat_min_lon_max_lat_max": str(BBOX),
            "created": dt.datetime.now().isoformat(timespec="seconds"),
            "note": "Daily values are CHIRPS pentads disaggregated with ERA5 (see CHC readme).",
        },
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    enc = {"precip": {"zlib": True, "complevel": 4, "chunksizes": (min(366, len(dates)), ny, nx)}}
    ds.to_netcdf(args.out, encoding=enc)
    print(f"wrote {args.out}  days={len(dates)} {dates[0]}..{dates[-1]}  "
          f"grid={ny}x{nx}  land_px={int(land.sum())}  max={vmax:.1f} mm")

    if args.delete_global:
        for p in files.values():
            p.unlink()
        print(f"deleted {len(files)} global tifs")


if __name__ == "__main__":
    main()
