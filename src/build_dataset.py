"""Preprocessing + gridding pipeline (report section 2.5).

Builds the weekly (cell, week) modelling table for Sumatra + Kalimantan:
  raw data  ->  0.25-deg grid cells  ->  weekly fire counts, rainfall features,
  peat share, climate indices  ->  data/processed/cell_week_features.parquet

Stages (each writes to data/interim/ so later stages can be re-run alone):
  grid     cells of the 0.25-deg CHIRPS grid that overlap Indonesian Sumatra/Kalimantan
  fires    clean FIRMS VIIRS hotspots, assign to cell + local week
  peat     peat share per cell from Global Peatland Map 2.0
  climate  weekly Nino 3.4 and DMI (IOD) aligned to model weeks
  features join everything, build features + next-week target + train/val/test split

Usage:
  .venv/bin/python src/build_dataset.py                 # all stages
  .venv/bin/python src/build_dataset.py --stages grid fires peat climate
"""
from __future__ import annotations

import argparse
import re
import time
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import rasterio.windows
import shapely
import xarray as xr

ROOT = Path(__file__).resolve().parents[1]
RAW, INTERIM, PROCESSED = ROOT / "data/raw", ROOT / "data/interim", ROOT / "data/processed"

# ---------------------------------------------------------------- config
BBOX = (94.5, -6.5, 119.5, 6.5)          # lon_min, lat_min, lon_max, lat_max (= CHIRPS crop)
RES = 0.25                               # deg, ~27.8 km at the equator
NROW = round((BBOX[3] - BBOX[1]) / RES)  # 52, row 0 = northernmost
NCOL = round((BBOX[2] - BBOX[0]) / RES)  # 100
MIN_LAND_FRAC = 0.10                     # keep cells with >=10% Indonesian Sumatra/Kalimantan land
COAST_BUFFER_DEG = 0.02                  # keep hotspots within ~2 km of the coastline polygons
DROP_LOW_CONFIDENCE = True               # target uses VIIRS nominal + high confidence only
DRY_DAY_MM = 1.0                         # a day with < 1 mm rain counts as dry
RAIN_WINDOWS = (7, 30, 60, 90, 120)      # days
FIRST_WEEK = "2012-01-23"                # first Monday after VIIRS S-NPP start (2012-01-20)
TRAIN_END_YEAR, VAL_YEAR = 2023, 2024    # split by the year of the *target* week

SUMATRA = ["Aceh", "North Sumatra", "West Sumatra", "Riau", "Riau Islands", "Jambi",
           "Bengkulu", "South Sumatra", "Bangka-Belitung Islands", "Lampung"]
KALIMANTAN = ["West Kalimantan", "Central Kalimantan", "South Kalimantan",
              "East Kalimantan", "North Kalimantan"]

FIRMS_DIR = RAW / "firms"
CHIRPS_NC = RAW / "chirps_v3_p25/chirps_v3_rnl_p25_daily_sumatra_kalimantan.nc"
PEAT_TIF = RAW / "peat/GPM2022_GMC/tif/peatGPA22WGS_2cl.tif"
BOUNDARIES = RAW / "boundaries/geoBoundaries-IDN-ADM1.geojson"
NINO_TXT = RAW / "climate_indices/nino34_weekly_cpc_oisst.txt"
DMI_NC = RAW / "climate_indices/dmi_weekly_noaa_osmc_oisst.nc"


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def cell_index(lon: np.ndarray, lat: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    col = np.floor((lon - BBOX[0]) / RES).astype(int)
    row = np.floor((BBOX[3] - lat) / RES).astype(int)
    return row, col


def load_regions() -> gpd.GeoDataFrame:
    prov = gpd.read_file(BOUNDARIES)
    prov = prov[prov.shapeName.isin(SUMATRA + KALIMANTAN)].copy()
    missing = set(SUMATRA + KALIMANTAN) - set(prov.shapeName)
    assert not missing, f"provinces not found in boundary file: {missing}"
    prov["region"] = np.where(prov.shapeName.isin(SUMATRA), "Sumatra", "Kalimantan")
    return prov[["shapeName", "shapeISO", "region", "geometry"]].rename(
        columns={"shapeName": "province", "shapeISO": "province_iso"})


# ---------------------------------------------------------------- stage: grid
def stage_grid() -> None:
    prov = load_regions()
    rows, cols = np.meshgrid(np.arange(NROW), np.arange(NCOL), indexing="ij")
    rows, cols = rows.ravel(), cols.ravel()
    x0 = BBOX[0] + cols * RES
    y1 = BBOX[3] - rows * RES
    boxes = shapely.box(x0, y1 - RES, x0 + RES, y1)
    cell_area = RES * RES

    # area of each province inside each cell (degree^2 is fine this close to the equator)
    tree = shapely.STRtree(boxes)
    overlap = np.zeros((len(boxes), len(prov)))
    for j, geom in enumerate(prov.geometry.values):
        idx = tree.query(geom, predicate="intersects")
        overlap[idx, j] = shapely.area(shapely.intersection(boxes[idx], geom)) / cell_area
    land_frac = overlap.sum(1)
    best = overlap.argmax(1)

    cells = gpd.GeoDataFrame({
        "cell_id": rows * NCOL + cols, "row": rows, "col": cols,
        "lon": x0 + RES / 2, "lat": y1 - RES / 2,
        "land_frac": land_frac.round(4),
        "province": prov.province.values[best], "province_iso": prov.province_iso.values[best],
        "region": prov.region.values[best],
    }, geometry=boxes, crs="EPSG:4326")
    cells = cells[cells.land_frac >= MIN_LAND_FRAC].reset_index(drop=True)
    INTERIM.mkdir(parents=True, exist_ok=True)
    cells.to_file(INTERIM / "grid_cells.gpkg", driver="GPKG")
    log(f"grid: {len(cells)} cells kept (land_frac >= {MIN_LAND_FRAC}); "
        f"{(cells.region == 'Sumatra').sum()} Sumatra, {(cells.region == 'Kalimantan').sum()} Kalimantan")


# ---------------------------------------------------------------- stage: fires
def stage_fires() -> None:
    cols = ["latitude", "longitude", "acq_date", "acq_time", "confidence", "frp", "daynight"]
    arch = pd.read_csv(next(FIRMS_DIR.glob("fire_archive_*.csv")), usecols=cols + ["type"],
                       dtype={"acq_time": str})
    nrt = pd.read_csv(next(FIRMS_DIR.glob("fire_nrt_*.csv")), usecols=cols, dtype={"acq_time": str})
    log(f"fires: read archive {len(arch):,} ({arch.acq_date.min()}..{arch.acq_date.max()}), "
        f"nrt {len(nrt):,} ({nrt.acq_date.min()}..{nrt.acq_date.max()})")
    assert arch.acq_date.max() < nrt.acq_date.min(), "archive and NRT overlap in time"

    # 1) archive: keep presumed vegetation fires only (type 0); remember static sources
    static = arch[arch["type"] != 0]
    static_bins = set(zip(np.floor(static.latitude / 0.01).astype(int),
                          np.floor(static.longitude / 0.01).astype(int)))
    n_static = len(static)
    arch = arch[arch["type"] == 0].drop(columns="type")
    # 2) NRT has no `type`: drop points within ~1 km of archive static sources
    bl, bo = np.floor(nrt.latitude / 0.01).astype(int), np.floor(nrt.longitude / 0.01).astype(int)
    near_static = np.zeros(len(nrt), bool)
    for dl in (-1, 0, 1):
        for do in (-1, 0, 1):
            near_static |= np.fromiter(((a + dl, b + do) in static_bins for a, b in zip(bl, bo)),
                                       bool, len(nrt))
    nrt = nrt[~near_static]
    log(f"fires: removed {n_static:,} archive static/volcano/offshore and {near_static.sum():,} NRT near them")

    df = pd.concat([arch.assign(source="archive"), nrt.assign(source="nrt")], ignore_index=True)
    df["confidence"] = df.confidence.astype(str).str.lower().str[0]   # l / n / h

    # 3) keep hotspots on (or within ~2 km of) Indonesian Sumatra/Kalimantan
    inb = df.longitude.between(BBOX[0], BBOX[2], inclusive="left") & \
          df.latitude.between(BBOX[1], BBOX[3], inclusive="neither")
    df = df[inb]
    land = load_regions().dissolve().geometry.values[0]
    land = shapely.simplify(land.buffer(COAST_BUFFER_DEG), 0.002)
    shapely.prepare(land)
    on_land = shapely.contains_xy(land, df.longitude.values, df.latitude.values)
    log(f"fires: {inb.sum():,} in bbox, {on_land.sum():,} on Sumatra/Kalimantan land")
    df = df[on_land].copy()

    # 4) local solar date (UTC + lon/15 h) so night passes fall on the right day
    utc = pd.to_datetime(df.acq_date) + pd.to_timedelta(
        df.acq_time.str[:2].astype(int) * 60 + df.acq_time.str[2:].astype(int), unit="m")
    df["local_date"] = (utc + pd.to_timedelta(df.longitude / 15, unit="h")).dt.normalize()
    df["week_start"] = df.local_date - pd.to_timedelta(df.local_date.dt.day_of_week, unit="D")
    r, c = cell_index(df.longitude.values, df.latitude.values)
    df["cell_id"] = r * NCOL + c
    df = df.drop(columns=["acq_time"]).reset_index(drop=True)
    df.to_parquet(INTERIM / "hotspots_clean.parquet", index=False)

    conf_ok = df.confidence != "l" if DROP_LOW_CONFIDENCE else np.ones(len(df), bool)
    counts = (df.assign(n_hotspots=conf_ok.astype(int), n_hotspots_all=1, frp=df.frp.where(conf_ok, 0))
                .groupby(["cell_id", "week_start"], as_index=False)
                .agg(n_hotspots=("n_hotspots", "sum"), n_hotspots_all=("n_hotspots_all", "sum"),
                     frp_sum=("frp", "sum")))
    counts.to_parquet(INTERIM / "cell_week_fire_counts.parquet", index=False)
    log(f"fires: {len(df):,} clean hotspots ({conf_ok.sum():,} nominal/high), "
        f"{len(counts):,} non-empty cell-weeks -> interim/hotspots_clean.parquet")


# ---------------------------------------------------------------- stage: peat
def stage_peat() -> None:
    cells = gpd.read_file(INTERIM / "grid_cells.gpkg")
    with rasterio.open(PEAT_TIF) as r:
        win = rasterio.windows.from_bounds(*BBOX, r.transform).round_offsets().round_lengths()
        a = r.read(1, window=win)
        tr = r.window_transform(win)
    ys, xs = np.mgrid[0:a.shape[0], 0:a.shape[1]]
    lon = tr.c + tr.a * (xs + 0.5)
    lat = tr.f + tr.e * (ys + 0.5)
    row, col = cell_index(lon.ravel(), lat.ravel())
    ok = (row >= 0) & (row < NROW) & (col >= 0) & (col < NCOL)
    cid = (row * NCOL + col)[ok]
    v = a.ravel()[ok]
    n_all = np.bincount(cid, minlength=NROW * NCOL)
    n_dom = np.bincount(cid, weights=(v == 1), minlength=NROW * NCOL)
    n_any = np.bincount(cid, weights=np.isin(v, (1, 2)), minlength=NROW * NCOL)
    out = pd.DataFrame({"cell_id": cells.cell_id})
    out["peat_frac_cell"] = (n_any[out.cell_id] / n_all[out.cell_id]).round(4)
    out["peat_dom_frac_cell"] = (n_dom[out.cell_id] / n_all[out.cell_id]).round(4)
    out["peat_frac_land"] = np.minimum(1, out.peat_frac_cell / cells.land_frac).round(4)
    out.to_parquet(INTERIM / "cell_peat.parquet", index=False)
    log(f"peat: raster values {dict(zip(*np.unique(v, return_counts=True)))}; "
        f"{(out.peat_frac_cell > 0).sum()} cells contain peat, mean share {out.peat_frac_land.mean():.3f}")


# ---------------------------------------------------------------- stage: climate
def read_nino34_weekly() -> pd.DataFrame:
    recs = []
    for line in NINO_TXT.read_text().splitlines():
        m = re.match(r"\s*(\d{2}[A-Z]{3}\d{4})\s+(.*)", line)
        if m:
            nums = re.findall(r"-?\d+\.\d", m.group(2))
            if len(nums) == 8:
                recs.append((pd.to_datetime(m.group(1), format="%d%b%Y"), float(nums[5])))
    return pd.DataFrame(recs, columns=["date", "nino34_anom"])


def stage_climate() -> None:
    nino = read_nino34_weekly()
    dmi = xr.open_dataset(DMI_NC).to_dataframe().reset_index().rename(
        columns={"TIME": "date", "DMI": "dmi"})
    dmi = dmi.dropna()
    nino["date"] = nino.date.astype("datetime64[ns]")
    dmi["date"] = dmi.date.astype("datetime64[ns]")
    weeks = pd.DataFrame({"week_start": pd.date_range(FIRST_WEEK, "2026-12-28", freq="W-MON",
                                                      unit="ns")})
    weeks["week_end"] = weeks.week_start + pd.Timedelta(days=6)
    # value known by the end of week t: CPC weeks are centred on Wednesday,
    # OSMC DMI weeks are stamped on Sunday -> take latest stamp <= week_end
    out = pd.merge_asof(weeks, nino.rename(columns={"date": "nino_date"}),
                        left_on="week_end", right_on="nino_date")
    out = pd.merge_asof(out, dmi.rename(columns={"date": "dmi_date"}),
                        left_on="week_end", right_on="dmi_date")
    out["nino34_age_days"] = (out.week_end - out.nino_date).dt.days
    out["dmi_age_days"] = (out.week_end - out.dmi_date).dt.days
    out = out.drop(columns=["week_end", "nino_date", "dmi_date"])
    out.to_parquet(INTERIM / "climate_weekly.parquet", index=False)
    log(f"climate: nino34 to {nino.date.max().date()}, dmi to {dmi.date.max().date()}; "
        f"max staleness nino {out.nino34_age_days.max()} d, dmi {out.dmi_age_days.max()} d")


# ---------------------------------------------------------------- stage: features
def rolling_sum(x: np.ndarray, n: int) -> np.ndarray:
    """Trailing n-day sum along axis 0 (NaN until n days are available)."""
    cs = np.cumsum(np.vstack([np.zeros((1, x.shape[1])), x]), axis=0)
    out = np.full_like(x, np.nan, dtype="float64")
    out[n - 1:] = cs[n:] - cs[:-n]
    return out


def stage_features() -> None:
    cells = gpd.read_file(INTERIM / "grid_cells.gpkg").drop(columns="geometry")
    C = len(cells)

    # ---- rainfall: daily series per cell ------------------------------------
    ds = xr.open_dataset(CHIRPS_NC)
    assert np.allclose(ds.lon.values, BBOX[0] + RES / 2 + RES * np.arange(NCOL))
    assert np.allclose(ds.lat.values, BBOX[3] - RES / 2 - RES * np.arange(NROW))
    P = ds.precip.values  # (days, NROW, NCOL)
    days = pd.DatetimeIndex(ds.time.values)
    land_px = ~np.isnan(P).all(0)
    # cells whose pixel CHIRPS treats as sea (tiny islands / coast): use nearest land pixel
    lr, lc = np.nonzero(land_px)
    src_r, src_c = cells.row.values.copy(), cells.col.values.copy()
    sea = ~land_px[src_r, src_c]
    for i in np.nonzero(sea)[0]:
        k = np.argmin((lr - src_r[i]) ** 2 + (lc - src_c[i]) ** 2)
        src_r[i], src_c[i] = lr[k], lc[k]
    log(f"features: {sea.sum()} cells use nearest CHIRPS land pixel")
    R = P[:, src_r, src_c].astype("float64")  # (days, C)

    rain = {f"rain_{n}d": rolling_sum(R, n) for n in RAIN_WINDOWS}
    dry = R < DRY_DAY_MM
    rain["dry_days_30d"] = rolling_sum(dry.astype(float), 30)
    run = np.zeros_like(R)
    for t in range(1, len(R)):
        run[t] = np.where(dry[t], run[t - 1] + 1, 0)
    run[0] = dry[0]
    rain["consec_dry_days"] = run

    # ---- week axis -----------------------------------------------------------
    last_rain_day = days.max()
    weeks = pd.date_range(FIRST_WEEK, last_rain_day - pd.Timedelta(days=6), freq="W-MON")
    fire_counts = pd.read_parquet(INTERIM / "cell_week_fire_counts.parquet")
    last_fire_week = fire_counts.week_start.max()
    # need features up to end of week t and the full target week t+1
    weeks = weeks[weeks + pd.Timedelta(days=7) <= last_fire_week]
    W = len(weeks)
    end_idx = days.get_indexer(weeks + pd.Timedelta(days=6))
    assert (end_idx >= 0).all()

    # ---- fire matrix on the full grid (neighbours may be outside kept cells) --
    wk_all = pd.date_range(FIRST_WEEK, last_fire_week, freq="W-MON")
    WA = len(wk_all)
    widx = wk_all.get_indexer(fire_counts.week_start)
    fc = fire_counts[widx >= 0]
    F = np.zeros((WA, NROW * NCOL))
    np.add.at(F, (widx[widx >= 0], fc.cell_id.values), fc.n_hotspots.values)
    FRP = np.zeros((WA, NROW * NCOL))
    np.add.at(FRP, (widx[widx >= 0], fc.cell_id.values), fc.frp_sum.values)
    G = F.reshape(WA, NROW, NCOL)
    pad = np.pad(G, ((0, 0), (1, 1), (1, 1)))
    neigh = sum(pad[:, 1 + dr:1 + dr + NROW, 1 + dc:1 + dc + NCOL]
                for dr in (-1, 0, 1) for dc in (-1, 0, 1) if (dr, dc) != (0, 0))
    neigh = neigh.reshape(WA, -1)
    cid = cells.cell_id.values
    Fc, NBc, FRPc = F[:, cid], neigh[:, cid], FRP[:, cid]

    def lagged_sum(M: np.ndarray, lo: int, hi: int) -> np.ndarray:
        """sum of M over weeks t+lo..t+hi (lo<=hi<=0); NaN if window starts before data."""
        cs = np.vstack([np.zeros((1, M.shape[1])), np.cumsum(M, 0)])
        out = np.full((WA, M.shape[1]), np.nan)
        t = np.arange(WA)
        ok = t + lo >= 0
        out[ok] = cs[t[ok] + hi + 1] - cs[t[ok] + lo]
        return out

    feats_fire = {
        "fire_count": Fc,
        "fire_lag1": lagged_sum(Fc, -1, -1),
        "fire_sum_4w": lagged_sum(Fc, -3, 0),
        "fire_sum_52w": lagged_sum(Fc, -51, 0),
        # target week t+1 one year earlier is t-51; window +-2 weeks
        "fire_same_season_ly": lagged_sum(Fc, -53, -49),
        "frp_sum": FRPc,
        "neigh_fire_count": NBc,
        "neigh_fire_sum_4w": lagged_sum(NBc, -3, 0),
    }
    t_idx = wk_all.get_indexer(weeks)
    target = Fc[t_idx + 1]

    # ---- long table ------------------------------------------------------------
    cols: dict[str, np.ndarray] = {
        "cell_id": np.tile(cid, W),
        "week_start": np.repeat(weeks.values, C),
    }
    for k, v in rain.items():
        cols[k] = v[end_idx].ravel().astype("float32")
    for k, v in feats_fire.items():
        cols[k] = v[t_idx].ravel().astype("float32")
    cols["fires_next"] = target.ravel().astype("int32")
    df = pd.DataFrame(cols)
    df["y_next"] = (df.fires_next > 0).astype("int8")

    df["target_week_start"] = df.week_start + pd.Timedelta(days=7)
    df["year"] = df.week_start.dt.year.astype("int16")
    df["month"] = (df.week_start + pd.Timedelta(days=6)).dt.month.astype("int8")
    df["week_of_year"] = df.week_start.dt.isocalendar().week.clip(upper=52).astype("int8")
    ty = df.target_week_start.dt.year
    df["split"] = np.select([ty <= TRAIN_END_YEAR, ty == VAL_YEAR], ["train", "val"], "test")

    # rainfall anomaly vs the cell's climatology from TRAINING years only (no leakage)
    for n in (30, 120):
        clim = (df[df.split == "train"].groupby(["cell_id", "week_of_year"])[f"rain_{n}d"]
                .mean().rename(f"clim_{n}d"))
        df = df.join(clim, on=["cell_id", "week_of_year"])
        df[f"rain_{n}d_anom"] = (df[f"rain_{n}d"] - df[f"clim_{n}d"]).astype("float32")
        df = df.drop(columns=f"clim_{n}d")

    static = cells[["cell_id", "lon", "lat", "land_frac", "province", "province_iso", "region"]]
    static = static.merge(pd.read_parquet(INTERIM / "cell_peat.parquet"), on="cell_id")
    df = df.merge(static, on="cell_id", how="left")
    df = df.merge(pd.read_parquet(INTERIM / "climate_weekly.parquet"), on="week_start", how="left")
    df["history_complete"] = df.fire_sum_52w.notna() & df.fire_same_season_ly.notna()
    for c in ("province", "province_iso", "region", "split"):
        df[c] = df[c].astype("category")

    PROCESSED.mkdir(parents=True, exist_ok=True)
    out = PROCESSED / "cell_week_features.parquet"
    df.to_parquet(out, index=False)
    log(f"features: {len(df):,} rows = {C} cells x {W} weeks "
        f"({weeks[0].date()}..{weeks[-1].date()}), {df.shape[1]} columns -> {out.relative_to(ROOT)}")
    write_quality_report(df, cells, sea.sum())


def write_quality_report(df: pd.DataFrame, cells: pd.DataFrame, n_sea_cells: int) -> None:
    lines = ["# Data quality report: cell_week_features.parquet", "",
             f"Generated {time.strftime('%Y-%m-%d %H:%M')} by `src/build_dataset.py`.", "",
             f"- Rows: {len(df):,} ({df.cell_id.nunique()} cells x {df.week_start.nunique()} weeks)",
             f"- Weeks: {df.week_start.min().date()} .. {df.week_start.max().date()} (Monday starts; target = following week)",
             f"- Cells: {len(cells)} at {RES} deg (~28 km); Sumatra {(cells.region == 'Sumatra').sum()}, "
             f"Kalimantan {(cells.region == 'Kalimantan').sum()}; {n_sea_cells} use nearest CHIRPS land pixel",
             f"- Positive rate (y_next=1): {df.y_next.mean():.2%} overall", "",
             "## Rows and positive rate by split", "",
             "| split | rows | positive rate | target weeks |", "|---|---|---|---|"]
    for s, g in df.groupby("split", observed=True):
        lines.append(f"| {s} | {len(g):,} | {g.y_next.mean():.2%} | "
                     f"{g.target_week_start.min().date()} .. {g.target_week_start.max().date()} |")
    lines += ["", "## Positive rate by year (target week year)", "", "| year | rows | positive rate | hotspots |",
              "|---|---|---|---|"]
    for y, g in df.groupby(df.target_week_start.dt.year):
        lines.append(f"| {y} | {len(g):,} | {g.y_next.mean():.2%} | {int(g.fires_next.sum()):,} |")
    lines += ["", "## Missing values per column", "", "| column | missing | note |", "|---|---|---|"]
    for c in df.columns:
        n = int(df[c].isna().sum())
        if n:
            note = "first year has no 52-week history" if c.startswith(("fire_sum_52w", "fire_same", "fire_lag", "neigh_fire_sum", "fire_sum_4w")) else ""
            lines.append(f"| {c} | {n:,} ({n / len(df):.1%}) | {note} |")
    lines += ["", "## Numeric summary", "", df.describe().T.round(3).to_markdown(), ""]
    (ROOT / "reports").mkdir(exist_ok=True)
    (ROOT / "reports/data_quality.md").write_text("\n".join(lines))
    log("features: wrote reports/data_quality.md")


STAGES = {"grid": stage_grid, "fires": stage_fires, "peat": stage_peat,
          "climate": stage_climate, "features": stage_features}

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stages", nargs="+", choices=list(STAGES), default=list(STAGES))
    for s in ap.parse_args().stages:
        log(f"=== {s}")
        STAGES[s]()
