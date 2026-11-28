"""Export the modelling table as CSV files for Altair AI Studio.

Same 28 features and train/val/test years as notebooks/02_models.py, plus the label `y_next`
and `target_week_start` (kept as a non-feature column; the AI Studio process sets it to role id).
Output: data/ai_studio/karhutla_{train,val,test}.csv
Usage : .venv/bin/python src/export_ai_studio.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data/ai_studio"
FEATURES = ["rain_7d", "rain_30d", "rain_60d", "rain_90d", "rain_120d", "rain_30d_anom", "rain_120d_anom",
            "dry_days_30d", "consec_dry_days", "nino34_anom", "dmi", "woy_sin", "woy_cos",
            "peat_frac_land", "peat_frac_cell", "peat_dom_frac_cell", "land_frac", "lon", "lat",
            "is_kalimantan", "fire_count", "fire_lag1", "fire_sum_4w", "fire_sum_52w",
            "fire_same_season_ly", "frp_sum", "neigh_fire_count", "neigh_fire_sum_4w"]

df = pd.read_parquet(ROOT / "data/processed/cell_week_features.parquet")
df["is_kalimantan"] = (df.region.astype(str) == "Kalimantan").astype("int8")
df["woy_sin"] = np.sin(2 * np.pi * df.week_of_year / 52)
df["woy_cos"] = np.cos(2 * np.pi * df.week_of_year / 52)
OUT.mkdir(parents=True, exist_ok=True)
for s in ("train", "val", "test"):
    d = df[df.split == s]
    out = d[["target_week_start"] + FEATURES + ["y_next"]].copy()
    out["target_week_start"] = out.target_week_start.dt.strftime("%Y-%m-%d")
    out.to_csv(OUT / f"karhutla_{s}.csv", index=False, float_format="%.5f")
    print(f"{s}: {len(out):,} rows, positive rate {out.y_next.mean():.3f}")
