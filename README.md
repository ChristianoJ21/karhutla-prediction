# Karhutla: next-week wildfire hotspot prediction (Sumatra + Kalimantan)

Data Science final project, UGM. Project plan: `docs/Progress_Report___Data_Science_Project.pdf`.

**Deliverables:** final report `report/final_report.pdf` and presentation `report/karhutla_presentation.pptx`.

**Headline result (test years 2025-2026):** LightGBM reaches PR-AUC 0.697, against 0.511 for "the cell burned
this week" and 0.479 for a tuned rainfall rule. In July-August 2026 it reaches 0.877. Altair AI Studio
(`ai_studio/karhutla_models.rmp`) reproduces it with Gradient Boosted Trees (ROC-AUC 0.879 vs 0.880).

| Step | File | Output |
|---|---|---|
| Data pipeline | `src/build_dataset.py` | `data/processed/cell_week_features.parquet`, `reports/data_quality.md` |
| EDA + baselines | `notebooks/01_eda_and_baselines.py` | `reports/eda_and_baselines.md`, figures 1-7 |
| Models | `notebooks/02_models.py` | `reports/modelling.md`, `models/lightgbm.txt`, figures 8-11 |
| AI Studio | `src/export_ai_studio.py`, `ai_studio/karhutla_models.rmp` | `ai_studio/results/ai_studio_metrics.csv` |

The data (`data/`, ~850 MB) is not in this repository. Download and rebuild it with the steps below;
sources and licences are in `data/DATA_SOURCES.md`. The FIRMS hotspot archive must be requested from
NASA FIRMS (VIIRS S-NPP 375 m, Indonesia, 2012-2026) and placed in `data/raw/firms/`.

## Folder layout

```
data/
  raw/                     downloaded data, never edited (see data/DATA_SOURCES.md)
    firms/                 NASA FIRMS VIIRS S-NPP hotspots, 2012-01-20 .. 2026-11-01
    chirps_v3_p25/         CHIRPS v3.0 daily rainfall, 0.25 deg, cropped to Sumatra+Kalimantan
    peat/                  Global Peatland Map 2.0 (Greifswald Mire Centre / UNEP 2022)
    climate_indices/       Nino 3.4 (weekly + monthly), ONI, DMI/IOD (weekly + monthly)
    boundaries/            Indonesian provinces (geoBoundaries ADM1)
  interim/                 outputs of each pipeline stage (safe to delete and rebuild)
  processed/
    cell_week_features.parquet   <- the modelling table (one row per cell x week)
src/
  download_chirps.sh       downloads CHIRPS daily global tifs
  crop_chirps.py           crops them to the study area -> one NetCDF
  build_dataset.py         gridding + feature pipeline -> data/processed/
notebooks/                 EDA and modelling (next steps)
reports/
  data_quality.md          row counts, positive rate per split/year, missing values
docs/                      progress report
```

## Setup

```bash
/opt/homebrew/bin/python3.12 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

## Rebuild everything from scratch

```bash
# 1. rainfall (~5,600 files, ~3.7 GB, ~1.5 h because the CHC server is slow)
bash src/download_chirps.sh /tmp/chirps_global 2011-08-01 2026-10-31 20
.venv/bin/python src/crop_chirps.py \
    data/raw/chirps_v3_p25/chirps_v3_rnl_p25_daily_sumatra_kalimantan.nc /tmp/chirps_global --delete-global

# 2. grid + features (~2 min)
.venv/bin/python src/build_dataset.py
```

FIRMS, the peat map, climate indices and boundaries are already in `data/raw/`
(download links in `data/DATA_SOURCES.md`).

## The modelling table

`data/processed/cell_week_features.parquet`, one row per (0.25 deg cell, week).
Weeks run Monday to Sunday. Features use data up to the end of week *t* only. The target is
whether the cell has at least one hotspot in week *t+1*.

| group | columns |
|---|---|
| keys | `cell_id`, `week_start`, `target_week_start`, `year`, `month`, `week_of_year`, `split` |
| target | `y_next` (0/1), `fires_next` (hotspot count in week t+1) |
| rainfall ("when") | `rain_7d`, `rain_30d`, `rain_60d`, `rain_90d`, `rain_120d` (mm), `rain_30d_anom`, `rain_120d_anom` (vs the cell's 2012-2023 climatology for that week of year), `dry_days_30d`, `consec_dry_days` (days < 1 mm) |
| fire history ("where") | `fire_count` (week t), `fire_lag1`, `fire_sum_4w`, `fire_sum_52w`, `fire_same_season_ly` (weeks t-53..t-49, i.e. around the target week one year earlier), `frp_sum`, `neigh_fire_count`, `neigh_fire_sum_4w` (8 neighbouring cells) |
| land ("where") | `peat_frac_land`, `peat_frac_cell`, `peat_dom_frac_cell`, `land_frac`, `lon`, `lat`, `province`, `province_iso`, `region` |
| climate | `nino34_anom` (weekly, deg C), `dmi` (weekly IOD), `nino34_age_days`, `dmi_age_days` (how old the latest value is) |
| flags | `history_complete` (False in the first ~year, when 52-week fire history is not yet available) |

Split (by the year of the target week): **train** 2012-2023, **val** 2024, **test** 2025-2026.

Load it:

```python
import pandas as pd
df = pd.read_parquet("data/processed/cell_week_features.parquet")
train, val, test = (df[df.split == s] for s in ("train", "val", "test"))
```
