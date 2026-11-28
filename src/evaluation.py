"""Shared evaluation metrics and baseline rules (used by notebooks 01 and 02).

Every scorer returns (alert, score): a 0/1 alert for precision/recall/F1 and a continuous
risk score for PR-AUC and recall@top-k%.
"""
from __future__ import annotations

from typing import Callable

import numpy as np
import pandas as pd
from sklearn.metrics import (average_precision_score, f1_score, precision_recall_curve,
                             precision_score, recall_score)

TOPK = (0.05, 0.10, 0.20)
RAIN_WINDOWS = ("rain_30d", "rain_60d", "rain_90d", "rain_120d")


def recall_at_topk(d: pd.DataFrame, score, k: float, seed: int = 42) -> float:
    """Each week, flag the k% highest-scoring cells; share of all fire cell-weeks caught.
    Capped at k / prevalence when more than k% of cells burn."""
    rng = np.random.default_rng(seed)  # random tie-break, deterministic
    s = pd.Series(np.asarray(score, float) + rng.uniform(0, 1e-6, len(d)), index=d.index)
    rank = s.groupby(d.week_start.values).rank(ascending=False, method="first")
    n = d.groupby("week_start").cell_id.transform("size")
    flagged = rank <= np.ceil(k * n)
    return float((flagged & (d.y_next == 1)).sum() / max(d.y_next.sum(), 1))


def evaluate(name: str, d: pd.DataFrame, alert, score) -> dict:
    y = d.y_next.values
    alert = np.asarray(alert, bool)
    new = d.fire_count.values == 0
    out = {"method": name, "PR-AUC": average_precision_score(y, score),
           "precision": precision_score(y, alert, zero_division=0),
           "recall": recall_score(y, alert, zero_division=0), "F1": f1_score(y, alert, zero_division=0),
           "recall_new": recall_score(y[new], alert[new], zero_division=0),
           "recall_continuing": recall_score(y[~new], alert[~new], zero_division=0)}
    for k in TOPK:
        out[f"recall@top{int(k * 100)}%"] = recall_at_topk(d, score, k)
    return out


def best_f1_threshold(y, score) -> float:
    p, r, t = precision_recall_curve(y, score)
    f1 = 2 * p[:-1] * r[:-1] / np.clip(p[:-1] + r[:-1], 1e-12, None)
    return float(t[np.argmax(f1)])


def tune_rain_rule(train: pd.DataFrame) -> dict[str, tuple[float, str, float]]:
    """Per region, pick the rain window and threshold that maximise F1 on TRAIN."""
    tuned = {}
    for r in ("Sumatra", "Kalimantan"):
        t = train[train.region == r]
        best = (-1.0, "", 0.0)
        for win in RAIN_WINDOWS:
            for thr in np.percentile(t[win], np.arange(2, 80, 2)):
                f1 = f1_score(t.y_next, t[win] < thr)
                if f1 > best[0]:
                    best = (float(f1), win, float(thr))
        tuned[r] = best
    return tuned


def make_baselines(train: pd.DataFrame, tuned: dict) -> dict[str, Callable]:
    clim = train.groupby(["cell_id", "week_of_year"]).y_next.mean().rename("clim")

    def rain_rule(d):
        alert, score = np.zeros(len(d), bool), np.zeros(len(d))
        for r, (_, win, thr) in tuned.items():
            m = (d.region == r).values
            alert[m] = d[win].values[m] < thr
            score[m] = (thr - d[win].values[m]) / thr  # lower rain relative to threshold = riskier
        return alert, score

    def rain_rule_literature(d):
        thr = np.where(d.region == "Sumatra", 350, 650)
        return d.rain_120d.values < thr, (thr - d.rain_120d.values) / thr

    def persistence(d):
        return d.fire_count.values > 0, d.fire_count.values.astype(float)

    def climatology(d):  # cell's fire frequency for that week of year in TRAIN years
        s = d.join(clim, on=["cell_id", "week_of_year"]).clim.fillna(0).values
        return s >= 0.5, s

    return {"Rainfall rule (tuned on train)": rain_rule,
            "Rainfall rule (Field & Shen 350/650 mm, 120 d)": rain_rule_literature,
            "Persistence (fire this week)": persistence,
            "Cell-week climatology (train)": climatology}
