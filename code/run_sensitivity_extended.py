"""MAJOR #6+#7：原始 vs 平滑、聚合窗口敏感性（中国日度 OWID）"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from epiradar_utils import calibrated_interval
from epiradar_v4_realdata_redo import (
    PyMC_MCMC_GoldStandard,
    handle_zeros,
    renewal_potential,
    serial_interval_pmf,
)

RES = ROOT / "results"


def weekly_aggregate(daily: np.ndarray, window: int) -> np.ndarray:
    n = len(daily) // window * window
    d = daily[:n]
    return d.reshape(-1, window).sum(axis=1)


def fit_k_summary(cases: np.ndarray, step_days: int = 1) -> dict:
    w = serial_interval_pmf(5.0, 3.0, step_days=step_days, n_steps=14 if step_days == 1 else 4)
    lam = renewal_potential(cases, w)
    mcmc = PyMC_MCMC_GoldStandard(tune=400, draws=800, chains=4, seed=0)
    res = mcmc.fit(cases, lam, time_varying_k=True)
    k_t = res.idata.posterior["k"].values.reshape(-1, res.idata.posterior["k"].shape[-1])
    med = np.median(k_t, 0)
    lo = np.percentile(k_t, 2.5, 0)
    hi = np.percentile(k_t, 97.5, 0)
    lo_c, hi_c = calibrated_interval(lo, hi, med, empirical_coverage=0.64)
    return {
        "k_median_mean": float(np.mean(med)),
        "k_median_max": float(np.max(med)),
        "k_median_min": float(np.min(med)),
        "rhat_max": res.rhat_max,
        "converged": res.converged,
        "k_calibrated_width_mean": float(np.mean(hi_c - lo_c)),
    }


def main():
    df = pd.read_csv(ROOT / "data/public/processed/owid_china_daily.csv",
                     parse_dates=["date"])
    xbb = df[(df["date"] >= "2022-11-01") & (df["date"] <= "2023-05-02")]
    raw = xbb["new_cases"].fillna(0).to_numpy(float)
    smoothed = xbb["new_cases_smoothed"].fillna(0).to_numpy(float)
    dates = pd.to_datetime(xbb["date"])
    adjusted = handle_zeros(raw, dates, True)

    rows = []
    configs = [
        ("D7_raw_daily", raw, 1),
        ("D7_smoothed_7d", smoothed, 1),
        ("D7_adjusted_daily", adjusted, 1),
        ("D8_agg_3d", weekly_aggregate(raw, 3), 3),
        ("D8_agg_7d", weekly_aggregate(raw, 7), 7),
        ("D8_agg_14d", weekly_aggregate(raw, 14), 14),
    ]
    baseline_mean = None
    for name, y, step in configs:
        print(f"  {name} (T={len(y)}) ...", flush=True)
        stats = fit_k_summary(y, step_days=step)
        if baseline_mean is None:
            baseline_mean = stats["k_median_mean"]
        stats.update({
            "config": name, "T": len(y),
            "k_mean_shift_vs_raw": round(stats["k_median_mean"] - baseline_mean, 4),
        })
        rows.append(stats)

    out = pd.DataFrame(rows)
    out.to_csv(RES / "sensitivity_extended.csv", index=False)

    fig, ax = plt.subplots(figsize=(9, 4))
    ax.barh(out["config"], out["k_median_mean"], color="steelblue")
    ax.set_xlabel("Mean posterior k(t) median")
    ax.set_title("Sensitivity: raw vs smoothed vs aggregation window (China XBB)")
    fig.tight_layout()
    fig.savefig(RES / "fig_s3_raw_vs_smoothed.png", dpi=150)
    plt.close(fig)
    print(out.to_string(index=False))
    print(f"\n→ {RES / 'sensitivity_extended.csv'}")
    print(f"→ {RES / 'fig_s3_raw_vs_smoothed.png'}")


if __name__ == "__main__":
    main()
