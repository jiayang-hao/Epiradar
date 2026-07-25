"""MAJOR：EAKF / APF / NUTS 速度对比（日本 XBB 35 周）"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from epiradar_core import eakf_rt, renewal_potential, run_nuts, serial_interval_pmf
from epiradar_v4_realdata_redo import APF_TVK_RealData, handle_zeros

RES = ROOT / "results"


def load_japan_weekly() -> np.ndarray:
    df = pd.read_csv(ROOT / "data/public/processed/owid_jpn_weekly.csv")
    xbb = df[(df.year == 2022) & (df.week >= 44) | (df.year == 2023) & (df.week <= 26)]
    return xbb["new_cases"].to_numpy(dtype=float)


def load_china_daily() -> np.ndarray:
    return np.load(ROOT / "data/china_xbb_cases.npy")


def bench(fn, n_repeat: int = 3) -> float:
    times = []
    for _ in range(n_repeat):
        t0 = time.perf_counter()
        fn()
        times.append(time.perf_counter() - t0)
    return float(np.median(times))


def main():
    w = serial_interval_pmf(5.0, 3.0, 7, 4)
    jpn = load_japan_weekly()
    chn = load_china_daily()
    lam_j = renewal_potential(jpn, w)
    dates = pd.date_range("2022-11-01", periods=len(chn), freq="D")
    chn_adj = handle_zeros(chn, dates, True)
    lam_c = renewal_potential(chn_adj, serial_interval_pmf(5.0, 3.0, 1, 14))
    apf = APF_TVK_RealData(n_particles=600, seed=42)

    rows = [
        {"method": "EAKF", "data": "Japan 35 weeks",
         "seconds": round(bench(lambda: eakf_rt(jpn, w, 300, 10.0, seed=42)), 3)},
        {"method": "APF tv-k", "data": "Japan 35 weeks",
         "seconds": round(bench(lambda: apf.fit(jpn, lam_j, True)), 3)},
        {"method": "NUTS M3", "data": "Japan 35 weeks",
         "seconds": round(bench(lambda: run_nuts(jpn, w, True, n_warmup=400,
                                                 n_samples=800, n_chains=4, seed=0), 1), 1)},
        {"method": "APF tv-k", "data": "China 183 days",
         "seconds": round(bench(lambda: apf.fit(chn_adj, lam_c, True)), 3)},
        {"method": "NUTS M3 (PyMC)", "data": "China 183 days",
         "seconds": round(bench(lambda: __import__(
             "epiradar_v4_realdata_redo", fromlist=["PyMC_MCMC_GoldStandard"]
         ).PyMC_MCMC_GoldStandard(tune=300, draws=500, chains=4).fit(
             chn_adj, lam_c, True), 1), 1)},
    ]
    nuts_j = rows[2]["seconds"]
    for r in rows:
        r["speedup_vs_nuts_jpn"] = round(nuts_j / r["seconds"], 1) if r["data"].startswith("Japan") else np.nan

    df = pd.DataFrame(rows)
    df.to_csv(RES / "benchmark_timing.csv", index=False)
    print(df.to_string(index=False))
    print(f"\n→ {RES / 'benchmark_timing.csv'}")


if __name__ == "__main__":
    main()
