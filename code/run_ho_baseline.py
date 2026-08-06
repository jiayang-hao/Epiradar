#!/usr/bin/env python3
"""Ho et al. (2023) comparable offline baseline vs EpiRadar full stack — Japan XBB."""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from epiradar_core import eakf_rt, renewal_potential, run_nuts, serial_interval_pmf
from epiradar_utils import CONFORMAL_FACTOR_95_POOLED, calibrated_interval

RES = ROOT / "results"


def load_japan_weekly() -> np.ndarray:
    df = pd.read_csv(ROOT / "data/public/processed/owid_jpn_weekly.csv")
    mask = ((df.year == 2022) & (df.week >= 44)) | ((df.year == 2023) & (df.week <= 26))
    return df.loc[mask, "new_cases"].to_numpy(dtype=float)


def identifiability_gate_weeks(cases: np.ndarray, w: np.ndarray) -> np.ndarray:
    lam = renewal_potential(cases, w)
    return (lam > 0) & (cases >= 0)


def metrics_from_kt(kt: pd.DataFrame, gate: np.ndarray,
                    empirical_cov: float = 0.64) -> dict:
    k_lo, k_hi = kt["k_lo"].to_numpy(), kt["k_hi"].to_numpy()
    k_med = kt["k_median"].to_numpy()
    lo_c, hi_c = calibrated_interval(
        k_lo, k_hi, k_med,
        empirical_coverage=empirical_cov,
        conformal_factor=CONFORMAL_FACTOR_95_POOLED,
    )
    nominal_w = np.nanmean(k_hi - k_lo)
    cal_w = np.nanmean(hi_c - lo_c)
    gated = gate[: len(k_med)]
    return {
        "k_median_min": float(np.nanmin(k_med)),
        "k_median_max": float(np.nanmax(k_med)),
        "k_nominal_width_mean": float(nominal_w),
        "k_calibrated_width_mean": float(np.nanmean(hi_c - lo_c)),
        "calibration_factor": round(float(cal_w / nominal_w) if nominal_w > 0 else np.nan, 2),
        "weeks_total": int(len(k_med)),
        "weeks_gate_pass": int(gated.sum()),
        "weeks_gate_suppressed": int((~gated).sum()),
    }


def run_nuts_m1_m3(cases: np.ndarray, w: np.ndarray, rerun: bool) -> tuple[dict, dict]:
    m3_path = RES / "kt_rt_jpn.csv"
    out_m3, out_m1 = {}, {}

    if rerun or not m3_path.is_file():
        t0 = time.perf_counter()
        _, idata_m3 = run_nuts(cases, w, True, n_warmup=400, n_samples=800, n_chains=4, seed=0)
        out_m3["nuts_seconds"] = round(time.perf_counter() - t0, 1)
        k = idata_m3.posterior["log_k"].values
        if k.ndim == 3:
            k = np.exp(k).reshape(-1, k.shape[-1])
        else:
            k = np.exp(k)
        r = np.exp(idata_m3.posterior["log_r"].values.reshape(-1, idata_m3.posterior["log_r"].shape[-1]))
        kt = pd.DataFrame({
            "week_idx": np.arange(k.shape[1]),
            "k_median": np.median(k, 0),
            "k_lo": np.percentile(k, 2.5, 0),
            "k_hi": np.percentile(k, 97.5, 0),
            "r_median": np.median(r, 0),
            "r_lo": np.percentile(r, 2.5, 0),
            "r_hi": np.percentile(r, 97.5, 0),
        })
        kt.to_csv(m3_path, index=False)
    else:
        kt = pd.read_csv(m3_path)
        bt = pd.read_csv(RES / "benchmark_timing.csv")
        out_m3["nuts_seconds"] = float(bt.loc[bt.method == "NUTS M3", "seconds"].iloc[0])

    gate = identifiability_gate_weeks(cases, w)
    out_m3.update(metrics_from_kt(kt, gate))
    out_m3["configuration"] = "Ho-comparable: offline NUTS M3 (tv-k)"
    out_m3["k_reporting"] = "nominal 95% NUTS intervals"
    out_m3["identifiability_gate"] = False
    out_m3["calibrated_intervals"] = False
    out_m3["eakf_seconds"] = 0.0

    t0 = time.perf_counter()
    _, idata_m1 = run_nuts(cases, w, False, n_warmup=300, n_samples=600, n_chains=4, seed=1)
    out_m1["nuts_seconds"] = round(time.perf_counter() - t0, 1)
    out_m1["configuration"] = "Fixed-k baseline: offline NUTS M1"
    out_m1["k_reporting"] = "fixed k (weakly informative prior)"
    out_m1["identifiability_gate"] = False
    out_m1["calibrated_intervals"] = False
    out_m1["eakf_seconds"] = 0.0
    summ = __import__("arviz").summary(idata_m1, var_names=["log_k"])
    out_m1["k_median_min"] = float(np.exp(summ.loc["log_k", "mean"] - 1.96 * summ.loc["log_k", "sd"]))
    out_m1["k_median_max"] = float(np.exp(summ.loc["log_k", "mean"] + 1.96 * summ.loc["log_k", "sd"]))
    return out_m3, out_m1


def epiradar_full(cases: np.ndarray, w: np.ndarray, m3: dict) -> dict:
    bt = pd.read_csv(RES / "benchmark_timing.csv")
    eakf_s = float(bt.loc[bt.method == "EAKF", "seconds"].iloc[0])
    sim = pd.read_csv(RES / "simulation_summary.csv")
    informative = sim[sim.scenario.isin(list("abc"))]
    emp_cov = float(informative["k_ci95_coverage_median"].median())
    kf = json.loads((RES / "kfold_comparison.json").read_text())
    full = dict(m3)
    full["configuration"] = "EpiRadar full: NUTS M3 + EAKF + gate + calibration"
    full["k_reporting"] = f"calibrated ~{round(0.95/emp_cov, 2)}x widening"
    full["identifiability_gate"] = True
    full["calibrated_intervals"] = True
    full["eakf_seconds"] = eakf_s
    full["total_operational_seconds"] = round(full["nuts_seconds"] + eakf_s, 3)
    full["sim_k_empirical_coverage_median_abc"] = round(emp_cov, 3)
    full["blocked_kfold_elpd_diff_M3_minus_M1"] = kf["elpd_diff_M3_minus_M1"]
    full["blocked_kfold_se_diff"] = kf["se_diff"]
    kt = pd.read_csv(RES / "kt_rt_jpn.csv")
    gate = identifiability_gate_weeks(cases, w)
    full.update(metrics_from_kt(kt, gate, empirical_cov=emp_cov))
    return full


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rerun-nuts", action="store_true", help="Re-fit NUTS M3 (slow)")
    ap.add_argument("--skip-m1", action="store_true", help="Skip M1 fit (faster)")
    args = ap.parse_args()

    cases = load_japan_weekly()
    w = serial_interval_pmf(5.0, 3.0, 7, 4)
    m3, m1 = run_nuts_m1_m3(cases, w, rerun=args.rerun_nuts)
    full = epiradar_full(cases, w, m3)

    rows = [m3, full]
    if not args.skip_m1:
        rows.insert(1, m1)

    df = pd.DataFrame(rows)
    df.to_csv(RES / "ho_baseline_comparison.csv", index=False)

    md_lines = [
        "# Ho et al. (2023) baseline comparison — Japan XBB 35 weeks",
        "",
        "Generated by `code/run_ho_baseline.py`.",
        "",
        df.to_markdown(index=False),
        "",
        "**Interpretation.** Ho-comparable layer = offline NUTS M3 (same NB tv-k framework).",
        "EpiRadar adds identifiability gate, calibrated k intervals, and EAKF online R(t).",
        "Blocked K-fold elpd diff and simulation coverage come from committed `results/`.",
    ]
    (RES / "ho_baseline_comparison.md").write_text("\n".join(md_lines), encoding="utf-8")
    print(df.to_string(index=False))
    print(f"\n→ {RES / 'ho_baseline_comparison.csv'}")
    print(f"→ {RES / 'ho_baseline_comparison.md'}")


if __name__ == "__main__":
    main()
