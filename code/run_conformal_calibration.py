#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
run_conformal_calibration.py — split-/cross-conformal calibration of k(t) intervals
=====================================================================================

Purpose (EpiRadar v6 §4.8):
    Replace the heuristic widening factor (target/empirical coverage ratio,
    0.95/0.64 ≈ 1.48, shipped conservative default 1.4×) with a distribution-free
    split-conformal factor carrying a finite-sample marginal coverage guarantee
    (Vovk et al. 2005; Angelopoulos & Bates 2021).

Design notes:
    * Because each simulation scenario has only 20 replicates, plain split-conformal
      would waste data. We use K-fold CROSS-conformal over replicates (K=5 folds of
      4 seeds): in each fold, conformity scores from 16 calibration seeds set the
      factor applied to the 4 held-out seeds. The shipped factor is the median of the
      K fold factors; held-out coverage is pooled across folds.
    * Conformity score (symmetric, scale-equivariant):
          s_i = |y_i - med_i| / max(halfwidth_i, eps)
      Widening factor at nominal level 1-alpha with n calibration points:
          w = Q_ceil((n+1)(1-alpha)/n) ( {s_i} )
      i.e. the standard finite-sample-corrected quantile (no interpolation).
    * The guarantee is MARGINAL over exchangeable replicates x weeks. It is NOT
      conditional on the incidence regime; the Fisher gate (§3.4.2) remains the
      fallback where estimation is inadmissible.

Input contracts
---------------
Mode "simulation" (per-week k(t) intervals from the known-truth simulation study):
    results/sim_intervals_<scenario>.csv with columns
        scenario, seed, week, k_true, k_median, k_lo95, k_hi95 [, k_lo80, k_hi80]
    NOTE: run_simulation_study.py currently aggregates per-seed metrics only.
    Patch `one_rep()` to also dump per-week rows (see PATCH NOTE at bottom).

Mode "forecast" (rolling-origin predictive intervals, e.g. the 19-origin Japan study):
    a CSV with columns
        origin, horizon, level, lower, median, upper, actual
    Factors are estimated per (horizon, level); early origins can be used as the
    calibration set and later origins as evaluation via --calib-frac.

Mode "selftest":
    Machinery validation with an analytic gamma-Poisson conjugate generator
    (numpy only). Deliberately mis-scaled intervals (factor 0.6 = undercoverage)
    must be expanded back to ~nominal on held-out replicates. This validates the
    code path end-to-end; it is NOT the paper number.

Outputs:
    results/conformal_calibration.json   (factors + pre/post held-out coverage)
    results/conformal_calibration.csv    (same, tabular)

Usage:
    python run_conformal_calibration.py selftest
    python run_conformal_calibration.py simulation --scenarios a b c
    python run_conformal_calibration.py forecast results/rolling_origins_jpn.csv
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

EPS = 1e-12


# ----------------------------------------------------------------------------- core
def conformal_factor(scores: np.ndarray, level: float) -> float:
    """Finite-sample-corrected conformal quantile of conformity scores."""
    s = np.sort(np.asarray(scores, dtype=float).ravel())
    n = s.size
    if n == 0:
        return float("nan")
    k = int(np.ceil((n + 1) * level))
    k = min(max(k, 1), n)
    return float(s[k - 1])


def scores_from_intervals(med, lo, hi, truth):
    half = np.maximum((np.asarray(hi, float) - np.asarray(lo, float)) / 2.0, EPS)
    return np.abs(np.asarray(truth, float) - np.asarray(med, float)) / half


def coverage(med, lo, hi, truth, factor=1.0):
    med, lo, hi, truth = map(lambda x: np.asarray(x, float), (med, lo, hi, truth))
    half = (hi - lo) / 2.0 * factor
    return float(np.mean((truth >= med - half) & (truth <= med + half)))


def cross_conformal(df: pd.DataFrame, level: float, fold_col: str,
                    lo_col: str, hi_col: str, med_col: str, truth_col: str,
                    n_folds: int = 5, seed: int = 0) -> dict:
    """K-fold cross-conformal over replicates (fold_col)."""
    reps = np.sort(df[fold_col].unique())
    rng = np.random.default_rng(seed)
    rng.shuffle(reps)
    folds = np.array_split(reps, n_folds)

    factors, pre_covs, post_covs = [], [], []
    for f in folds:
        calib = df[~df[fold_col].isin(f)]
        held = df[df[fold_col].isin(f)]
        s = scores_from_intervals(calib[med_col], calib[lo_col], calib[hi_col],
                                  calib[truth_col])
        w = conformal_factor(s, level)
        factors.append(w)
        pre_covs.append(coverage(held[med_col], held[lo_col], held[hi_col],
                                 held[truth_col], factor=1.0))
        post_covs.append(coverage(held[med_col], held[lo_col], held[hi_col],
                                  held[truth_col], factor=w))
    return {
        "level": level,
        "n_folds": n_folds,
        "factor_median": float(np.median(factors)),
        "factor_iqr": [float(np.quantile(factors, 0.25)),
                       float(np.quantile(factors, 0.75))],
        "heldout_coverage_before": float(np.mean(pre_covs)),
        "heldout_coverage_after": float(np.mean(post_covs)),
    }


# ----------------------------------------------------------------------------- modes
def mode_simulation(args) -> list[dict]:
    res_dir = Path(args.res_dir)
    out = []
    for sc in args.scenarios:
        fp = res_dir / f"sim_intervals_{sc}.csv"
        if not fp.exists():
            print(f"[skip] {fp} not found — see PATCH NOTE in this file's docstring.")
            continue
        df = pd.read_csv(fp)
        for level, (lo_c, hi_c) in {0.95: ("k_lo95", "k_hi95"),
                                    0.80: ("k_lo80", "k_hi80")}.items():
            if lo_c not in df.columns:
                continue
            r = cross_conformal(df, level, "seed", lo_c, hi_c, "k_median", "k_true",
                                n_folds=args.folds, seed=args.seed)
            r.update({"mode": "simulation", "scenario": sc,
                      "n_replicates": int(df["seed"].nunique()),
                      "n_scores": int(len(df))})
            out.append(r)
    return out


def mode_forecast(args) -> list[dict]:
    df = pd.read_csv(args.forecast_csv)
    out = []
    origins = np.sort(df["origin"].unique())
    n_cal = max(1, int(round(len(origins) * args.calib_frac)))
    cal_origins, eval_origins = origins[:n_cal], origins[n_cal:]
    for (h, lev), g in df.groupby(["horizon", "level"]):
        cal = g[g["origin"].isin(cal_origins)]
        eva = g[g["origin"].isin(eval_origins)] if len(eval_origins) else g
        s = scores_from_intervals(cal["median"], cal["lower"], cal["upper"],
                                  cal["actual"])
        w = conformal_factor(s, lev)
        out.append({
            "mode": "forecast", "horizon": int(h), "level": float(lev),
            "factor": w,
            "heldout_coverage_before": coverage(eva["median"], eva["lower"],
                                                eva["upper"], eva["actual"], 1.0),
            "heldout_coverage_after": coverage(eva["median"], eva["lower"],
                                               eva["upper"], eva["actual"], w),
            "n_calib_origins": int(len(cal_origins)),
            "n_eval_origins": int(len(eva_origins)) if len(eval_origins) else 0,
        })
    return out


def mode_selftest(args) -> list[dict]:
    """Analytic gamma-Poisson conjugate generator; intervals mis-scaled by 0.6."""
    from scipy.stats import gamma as gamma_dist
    from scipy.stats import norm

    rng = np.random.default_rng(42)
    n_rep, T = 40, 35
    rows = []
    for rep in range(n_rep):
        k_true = np.concatenate([np.full(12, 0.3), np.full(12, 1.2), np.full(11, 0.5)])
        lam = np.full(T, 5000.0)
        c = rng.poisson(rng.gamma(shape=k_true, scale=lam / k_true))
        a, b = 5.0, 1.0  # gamma prior on k
        for t in range(T):
            a += c[t] / lam[t] * 10.0      # pseudo-informative conjugate-ish update
            b += 10.0
            med = a / b
            sd = np.sqrt(a) / b
            z95, z80 = norm.ppf(0.975), norm.ppf(0.9)
            rows.append(dict(seed=rep, week=t, k_true=k_true[t], k_median=med,
                             k_lo95=med - 0.6 * z95 * sd, k_hi95=med + 0.6 * z95 * sd,
                             k_lo80=med - 0.6 * z80 * sd, k_hi80=med + 0.6 * z80 * sd))
    df = pd.DataFrame(rows)
    out = []
    for level, (lo_c, hi_c) in {0.95: ("k_lo95", "k_hi95"),
                                0.80: ("k_lo80", "k_hi80")}.items():
        r = cross_conformal(df, level, "seed", lo_c, hi_c, "k_median", "k_true",
                            n_folds=args.folds, seed=args.seed)
        r.update({"mode": "selftest", "scenario": "analytic-misscaled-0.6",
                  "n_replicates": n_rep, "n_scores": len(df)})
        out.append(r)
    return out


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["simulation", "forecast", "selftest"])
    ap.add_argument("forecast_csv", nargs="?", default=None)
    ap.add_argument("--scenarios", nargs="+", default=["a", "b", "c", "d"])
    ap.add_argument("--res-dir", default=str(Path(__file__).resolve().parents[1] / "results"))
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--calib-frac", type=float, default=0.5)
    args = ap.parse_args()

    if args.mode == "simulation":
        rows = mode_simulation(args)
    elif args.mode == "forecast":
        if not args.forecast_csv:
            raise SystemExit("forecast mode requires a CSV path")
        rows = mode_forecast(args)
    else:
        rows = mode_selftest(args)

    if not rows:
        raise SystemExit("nothing computed (missing inputs?)")

    res_dir = Path(args.res_dir)
    res_dir.mkdir(exist_ok=True)
    js = res_dir / "conformal_calibration.json"
    cs = res_dir / "conformal_calibration.csv"
    js.write_text(json.dumps({"rows": rows}, indent=2, ensure_ascii=False), encoding="utf-8")
    pd.DataFrame(rows).to_csv(cs, index=False)
    print(json.dumps({"rows": rows}, indent=2, ensure_ascii=False))
    print(f"\nwritten: {js}\nwritten: {cs}")


if __name__ == "__main__":
    main()

# =============================================================================
# PATCH NOTE — emit per-week intervals from run_simulation_study.py
# =============================================================================
# In one_rep(), after fitting, the posterior k(t) median and 95%/80% intervals are
# already available (they feed the coverage metric). Add a dump of one row per week:
#
#     rows = []
#     for t in range(T):
#         rows.append(dict(scenario=scenario, seed=seed, week=t,
#                          k_true=K_TRUE[t],
#                          k_median=float(k_med[t]),
#                          k_lo95=float(k_lo95[t]), k_hi95=float(k_hi95[t]),
#                          k_lo80=float(k_lo80[t]), k_hi80=float(k_hi80[t])))
#     pd.DataFrame(rows).to_csv(RES / f"sim_intervals_{scenario}.csv",
#                               mode="a", header=not (RES / f"sim_intervals_{scenario}.csv").exists(),
#                               index=False)
#
# Then run:  python code/run_simulation_study.py all 1 20
#            python code/run_conformal_calibration.py simulation --scenarios a b c
# and ship the resulting factor_median (level 0.95) as the calibrated widening.
