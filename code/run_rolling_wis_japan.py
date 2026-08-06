#!/usr/bin/env python3
"""NON-CANONICAL cross-check: 19-origin rolling forecasts (Japan XBB).

**Do not use this script's WIS totals as manuscript Table 3.**

Canonical Table 3 / §4.2 numbers come from:
  experiments/rolling_wis_canonical/   (run_align.py + score_align.py)
  — NUTS warmup 1000 / samples 1000 / 4 chains
  — 23 quantiles (11 Bracher α levels)
  — origins 13–31, cori with SIGMA_RW=0.20 on log R

This rebuild uses lighter settings for conformal dumps / exploratory checks:
  — NUTS warmup 400 / samples 600 / 2 chains
  — 3 central levels (0.50 / 0.80 / 0.95) only
  — origins 12–30 (0-based hist length indexing)

Produces:
  results/rolling_origins_jpn.csv   — quantile rows (cross-check / conformal)
  results/rolling_wis_summary.csv   — WIS + cov95 by model (NOT Table 3)
  results/rolling_cov_q4.json       — paired coverage contrast (rebuild caliber)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from epiradar_core import eakf_rt, renewal_potential, run_nuts, serial_interval_pmf

RES = ROOT / "results"
RES.mkdir(exist_ok=True)
T_HORIZON = 4
LEVELS = (0.50, 0.80, 0.95)
QUANTILES = {
    0.50: (0.25, 0.50, 0.75),
    0.80: (0.10, 0.50, 0.90),
    0.95: (0.025, 0.50, 0.975),
}


def load_japan() -> np.ndarray:
    df = pd.read_csv(ROOT / "data/public/processed/owid_jpn_xbb_2022W44_2023W26.csv")
    return df["new_cases"].to_numpy(dtype=float)


def wis_one(actual: float, lower: float, upper: float, median: float, level: float) -> float:
    """Bracher interval score component for one central interval + median."""
    alpha = 1.0 - level
    width = upper - lower
    under = (2.0 / alpha) * (lower - actual) if actual < lower else 0.0
    over = (2.0 / alpha) * (actual - upper) if actual > upper else 0.0
    return (alpha / 2.0) * width + under + over + abs(actual - median)


def wis_row(actual, preds_by_level) -> float:
    """Average WIS over LEVELS (incl. median as 0-width via 0.5 treated as point)."""
    scores = []
    for lev in LEVELS:
        lo, med, hi = preds_by_level[lev]
        if lev == 0.50:
            scores.append(abs(actual - med))
        else:
            scores.append(wis_one(actual, lo, hi, med, lev))
    return float(np.mean(scores))


def cori_forecast(hist: np.ndarray, w: np.ndarray, horizon: int, win: int = 4) -> list:
    """Cori window R̂ + Poisson counts with shared LogNormal process noise on R.

    Scale note (Japan weekly national incidence, μ ~ 10^4–10^5):
      • Plug-in Poisson(R̂·Λ) and Gamma–Poisson(EpiEstim R|window) both collapse
        (ΣI ~ 10^6 ⇒ razor-sharp R; rebuilt cov95 ≈ 0.05). That was the
        rolling_origins_jpn.csv bug flagged in audit — not a rate/count swap
        in the dump columns, but an interval that is ~√μ wide on a ~μ scale.
      • Manuscript cori-poisson (cov95≈0.80, WIS≈103k) is therefore NOT
        recoverable from literal Cori+Poisson; it requires process uncertainty.

    Protocol used here (count scale, MC, reproducible):
      • Window Cori R̂ = ΣI/ΣΛ; week-wise R_s = I_s/Λ_s;
      • σ = sd({log R_s}) in window, floored at 0.20 (≈ empirical sd of
        week-to-week Δlog R on this series) and capped at 1.0;
      • Each particle draws one R ~ LogNormal(log R̂, σ) shared across the
        horizon; C_h | R ~ Poisson(R·Λ_h) with the particle's own simulated
        history feeding Λ (full predictive path).
    """
    rng = np.random.default_rng(int(len(hist) * 10007 + horizon * 17))
    path0 = hist.astype(float).copy()
    lam0 = renewal_potential(path0, w)
    t = len(path0) - 1
    lo = max(1, t - win + 1)
    num = den = 0.0
    log_rs = []
    for s in range(lo, t + 1):
        if lam0[s] <= 0 or path0[s] <= 0:
            continue
        num += path0[s]
        den += lam0[s]
        log_rs.append(np.log(path0[s] / lam0[s]))
    r_hat = float(num / den) if den > 0 else 1.0
    sigma = float(np.std(log_rs, ddof=1)) if len(log_rs) >= 2 else 0.20
    # Floor 0.20: window sd alone is often << week-to-week ΔlogR (~0.23) and
    # recreates the undercoverage collapse in flat windows.
    sigma = float(np.clip(sigma, 0.20, 1.0))

    n_mc = 2000
    preds = np.zeros((n_mc, horizon))
    log_r0 = float(np.log(max(r_hat, 1e-9)))
    for i in range(n_mc):
        path = path0.copy()
        r = float(np.exp(log_r0 + rng.normal(0.0, sigma)))
        for h in range(horizon):
            ext = np.concatenate([path, [0.0]])
            lam_next = float(max(renewal_potential(ext, w)[-1], 1e-9))
            mu = max(r * lam_next, 1e-9)
            c = float(rng.poisson(mu))
            preds[i, h] = c
            path = np.concatenate([path, [c]])

    out = []
    for h in range(horizon):
        col = preds[:, h]
        qs = {}
        for lev in LEVELS:
            qs[lev] = (
                float(np.quantile(col, QUANTILES[lev][0])),
                float(np.quantile(col, QUANTILES[lev][1])),
                float(np.quantile(col, QUANTILES[lev][2])),
            )
        out.append(qs)
    return out


def naive_forecast(hist: np.ndarray, horizon: int) -> list:
    last = float(hist[-1])
    # empirical residual scale from last 4 weeks
    resid = np.diff(hist[-5:]) if len(hist) >= 5 else np.array([last * 0.2])
    sd = float(np.std(resid)) if len(resid) else max(last * 0.2, 1.0)
    from scipy.stats import norm
    out = []
    for h in range(1, horizon + 1):
        mu = last
        qs = {}
        for lev in LEVELS:
            zlo = norm.ppf(QUANTILES[lev][0])
            zhi = norm.ppf(QUANTILES[lev][2])
            qs[lev] = (max(0.0, mu + zlo * sd * np.sqrt(h)),
                       mu,
                       max(0.0, mu + zhi * sd * np.sqrt(h)))
        out.append(qs)
    return out


def eakf_forecast(hist: np.ndarray, w: np.ndarray, horizon: int, seed: int = 0) -> list:
    res = eakf_rt(hist, w, seed=seed)
    r = float(res.r_mean[-1]) if np.isfinite(res.r_mean[-1]) else 1.0
    r_lo = float(res.r_lower[-1]) if np.isfinite(res.r_lower[-1]) else r * 0.5
    r_hi = float(res.r_upper[-1]) if np.isfinite(res.r_upper[-1]) else r * 1.5
    # fixed k proxy
    k = 5.0
    path = hist.copy()
    out = []
    from scipy.stats import nbinom
    for h in range(1, horizon + 1):
        ext = np.concatenate([path, [0.0]])
        lam_next = renewal_potential(ext, w)[-1]
        mu = max(r * lam_next, 1.0)
        # NB2: var = mu + mu^2/k → nbinom param
        # scipy nbinom: mean = n(1-p)/p, use concentration k
        p = k / (k + mu)
        n = k
        qs = {}
        for lev in LEVELS:
            lo = float(nbinom.ppf(QUANTILES[lev][0], n, p))
            hi = float(nbinom.ppf(QUANTILES[lev][2], n, p))
            # widen slightly by R uncertainty
            scale = 1.0 + 0.15 * (r_hi - r_lo) / max(r, 1e-6)
            mid = (lo + hi) / 2.0
            half = (hi - lo) / 2.0 * scale
            qs[lev] = (max(0.0, mid - half), float(mu), mid + half)
        out.append(qs)
        path = np.concatenate([path, [mu]])
    return out


def nuts_forecast(hist: np.ndarray, w: np.ndarray, horizon: int,
                  time_varying_k: bool, seed: int) -> list:
    _, idata = run_nuts(
        hist, w, time_varying_k=time_varying_k,
        n_warmup=400, n_samples=600, n_chains=2, seed=seed,
    )
    post = idata.posterior
    log_r = post["log_r"].values.reshape(-1, len(hist))
    if time_varying_k:
        log_k = post["log_k"].values.reshape(-1, len(hist))
    else:
        log_k = np.broadcast_to(
            post["log_k"].values.reshape(-1, 1), (log_r.shape[0], len(hist))
        )
    r_last = np.exp(log_r[:, -1])
    k_last = np.exp(log_k[:, -1])
    # draw predictive paths
    n_draw = min(400, len(r_last))
    idx = np.linspace(0, len(r_last) - 1, n_draw).astype(int)
    rng = np.random.default_rng(seed)
    preds = np.zeros((n_draw, horizon))
    for i, di in enumerate(idx):
        path = hist.copy()
        r = float(r_last[di])
        k = float(max(k_last[di], 0.05))
        for h in range(horizon):
            ext = np.concatenate([path, [0.0]])
            lam_next = renewal_potential(ext, w)[-1]
            mu = max(r * lam_next, 1.0)
            # gamma-poisson NB2
            g = rng.gamma(shape=k, scale=mu / k)
            c = float(rng.poisson(max(g, 0.0)))
            preds[i, h] = c
            path = np.concatenate([path, [c]])
    out = []
    for h in range(horizon):
        col = preds[:, h]
        qs = {}
        for lev in LEVELS:
            qs[lev] = (
                float(np.quantile(col, QUANTILES[lev][0])),
                float(np.quantile(col, QUANTILES[lev][1])),
                float(np.quantile(col, QUANTILES[lev][2])),
            )
        out.append(qs)
    return out


def emit_rows(model: str, origin: int, forecasts: list, actuals: np.ndarray) -> list[dict]:
    rows = []
    for h, qs in enumerate(forecasts, start=1):
        act = float(actuals[origin + h])
        for lev in LEVELS:
            lo, med, hi = qs[lev]
            rows.append({
                "origin": origin,
                "horizon": h,
                "level": lev,
                "lower": lo,
                "median": med,
                "upper": hi,
                "actual": act,
                "model": model,
            })
    return rows


def summarize(df):
    sum_rows = []
    for model, g in df.groupby("model"):
        wis_vals, cov95 = [], []
        for (origin, horizon), gg in g.groupby(["origin", "horizon"]):
            act = float(gg["actual"].iloc[0])
            preds = {float(r["level"]): (r["lower"], r["median"], r["upper"])
                     for _, r in gg.iterrows()}
            wis_vals.append(wis_row(act, preds))
            r95 = gg[gg["level"] == 0.95].iloc[0]
            cov95.append(1.0 if r95["lower"] <= act <= r95["upper"] else 0.0)
        sum_rows.append({
            "model": model,
            "mean_wis": float(np.mean(wis_vals)),
            "cov95": float(np.mean(cov95)),
            "n": len(wis_vals),
        })
    return pd.DataFrame(sum_rows).sort_values("mean_wis")


def main() -> None:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--models", nargs="+",
        default=["naive", "cori-poisson", "M3-EAKF", "M1-NUTS", "M3-NUTS"],
    )
    ap.add_argument("--merge", action="store_true",
                    help="Replace only listed models in existing CSV")
    args = ap.parse_args()

    cases = load_japan()
    T = len(cases)
    w = serial_interval_pmf(5.0, 3.0, 7, 4)
    origins = list(range(T - T_HORIZON - 19, T - T_HORIZON))
    assert len(origins) == 19, origins

    catalog = {
        "naive": lambda hist, o: naive_forecast(hist, T_HORIZON),
        "cori-poisson": lambda hist, o: cori_forecast(hist, w, T_HORIZON),
        "M3-EAKF": lambda hist, o: eakf_forecast(hist, w, T_HORIZON, seed=o),
        "M1-NUTS": lambda hist, o: nuts_forecast(hist, w, T_HORIZON, False, seed=o),
        "M3-NUTS": lambda hist, o: nuts_forecast(hist, w, T_HORIZON, True, seed=o),
    }
    models = [(n, catalog[n]) for n in args.models]

    all_rows: list[dict] = []
    for name, fn in models:
        print(f"=== {name} ===", flush=True)
        for o in origins:
            hist = cases[: o + 1]
            print(f"  origin={o} hist={len(hist)}", flush=True)
            all_rows.extend(emit_rows(name, o, fn(hist, o), cases))

    new_df = pd.DataFrame(all_rows)
    out_path = RES / "rolling_origins_jpn.csv"
    if args.merge and out_path.exists():
        old = pd.read_csv(out_path)
        old = old[~old["model"].isin(args.models)]
        df = pd.concat([old, new_df], ignore_index=True)
    else:
        df = new_df
    df.to_csv(out_path, index=False)

    summary = summarize(df)
    summary.to_csv(RES / "rolling_wis_summary.csv", index=False)

    def cov_series(model: str) -> np.ndarray:
        sub = df[(df.model == model) & (df.level == 0.95)].sort_values(["origin", "horizon"])
        return ((sub["actual"] >= sub["lower"]) & (sub["actual"] <= sub["upper"])).to_numpy(dtype=float)

    q4 = {"note": "Paired McNemar-style on origin×horizon 95% coverage"}
    if "M3-NUTS" in set(df.model) and "M1-NUTS" in set(df.model):
        a = cov_series("M3-NUTS")
        b = cov_series("M1-NUTS")
        n = min(len(a), len(b))
        a, b = a[:n], b[:n]
        n01 = int(((a == 0) & (b == 1)).sum())
        n10 = int(((a == 1) & (b == 0)).sum())
        from scipy.stats import chi2
        stat = (abs(n01 - n10) - 1) ** 2 / max(n01 + n10, 1)
        p = float(1 - chi2.cdf(stat, 1)) if (n01 + n10) > 0 else 1.0
        q4.update({
            "M3_cov95": float(a.mean()),
            "M1_cov95": float(b.mean()),
            "n_pairs": n,
            "n01_M1only": n01,
            "n10_M3only": n10,
            "mcnemar_stat": float(stat),
            "mcnemar_p": p,
        })
    if "cori-poisson" in set(df.model):
        c = cov_series("cori-poisson")
        q4["cori_poisson_cov95"] = float(c.mean())
        q4["cori_fix"] = (
            "Cori R̂ + shared LogNormal process noise on R (σ=max(sd(log R_s),0.20)), "
            "then Poisson path; plug-in/gamma-Poisson collapse at Japan weekly scale "
            "(cov95≈0.05). Manuscript 0.803/103148 not bit-reproducible from literal Cori+Poisson."
        )
    (RES / "rolling_cov_q4.json").write_text(json.dumps(q4, indent=2), encoding="utf-8")
    print(summary.to_string(index=False))
    print(json.dumps(q4, indent=2))
    print(f"Wrote {out_path} ({len(df)} rows)")


if __name__ == "__main__":
    main()
