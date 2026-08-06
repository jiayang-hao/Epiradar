#!/usr/bin/env python3
"""19-origin rolling-origin forecast dumps for Japan XBB (M1 deliverable).

Produces:
  results/rolling_origins_jpn.csv   — quantile rows for conformal / Q4
  results/rolling_wis_summary.csv   — WIS + cov95 by model
  results/rolling_cov_q4.json       — paired coverage contrast (Q4)

Models: naive, cori-poisson, M3-EAKF, M1-NUTS, M3-NUTS.
NUTS uses warmup=500 / samples=1000 / 2 chains (tractable; not identical to
paper's full Japan batch settings) — dump is for conformal + significance,
not a bit-exact replay of WIS=1.2223.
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


def cori_forecast(hist: np.ndarray, w: np.ndarray, horizon: int, win: int = 4) -> dict:
    """Poisson Cori-style: R = sum_recent / sum_Λ, then μ = R·Λ_forward (plug-in)."""
    t = len(hist) - 1
    lam = renewal_potential(hist, w)
    # use last `win` weeks with lam>0
    rs = []
    for s in range(max(1, t - win + 1), t + 1):
        if lam[s] > 0:
            rs.append(hist[s] / lam[s])
    r_hat = float(np.mean(rs)) if rs else 1.0
    # multi-step: append predicted means
    path = hist.copy()
    out = []
    for h in range(1, horizon + 1):
        lam_f = renewal_potential(path, w)[-1] if len(path) else 0.0
        # next week potential from extended series
        ext = np.concatenate([path, [0.0]])
        lam_next = renewal_potential(ext, w)[-1]
        mu = max(r_hat * lam_next, 1.0)
        # Poisson predictive quantiles
        from scipy.stats import poisson
        qs = {lev: (float(poisson.ppf(QUANTILES[lev][0], mu)),
                    float(mu),
                    float(poisson.ppf(QUANTILES[lev][2], mu))) for lev in LEVELS}
        out.append(qs)
        path = np.concatenate([path, [mu]])
    return out  # list length horizon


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


def main() -> None:
    cases = load_japan()
    T = len(cases)
    w = serial_interval_pmf(5.0, 3.0, 7, 4)
    # 19 origins: indices 12..30 inclusive
    origins = list(range(T - T_HORIZON - 19, T - T_HORIZON))
    assert len(origins) == 19, origins

    models = [
        ("naive", lambda hist, o: naive_forecast(hist, T_HORIZON)),
        ("cori-poisson", lambda hist, o: cori_forecast(hist, w, T_HORIZON)),
        ("M3-EAKF", lambda hist, o: eakf_forecast(hist, w, T_HORIZON, seed=o)),
        ("M1-NUTS", lambda hist, o: nuts_forecast(hist, w, T_HORIZON, False, seed=o)),
        ("M3-NUTS", lambda hist, o: nuts_forecast(hist, w, T_HORIZON, True, seed=o)),
    ]

    all_rows: list[dict] = []
    for name, fn in models:
        print(f"=== {name} ===", flush=True)
        for o in origins:
            hist = cases[: o + 1]
            print(f"  origin={o} hist={len(hist)}", flush=True)
            fc = fn(hist, o)
            all_rows.extend(emit_rows(name, o, fc, cases))
        # checkpoint
        pd.DataFrame(all_rows).to_csv(RES / "rolling_origins_jpn.csv", index=False)

    df = pd.DataFrame(all_rows)
    df.to_csv(RES / "rolling_origins_jpn.csv", index=False)

    # summaries
    sum_rows = []
    for model, g in df.groupby("model"):
        # WIS: average over origin×horizon using all levels
        wis_vals = []
        cov95 = []
        for (origin, horizon), gg in g.groupby(["origin", "horizon"]):
            act = float(gg["actual"].iloc[0])
            preds = {}
            for _, r in gg.iterrows():
                preds[float(r["level"])] = (r["lower"], r["median"], r["upper"])
            wis_vals.append(wis_row(act, preds))
            r95 = gg[gg["level"] == 0.95].iloc[0]
            cov95.append(1.0 if r95["lower"] <= act <= r95["upper"] else 0.0)
        sum_rows.append({
            "model": model,
            "mean_wis": float(np.mean(wis_vals)),
            "cov95": float(np.mean(cov95)),
            "n": len(wis_vals),
        })
    summary = pd.DataFrame(sum_rows).sort_values("mean_wis")
    summary.to_csv(RES / "rolling_wis_summary.csv", index=False)

    # Q4: coverage contrast M3 vs M1 (paired by origin×horizon)
    def cov_series(model: str) -> np.ndarray:
        sub = df[(df.model == model) & (df.level == 0.95)].sort_values(["origin", "horizon"])
        return ((sub["actual"] >= sub["lower"]) & (sub["actual"] <= sub["upper"])).to_numpy(dtype=float)

    q4 = {"note": "Paired McNemar-style on origin×horizon 95% coverage"}
    if "M3-NUTS" in df.model.values and "M1-NUTS" in df.model.values:
        a = cov_series("M3-NUTS")
        b = cov_series("M1-NUTS")
        n = min(len(a), len(b))
        a, b = a[:n], b[:n]
        # McNemar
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
    (RES / "rolling_cov_q4.json").write_text(json.dumps(q4, indent=2), encoding="utf-8")
    print(summary.to_string(index=False))
    print(json.dumps(q4, indent=2))
    print(f"Wrote {RES / 'rolling_origins_jpn.csv'} ({len(df)} rows)")


if __name__ == "__main__":
    main()
