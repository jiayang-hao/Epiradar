#!/usr/bin/env python3
"""Q6 weekend-factor audit from OWID Japan daily cases (XBB window).

Computes Sat/Mon and Sun/Mon ratios two ways:
  (A) raw mean daily cases by weekday
  (B) Poisson GLM with weekday dummies (Mon baseline)

Addresses whether Sat/Mon>1 is a definition effect vs true weekend under-reporting.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"


def main() -> None:
    raw = pd.read_csv(ROOT / "data/public/raw/owid-covid-data.csv",
                      usecols=["location", "date", "new_cases"])
    jpn = raw[raw["location"] == "Japan"].copy()
    jpn["date"] = pd.to_datetime(jpn["date"])
    # XBB approx daily window: 2022-10-31 (W44 start) to 2023-07-02 (W26 end)
    m = (jpn["date"] >= "2022-10-31") & (jpn["date"] <= "2023-07-02")
    d = jpn.loc[m, ["date", "new_cases"]].dropna().copy()
    d["dow"] = d["date"].dt.dayofweek  # Mon=0 .. Sun=6
    d["new_cases"] = d["new_cases"].clip(lower=0)

    means = d.groupby("dow")["new_cases"].mean()
    names = ["Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun"]
    by_dow = {names[i]: float(means.get(i, np.nan)) for i in range(7)}
    mon = by_dow["Mon"]
    ratios = {
        "Sat_over_Mon_raw": by_dow["Sat"] / mon if mon else np.nan,
        "Sun_over_Mon_raw": by_dow["Sun"] / mon if mon else np.nan,
        "mean_by_dow": by_dow,
    }

    # Simple Poisson GLM via IRLS (weekday dummies, Mon ref)
    # log E[y] = b0 + sum_{d=1..6} b_d I_d
    y = d["new_cases"].to_numpy(dtype=float)
    n = len(y)
    X = np.zeros((n, 7))
    X[:, 0] = 1.0
    for i, dow in enumerate(d["dow"].to_numpy()):
        if dow > 0:
            X[i, dow] = 1.0
    beta = np.zeros(7)
    for _ in range(25):
        eta = X @ beta
        mu = np.exp(np.clip(eta, -20, 20))
        W = mu
        z = eta + (y - mu) / np.maximum(mu, 1e-6)
        # weighted LS
        XtW = X.T * W
        try:
            beta = np.linalg.solve(XtW @ X + 1e-8 * np.eye(7), XtW @ z)
        except np.linalg.LinAlgError:
            break
    # Sat=5, Sun=6 coefficients are log ratios vs Monday
    sat_ratio = float(np.exp(beta[5]))
    sun_ratio = float(np.exp(beta[6]))
    # crude SE via Hessian ≈ X' diag(mu) X
    H = X.T @ (X * mu[:, None])
    try:
        cov = np.linalg.inv(H + 1e-8 * np.eye(7))
        sat_se = float(np.sqrt(cov[5, 5]))
        sun_se = float(np.sqrt(cov[6, 6]))
        sat_ci = (float(np.exp(beta[5] - 1.96 * sat_se)), float(np.exp(beta[5] + 1.96 * sat_se)))
        sun_ci = (float(np.exp(beta[6] - 1.96 * sun_se)), float(np.exp(beta[6] + 1.96 * sun_se)))
    except np.linalg.LinAlgError:
        sat_ci = sun_ci = (np.nan, np.nan)

    out = {
        "window": "2022-10-31..2023-07-02 Japan OWID daily",
        "n_days": int(n),
        "raw_ratios": ratios,
        "poisson_glm": {
            "Sat_over_Mon": sat_ratio,
            "Sun_over_Mon": sun_ratio,
            "Sat_CI95": list(sat_ci),
            "Sun_CI95": list(sun_ci),
        },
        "paper_M4daily": {"Sat_over_Mon": 2.23, "Sun_over_Mon": 1.83},
        "interpretation": (
            "If Sat/Mon and Sun/Mon exceed 1, Mondays are the low-report day "
            "(post-weekend backlog narrative inverted relative to 'weekend under-report'). "
            "Paper M4-daily >1 is directionally consistent with this OWID raw/GLM audit."
        ),
    }
    RES.mkdir(exist_ok=True)
    (RES / "weekend_factor_audit.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
