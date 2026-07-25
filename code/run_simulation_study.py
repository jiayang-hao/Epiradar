"""CRITICAL #1+#2：k(t) 可识别性模拟研究 + CI 经验覆盖率

场景:
  a) 纯 NB 生成（理想）
  b) 时变报告率 ρ_t
  c) 附加对数正态观测噪声
  d) 稀疏/批量报告（中国型：86% 零报告周）

用法:
  python run_simulation_study.py all 1 20        # 四场景 seed 1-20
  python run_simulation_study.py a 1 20          # 单场景
  python aggregate_simulation.py                 # 汇总 + 出图
"""
from __future__ import annotations

import sys
from pathlib import Path

import arviz as az
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from epiradar_core import renewal_potential, run_nuts, serial_interval_pmf

RES = ROOT / "results"
T = 35
w = serial_interval_pmf(5.0, 3.0, 7, 4)
R_TRUE = np.concatenate([np.full(10, 1.25), np.full(10, 0.90),
                         np.full(8, 1.15), np.full(7, 0.85)])
K_TRUE = np.concatenate([np.full(12, 0.3), np.full(12, 1.2),
                         np.full(11, 0.5)])
BASE_INC = 5000.0
SCENARIOS = ("a", "b", "c", "d")


def simulate(scenario: str, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    cases = np.zeros(T)
    for t in range(T):
        lam = renewal_potential(cases, w)[t]
        mu = R_TRUE[t] * lam if t > 0 else BASE_INC * R_TRUE[t]
        mu = max(mu, 1.0)
        k = K_TRUE[t]
        g = rng.gamma(shape=k, scale=mu / k)
        c = float(rng.poisson(max(g, 0.0)))
        if scenario == "b":
            rho = 0.7 + 0.2 * np.sin(2 * np.pi * t / 17.5)
            c = float(rng.binomial(int(c), rho))
        elif scenario == "c":
            c = float(round(c * np.exp(rng.normal(0, 0.3))))
        elif scenario == "d":
            # 中国型稀疏报告：~86% 周零报告（观测链断裂 → 可识别性退化）
            if t > 0 and rng.random() < 0.86:
                c = 0.0
        cases[t] = c
    return cases


def one_rep(scenario: str, seed: int, n_warmup: int = 500,
            n_samples: int = 1000) -> dict:
    cases = simulate(scenario, seed)
    _, idata = run_nuts(cases, w, time_varying_k=True,
                        n_warmup=n_warmup, n_samples=n_samples,
                        n_chains=4, seed=seed)
    post = idata.posterior
    logk = post["log_k"].values.reshape(-1, T)
    logr = post["log_r"].values.reshape(-1, T)
    valid = renewal_potential(cases, w) > 0

    def metrics(est, truth):
        med = np.median(est, 0)
        lo = np.percentile(est, 2.5, 0)
        hi = np.percentile(est, 97.5, 0)
        m = valid & (truth > 0)
        if m.sum() == 0:
            return np.nan, np.nan
        rmse = float(np.sqrt(np.mean((med[m] - np.log(truth)[m]) ** 2)))
        cover = float(np.mean((np.log(truth)[m] >= lo[m]) & (np.log(truth)[m] <= hi[m])))
        return rmse, cover

    logk_rmse, k_cover = metrics(logk, K_TRUE)
    logr_rmse, r_cover = metrics(logr, R_TRUE)
    diag = az.summary(idata)
    rhat_col = "r_hat" if "r_hat" in diag.columns else "r-hat"
    ess_col = "ess_bulk" if "ess_bulk" in diag.columns else "ess bulk"
    zero_frac = float((cases == 0).mean())
    return {
        "scenario": scenario, "seed": seed, "zero_frac": round(zero_frac, 4),
        "logk_rmse": round(logk_rmse, 4) if np.isfinite(logk_rmse) else np.nan,
        "k_ci95_coverage": round(k_cover, 4) if np.isfinite(k_cover) else np.nan,
        "logr_rmse": round(logr_rmse, 4) if np.isfinite(logr_rmse) else np.nan,
        "r_ci95_coverage": round(r_cover, 4) if np.isfinite(r_cover) else np.nan,
        "rhat_max": round(float(diag[rhat_col].max()), 3),
        "ess_min": int(diag[ess_col].min()),
    }


def run_scenario(scenario: str, rep_lo: int, rep_hi: int) -> None:
    out_path = RES / f"simstudy_{scenario}.csv"
    rows = pd.read_csv(out_path).to_dict("records") if out_path.exists() else []
    done = {r["seed"] for r in rows if r.get("scenario") == scenario}
    for seed in range(rep_lo, rep_hi + 1):
        if seed in done:
            continue
        print(f"场景 {scenario} seed={seed} ...", flush=True)
        rows.append(one_rep(scenario, seed))
        pd.DataFrame(rows).to_csv(out_path, index=False)
        print(f"  → {rows[-1]}", flush=True)


if __name__ == "__main__":
    scenario = sys.argv[1]
    rep_lo, rep_hi = int(sys.argv[2]), int(sys.argv[3])
    if scenario == "all":
        for sc in SCENARIOS:
            run_scenario(sc, rep_lo, rep_hi)
    else:
        run_scenario(scenario, rep_lo, rep_hi)
