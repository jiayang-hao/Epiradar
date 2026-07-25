"""CRITICAL #1+#2：k(t) 可识别性模拟研究 + CI 经验覆盖率

设计（回应两份评审的致命缺陷）：
  场景 a) 纯 NB 生成（理想条件，模型正确设定）
  场景 b) 时变报告率 ρ_t（均值模型误设：ascertainment 波动）
  场景 c) 附加对数正态观测噪声（超额方差与 k 混淆）

每个场景 6 次独立重复（不同种子），拟合 NUTS M3（时变 k），指标：
  - log k(t) 恢复 RMSE（中位数 vs 真值）
  - 95% CI 经验覆盖率（真值落在后验 CI 内的周占比）—— 直接回应
    "18.1% CI 覆盖率"问题：此处用 NUTS 全后验而非粒子滤波
  - log R(t) 恢复 RMSE 与覆盖率
  - Rhat_max / ESS_min（收敛审计）

用法: python run_simulation_study.py <a|b|c> <rep_start> <rep_end>
结果追加写入 results/simstudy_<scenario>.csv
"""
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

# 真值轨迹（分阶段，模拟波次）
R_TRUE = np.concatenate([np.full(10, 1.25), np.full(10, 0.90),
                         np.full(8, 1.15), np.full(7, 0.85)])
K_TRUE = np.concatenate([np.full(12, 0.3), np.full(12, 1.2),
                         np.full(11, 0.5)])
BASE_INC = 5000.0  # 基线周发病水平（中等计数）


def simulate(scenario: str, seed: int):
    """按场景生成合成周病例序列。返回 (cases, R_TRUE, K_TRUE)。"""
    rng = np.random.default_rng(seed)
    cases = np.zeros(T)
    for t in range(T):
        lam = renewal_potential(cases, w)[t]
        mu = R_TRUE[t] * lam if t > 0 else BASE_INC * R_TRUE[t]
        mu = max(mu, 1.0)
        k = K_TRUE[t]
        g = rng.gamma(shape=k, scale=mu / k)
        c = rng.poisson(max(g, 0.0))
        if scenario == "b":   # 时变报告率（均值误设）
            rho = 0.7 + 0.2 * np.sin(2 * np.pi * t / 17.5)
            c = rng.binomial(int(c), rho)
        elif scenario == "c":  # 附加观测噪声（与 k 混淆）
            c = int(round(c * np.exp(rng.normal(0, 0.3))))
        cases[t] = c
    return cases


def one_rep(scenario: str, seed: int) -> dict:
    cases = simulate(scenario, seed)
    mcmc, idata = run_nuts(cases, w, time_varying_k=True,
                           n_warmup=500, n_samples=1000, n_chains=4,
                           seed=seed)
    post = idata.posterior
    logk = post["log_k"].values.reshape(-1, T)
    logr = post["log_r"].values.reshape(-1, T)
    valid = renewal_potential(cases, w) > 0

    def metrics(est, truth):
        med = np.median(est, 0)
        lo = np.percentile(est, 2.5, 0)
        hi = np.percentile(est, 97.5, 0)
        rmse = float(np.sqrt(np.mean((med[valid] - np.log(truth)[valid]) ** 2)))
        cover = float(np.mean((np.log(truth)[valid] >= lo[valid])
                              & (np.log(truth)[valid] <= hi[valid])))
        return rmse, cover

    logk_rmse, k_cover = metrics(logk, K_TRUE)
    logr_rmse, r_cover = metrics(logr, R_TRUE)
    diag = az.summary(idata)
    return {"scenario": scenario, "seed": seed,
            "logk_rmse": round(logk_rmse, 4),
            "k_ci95_coverage": round(k_cover, 4),
            "logr_rmse": round(logr_rmse, 4),
            "r_ci95_coverage": round(r_cover, 4),
            "rhat_max": round(float(diag["r_hat"].max()), 3),
            "ess_min": int(diag["ess_bulk"].min())}


if __name__ == "__main__":
    scenario = sys.argv[1]
    rep_lo, rep_hi = int(sys.argv[2]), int(sys.argv[3])
    out_path = RES / f"simstudy_{scenario}.csv"
    rows = []
    if out_path.exists():
        rows = pd.read_csv(out_path).to_dict("records")
    for seed in range(rep_lo, rep_hi + 1):
        print(f"场景 {scenario} rep seed={seed} ...", flush=True)
        rows.append(one_rep(scenario, seed))
        pd.DataFrame(rows).to_csv(out_path, index=False)
        print(f"  → {rows[-1]}", flush=True)
    df = pd.DataFrame(rows)
    print(f"\n场景 {scenario} 汇总 (n={len(df)}):")
    print(df[["logk_rmse", "k_ci95_coverage", "logr_rmse",
              "r_ci95_coverage", "rhat_max", "ess_min"]].describe()
          .loc[["mean", "min", "max"]].to_string())
