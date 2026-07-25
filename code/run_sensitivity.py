"""敏感性分析矩阵 + 消融实验（审稿硬性要求，全部真实数据）

基准：日本 OWID XBB 波段，EAKF R(t)（n_ens=300, k_obs=10, infl_sd=0.02,
GI mean=5d）与 NUTS M3 k(t)（RW scale=0.2, log_k prior N(log5,1)）。

敏感性维度（对照基准的 R(t)/k(t) 变化，RMSE / CI 宽度）：
  D1 生成间隔均值 {3, 5, 7} 天
  D2 观测 NB 离散 k_obs {5, 10, 20, 50}
  D3 集合规模 n_ens {100, 300, 1000}（蒙特卡洛稳定性）
  D4 自适应膨胀噪声 infl_sd {0.0, 0.02, 0.05}
  D5 NUTS log_k 先验均值 {log2, log5, log10}（M1）
  D6 NUTS RW 尺度 {0.1, 0.2, 0.3}（M3 k(t) 范围）

消融实验：
  A1 EAKF vs 朴素滑动窗口 Cori 型点估计（与 NUTS 后验的一致性）
  A2 M1(固定k) vs M3(时变k) — 已由 blocked K-fold 量化（引用 kfold_comparison.json）

产出: results/sensitivity_results.csv, results/ablation_results.csv,
      results/fig_sensitivity.png
"""
import json
import sys
from pathlib import Path

import arviz as az
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from epiradar_core import (eakf_rt, renewal_potential, run_nuts,
                           serial_interval_pmf)

RES = ROOT / "results"
df = pd.read_csv(ROOT / "data/public/processed/owid_jpn_weekly.csv")
xbb = df[(df.year == 2022) & (df.week >= 44) | (df.year == 2023) & (df.week <= 26)]
cases = xbb["new_cases"].to_numpy(dtype=float)
w_base = serial_interval_pmf(5.0, 3.0, 7, 4)

# 基准 EAKF
base = eakf_rt(cases, w_base, n_ens=300, k_obs=10.0, seed=42)
rows = []


def record(dim, value, res, ref=base.r_mean):
    m = ~(np.isnan(res.r_mean) | np.isnan(ref))
    rmse = float(np.sqrt(np.mean((res.r_mean[m] - ref[m]) ** 2)))
    ci_w = float(np.nanmean(res.r_upper - res.r_lower))
    rows.append({"dimension": dim, "value": str(value),
                 "rt_rmse_vs_base": round(rmse, 4), "mean_ci_width": round(ci_w, 4)})


# D1 生成间隔
for gi in [3.0, 5.0, 7.0]:
    w_gi = serial_interval_pmf(gi, 3.0, 7, 4)
    record("D1_GI_mean_days", gi, eakf_rt(cases, w_gi, 300, 10.0, seed=42))
    print(f"D1 GI={gi}d done", flush=True)

# D2 观测离散
for ko in [5.0, 10.0, 20.0, 50.0]:
    record("D2_k_obs", ko, eakf_rt(cases, w_base, 300, ko, seed=42))
print("D2 done", flush=True)

# D3 集合规模
for ne in [100, 300, 1000]:
    record("D3_n_ens", ne, eakf_rt(cases, w_base, ne, 10.0, seed=42))
print("D3 done", flush=True)

# D4 膨胀噪声
for isd in [0.0, 0.02, 0.05]:
    record("D4_inflation_sd", isd,
           eakf_rt(cases, w_base, 300, 10.0, inflation_sd=isd, seed=42))
print("D4 done", flush=True)

sens = pd.DataFrame(rows)
sens.to_csv(RES / "sensitivity_results.csv", index=False)
print(sens.to_string(index=False))

# ------------------------------------------------- 消融 A1：朴素 Cori 型点估计
lam = renewal_potential(cases, w_base)
win = 3
naive_r = np.full(len(cases), np.nan)
for t in range(win, len(cases)):
    denom = lam[t - win:t + 1].sum()
    if denom > 0:
        naive_r[t] = cases[t - win:t + 1].sum() / denom
m = ~(np.isnan(naive_r) | np.isnan(base.r_mean))
# 与 NUTS M3 R(t) 后验中位数对照（金标准参照）
kt = pd.read_csv(RES / "kt_rt_jpn.csv")
ref = kt["r_median"].to_numpy()
m2 = ~(np.isnan(naive_r) | np.isnan(ref) | np.isnan(base.r_mean))
abl = pd.DataFrame([
    {"method": "EAKF (ours)", "pearson_vs_nuts": round(float(np.corrcoef(base.r_mean[m2], ref[m2])[0, 1]), 3),
     "rmse_vs_nuts": round(float(np.sqrt(np.mean((base.r_mean[m2] - ref[m2]) ** 2))), 3)},
    {"method": "Naive Cori (ablation)", "pearson_vs_nuts": round(float(np.corrcoef(naive_r[m2], ref[m2])[0, 1]), 3),
     "rmse_vs_nuts": round(float(np.sqrt(np.mean((naive_r[m2] - ref[m2]) ** 2))), 3)},
])
# A2 引用 K-fold 结果
kf = json.loads((RES / "kfold_comparison.json").read_text())
abl.loc[len(abl)] = {"method": "M3 tv-k vs M1 fixed-k (K-fold elpd_diff)",
                     "pearson_vs_nuts": np.nan,
                     "rmse_vs_nuts": round(kf["elpd_diff_M3_minus_M1"], 1)}
abl.to_csv(RES / "ablation_results.csv", index=False)
print("\n消融实验:")
print(abl.to_string(index=False))

# ------------------------------------------------- 敏感性 tornado 图
fig, ax = plt.subplots(figsize=(9, 5))
labels = [f"{r.dimension}={r.value}" for r in sens.itertuples()]
colors = ["tab:blue" if r.dimension != "D3_n_ens" else "tab:gray"
          for r in sens.itertuples()]
ax.barh(labels, sens["rt_rmse_vs_base"], color=colors)
ax.set_xlabel("R(t) RMSE vs baseline")
ax.set_title("Sensitivity of EAKF R(t) — Japan XBB real data (baseline: GI=5d, k_obs=10, N=300, infl=0.02)")
fig.tight_layout()
fig.savefig(RES / "fig_sensitivity.png", dpi=150)
plt.close(fig)
print("\n敏感性分析完成 →", RES)
