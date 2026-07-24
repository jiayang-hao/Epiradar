"""Phase 3：真实数据 k(t) 轨迹 + 欧洲三病原 TAI 验证

A) 日本 OWID XBB 波段：M3 (时变k) NUTS 后验 → k(t) 与 R(t) 轨迹图
B) ECDC ERVISS 2023-24 冬季：流感/RSV/SARS-CoV-2 哨点阳性率×检测数
   作为代理发病数 → 逐病原 EAKF R(t) → TAI（传播优势指数）

产出（results/）：
  - kt_rt_jpn.csv / fig_kt_rt_jpn.png
  - tai_summary.csv / fig_ecdc_tai.png
"""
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
from epiradar_core import eakf_rt, run_nuts, serial_interval_pmf

RES = ROOT / "results"
RES.mkdir(exist_ok=True)
w = serial_interval_pmf(mean_days=5.0, sd_days=3.0, step_days=7, n_steps=4)

# ============================================================ A) 日本 k(t)/R(t)
df = pd.read_csv(ROOT / "data/public/processed/owid_jpn_weekly.csv")
xbb = df[(df.year == 2022) & (df.week >= 44) | (df.year == 2023) & (df.week <= 26)]
cases = xbb["new_cases"].to_numpy(dtype=float)
print("A) 日本 XBB M3 NUTS ...", flush=True)
mcmc, idata = run_nuts(cases, w, time_varying_k=True,
                       n_warmup=1000, n_samples=2000, n_chains=4, seed=0)
diag = az.summary(idata)
print(f"   Rhat_max={diag['r_hat'].max():.3f}, ESS_min={diag['ess_bulk'].min():.0f}")
post = idata.posterior
k_t = np.exp(post["log_k"]).values.reshape(-1, len(cases))
r_t = np.exp(post["log_r"]).values.reshape(-1, len(cases))
out = pd.DataFrame({
    "week_idx": np.arange(len(cases)),
    "k_median": np.median(k_t, 0), "k_lo": np.percentile(k_t, 2.5, 0),
    "k_hi": np.percentile(k_t, 97.5, 0),
    "r_median": np.median(r_t, 0), "r_lo": np.percentile(r_t, 2.5, 0),
    "r_hi": np.percentile(r_t, 97.5, 0),
})
out.to_csv(RES / "kt_rt_jpn.csv", index=False)
print(f"   k(t) 后验中位数范围 [{out.k_median.min():.2f}, {out.k_median.max():.2f}]")
print(f"   R(t) 后验中位数范围 [{out.r_median.min():.2f}, {out.r_median.max():.2f}]")

fig, axes = plt.subplots(3, 1, figsize=(9, 10), sharex=True)
axes[0].plot(cases / 1000, lw=1.5, color="gray")
axes[0].set_ylabel("Weekly cases (×10³)")
axes[0].set_title("Japan COVID-19 XBB wave — OWID real data, NUTS M3 posterior")
axes[1].plot(out.r_median, lw=2, color="tab:blue", label="R(t) median")
axes[1].fill_between(out.week_idx, out.r_lo, out.r_hi, alpha=0.3, color="tab:blue")
axes[1].axhline(1.0, color="red", ls="--", lw=1)
axes[1].set_ylabel("R(t)")
axes[1].legend()
axes[2].plot(out.k_median, lw=2, color="tab:orange", label="k(t) median")
axes[2].fill_between(out.week_idx, out.k_lo, out.k_hi, alpha=0.3, color="tab:orange")
axes[2].set_ylabel("Dispersion k(t)")
axes[2].set_xlabel("Week (from 2022-W44)")
axes[2].legend()
fig.tight_layout()
fig.savefig(RES / "fig_kt_rt_jpn.png", dpi=150)
plt.close(fig)

# ============================================================ B) ECDC TAI
print("\nB) ECDC 2023-24 冬季三病原 TAI ...", flush=True)
ec = pd.read_csv(ROOT / "data/public/processed/ecdc_winter_2023_24.csv")
tai_rows = []
fig, axes = plt.subplots(5, 1, figsize=(9, 14), sharex=True)
for i, country in enumerate(sorted(ec.countryname.unique())):
    sub = ec[ec.countryname == country]
    r_by_path = {}
    for pathogen in ["Influenza", "RSV", "SARS-CoV-2"]:
        s = sub[sub.pathogen == pathogen].sort_values("yearweek")
        if len(s) < 8:
            continue
        proxy = (s["positivity"].fillna(0) / 100.0 * s["tests"].fillna(0)).to_numpy()
        if proxy.sum() < 100:  # 数据过少跳过
            continue
        res = eakf_rt(proxy, w, n_ens=300, k_obs=20.0, seed=hash(country + pathogen) % 2**31)
        r_by_path[pathogen] = res.r_mean
        axes[i].plot(res.r_mean, lw=1.5, label=pathogen)
    axes[i].axhline(1.0, color="red", ls="--", lw=0.8)
    axes[i].set_ylabel("R(t)")
    axes[i].set_title(country, fontsize=10)
    if r_by_path:
        axes[i].legend(fontsize=8)
    # TAI: 两两 R(t) 差的全程均值（正值=行病原传播优势）
    paths = list(r_by_path)
    for a in range(len(paths)):
        for b in range(a + 1, len(paths)):
            ra, rb = r_by_path[paths[a]], r_by_path[paths[b]]
            m = ~(np.isnan(ra) | np.isnan(rb))
            tai = float(np.mean(ra[m] - rb[m]))
            tai_rows.append({"country": country, "pathogen_a": paths[a],
                             "pathogen_b": paths[b], "TAI": tai,
                             "overlap_weeks": int(m.sum())})
axes[-1].set_xlabel("Week (2023-W40 ~ 2024-W20)")
fig.suptitle("Pathogen-specific EAKF R(t) — ECDC ERVISS sentinel surveillance (real data)")
fig.tight_layout()
fig.savefig(RES / "fig_ecdc_tai.png", dpi=150)
plt.close(fig)
tai_df = pd.DataFrame(tai_rows)
tai_df.to_csv(RES / "tai_summary.csv", index=False)
print(tai_df.to_string(index=False))
print("\nPhase 3 完成 →", RES)
