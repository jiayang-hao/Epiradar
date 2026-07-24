"""真实数据验证运行脚本（日本 OWID XBB 波段）

产出（results/）：
  - fig_rt_jpn.png          EAKF R(t) 轨迹 + 95% CI
  - nuts_summary_m1.csv     NUTS M1(固定k) ArviZ 诊断汇总
  - nuts_summary_m3.csv     NUTS M3(时变k) ArviZ 诊断汇总
  - fig_trace_m1.png        M1 trace plot（审稿要求）
  - loo_comparison.csv      PSIS-LOO-CV 模型比较（elpd_diff ± SE, Pareto k）
  - fisher_info.json        (logR, logk) Fisher 信息矩阵 + 相关/条件方差
"""
import json
import sys
from pathlib import Path

import arviz as az
import jax
import jax.numpy as jnp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from epiradar_core import (eakf_rt, fisher_information_mc, nb_renewal_model,
                           renewal_potential, run_nuts, serial_interval_pmf)
from numpyro.infer import log_likelihood

RES = ROOT / "results"
RES.mkdir(exist_ok=True)

# ------------------------------------------------------------ 数据
df = pd.read_csv(ROOT / "data/public/processed/owid_jpn_weekly.csv")
xbb = df[(df.year == 2022) & (df.week >= 44) | (df.year == 2023) & (df.week <= 26)]
cases = xbb["new_cases"].to_numpy(dtype=float)
print(f"日本 XBB 窗口: {len(cases)} 周, 周新增范围 [{cases.min():.0f}, {cases.max():.0f}]")

w = serial_interval_pmf(mean_days=5.0, sd_days=3.0, step_days=7, n_steps=4)
print("生成间隔 PMF (周):", np.round(w, 3))

# ------------------------------------------------------------ EAKF R(t)
eakf = eakf_rt(cases, w, n_ens=300, k_obs=10.0, seed=42)
t_axis = np.arange(len(cases))
fig, ax = plt.subplots(figsize=(9, 4.5))
ax.plot(t_axis, eakf.r_mean, lw=2, label="EAKF R(t) posterior mean")
ax.fill_between(t_axis, eakf.r_lower, eakf.r_upper, alpha=0.3, label="95% CI")
ax.axhline(1.0, color="red", ls="--", lw=1, label="R = 1 threshold")
ax.set_xlabel("Week (from 2022-W44)")
ax.set_ylabel("R(t)")
ax.set_title("EpiRadar EAKF — Japan COVID-19 XBB wave (OWID real data)")
ax.legend()
fig.tight_layout()
fig.savefig(RES / "fig_rt_jpn.png", dpi=150)
print(f"EAKF 完成: R(t) 均值={np.nanmean(eakf.r_mean):.2f}, "
      f"范围 [{np.nanmin(eakf.r_mean):.2f}, {np.nanmax(eakf.r_mean):.2f}]")

# ------------------------------------------------------------ NUTS 金标准
results = {}
for name, tvk in [("m1", False), ("m3", True)]:
    print(f"运行 NUTS {name.upper()} (time_varying_k={tvk}) ...", flush=True)
    mcmc, idata = run_nuts(cases, w, time_varying_k=tvk,
                           n_warmup=1000, n_samples=2000, n_chains=4, seed=0)
    summ = az.summary(idata, var_names=["log_k"] if not tvk else None,
                      filter_vars="like")
    summ.to_csv(RES / f"nuts_summary_{name}.csv")
    diag = az.summary(idata)
    rhat_max = diag["r_hat"].max()
    ess_min = diag["ess_bulk"].min()
    print(f"  {name.upper()}: Rhat_max={rhat_max:.3f} (要求<1.01), "
          f"ESS_min={ess_min:.0f} (要求>400)")
    # pointwise log-likelihood → LOO
    post = mcmc.get_samples(group_by_chain=False)
    ll = log_likelihood(nb_renewal_model, post,
                        cases=jnp.asarray(cases), lam=jnp.asarray(renewal_potential(cases, w)),
                        time_varying_k=tvk)
    ll_idata = az.from_dict(
        log_likelihood={"obs": np.asarray(ll["obs"])})
    idata.log_likelihood = ll_idata.log_likelihood
    results[name] = idata

# M1 trace plot（审稿硬性要求）
az.plot_trace(results["m1"], var_names=["log_k"], compact=True)
plt.tight_layout()
plt.savefig(RES / "fig_trace_m1.png", dpi=150)
plt.close("all")

# ------------------------------------------------------------ PSIS-LOO-CV
comp = az.compare({"M1_fixed_k": results["m1"], "M3_tv_k": results["m3"]},
                  ic="loo", var_name="obs")
comp.to_csv(RES / "loo_comparison.csv")
print("\nPSIS-LOO-CV:")
print(comp[["elpd_loo", "elpd_diff", "se", "p_loo"]].to_string())
pareto_k_max = max(
    az.loo(results["m1"], var_name="obs", pointwise=True).pareto_k.max(),
    az.loo(results["m3"], var_name="obs", pointwise=True).pareto_k.max())
print(f"Pareto k max = {pareto_k_max:.3f} (要求<0.7)")

# ------------------------------------------------------------ Fisher 信息
print("\n计算 Fisher 信息矩阵 (300 次 Monte Carlo) ...", flush=True)
info = fisher_information_mc(cases, w, r0=1.1, k0=5.0, n_rep=300, seed=7)
cov = np.linalg.inv(info)
corr = info[0, 1] / np.sqrt(info[0, 0] * info[1, 1])
out = {
    "fisher_info": info.tolist(),
    "param_order": ["logR", "logk"],
    "logR_logk_correlation": float(corr),
    "sd_logR_marginal": float(np.sqrt(cov[0, 0])),
    "sd_logk_marginal": float(np.sqrt(cov[1, 1])),
    "interpretation": ("|corr|→1 表示 R-k 联合不可识别；"
                       "sd_logk 给出该数据量下 k 估计的 CRLB 下界"),
}
(RES / "fisher_info.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
print("\n全部完成 →", RES)
