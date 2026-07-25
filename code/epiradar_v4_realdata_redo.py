"""EpiRadar v4 — 真实数据完整重做（PyMC NUTS + APF + 消融实验）

一键流水线：RealDataLoader → PyMC NUTS → APF → ArviZ 诊断 → 消融实验

用法:
    conda activate epiradar
    cd D:\\epiradar_project\\code
    python epiradar_v4_realdata_redo.py
"""
from __future__ import annotations

import json
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import arviz as az
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pymc as pm
from scipy.special import gammaln
from scipy.stats import gamma as gamma_dist

warnings.filterwarnings("ignore", category=UserWarning)

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "public"
RES = ROOT / "results"
RES.mkdir(exist_ok=True)

# ------------------------------------------------------------------ 工具
def serial_interval_pmf(mean_days: float = 5.0, sd_days: float = 3.0,
                          step_days: int = 1, n_steps: int = 14) -> np.ndarray:
    shape = (mean_days / sd_days) ** 2
    scale = sd_days**2 / mean_days
    edges = np.arange(0, (n_steps + 1) * step_days, step_days)
    w = np.diff(gamma_dist.cdf(edges, a=shape, scale=scale))
    return w / w.sum()


def renewal_potential(cases: np.ndarray, w: np.ndarray) -> np.ndarray:
    lam = np.zeros_like(cases, dtype=float)
    for s in range(1, len(w) + 1):
        lam[s:] += cases[:-s] * w[s - 1]
    return lam


def weekend_mask(dates: pd.Series | pd.DatetimeIndex) -> np.ndarray:
    idx = pd.DatetimeIndex(dates)
    return np.asarray(idx.dayofweek >= 5)


def handle_zeros(cases: np.ndarray, dates: pd.DatetimeIndex,
                 use_weekend_adj: bool = True) -> np.ndarray:
    """零值/周末报告缺口：向前填充 + 周末观测降权（通过返回修正计数）。"""
    y = cases.astype(float).copy()
    y = np.where(np.isnan(y), 0.0, y)
    # 零报告日用 7 日滚动中位数替代（仅对连续零段）
    for i in range(len(y)):
        if y[i] <= 0:
            lo, hi = max(0, i - 3), min(len(y), i + 4)
            pool = y[lo:hi]
            pool = pool[pool > 0]
            if len(pool):
                y[i] = np.median(pool)
            elif i > 0:
                y[i] = y[i - 1] * 0.5
    if use_weekend_adj:
        wk = weekend_mask(dates)
        # 周末计数向相邻工作日分摊（简单 1.5× 补偿）
        y[wk] = y[wk] * 1.5
    return np.clip(y, 0.0, None)


# ------------------------------------------------------------------ RealDataLoader
@dataclass
class RealDataBundle:
    owid: pd.DataFrame
    china_xbb: pd.DataFrame
    ecdc: dict[str, pd.DataFrame]
    flunet: pd.DataFrame
    meta: dict[str, Any] = field(default_factory=dict)


class RealDataLoader:
    """从硬盘加载 OWID / ECDC(6) / FluNet 真实数据。"""

    OWID_PATH = DATA / "raw" / "owid-covid-data.csv"
    FLUNET_PATH = DATA / "raw" / "flunet_viw_fnt.csv"
    ECDC_DIR = DATA / "raw" / "ecdc"

    def load_all(self, focus_countries: tuple[str, ...] = ("CHN", "JPN", "KOR")
                 ) -> RealDataBundle:
        print(f"[OWID] 加载 {self.OWID_PATH} ...", flush=True)
        cols = ["iso_code", "location", "date", "new_cases", "new_cases_smoothed"]
        owid = pd.read_csv(self.OWID_PATH, usecols=lambda c: c in cols,
                           parse_dates=["date"], low_memory=False)
        owid = owid[owid["iso_code"].isin(focus_countries)].copy()
        t0, t1 = "2022-10-01", "2024-03-31"
        owid = owid[(owid["date"] >= t0) & (owid["date"] <= t1)]
        print(f"  → {len(owid):,} rows, {owid['iso_code'].nunique()} countries, "
              f"{t0} to {t1}", flush=True)

        china = owid[owid["iso_code"] == "CHN"].sort_values("date").reset_index(drop=True)
        xbb = china[(china["date"] >= "2022-11-01") & (china["date"] <= "2023-05-02")]
        cases = xbb["new_cases"].fillna(0).to_numpy(dtype=float)
        print(f"[China XBB] {len(xbb)} days, daily cases: "
              f"{cases.mean():.1f} ± {cases.std():.1f}", flush=True)

        print(f"[ECDC] 加载 {self.ECDC_DIR} ...", flush=True)
        ecdc = {}
        for fp in sorted(self.ECDC_DIR.glob("*.csv")):
            ecdc[fp.stem] = pd.read_csv(fp, low_memory=False)
            print(f"  → {fp.name}: {len(ecdc[fp.stem]):,} rows", flush=True)

        print(f"[FluNet] 加载 {self.FLUNET_PATH} ...", flush=True)
        flunet = pd.read_csv(self.FLUNET_PATH, low_memory=False)
        print(f"  → {len(flunet):,} rows", flush=True)

        meta = {"owid_rows": len(owid), "xbb_days": len(xbb),
                "ecdc_files": len(ecdc), "flunet_rows": len(flunet)}
        return RealDataBundle(owid=owid, china_xbb=xbb, ecdc=ecdc,
                              flunet=flunet, meta=meta)


# ------------------------------------------------------------------ PyMC NUTS 金标准
@dataclass
class MCMCResult:
    idata: az.InferenceData
    summary: pd.DataFrame
    converged: bool
    rhat_max: float
    ess_min: float
    k_posterior: dict[str, float]


class PyMC_MCMC_GoldStandard:
    """PyMC NUTS + ArviZ 收敛诊断（顶刊金标准）。"""

    def __init__(self, tune: int = 1000, draws: int = 2000, chains: int = 4,
                 target_accept: float = 0.95, seed: int = 42):
        self.tune = tune
        self.draws = draws
        self.chains = chains
        self.target_accept = target_accept
        self.seed = seed

    @staticmethod
    def _build_model(cases: np.ndarray, lam: np.ndarray,
                     time_varying_k: bool, obs_mask: np.ndarray | None = None):
        T = len(cases)
        if obs_mask is None:
            obs_mask = lam > 0
        obs_idx = np.where(obs_mask)[0]
        y_obs = cases[obs_idx]
        lam_obs = lam[obs_idx]

        coords = {"time": np.arange(T), "obs_idx": obs_idx}
        with pm.Model(coords=coords) as model:
            sigma_r = 0.2
            log_r = pm.GaussianRandomWalk(
                "log_r", sigma=sigma_r, init_dist=pm.Normal.dist(0.0, 0.5),
                dims="time")
            if time_varying_k:
                log_k = pm.GaussianRandomWalk(
                    "log_k", sigma=sigma_r, init_dist=pm.Normal.dist(np.log(5.0), 0.5),
                    dims="time")
            else:
                log_k = pm.Normal("log_k", mu=np.log(5.0), sigma=1.0)

            r = pm.Deterministic("r", pm.math.exp(log_r), dims="time")
            k = pm.Deterministic("k", pm.math.exp(log_k),
                                 dims="time" if time_varying_k else None)
            mu = pm.math.clip(r[obs_idx] * lam_obs, 1e-9, 1e12)
            alpha = k[obs_idx] if time_varying_k else k
            pm.NegativeBinomial("y", mu=mu, alpha=alpha, observed=y_obs, dims="obs_idx")
        return model

    def fit(self, cases: np.ndarray, lam: np.ndarray,
            time_varying_k: bool = True,
            obs_mask: np.ndarray | None = None) -> MCMCResult:
        print(f"[PyMC NUTS] 启动采样: {self.chains} chains × "
              f"({self.tune} tune + {self.draws} samples)", flush=True)
        model = self._build_model(cases, lam, time_varying_k, obs_mask)
        with model:
            idata = pm.sample(
                draws=self.draws, tune=self.tune, chains=self.chains,
                target_accept=self.target_accept, random_seed=self.seed,
                progressbar=True, return_inferencedata=True,
                nuts_sampler="numpyro",
                idata_kwargs={"log_likelihood": False},
            )
        summ = az.summary(idata)
        rhat_col = "r_hat" if "r_hat" in summ.columns else "r-hat"
        ess_col = "ess_bulk" if "ess_bulk" in summ.columns else "ess bulk"
        rhat_max = float(summ[rhat_col].max())
        ess_min = float(summ[ess_col].min())
        converged = (rhat_max < 1.01) and (ess_min > 400)
        print(f"  Rhat max: {rhat_max:.3f} (< 1.01? {rhat_max < 1.01})", flush=True)
        print(f"  ESS min: {ess_min:.0f} (> 400? {ess_min > 400})", flush=True)
        print(f"  收敛: {converged}", flush=True)

        post_k = idata.posterior["k"].values
        if post_k.ndim == 4:  # (chain, draw, time)
            k_flat = post_k.reshape(-1, post_k.shape[-1])
            k_mean = float(np.mean(k_flat))
            k_sd = float(np.std(k_flat))
            k_lo, k_hi = np.percentile(k_flat, [2.5, 97.5])
        else:
            k_flat = post_k.reshape(-1)
            k_mean = float(np.mean(k_flat))
            k_sd = float(np.std(k_flat))
            k_lo, k_hi = np.percentile(k_flat, [2.5, 97.5])
        k_post = {"mean": k_mean, "sd": k_sd, "hdi_lo": float(k_lo), "hdi_hi": float(k_hi)}
        print(f"  k posterior: mean = {k_mean:.3f}, sd = {k_sd:.3f}, "
              f"95% HDI = [{k_lo:.3f}, {k_hi:.3f}]", flush=True)
        return MCMCResult(idata, summ, converged, rhat_max, ess_min, k_post)

    def save_diagnostics(self, idata: az.InferenceData, out_path: Path) -> None:
        """6-panel ArviZ 诊断图: trace / rank / autocorr / ess / rhat / k(t)。"""
        fig, axes = plt.subplots(2, 3, figsize=(14, 10))
        summ = az.summary(idata)
        rhat_col = "r_hat" if "r_hat" in summ.columns else "r-hat"
        ess_col = "ess_bulk" if "ess_bulk" in summ.columns else "ess bulk"

        # 1) trace — log_k[0] 代表量
        log_k = idata.posterior["log_k"].values
        if log_k.ndim >= 3:
            samples = log_k[:, :, 0].reshape(-1)
            label = "log_k[0]"
        else:
            samples = log_k.reshape(-1)
            label = "log_k"
        n_chains = idata.posterior.sizes.get("chain", log_k.shape[0])
        for c in range(min(4, n_chains)):
            if log_k.ndim >= 3:
                axes[0, 0].plot(log_k[c, :, 0], alpha=0.35, lw=0.6)
            else:
                axes[0, 0].plot(log_k[c, :], alpha=0.35, lw=0.6)
        axes[0, 0].set_title(f"Trace ({label})", fontsize=10)
        axes[0, 0].set_xlabel("Draw")

        # 2) rank histogram
        ranks = samples.argsort().argsort() / max(len(samples) - 1, 1)
        axes[0, 1].hist(ranks, bins=20, color="steelblue", edgecolor="white")
        axes[0, 1].set_title("Rank (pooled)", fontsize=10)
        axes[0, 1].set_xlabel("Rank quantile")

        # 3) autocorr
        x = samples - samples.mean()
        acf = np.correlate(x, x, mode="full")[len(x) - 1:][:51]
        acf = acf / (acf[0] + 1e-12)
        axes[0, 2].plot(acf, color="tab:purple")
        axes[0, 2].axhline(0, color="gray", lw=0.5)
        axes[0, 2].set_title("Autocorr (pooled)", fontsize=10)
        axes[0, 2].set_xlabel("Lag")

        # 4) ESS
        ess = summ[ess_col]
        axes[1, 0].barh(range(len(ess)), ess.values, color="steelblue")
        axes[1, 0].set_yticks(range(len(ess)))
        axes[1, 0].set_yticklabels([n[:18] for n in ess.index], fontsize=6)
        axes[1, 0].axvline(400, color="red", ls="--", lw=1)
        axes[1, 0].set_xlabel("ESS bulk")
        axes[1, 0].set_title("ESS", fontsize=10)

        # 5) Rhat
        rh = summ[rhat_col]
        colors = ["green" if v < 1.01 else "orange" for v in rh.values]
        axes[1, 1].barh(range(len(rh)), rh.values, color=colors)
        axes[1, 1].set_yticks(range(len(rh)))
        axes[1, 1].set_yticklabels([n[:18] for n in rh.index], fontsize=6)
        axes[1, 1].axvline(1.01, color="red", ls="--", lw=1)
        axes[1, 1].set_xlabel("R-hat")
        axes[1, 1].set_title("R-hat", fontsize=10)

        # 6) k(t) posterior band
        if "k" in idata.posterior and idata.posterior["k"].ndim >= 3:
            k_t = idata.posterior["k"].values.reshape(-1, idata.posterior["k"].shape[-1])
            med = np.median(k_t, axis=0)
            lo = np.percentile(k_t, 2.5, axis=0)
            hi = np.percentile(k_t, 97.5, axis=0)
            t = np.arange(len(med))
            axes[1, 2].plot(t, med, lw=1.5, color="tab:orange")
            axes[1, 2].fill_between(t, lo, hi, alpha=0.25, color="tab:orange")
            axes[1, 2].set_ylabel("k(t)")
            axes[1, 2].set_xlabel("Day")
            axes[1, 2].set_title("k(t) posterior (MCMC)", fontsize=10)
        else:
            az.plot_forest(idata, var_names=["k"], ax=axes[1, 2])
            axes[1, 2].set_title("k posterior", fontsize=10)

        fig.suptitle("PyMC NUTS — ArviZ MCMC Diagnostics (6 panels)", fontsize=12)
        fig.tight_layout()
        fig.savefig(out_path, dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"[Arviz] 诊断图已保存: {out_path}", flush=True)


# ------------------------------------------------------------------ APF (真实数据优化)
@dataclass
class APFResult:
    r_mean: np.ndarray
    r_lo: np.ndarray
    r_hi: np.ndarray
    k_mean: np.ndarray
    k_lo: np.ndarray
    k_hi: np.ndarray


class APF_TVK_RealData:
    """辅助粒子滤波 — 零值/周末调整后的真实计数。"""

    def __init__(self, n_particles: int = 800, rw_sd: float = 0.08,
                 seed: int = 7):
        self.n_particles = n_particles
        self.rw_sd = rw_sd
        self.rng = np.random.default_rng(seed)

    @staticmethod
    def _nb_logpmf_vec(y, mu, k):
        mu = np.clip(mu, 1e-9, None)
        k = np.clip(k, 1e-9, None)
        p = k / (k + mu)
        return (gammaln(y + k) - gammaln(k) - gammaln(y + 1)
                + k * np.log(p) + y * np.log1p(-p))

    def fit(self, cases: np.ndarray, lam: np.ndarray,
            time_varying_k: bool = True) -> APFResult:
        T = len(cases)
        n = self.n_particles
        log_r = self.rng.normal(0.0, 0.3, size=n)
        log_k = self.rng.normal(np.log(5.0), 0.5, size=(n, T) if time_varying_k else n)
        weights = np.ones(n) / n

        r_store = np.zeros((n, T))
        k_store = np.zeros((n, T))

        for t in range(T):
            if t > 0:
                log_r = log_r + self.rng.normal(0, self.rw_sd, size=n)
                if time_varying_k:
                    log_k[:, t] = log_k[:, t - 1] + self.rng.normal(0, self.rw_sd, size=n)
                else:
                    log_k = log_k + self.rng.normal(0, 0.02, size=n)

            r = np.exp(log_r)
            if time_varying_k:
                k_t = np.exp(log_k[:, t])
            else:
                k_t = np.exp(log_k)

            if lam[t] <= 0 or cases[t] < 0:
                r_store[:, t] = r
                k_store[:, t] = k_t
                continue

            mu = np.clip(r * lam[t], 1e-9, None)
            # 辅助权重：用期望 mu 的 NB 密度
            mu_bar = mu.mean()
            k_bar = k_t.mean()
            aux = self._nb_logpmf_vec(cases[t], np.full(n, mu_bar), np.full(n, k_bar))
            aux = aux - aux.max()
            w_aux = weights * np.exp(aux)
            w_aux = w_aux / (w_aux.sum() + 1e-12)
            idx = self.rng.choice(n, size=n, replace=True, p=w_aux)
            log_r = log_r[idx]
            if time_varying_k:
                log_k[:, t] = log_k[idx, t]
                k_t = np.exp(log_k[:, t])
            else:
                log_k = log_k[idx]
                k_t = np.exp(log_k)

            mu = np.clip(np.exp(log_r) * lam[t], 1e-9, None)
            lik = self._nb_logpmf_vec(cases[t], mu, k_t)
            lik = lik - lik.max()
            weights = np.exp(lik)
            weights = weights / (weights.sum() + 1e-12)

            r_store[:, t] = np.exp(log_r)
            k_store[:, t] = k_t

            # 系统重采样防退化
            neff = 1.0 / np.sum(weights ** 2)
            if neff < n * 0.5:
                idx = self.rng.choice(n, size=n, replace=True, p=weights)
                log_r = log_r[idx]
                if time_varying_k:
                    log_k = log_k[idx]
                else:
                    log_k = log_k[idx]
                weights = np.ones(n) / n

        return APFResult(
            r_mean=np.average(r_store, axis=0, weights=weights),
            r_lo=np.percentile(r_store, 2.5, axis=0),
            r_hi=np.percentile(r_store, 97.5, axis=0),
            k_mean=np.average(k_store, axis=0, weights=weights),
            k_lo=np.percentile(k_store, 2.5, axis=0),
            k_hi=np.percentile(k_store, 97.5, axis=0),
        )


# ------------------------------------------------------------------ 消融实验
class AblationStudy:
    """8 配置消融 — 量化各组件边际贡献。"""

    CONFIGS = [
        ("C1_baseline_mcmc_tv_k", {"method": "mcmc", "tv_k": True, "weekend": True, "zero": True, "gi": 5.0}),
        ("C2_mcmc_fixed_k", {"method": "mcmc", "tv_k": False, "weekend": True, "zero": True, "gi": 5.0}),
        ("C3_apf_tv_k", {"method": "apf", "tv_k": True, "weekend": True, "zero": True, "gi": 5.0}),
        ("C4_apf_fixed_k", {"method": "apf", "tv_k": False, "weekend": True, "zero": True, "gi": 5.0}),
        ("C5_no_weekend_adj", {"method": "apf", "tv_k": True, "weekend": False, "zero": True, "gi": 5.0}),
        ("C6_no_zero_impute", {"method": "apf", "tv_k": True, "weekend": True, "zero": False, "gi": 5.0}),
        ("C7_gi_mean_3d", {"method": "apf", "tv_k": True, "weekend": True, "zero": True, "gi": 3.0}),
        ("C8_gi_mean_7d", {"method": "apf", "tv_k": True, "weekend": True, "zero": True, "gi": 7.0}),
    ]

    def __init__(self, mcmc: PyMC_MCMC_GoldStandard, apf: APF_TVK_RealData):
        self.mcmc = mcmc
        self.apf = apf

    def run(self, xbb: pd.DataFrame, baseline_k: np.ndarray) -> pd.DataFrame:
        print("\n[Ablation] 8 配置消融实验 ...", flush=True)
        dates = pd.to_datetime(xbb["date"])
        raw_cases = xbb["new_cases"].fillna(0).to_numpy(dtype=float)
        rows = []
        for name, cfg in self.CONFIGS:
            y = (handle_zeros(raw_cases, dates, use_weekend_adj=cfg["weekend"])
                 if cfg["zero"] else raw_cases.copy())
            w = serial_interval_pmf(cfg["gi"], 3.0, step_days=1, n_steps=14)
            lam = renewal_potential(y, w)
            if cfg["method"] == "mcmc":
                lite = PyMC_MCMC_GoldStandard(tune=400, draws=800, chains=2, seed=hash(name) % 2**31)
                res = lite.fit(y, lam, time_varying_k=cfg["tv_k"])
                post_k = res.idata.posterior["k"].values
                if post_k.ndim >= 3:
                    k_med = np.median(post_k.reshape(-1, post_k.shape[-1]), axis=0)
                else:
                    k_med = np.full(len(y), float(np.median(post_k)))
                rmse_k = float(np.sqrt(np.mean((k_med - baseline_k) ** 2)))
                rows.append({"config": name, "method": cfg["method"],
                             "tv_k": cfg["tv_k"], "rhat_max": res.rhat_max,
                             "ess_min": res.ess_min, "k_rmse_vs_baseline": rmse_k,
                             "converged": res.converged})
                print(f"  {name}: Rhat={res.rhat_max:.3f}, k_RMSE={rmse_k:.3f}", flush=True)
            else:
                res = self.apf.fit(y, lam, time_varying_k=cfg["tv_k"])
                rmse_k = float(np.sqrt(np.mean((res.k_mean - baseline_k) ** 2)))
                rows.append({"config": name, "method": cfg["method"],
                             "tv_k": cfg["tv_k"], "rhat_max": np.nan,
                             "ess_min": np.nan, "k_rmse_vs_baseline": rmse_k,
                             "converged": np.nan})
                print(f"  {name}: k_RMSE={rmse_k:.3f}", flush=True)
        df = pd.DataFrame(rows)
        out = RES / "ablation_v4_results.csv"
        df.to_csv(out, index=False)
        print(f"[Ablation] 结果 → {out}", flush=True)
        return df


# ------------------------------------------------------------------ 主流水线
class EpiRadarRealDataPipeline:
    def __init__(self):
        self.loader = RealDataLoader()
        self.mcmc = PyMC_MCMC_GoldStandard(tune=1000, draws=2000, chains=4)
        self.apf = APF_TVK_RealData(n_particles=800)

    def run(self) -> dict[str, Any]:
        bundle = self.loader.load_all()
        xbb = bundle.china_xbb
        dates = pd.to_datetime(xbb["date"])
        raw = xbb["new_cases"].fillna(0).to_numpy(dtype=float)
        cases = handle_zeros(raw, dates, use_weekend_adj=True)
        w = serial_interval_pmf(5.0, 3.0, step_days=1, n_steps=14)
        lam = renewal_potential(cases, w)

        # --- PyMC NUTS 金标准 (M3 时变 k)
        mcmc_res = self.mcmc.fit(cases, lam, time_varying_k=True)
        diag_path = RES / "mcmc_diagnostics.png"
        self.mcmc.save_diagnostics(mcmc_res.idata, diag_path)
        mcmc_res.summary.to_csv(RES / "mcmc_summary_v4.csv")

        # --- k(t) 曲线
        post = mcmc_res.idata.posterior
        k_t = post["k"].values.reshape(-1, post["k"].shape[-1])
        r_t = post["r"].values.reshape(-1, post["r"].shape[-1])
        kt_df = pd.DataFrame({
            "date": dates.values,
            "day_idx": np.arange(len(cases)),
            "cases": raw,
            "cases_adj": cases,
            "k_median": np.median(k_t, 0), "k_lo": np.percentile(k_t, 2.5, 0),
            "k_hi": np.percentile(k_t, 97.5, 0),
            "r_median": np.median(r_t, 0), "r_lo": np.percentile(r_t, 2.5, 0),
            "r_hi": np.percentile(r_t, 97.5, 0),
        })
        kt_df.to_csv(RES / "kt_rt_chn_xbb.csv", index=False)

        fig, axes = plt.subplots(3, 1, figsize=(10, 10), sharex=True)
        axes[0].plot(raw, color="gray", lw=1, label="raw")
        axes[0].plot(cases, color="black", lw=1, alpha=0.6, label="adjusted")
        axes[0].set_ylabel("Daily cases")
        axes[0].legend(fontsize=8)
        axes[0].set_title("China COVID-19 XBB wave — OWID real data")
        axes[1].plot(kt_df.r_median, color="tab:blue", lw=2)
        axes[1].fill_between(kt_df.day_idx, kt_df.r_lo, kt_df.r_hi, alpha=0.25)
        axes[1].axhline(1.0, color="red", ls="--", lw=1)
        axes[1].set_ylabel("R(t)")
        axes[2].plot(kt_df.k_median, color="tab:orange", lw=2, label="MCMC")
        axes[2].fill_between(kt_df.day_idx, kt_df.k_lo, kt_df.k_hi, alpha=0.25)
        axes[2].set_ylabel("k(t)")
        axes[2].set_xlabel("Day index")
        fig.tight_layout()
        fig.savefig(RES / "fig_kt_rt_chn_xbb.png", dpi=150)
        plt.close(fig)
        print(f"[Plot] k(t)/R(t) → {RES / 'fig_kt_rt_chn_xbb.png'}", flush=True)

        # --- APF vs MCMC 后验对比
        apf_res = self.apf.fit(cases, lam, time_varying_k=True)
        cmp_df = pd.DataFrame({
            "day_idx": np.arange(len(cases)),
            "k_mcmc_median": kt_df.k_median,
            "k_mcmc_lo": kt_df.k_lo, "k_mcmc_hi": kt_df.k_hi,
            "k_apf_mean": apf_res.k_mean,
            "k_apf_lo": apf_res.k_lo, "k_apf_hi": apf_res.k_hi,
            "r_mcmc_median": kt_df.r_median,
            "r_apf_mean": apf_res.r_mean,
        })
        cmp_df.to_csv(RES / "apf_vs_mcmc_posterior.csv", index=False)
        m = ~(np.isnan(cmp_df.k_mcmc_median) | np.isnan(cmp_df.k_apf_mean))
        corr_k = float(np.corrcoef(cmp_df.loc[m, "k_mcmc_median"], cmp_df.loc[m, "k_apf_mean"])[0, 1])
        rmse_k = float(np.sqrt(np.mean((cmp_df.loc[m, "k_mcmc_median"] - cmp_df.loc[m, "k_apf_mean"]) ** 2)))
        print(f"[APF vs MCMC] k(t) Pearson r={corr_k:.3f}, RMSE={rmse_k:.3f}", flush=True)

        fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
        ax[0].plot(cmp_df.k_mcmc_median, lw=2, label="MCMC median", color="tab:orange")
        ax[0].fill_between(cmp_df.day_idx, cmp_df.k_mcmc_lo, cmp_df.k_mcmc_hi,
                           alpha=0.2, color="tab:orange")
        ax[0].plot(cmp_df.k_apf_mean, lw=1.5, ls="--", label="APF mean", color="tab:green")
        ax[0].set_ylabel("k(t)")
        ax[0].set_xlabel("Day")
        ax[0].legend()
        ax[0].set_title(f"k(t) posterior: MCMC vs APF (r={corr_k:.2f})")
        ax[1].scatter(cmp_df.loc[m, "k_mcmc_median"], cmp_df.loc[m, "k_apf_mean"],
                      s=12, alpha=0.6)
        lims = [0, max(cmp_df.loc[m, "k_mcmc_median"].max(), cmp_df.loc[m, "k_apf_mean"].max()) * 1.05]
        ax[1].plot(lims, lims, "r--", lw=1)
        ax[1].set_xlim(lims)
        ax[1].set_ylim(lims)
        ax[1].set_xlabel("MCMC k(t) median")
        ax[1].set_ylabel("APF k(t) mean")
        ax[1].set_title("Posterior comparison")
        fig.tight_layout()
        fig.savefig(RES / "fig_apf_vs_mcmc.png", dpi=150)
        plt.close(fig)

        # --- 消融
        ablation = AblationStudy(self.mcmc, self.apf)
        ablation_df = ablation.run(xbb, baseline_k=kt_df.k_median.to_numpy())

        report = {
            "mcmc": {"rhat_max": mcmc_res.rhat_max, "ess_min": mcmc_res.ess_min,
                     "converged": mcmc_res.converged, "k_posterior": mcmc_res.k_posterior},
            "apf_vs_mcmc": {"pearson_k": corr_k, "rmse_k": rmse_k},
            "data_meta": bundle.meta,
            "outputs": {
                "diagnostics": str(diag_path),
                "kt_curve": str(RES / "fig_kt_rt_chn_xbb.png"),
                "apf_comparison": str(RES / "fig_apf_vs_mcmc.png"),
            },
        }
        (RES / "pipeline_v4_report.json").write_text(json.dumps(report, indent=2))
        print(f"\n{'=' * 60}\n流水线完成 → {RES}\n{'=' * 60}", flush=True)
        return report


if __name__ == "__main__":
    EpiRadarRealDataPipeline().run()
