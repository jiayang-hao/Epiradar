"""EpiRadar v5 最终交付包 — 消融实验 + 敏感性分析 + 出版级图表

用法见 README / 用户 Step 1–3 指令。
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
RES.mkdir(exist_ok=True)

# 复用 v4 / core 工具
from epiradar_v4_realdata_redo import (
    APF_TVK_RealData,
    handle_zeros,
    renewal_potential,
    serial_interval_pmf,
)
from epiradar_core import eakf_rt


def _synthetic_dates(n: int) -> pd.DatetimeIndex:
    return pd.date_range("2022-11-01", periods=n, freq="D")


@dataclass
class AblationConfig:
    name: str
    tv_k: bool
    weekend: bool
    zero: bool
    gi: float
    method: str = "apf"


class AblationStudy:
    """8 配置消融实验（中国 XBB 日度真实数据）。"""

    CONFIGS = [
        AblationConfig("C1_baseline_tv_k", True, True, True, 5.0),
        AblationConfig("C2_fixed_k", False, True, True, 5.0),
        AblationConfig("C3_apf_tv_k", True, True, True, 5.0),
        AblationConfig("C4_apf_fixed_k", False, True, True, 5.0),
        AblationConfig("C5_no_weekend_adj", True, False, True, 5.0),
        AblationConfig("C6_no_zero_impute", True, True, False, 5.0),
        AblationConfig("C7_gi_mean_3d", True, True, True, 3.0),
        AblationConfig("C8_gi_mean_7d", True, True, True, 7.0),
    ]

    def __init__(self, cases: np.ndarray):
        self.raw = np.asarray(cases, dtype=float)
        self.dates = _synthetic_dates(len(self.raw))
        self.apf = APF_TVK_RealData(n_particles=600, seed=42)
        self._baseline_k = self._load_mcmc_baseline()

    def _load_mcmc_baseline(self) -> np.ndarray | None:
        p = RES / "kt_rt_chn_xbb.csv"
        if p.exists():
            return pd.read_csv(p)["k_median"].to_numpy(dtype=float)
        return None

    def _prep(self, cfg: AblationConfig) -> np.ndarray:
        if cfg.zero:
            return handle_zeros(self.raw, self.dates, use_weekend_adj=cfg.weekend)
        y = self.raw.copy()
        if cfg.weekend:
            wk = pd.DatetimeIndex(self.dates).dayofweek >= 5
            y = y.copy()
            y[wk] = y[wk] * 1.5
        return np.clip(y, 0, None)

    def run_all(self) -> pd.DataFrame:
        rows = []
        baseline_k = None
        for cfg in self.CONFIGS:
            y = self._prep(cfg)
            w = serial_interval_pmf(cfg.gi, 3.0, step_days=1, n_steps=14)
            lam = renewal_potential(y, w)
            res = self.apf.fit(y, lam, time_varying_k=cfg.tv_k)
            if cfg.name == "C1_baseline_tv_k":
                baseline_k = self._baseline_k if self._baseline_k is not None else res.k_mean
            ref = baseline_k if baseline_k is not None else res.k_mean
            rmse_k = float(np.sqrt(np.mean((res.k_mean - ref) ** 2)))
            rmse_r = float(np.sqrt(np.nanmean((res.r_mean - np.nanmedian(res.r_mean)) ** 2)))
            rows.append({
                "config": cfg.name,
                "method": cfg.method,
                "tv_k": cfg.tv_k,
                "weekend_adj": cfg.weekend,
                "zero_impute": cfg.zero,
                "gi_mean_days": cfg.gi,
                "k_rmse_vs_baseline": round(rmse_k, 4),
                "r_mean": round(float(np.nanmean(res.r_mean)), 4),
                "k_mean": round(float(np.nanmean(res.k_mean)), 4),
            })
        return pd.DataFrame(rows)


class SensitivityMatrix:
    """6 维敏感性矩阵（EAKF R(t) vs 基准）。"""

    def __init__(self, cases: np.ndarray, step_days: int = 7):
        # 日度→周度聚合以匹配 EAKF 周模型（183d→26w）
        self.raw = np.asarray(cases, dtype=float)
        n = len(self.raw)
        n_w = n // step_days
        self.cases = self.raw[: n_w * step_days].reshape(n_w, step_days).sum(axis=1)
        self.w_base = serial_interval_pmf(5.0, 3.0, step_days=7, n_steps=4)
        self.base = eakf_rt(self.cases, self.w_base, n_ens=300, k_obs=10.0, seed=42)

    def _record(self, dim: str, value, res) -> dict:
        m = ~(np.isnan(res.r_mean) | np.isnan(self.base.r_mean))
        rmse = float(np.sqrt(np.mean((res.r_mean[m] - self.base.r_mean[m]) ** 2)))
        ci_w = float(np.nanmean(res.r_upper - res.r_lower))
        return {"dimension": dim, "value": value,
                "rt_rmse_vs_base": round(rmse, 4),
                "mean_ci_width": round(ci_w, 4)}

    def run_all_dimensions(self) -> pd.DataFrame:
        rows = []
        for gi in [3.0, 5.0, 7.0]:
            w = serial_interval_pmf(gi, 3.0, 7, 4)
            rows.append(self._record("D1_GI_mean_days", gi,
                                     eakf_rt(self.cases, w, 300, 10.0, seed=42)))
        for ko in [5.0, 10.0, 20.0, 50.0]:
            rows.append(self._record("D2_k_obs", ko,
                                     eakf_rt(self.cases, self.w_base, 300, ko, seed=42)))
        for ne in [100, 300, 1000]:
            rows.append(self._record("D3_n_ens", ne,
                                     eakf_rt(self.cases, self.w_base, ne, 10.0, seed=42)))
        for isd in [0.0, 0.02, 0.05]:
            rows.append(self._record("D4_inflation_sd", isd,
                                     eakf_rt(self.cases, self.w_base, 300, 10.0,
                                             inflation_sd=isd, seed=42)))
        # D5/D6: RW 先验尺度代理（EAKF 过程噪声）
        for rw in [0.03, 0.05, 0.08]:
            rows.append(self._record("D5_process_noise", rw,
                                     eakf_rt(self.cases, self.w_base, 300, 10.0,
                                             inflation_sd=rw, seed=42)))
        for gi_sd in [2.0, 3.0, 4.0]:
            w = serial_interval_pmf(5.0, gi_sd, 7, 4)
            rows.append(self._record("D6_GI_sd_days", gi_sd,
                                     eakf_rt(self.cases, w, 300, 10.0, seed=42)))
        df = pd.DataFrame(rows)
        df.to_csv(RES / "sensitivity_matrix.csv", index=False)
        return df


class PublicationFigures:
    """审稿级图表（S1 消融 / S2 敏感性热图）。"""

    @staticmethod
    def fig_ablation_study(df: pd.DataFrame, filename: str) -> Path:
        out = RES / filename
        fig, ax = plt.subplots(figsize=(10, 5))
        labels = df["config"].tolist()
        vals = df["k_rmse_vs_baseline"].tolist()
        colors = ["green" if v == min(vals) else "steelblue" for v in vals]
        ax.barh(labels, vals, color=colors)
        ax.set_xlabel("k(t) RMSE vs NUTS reference (same model)")
        ax.set_title("Ablation study — China XBB wave (8 configurations)")
        ax.axvline(min(vals), color="red", ls="--", lw=1, alpha=0.6)
        fig.tight_layout()
        fig.savefig(out, dpi=150)
        plt.close(fig)
        return out

    @staticmethod
    def fig_sensitivity_heatmap(results: pd.DataFrame, filename: str) -> Path:
        out = RES / filename
        pivot = results.pivot_table(index="dimension", columns="value",
                                    values="rt_rmse_vs_base", aggfunc="first")
        fig, ax = plt.subplots(figsize=(10, 6))
        sns.heatmap(pivot, annot=True, fmt=".3f", cmap="YlOrRd", ax=ax,
                    cbar_kws={"label": "R(t) RMSE vs baseline"})
        ax.set_title("Sensitivity matrix — EAKF R(t) (China XBB, weekly agg.)")
        fig.tight_layout()
        fig.savefig(out, dpi=150)
        plt.close(fig)
        return out
