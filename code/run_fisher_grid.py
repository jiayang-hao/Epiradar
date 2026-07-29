#!/usr/bin/env python3
"""Fisher information grid over (incidence scale, k) — Figure S4 source data."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from epiradar_core import fisher_information_mc, serial_interval_pmf

RES = ROOT / "results"


def synthetic_cases(mean_incidence: float, T: int = 35, seed: int = 0) -> np.ndarray:
    rng = np.random.default_rng(seed)
    base = rng.poisson(lam=max(mean_incidence / 7, 1.0), size=T * 7)
    return weekly_aggregate(base)


def weekly_aggregate(daily: np.ndarray) -> np.ndarray:
    n = len(daily) // 7 * 7
    return daily[:n].reshape(-1, 7).sum(axis=1)


def fisher_at_scale(mean_weekly: float, k0: float, n_rep: int = 100) -> dict:
    cases = synthetic_cases(mean_weekly, seed=int(mean_weekly) % 997)
    w = serial_interval_pmf(5.0, 3.0)
    info = fisher_information_mc(cases, w, r0=1.0, k0=k0, n_rep=n_rep, seed=42)
    cov = np.linalg.inv(info)
    corr = cov[0, 1] / np.sqrt(cov[0, 0] * cov[1, 1])
    return {
        "mean_weekly_incidence": mean_weekly,
        "k0": k0,
        "logR_logk_correlation": float(corr),
        "sd_logk_marginal": float(np.sqrt(cov[1, 1])),
        "sd_logR_marginal": float(np.sqrt(cov[0, 0])),
    }


def main():
    # Grid: weekly mean incidence × true k (model-internal identifiability)
    incidence_grid = [500, 1000, 5000, 20000, 100000, 500000]
    k_grid = [0.1, 0.3, 0.5, 1.0, 2.0]
    rows = []
    for inc in incidence_grid:
        for k in k_grid:
            rows.append(fisher_at_scale(inc, k, n_rep=80))
    df = pd.DataFrame(rows)
    df.to_csv(RES / "fisher_grid.csv", index=False)

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        pivot_corr = df.pivot(index="k0", columns="mean_weekly_incidence", values="logR_logk_correlation")
        pivot_sd = df.pivot(index="k0", columns="mean_weekly_incidence", values="sd_logk_marginal")
        fig, axes = plt.subplots(1, 2, figsize=(10, 4))
        im0 = axes[0].imshow(pivot_corr.values, aspect="auto", origin="lower", cmap="RdBu_r", vmin=-1, vmax=1)
        axes[0].set_title(r"$\rho$(log R, log k)")
        axes[0].set_yticks(range(len(k_grid)), [str(x) for x in k_grid])
        axes[0].set_xticks(range(len(incidence_grid)), [str(x) for x in incidence_grid], rotation=45, ha="right")
        axes[0].set_xlabel("Mean weekly incidence")
        axes[0].set_ylabel("k")
        plt.colorbar(im0, ax=axes[0], fraction=0.046)
        im1 = axes[1].imshow(pivot_sd.values, aspect="auto", origin="lower", cmap="viridis")
        axes[1].set_title(r"CR SD(log k)")
        axes[1].set_yticks(range(len(k_grid)), [str(x) for x in k_grid])
        axes[1].set_xticks(range(len(incidence_grid)), [str(x) for x in incidence_grid], rotation=45, ha="right")
        axes[1].set_xlabel("Mean weekly incidence")
        plt.colorbar(im1, ax=axes[1], fraction=0.046)
        fig.tight_layout()
        fig.savefig(RES / "fig_fisher_grid.png", dpi=150)
        plt.close(fig)
        print(f"Wrote {RES / 'fig_fisher_grid.png'}")
    except ImportError as e:
        print(f"Skip figure (matplotlib unavailable): {e}")

    print(df.to_string(index=False))
    print(f"\nWrote {RES / 'fisher_grid.csv'}")


if __name__ == "__main__":
    main()
