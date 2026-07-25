"""汇总模拟研究结果并生成 fig_sim_recovery.png / fig_sim_coverage.png"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
sys_path = ROOT / "code"
import sys

sys.path.insert(0, str(sys_path))
from epiradar_utils import summarize_replicates

LABELS = {
    "a": "(a) Ideal NB",
    "b": "(b) Time-varying ascertainment",
    "c": "(c) Confounded obs. noise",
    "d": "(d) Sparse/batch reporting",
}
METRICS = ["logk_rmse", "k_ci95_coverage", "logr_rmse", "r_ci95_coverage"]


def load_all() -> pd.DataFrame:
    frames = []
    for sc in LABELS:
        p = RES / f"simstudy_{sc}.csv"
        if p.exists():
            frames.append(pd.read_csv(p))
    if not frames:
        raise FileNotFoundError("No simstudy_*.csv found. Run run_simulation_study.py first.")
    return pd.concat(frames, ignore_index=True)


def main():
    df = load_all()
    summary = summarize_replicates(df, METRICS)
    summary.to_csv(RES / "simulation_summary.csv", index=False)

    # --- recovery figure
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    scenarios = [s for s in LABELS if s in df["scenario"].unique()]
    x = np.arange(len(scenarios))
    for ax, col, ylab in [(axes[0], "logk_rmse", "log k(t) RMSE"),
                          (axes[1], "logr_rmse", "log R(t) RMSE")]:
        meds = [df.loc[df.scenario == s, col].median() for s in scenarios]
        q1 = [df.loc[df.scenario == s, col].quantile(0.25) for s in scenarios]
        q3 = [df.loc[df.scenario == s, col].quantile(0.75) for s in scenarios]
        ax.bar(x, meds, color="steelblue", alpha=0.85)
        ax.errorbar(x, meds, yerr=[np.array(meds) - np.array(q1),
                                   np.array(q3) - np.array(meds)],
                    fmt="none", color="black", capsize=4)
        ax.set_xticks(x)
        ax.set_xticklabels([LABELS[s] for s in scenarios], fontsize=8)
        ax.set_ylabel(ylab)
    fig.suptitle("Simulation study — parameter recovery (median [IQR])", fontsize=11)
    fig.tight_layout()
    fig.savefig(RES / "fig_sim_recovery.png", dpi=150)
    plt.close(fig)

    # --- coverage figure
    fig, ax = plt.subplots(figsize=(8, 4.5))
    w = 0.35
    k_cov = [df.loc[df.scenario == s, "k_ci95_coverage"].median() for s in scenarios]
    r_cov = [df.loc[df.scenario == s, "r_ci95_coverage"].median() for s in scenarios]
    ax.bar(x - w / 2, k_cov, w, label="k(t) 95% CI", color="tab:orange")
    ax.bar(x + w / 2, r_cov, w, label="R(t) 95% CI", color="tab:blue")
    ax.axhline(0.95, color="red", ls="--", lw=1, label="Nominal 95%")
    ax.axhline(0.64, color="gray", ls=":", lw=1, label="NUTS k median (~64%)")
    ax.set_xticks(x)
    ax.set_xticklabels([LABELS[s] for s in scenarios], fontsize=8)
    ax.set_ylabel("Empirical coverage")
    ax.set_ylim(0, 1.05)
    ax.legend(fontsize=8)
    ax.set_title("Simulation study — empirical 95% interval coverage")
    fig.tight_layout()
    fig.savefig(RES / "fig_sim_coverage.png", dpi=150)
    plt.close(fig)

    md = RES / "simulation_study_report.md"
    md.write_text("# Simulation study summary (auto-generated)\n\n"
                  + summary.to_csv(index=False)
                  + "\n\nFigures: fig_sim_recovery.png, fig_sim_coverage.png\n",
                  encoding="utf-8")
    print(summary.to_string(index=False))
    print(f"\n→ {RES / 'simulation_summary.csv'}")
    print(f"→ {RES / 'fig_sim_recovery.png'}")
    print(f"→ {RES / 'fig_sim_coverage.png'}")


if __name__ == "__main__":
    main()
