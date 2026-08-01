# EpiRadar — serial_interval_pmf & renewal_potential
# Canonical source: code/epiradar_core.py (lines 25–51)
# Used by: run_simulation_study.py, run_phase3_real.py, run_fisher_grid.py, etc.

from __future__ import annotations

import numpy as np


def serial_interval_pmf(
    mean_days: float = 5.0,
    sd_days: float = 3.0,
    step_days: int = 7,
    n_steps: int = 6,
) -> np.ndarray:
    """Gamma serial interval discretized to weekly (or daily) PMF.

    COVID-19 default: mean≈5d, sd≈3d. Weekly data uses step_days=7, n_steps=4.

    Returns:
        Normalized PMF of length n_steps; w[s-1] weights lag s.
    """
    shape = (mean_days / sd_days) ** 2
    scale = sd_days**2 / mean_days
    from scipy.stats import gamma as gamma_dist

    edges = np.arange(0, (n_steps + 1) * step_days, step_days)
    w = np.diff(gamma_dist.cdf(edges, a=shape, scale=scale))
    return w / w.sum()


def renewal_potential(cases: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Renewal equation potential Λ_t = Σ_s C_{t-s} · w_s  (Cori et al. 2013)."""
    lam = np.zeros_like(cases, dtype=float)
    for s in range(1, len(w) + 1):
        lam[s:] += cases[:-s] * w[s - 1]
    return lam


if __name__ == "__main__":
    w = serial_interval_pmf(5.0, 3.0, step_days=7, n_steps=4)
    print("Weekly PMF (4 lags):", np.round(w, 4), "sum=", w.sum())
    cases = np.array([100, 200, 150, 300, 250], dtype=float)
    print("Renewal potential:", np.round(renewal_potential(cases, w), 2))
