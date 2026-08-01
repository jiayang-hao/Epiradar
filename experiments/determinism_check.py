#!/usr/bin/env python3
"""Seed determinism audit for NumPyro NUTS posterior samples.

Runs the same small M3 fit twice with identical seed → posterior draws must
match exactly (max|Δ|=0 on stacked samples). A third fit with a different
seed must differ.

Usage (from repository root):
    python experiments/determinism_check.py
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))

import numpy as np

from epiradar_core import renewal_potential, run_nuts, serial_interval_pmf

# Small but non-trivial: 20 weeks, 2 chains, modest warmup/samples (CI-friendly).
T = 20
SEED_A = 42
SEED_B = 99
N_WARMUP = 400
N_SAMPLES = 200
N_CHAINS = 2


def _synthetic_cases(seed: int = 0) -> np.ndarray:
    rng = np.random.default_rng(seed)
    w = serial_interval_pmf(5.0, 3.0, step_days=7, n_steps=4)
    r_true = np.concatenate([np.full(8, 1.2), np.full(12, 0.9)])
    cases = np.zeros(T)
    cases[0] = 200.0
    for t in range(1, T):
        lam = renewal_potential(cases, w)[t]
        mu = max(r_true[t] * lam, 1.0)
        g = rng.gamma(shape=0.5, scale=mu / 0.5)
        cases[t] = float(rng.poisson(max(g, 0.0)))
    return cases


def _posterior_matrix(idata, var: str = "log_k") -> np.ndarray:
    arr = idata.posterior[var].values
    return arr.reshape(-1, arr.shape[-1])


def _run(seed: int, cases: np.ndarray, w: np.ndarray):
    _, idata = run_nuts(
        cases,
        w,
        time_varying_k=True,
        n_warmup=N_WARMUP,
        n_samples=N_SAMPLES,
        n_chains=N_CHAINS,
        seed=seed,
    )
    return idata


def main() -> int:
    cases = _synthetic_cases(seed=7)
    w = serial_interval_pmf(5.0, 3.0, step_days=7, n_steps=4)

    print("determinism_check: fit 1 (seed=%d) ..." % SEED_A, flush=True)
    idata1 = _run(SEED_A, cases, w)
    print("determinism_check: fit 2 (seed=%d) ..." % SEED_A, flush=True)
    idata2 = _run(SEED_A, cases, w)
    print("determinism_check: fit 3 (seed=%d) ..." % SEED_B, flush=True)
    idata3 = _run(SEED_B, cases, w)

    for var in ("log_r", "log_k"):
        a = _posterior_matrix(idata1, var)
        b = _posterior_matrix(idata2, var)
        c = _posterior_matrix(idata3, var)
        same = float(np.max(np.abs(a - b)))
        diff = float(np.max(np.abs(a - c)))
        print(f"  {var}: same-seed max|Δ|={same:.3e}, cross-seed max|Δ|={diff:.3e}")

        if same != 0.0:
            print(f"determinism_check: FAIL — {var} not bit-identical under same seed",
                  file=sys.stderr)
            return 1
        if diff == 0.0:
            print(f"determinism_check: FAIL — {var} identical across different seeds",
                  file=sys.stderr)
            return 1

    print("determinism_check: PASS (same-seed max|Δ|=0, different-seed differs)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
