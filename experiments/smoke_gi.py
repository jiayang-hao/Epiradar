#!/usr/bin/env python3
"""Canonical generation-interval PMF smoke check (weekly, 4 lags).

Expected: [0.7852, 0.2026, 0.0117, 0.0005] for mean=5d, sd=3d, step=7d.
Exit 0 on match; non-zero otherwise.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))

import numpy as np

from epiradar_core import serial_interval_pmf

CANONICAL = np.array([0.7852, 0.2026, 0.0117, 0.0005])
TOL = 1e-4


def main() -> int:
    w = serial_interval_pmf(mean_days=5.0, sd_days=3.0, step_days=7, n_steps=4)
    diff = np.max(np.abs(w - CANONICAL))
    print(f"weekly PMF: {np.round(w, 4).tolist()}")
    print(f"canonical:  {CANONICAL.tolist()}")
    print(f"max|Δ|={diff:.2e}")
    if diff <= TOL and abs(w.sum() - 1.0) < 1e-12:
        print("smoke_gi: PASS")
        return 0
    print("smoke_gi: FAIL", file=sys.stderr)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
