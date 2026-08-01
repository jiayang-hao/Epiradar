#!/usr/bin/env python3
"""Verify committed Fisher grid (Figure S4 source CSV)."""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))

import pandas as pd

from paths import RESULTS


def main() -> int:
    path = RESULTS / "fisher_grid.csv"
    if not path.is_file():
        print(f"align_fisher: missing {path}", file=sys.stderr)
        return 1
    g = pd.read_csv(path)
    if len(g) != 30:
        print(f"align_fisher: expected 30 rows, got {len(g)}", file=sys.stderr)
        return 1
    rho_max = g["logR_logk_correlation"].abs().max()
    if rho_max >= 0.05:
        print(f"align_fisher: |rho| max {rho_max:.4f} >= 0.05", file=sys.stderr)
        return 1
    sd = g["sd_logk_marginal"]
    if not sd.between(0.15, 0.30).all():
        print("align_fisher: sd_logk_marginal out of [0.15, 0.30]", file=sys.stderr)
        return 1
    print(f"align_fisher: PASS (30 pts, |rho|_max={rho_max:.4f})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
