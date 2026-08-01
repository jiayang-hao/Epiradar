#!/usr/bin/env python3
"""Verify committed Japan M3 posterior trajectories (schema + paper bounds)."""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))

import pandas as pd

from paths import DATA_PROCESSED, RESULTS


def main() -> int:
    cases_path = DATA_PROCESSED / "owid_jpn_xbb_2022W44_2023W26.csv"
    kt_path = RESULTS / "kt_rt_jpn.csv"
    for p in (cases_path, kt_path):
        if not p.is_file():
            print(f"align_japan: missing {p}", file=sys.stderr)
            return 1

    cases = pd.read_csv(cases_path)
    kt = pd.read_csv(kt_path)
    assert len(cases) == 35, "expected 35-week XBB window"
    assert len(kt) == 35, "kt_rt_jpn must have 35 rows"
    cols = {"week_idx", "k_median", "k_lo", "k_hi", "r_median", "r_lo", "r_hi"}
    assert cols.issubset(kt.columns), f"missing columns: {cols - set(kt.columns)}"
    kmin, kmax = kt["k_median"].min(), kt["k_median"].max()
    if not (0.1 < kmin < 0.3 and 2.5 < kmax < 4.0):
        print(f"align_japan: k range [{kmin:.3f}, {kmax:.3f}] outside paper bounds",
              file=sys.stderr)
        return 1
    print(f"align_japan: PASS (35 weeks, k∈[{kmin:.2f}, {kmax:.2f}])")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
