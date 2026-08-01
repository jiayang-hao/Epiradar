"""Build data/china_xbb_cases.npy from processed OWID China daily series."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
daily = ROOT / "data/public/processed/owid_china_daily.csv"
out = ROOT / "data/china_xbb_cases.npy"


def main() -> None:
    df = pd.read_csv(daily, parse_dates=["date"])
    xbb = df[(df["date"] >= "2022-11-01") & (df["date"] <= "2023-05-02")]
    raw = xbb["new_cases"].fillna(0).to_numpy(dtype=float)
    out.parent.mkdir(parents=True, exist_ok=True)
    np.save(out, raw)
    print(f"saved {out} shape={raw.shape} mean={raw.mean():.1f}")


if __name__ == "__main__":
    main()
