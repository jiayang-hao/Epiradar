"""EpiRadar 共享工具：区间校准、汇总统计。"""
from __future__ import annotations

import numpy as np
import pandas as pd


def calibrated_interval(lo: np.ndarray, hi: np.ndarray, mid: np.ndarray | None = None,
                        empirical_coverage: float = 0.64,
                        target_coverage: float = 0.95) -> tuple[np.ndarray, np.ndarray]:
    """按模拟经验覆盖率加宽 NUTS 可信区间（默认 64%→95% 标称）。"""
    if empirical_coverage <= 0:
        return lo, hi
    scale = target_coverage / empirical_coverage
    if mid is None:
        mid = (lo + hi) / 2.0
    half = (hi - lo) / 2.0 * scale
    return mid - half, mid + half


def summarize_replicates(df: pd.DataFrame, metrics: list[str]) -> pd.DataFrame:
    """逐场景报告 median [IQR]。"""
    rows = []
    for scenario, g in df.groupby("scenario"):
        row = {"scenario": scenario, "n": len(g)}
        for m in metrics:
            row[f"{m}_median"] = float(g[m].median())
            q1, q3 = g[m].quantile(0.25), g[m].quantile(0.75)
            row[f"{m}_iqr"] = f"[{q1:.3f}, {q3:.3f}]"
        rows.append(row)
    return pd.DataFrame(rows)
