"""EpiRadar 共享工具：区间校准、汇总统计。"""
from __future__ import annotations

import numpy as np
import pandas as pd

# Pooled 5-fold cross-conformal factor on LOG-k scale (cleaned protocol:
# drop seed 99, exclude burn-in weeks 1–4, scenarios a–c). See
# results/conformal_clean_logscale.json. Natural-scale 4.93 was INVALID
# (100% of widened lower bounds negative).
CONFORMAL_FACTOR_95_POOLED = 2.07
CONFORMAL_FACTOR_80_POOLED = 2.11


def calibrated_interval(lo: np.ndarray, hi: np.ndarray, mid: np.ndarray | None = None,
                        empirical_coverage: float = 0.64,
                        target_coverage: float = 0.95,
                        conformal_factor: float | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Widen NUTS credible intervals to target coverage.

    If ``conformal_factor`` is set, use the cross-conformal multiplicative factor
    (preferred; see results/conformal_calibration_summary.json). Otherwise fall back
    to the legacy empirical ratio target_coverage / empirical_coverage (~1.48 at 95%).
    """
    if conformal_factor is not None:
        scale = conformal_factor
    elif empirical_coverage <= 0:
        return lo, hi
    else:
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
