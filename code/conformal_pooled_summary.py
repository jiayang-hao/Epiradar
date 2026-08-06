"""Summarize pooled conformal factors for manuscript §4.8."""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from run_conformal_calibration import cross_conformal

RES = Path(__file__).resolve().parents[1] / "results"


def main() -> None:
    dfs = [pd.read_csv(RES / f"sim_intervals_{sc}.csv") for sc in "abc"]
    all_df = pd.concat(dfs, ignore_index=True)
    out = {"per_scenario": json.loads((RES / "conformal_calibration.json").read_text())["rows"]}
    for level, lo, hi in [(0.95, "k_lo95", "k_hi95"), (0.8, "k_lo80", "k_hi80")]:
        r = cross_conformal(all_df, level, "seed", lo, hi, "k_median", "k_true", n_folds=5, seed=0)
        r["mode"] = "simulation_pooled_abc"
        out[f"pooled_{int(level*100)}"] = r
    f95 = [r["factor_median"] for r in out["per_scenario"] if r["level"] == 0.95]
    out["summary"] = {
        "scenario_median_factor_95": float(pd.Series(f95).median()),
        "heuristic_148": 0.95 / 0.64,
        "legacy_repo_14": 1.4,
    }
    path = RES / "conformal_calibration_summary.json"
    path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out["summary"], indent=2))
    print("pooled 95%:", out["pooled_95"])


if __name__ == "__main__":
    main()
