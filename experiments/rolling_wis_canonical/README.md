# Canonical rolling-origin WIS pipeline (Table 3)

**Status:** **CANONICAL** — source of manuscript Table 3 / §4.2 absolute WIS, cov95, and block-bootstrap relative WIS.

**Non-canonical rebuild:** `code/run_rolling_wis_japan.py` (lighter NUTS, 3 quantile levels, origins 12–30) is a cross-check only. Do **not** treat its `results/rolling_wis_summary.csv` as Table 3.

## Protocol (locked)

| Item | Value |
|------|--------|
| Data | `data/owid_jpn_xbb_2022W44_2023W26.csv` (35 weeks) |
| Origins | 13–31 (1-indexed week labels in forecasts; 19 origins), horizons 1–4 |
| NUTS (rolling) | **warmup 1000 / samples 1000 / 4 chains** |
| Full-window M3 re-run (elsewhere) | warmup 1000 / samples 2000 / 4 chains |
| Quantiles | **23** levels → Bracher WIS with 11 α |
| Cori baseline | Cori R̂ + Gaussian RW on log R (**σ = 0.20**) + Poisson path sampling (`SIGMA_RW` in `scripts/run_align.py`) |
| Scoring | `epiradar_core/scoring.py` + `scripts/score_align.py` (paired block bootstrap B=1000) |

## Headline numbers (bit-locked in `results/`)

| model-engine | mean WIS | cov95 |
|---|---:|---:|
| naive-point | 153,462 | 0.803 |
| M3-NUTS | 125,551 | 0.816 |
| M3-EAKF | 107,102 | 0.776 |
| M1-NUTS | 103,457 | 0.776 |
| cori-poisson | 103,148 | 0.803 |

Relative WIS (other / M3-NUTS): vs naive **1.2223 [1.0700, 1.4889]**; vs cori 0.8216; vs M1 0.8240; vs EAKF 0.8530 — see `results/bootstrap_relwis.csv`.

Independent re-score of `results/forecasts.csv` (8,740 rows) recovers all 380 WIS values within **6×10⁻¹¹**.

## Layout

```
scripts/run_align.py      # fit + forecast (checkpointed)
scripts/score_align.py    # WIS + bootstrap
epiradar_core/            # snapshot used at production time
data/                     # Japan XBB weekly counts
results/                  # forecasts, scores, bootstrap, summary
README_zh.md              # Chinese deposit note (M8)
```

## Reproduce scoring only (no JAX)

```bash
PYTHONPATH=experiments/rolling_wis_canonical \
  python -c "from pathlib import Path; import pandas as pd; ..."
```

Or re-run `scripts/score_align.py` with `PYTHONPATH` pointing at this folder’s `epiradar_core`.

Full NUTS re-fit requires the pinned jax/numpyro stack and is expensive (~38 fits).
