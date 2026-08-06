# EpiRadar Results Data Dictionary

Field-level documentation for every authoritative output in this directory. **Every number quoted in the manuscript (`docs/EpiRadar_v5_paper.md`) traces to one of these files.** Provenance column names the script that generates each file; seeds are fixed per script so reruns reproduce the files exactly.

Coverage values are fractions in [0, 1] unless shown as % in the paper (paper multiplies by 100). RMSE values are on the natural-log scale of the parameter. Bracketed IQR strings in summary files are quartiles Q1–Q3 across replicates.

---

## 1. Simulation study

### `simulation_summary.csv` — scenario-level summary (paper Table 2)
Provenance: `code/aggregate_simulation.py` from `simstudy_{a-d}.csv`.

| Column | Type | Meaning |
|---|---|---|
| `scenario` | str {a,b,c,d} | a: ideal NB; b: time-varying ascertainment ρ∈[0.5,0.9]; c: confounded lognormal obs. noise σ=0.3; d: sparse/batch reporting |
| `n` | int | replicates entering the summary (**20** in the full grid) |
| `logk_rmse_median` / `_iqr` | float / str | log-scale RMSE of posterior-median k(t) vs truth |
| `k_ci95_coverage_median` / `_iqr` | float / str | empirical coverage of nominal 95% k(t) intervals |
| `logr_rmse_median` / `_iqr` | float / str | same for R(t) |
| `r_ci95_coverage_median` / `_iqr` | float / str | same for R(t) |

Scenario d caveat: RMSE is computed only over weeks with Λ_t > 0; 100% coverage reflects uninformative over-wide intervals (boundary finding, not success).

### `simstudy_{a,b,c}.csv` — per-replicate metrics
Provenance: `code/run_simulation_study.py` (one row per seed).

| Column | Type | Meaning |
|---|---|---|
| `scenario`, `seed` | str, int | scenario id and RNG seed |
| `logk_rmse`, `logr_rmse` | float | log-scale RMSE of posterior medians |
| `k_ci95_coverage`, `r_ci95_coverage` | float ∈[0,1] | empirical 95% interval coverage |
| `rhat_max` | float | max Gelman–Rubin Rhat over parameters (≤1.01 required) |
| `ess_min` | float | min bulk ESS over parameters |

### `simstudy_d.csv` — sparse-reporting scenario (adds `zero_frac`)
Same columns as above, plus:

| Column | Type | Meaning |
|---|---|---|
| `zero_frac` | float ∈[0,1] | fraction of zero-report weeks in the simulated series (0.94–1.00 realized) |

Rows with missing `logk_rmse`/coverage (seed 6: 100% zero weeks) mark replicates where no Λ_t > 0 week existed and k(t) was not identifiable — kept deliberately, not excluded.

## 2. Real-data validation (Japan XBB wave, OWID weekly 2022-W44–2023-W26)

### `kt_rt_jpn.csv` — posterior trajectories (paper Fig. 2)
Provenance: `code/run_phase3_real.py`.

| Column | Type | Meaning |
|---|---|---|
| `week_idx` | int | ISO-week index, 0 = 2022-W44 |
| `k_median`, `k_lo`, `k_hi` | float | posterior median and 95% interval of k(t) (range of median: 0.22–3.31) |
| `r_median`, `r_lo`, `r_hi` | float | same for R(t) (median range 0.68–1.12) |

### `kt_rt_chn_xbb.csv` — China sparse boundary case
Columns: `date`, `day_idx`, `cases` (raw daily), `cases_adj` (preprocessed), then k/R median+intervals as above. 86% zero-report days — documented boundary case, not validation.

### `kfold_comparison.json` — blocked 5-fold CV (M1 fixed-k vs M3 time-varying-k)
Provenance: `code/run_phase3_real.py`. Keys `M1_fixed_k`, `M3_tv_k`, each with `elpd`, `se`, `fold_elpds` (5 contiguous weekly blocks), `pointwise_lpd`. Paper value: elpd(M3) − elpd(M1) = **+113.5 ± 89.4**.

### `fisher_info.json` — Monte-Carlo expected Fisher information
Provenance: `code/run_phase3_real.py` (300 replicates, exact Hessians via JAX). Keys: `fisher_info` (2×2 matrix), `param_order` [logR, logk], `logR_logk_correlation` (**0.014**), `sd_logR_marginal` (0.081), `sd_logk_marginal` (**0.251**, Cramér–Rao), `interpretation`.

### `nuts_summary_m1.csv` / `nuts_summary_m3.csv`
ArviZ `summary()` export: per-parameter `mean`, `sd`, `hdi_3%`, `hdi_97%`, `mcse_*`, `ess_bulk`, `ess_tail`, `r_hat`. Convergence gate: r_hat ≤ 1.01, ess_bulk ≥ 400.

## 3. Sensitivity, ablation, benchmark

### `sensitivity_extended.csv` — raw vs smoothed (reviewer point #6)
Provenance: `code/run_sensitivity_extended.py` (China XBB daily data).

| Column | Type | Meaning |
|---|---|---|
| `config` | str | D7_raw_daily / D7_smoothed_7d / D7_adjusted_daily / D8_agg_{3,7,14}d |
| `k_median_mean`, `_max`, `_min` | float | summary of posterior-median k(t) trajectory (raw: 0.025; smoothed: 38.9) |
| `rhat_max`, `converged` | float, bool | convergence gate |
| `k_calibrated_width_mean` | float | mean calibrated interval width |
| `T` | int | series length (days) |
| `k_mean_shift_vs_raw` | float | mean k minus raw-config mean k |

### `sensitivity_matrix.csv` — EAKF robustness grid
Columns: `dimension` (D1_GI_mean_days / D2_k_obs / D3_ensemble / D4_inflation), `value`, `rt_rmse_vs_base`, `mean_ci_width`.

### `ablation_results.csv` — estimator comparison vs NUTS posterior
Columns: `method` (EAKF (ours) / naive Cori sliding-window), `pearson_vs_nuts` (0.846 / 0.837), `rmse_vs_nuts` (0.168 / 0.222).

### `benchmark_timing.csv` — runtime (paper Table 4)
Provenance: `code/run_benchmark_timing.py` (best of 3 repeats). Hardware: Intel i7-9750H @ 2.60 GHz, 16 GB RAM, Windows x64, JAX CPU backend — see README §Hardware.

| Column | Type | Meaning |
|---|---|---|
| `method` | str | EAKF / APF tv-k / NUTS M3 (NumPyro) / NUTS M3 (PyMC) |
| `data` | str | "Japan 35 weeks" or "China 183 days" |
| `seconds` | float | wall-clock fit time |
| `speedup_vs_nuts_jpn` | float | relative to NUTS M3 Japan (blank for China rows) |

## 4. Multi-pathogen illustration

### `tai_summary.csv` — pairwise transmission advantage index (paper Table 3)
Provenance: `code/run_real_validation.py` from ECDC ERVISS (2023-W40–2024-W20).
Columns: `country`, `pathogen_a`, `pathogen_b`, `TAI` (log-scale advantage of a over b; +0.23 = Flu vs SC2 France), `overlap_weeks`. Illustrative only — proxy incidence (positivity × tests), interpret rankings not magnitudes.

## 5. Figures

All figures are script-generated (no manual editing): `fig_kt_rt_jpn.png` ← `run_phase3_real.py`; `fig_sim_recovery.png`, `fig_sim_coverage.png` ← `aggregate_simulation.py`; `fig_s1_ablation.png`, `fig_s2_sensitivity.png` ← sensitivity/ablation scripts; `fig_s3_raw_vs_smoothed.png` ← `run_sensitivity_extended.py`; `fig_ecdc_tai.png` ← `run_real_validation.py`; `fig_trace_m1.png`, `fig_rank_m1.png` ← ArviZ diagnostics.

## 6. Other files

- `literature_verification.md` — independent reference verification log (incl. the retracted/fabricated Guo Z citation that was removed).
- `revision_pipeline.log`, `pipeline_v4_run.log` — full stdout of pipeline runs.
- Files matching `*_v4_*`, `loo_comparison.csv`, `apf_vs_mcmc_posterior.csv` — earlier-version artifacts retained for audit; superseded by the files above.

## 7. Rolling-origin WIS (Japan XBB)

### Canonical (manuscript Table 3) — `experiments/rolling_wis_canonical/results/`

| File | Role |
|---|---|
| `forecasts.csv` | 8,740 quantile rows (19×4×5×23) |
| `scores_agg.csv` | Absolute mean WIS / cov95 per model |
| `bootstrap_relwis.csv` | Relative WIS + block-bootstrap CIs |

### Non-canonical rebuild — `results/rolling_*.csv|json`

Provenance: `code/run_rolling_wis_japan.py`. Lighter NUTS / 3 quantile levels. **Not** Table 3. See `SPEC.md` §5 and `experiments/rolling_wis_canonical/README.md`.
