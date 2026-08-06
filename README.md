# EpiRadar

**Time-varying superspreading potential from aggregate surveillance data — identifiability limits and real-data validation.**

**Release:** `v5.7-repro` — reproducibility engineering (determinism audit, CI, repo-relative paths). See `docs/EpiRadar_v6_supplement.md`.

EpiRadar jointly estimates the time-varying reproduction number *R(t)* and the dispersion parameter *k(t)* of the offspring distribution from **weekly aggregate case counts only** — no contact-tracing or individual-level data required — and quantifies when that joint estimation problem is and is not identifiable.

Companion manuscript: `docs/EpiRadar_v5_paper.md` (v5.2, targeting *Epidemics* / *BMC Medicine*).

---

## Headline results (all traceable to `results/*.csv|json`)

| Claim | Value | Source file |
|---|---|---|
| Simulation: log-*k* RMSE, informative scenarios (median) | 0.70–0.81 (≈2× multiplicative factor) | `results/simulation_summary.csv` |
| Simulation: empirical 95% CI coverage, *k(t)* / *R(t)* | 63–71% / 75–100% (nominal 95%) | `results/simulation_summary.csv` |
| Scenario d (median 94% zero-report weeks) | 1/20 replicates unidentifiable; over-wide intervals | `results/simstudy_d.csv` |
| Japan XBB wave: blocked 5-fold CV, M3 − M1 elpd | +113.5 ± 89.4 (time-varying *k* favored) | `results/kfold_comparison.json` |
| Japan XBB wave: posterior *k(t)* range | 0.22–3.31 (consistent with Ho et al. 2023) | `results/kt_rt_jpn.csv` |
| Fisher information at Japan incidence scale | corr(log *R*, log *k*) = 0.014; CR-SD(log *k*) = 0.25 | `results/fisher_info.json` |
| Raw vs 7-day-smoothed OWID input | mean *k* 0.025 vs 38.9 — smoothing biases *k* upward | `results/sensitivity_extended.csv` |
| Japan XBB rolling WIS (Table 3, canonical) | M3-NUTS 125,551; rel vs naive 1.2223 [1.07, 1.49]; cov95 0.816 | `experiments/rolling_wis_canonical/results/scores_agg.csv` |
| Log-scale conformal (sim k intervals) | pooled w = 2.07 (95%), 2.11 (80%) | `results/conformal_clean_logscale.json` |

## Hardware benchmark reference

All runtime figures in `results/benchmark_timing.csv` were measured on:

- **CPU:** Intel Core i7-9750H @ 2.60 GHz (6 cores / 12 threads)
- **RAM:** 16 GB
- **OS:** Windows 10/11 x64, single machine, no GPU acceleration
- **Software:** conda env `epiradar` (Python 3.11), JAX/NumPyro CPU backend

Absolute runtimes will differ on other hardware; the EAKF-vs-NUTS *ratio* is the robust quantity.

## Repository layout

```
code/            Analysis scripts (run directly, not an installable package)
  epiradar_core.py            EAKF tracker, NUTS models, Fisher information, blocked K-fold
  epiradar_utils.py           Interval calibration, replicate summaries
  run_revision_pipeline.py    One-command reproduction entry point
  run_simulation_study.py     Four-scenario simulation (a: ideal NB, b: ascertainment, c: confounded noise, d: sparse reporting)
  run_benchmark_timing.py     Runtime benchmark
  run_sensitivity_extended.py Raw vs smoothed vs aggregation-window sensitivity
  aggregate_simulation.py     Summary tables + simulation figures
data/            Public surveillance data (OWID, ECDC ERVISS, WHO FluNet) + processed series
docs/            Manuscript (v5.2), cover letter, revision checklist
results/         All authoritative outputs — every number in the paper traces here
  data_dictionary.md          Field-level documentation of every result file
tests/           pytest suite (unit + regression + results-consistency tests)
experiments/     determinism_check.py, smoke_gi.py, align_japan/fisher.py,
                 **rolling_wis_canonical/** ← manuscript Table 3 production dump
code/run_rolling_wis_japan.py   NON-CANONICAL rebuild (do not use for Table 3)
run_all.py       One-command verify: test → determinism → smoke → align
Makefile         make test / determinism / smoke-gi / align-* / sim-a/b/c
.github/workflows/ci.yml   Push-triggered CI (no extra config)
CITATION.cff / .zenodo.json   Citation & Zenodo metadata (fill GitHub URL before release)
env/environment.yml           Conda environment specification
requirements.txt / pyproject.toml   Pinned Python dependencies (exact versions used for the paper)
```

## Quick start

```bash
# 1. Environment (recommended: conda)
conda env create -f env/environment.yml
conda activate epiradar
#    (or, inside an existing Python 3.10+ env: pip install -r requirements.txt)

# 2. Verify the installation (test + determinism + GI smoke + result alignment)
python run_all.py

# 3. Or via Make (Git Bash / Linux / macOS)
make verify

# 4. Acceptance reproduction (6 replicates/scenario, ~7 min)
cd code
python run_revision_pipeline.py --quick

# 5. Full reproduction (20 replicates/scenario, ~1–2 h)
python run_revision_pipeline.py
```

Outputs are written to `results/`; compare against the committed CSVs to verify numerical reproduction.

## Tests

```bash
pytest                    # fast suite: unit tests + results-consistency regression
pytest -m slow            # additionally: small live NUTS fit (integration test, few minutes)
pytest tests/test_suite.py -v
```

The consistency tests fail if any number in `results/` drifts from the schema and bounds documented in `results/data_dictionary.md` — run them after every pipeline change.

## Data sources (all public, aggregate, de-identified)

| Source | Use | Access date |
|---|---|---|
| [Our World in Data COVID-19](https://github.com/owid/covid-19-data) | Japan XBB wave (primary validation), China sparse-reporting boundary case | 2026-07-24 |
| [ECDC/WHO-Europe ERVISS](https://github.com/EU-ECDC/Respiratory_viruses_weekly_data) | Multi-pathogen illustration (influenza / RSV / SARS-CoV-2, five countries, winter 2023/24) | 2026-07-24 |
| [WHO FluNet](https://www.who.int/tools/flunet) (xMart FLUMART VIW_FNT) | China virological surveillance, seasonal context | 2026-07-24 |

No individual-level data were accessed; ethics approval was not required.

## Citation

Hao J, Zhao S. *EpiRadar: Time-Varying Superspreading Potential from Aggregate Surveillance Data — Identifiability Limits and Real-Data Validation.* Manuscript v5.2, 2026. (Under preparation for *Epidemics*.)

## License

MIT — see `LICENSE`.
