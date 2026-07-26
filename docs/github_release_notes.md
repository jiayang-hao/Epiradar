# GitHub 发布配套文案（v5.3-rc）

## 1. About / Description（Settings → General → Description）

**English（推荐，258 字符内）：**
> Time-varying R(t) and dispersion k(t) from weekly aggregate surveillance counts — negative-binomial renewal state-space model, EAKF + NUTS inference, identifiability limits quantified, fully reproducible (companion to manuscript v5.3)

**中文（备用）：**
> 仅基于周度汇总监测数据联合估计时变 R(t) 与离散参数 k(t)：负二项更新方程状态空间模型，EAKF + NUTS 双推断，量化可识别性边界，全流程可复现（配套论文 v5.3）

> ⚠️ 修正点：不要使用旧版 About 中的「SIR 传播动力学」——本项目没有 SIR 模块，核心模型是 **negative-binomial renewal state-space model**（`code/epiradar_core.py`）。多病原体分析（ECDC 流感/RSV/新冠）是 **supplementary illustration**，主验证为日本 OWID 周度数据。

## 2. Topics

```
epidemiology  superspreading  reproduction-number  dispersion-parameter
bayesian-inference  state-space-model  numpyro  pymc  ensemble-kalman-filter
surveillance  reproducible-research  python
```

## 3. Release notes（tag: v5.3-rc）

```markdown
## EpiRadar v5.3-rc — Manuscript reproducibility snapshot

Reproducibility snapshot accompanying manuscript v5.3:
*EpiRadar: Time-Varying Superspreading Potential from Aggregate Surveillance Data — Identifiability Limits and Real-Data Validation* (Hao & Zhao; under preparation for *Epidemics*).

### What this release contains

- **Full simulation grid**: 4 scenarios × 20 replicates (80 NUTS fits, all Rhat ≤ 1.01), including the sparse-reporting boundary scenario (median 94% zero-report weeks; 1/20 replicates fully unidentifiable — kept, not excluded).
- **Real-data validation**: Japan XBB wave (OWID weekly) — blocked 5-fold CV favors time-varying *k* (elpd +113.5 ± 89.4); posterior *k(t)* 0.22–3.31, consistent with Ho et al. (2023); Fisher information shows near-orthogonal *R*–*k* (corr 0.014) at high incidence.
- **Runtime benchmark**: EAKF 0.007 s vs NUTS 21.8 s per 35-week fit (~3,100×; Intel i7-9750H, 16 GB, JAX CPU).
- **Test suite**: 29 pytest tests (unit + results-consistency + live NUTS integration) pinning every manuscript number to `results/*.csv|json`.

### Key numbers (all traceable to `results/`)

| Metric | Value | Source |
|---|---|---|
| log-*k* RMSE, informative scenarios (median) | 0.70–0.81 | `simulation_summary.csv` |
| Empirical 95% CI coverage, *k(t)* / *R(t)* | 63–71% / 75–100% | `simulation_summary.csv` |
| Raw vs 7-day-smoothed input, mean *k* | 0.025 vs 38.9 | `sensitivity_extended.csv` |
| EAKF vs NUTS runtime (Japan 35 wk) | 0.007 s vs 21.8 s | `benchmark_timing.csv` |

### Reproduce

```bash
conda env create -f env/environment.yml && conda activate epiradar
pytest                                  # 28 fast consistency/unit tests
cd code && python run_revision_pipeline.py --quick   # ~7 min acceptance
python run_revision_pipeline.py                      # full 20×4 grid, ~1–2 h
```

Data: OWID COVID-19, ECDC/WHO-Europe ERVISS, WHO FluNet — all public, aggregate, de-identified (accessed 2026-07-24).

License: MIT.
```
