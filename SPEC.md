# EpiRadar SPEC — Identifiability gate & calibration defaults

**Version:** v6.0-submission  
**Status:** Production defaults for gated k(t) reporting  
**Related:** `code/epiradar_utils.py`, `code/run_ho_baseline.py`, `results/conformal_clean_logscale.json`

---

## 1. Generation interval (GI)

| Parameter | Default | Notes |
|---|---|---|
| Mean (days) | **5.0** | Literature COVID default; Omicron shorter GI covered by ±40% sensitivity |
| SD (days) | **3.0** | |
| Discretization | weekly step 7 d, n_steps=4 | Svensson-style CDF differencing |

**Decision (M5):** Keep 5-day centre for submission; do not re-centre to 3–3.5 d without full re-run.

---

## 2. Random-walk priors

| Parameter | Default | Rationale |
|---|---|---|
| σ_R | 0.2 | |
| σ_k | **0.2** | Coverage calibration default (0.1 under-, 0.4 over-covers) |

---

## 3. Identifiability gate (abstention)

### 3.1 Semantics

When **gate-on**, suppress k(t) output and report R(t) only. Abstention is preferred to over-confident narrow k intervals.

### 3.2 Triggers (OR)

1. **Energy:** Λ_t ≤ 0 (no renewal support) — always gate-on for k.  
2. **Jump flag:** `|median(log k_t) − median(log k_{t−1})| > τ_dlog`  
3. **Width flag:** `sd(log k_t) > τ_sd` (optional; implementation may omit if not estimated online)

### 3.3 Default thresholds

| Threshold | Value | Source |
|---|---|---|
| τ_dlog | **0.04** | Simulation Youden optimum ≈0.03–0.04 (scenarios a–c); conservative operating point |
| τ_sd | **1.0** (log-k) | Soft cap; weeks with huge posterior sd are non-informative |

**Validation (not circular):** Against simulation gold-standard high-error weeks, `|dlog|` flag AUC **0.64–0.71** (pooled 0.64). Interpreted as a **moderate-strength tripwire**, not a high-AUC classifier.

External descriptive stats (Japan/ECDC narrative in manuscript): gate-on mean |dlog| 2.25 vs gate-off 0.21 — descriptive only.

---

## 4. Conformal calibration (log-k intervals)

Protocol (cleaned):

- Drop seed 99; exclude burn-in weeks 1–4  
- Conformity on **log** scale  
- 5-fold cross-conformal over seeds; scenarios a–c  

| Level | Pooled factor w | Held-out coverage before → after |
|---|---|---|
| 95% | **2.07** | 0.67 → 0.94 |
| 80% | **2.11** | 0.41 → 0.80 |

Natural-scale half-width expands ≈**7.6×** on average — report as sharpness cost.  
**Do not** use natural-scale w≈4.93 (invalid: negative lower bounds).  
**Do not** extrapolate simulation k-interval factors to real-data **count** forecast intervals (separate conformal on `rolling_origins_jpn.csv`).

Code defaults: `epiradar_utils.CONFORMAL_FACTOR_95_POOLED = 2.07`.

---

## 5. Rolling-origin WIS (Japan XBB, Table 3)

| Item | Canonical | Non-canonical rebuild |
|---|---|---|
| Location | `experiments/rolling_wis_canonical/` | `code/run_rolling_wis_japan.py` |
| NUTS | 1000 warmup / 1000 samples / 4 chains | 400 / 600 / 2 |
| Quantiles | 23 (11 α) | 3 levels |
| Table 3 | **Yes** (`results/scores_agg.csv`) | No — exploratory / conformal only |
| Cori | `SIGMA_RW = 0.20` on log R + Poisson paths | process-noise variant; not bit-identical |

Absolute WIS / cov95 / relative WIS in the manuscript **must** match `experiments/rolling_wis_canonical/results/`.

---

## 6. Burn-in

Evaluate posteriors from week **5** onward (0-based index ≥4), matching EpiEstim-style warm-up for Λ.

---

## 7. Change log

| Date | Change |
|---|---|
| 2026-08-06 | Initial SPEC for v6.0-submission; conformal 2.07; GI keep-5; τ_dlog=0.04 |
| 2026-08-06 | M8: deposit canonical rolling WIS under `experiments/rolling_wis_canonical/`; mark rebuild non-canonical |
