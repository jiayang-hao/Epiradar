# EpiRadar: Time-Varying Superspreading Potential from Aggregate Surveillance Data — Identifiability Limits and Real-Data Validation

**Authors:** Jiayang Hao¹, Shi Zhao¹,*  
**Affiliation:** ¹School of Public Health, Tianjin Medical University, Tianjin 300070, China  
**Corresponding author:** zhao.shi@tmu.edu.cn  
**Manuscript type:** Methodology ｜ **Draft:** v5.6 (2026-07-29) — Ho differentiation explicit; Fisher grid; Q1–Q3 narrative

---

## Abstract

**Background.** Ho et al. (2023) showed that overdispersion-aware negative-binomial models can improve **time-varying *R(t)* estimation** from aggregate counts, with *k(t)* entering as a supporting parameter. Whether *k(t)* can be **monitored independently**, and **when such estimates are trustworthy**, remains unresolved.

**Methods.** EpiRadar treats *k(t)* as an independent surveillance target under a NB renewal state-space model. NUTS (NumPyro) provides reference *k(t)* posteriors; an EAKF enables online *R(t)* tracking. We grid Monte-Carlo Fisher information over incidence and *k*, run a four-scenario known-truth simulation (20 replicates each), audit empirical interval coverage, and apply an identifiability gate plus calibration-informed widening (~**1.4×** for *k*).

**Results.** **Q1 (Recoverability):** log-*k* RMSE medians 0.70–0.81 (≈2× multiplicative error) in informative scenarios; Fisher grid shows near-orthogonal log *R*–log *k* at Japan-scale incidence (ρ = 0.014). **Q2 (Boundary):** sparse/batch reporting (94% zero weeks) left 1/20 replicates unidentifiable; *k* coverage 63–71% (nominal 95%) → operational **1.4× calibration**. **Q3 (Deployment):** Japan *k(t)* 0.22–3.31, externally consistent with Ho et al.; EAKF 0.007 s vs NUTS 21.8 s; 7-day smoothing inflated mean *k* **1560×** (0.025→38.9).

**Conclusions.** The advance over Ho et al. is not re-establishing feasibility but an **audited monitoring standard** — known-truth calibration, Fisher boundaries, identifiability gating — for aggregate-data superspreading claims.

**Keywords:** superspreading; dispersion parameter; identifiability; calibration; aggregate surveillance; reproduction number

---

## 1. Introduction

### 1.1 Problem

Public-health agencies often receive **weekly aggregate case counts** without contact-tracing infrastructure. Superspreading — quantified by the offspring dispersion *k* [9] (small *k* → high heterogeneity) — governs cluster risk and the payoff to targeted control. Recovery of *k(t)* from a single incidence series is constrained by identifiability; this paper makes that constraint the central object of study.

### 1.2 Prior work

**Individual-level tools.** The **modelSSE** R package [1] (Zhao et al., *Bull Math Biol* 2025, software paper) characterizes superspreading from **contact-tracing data** with constant *k*. Its authors note time-varying *k* and aggregate-data settings as future directions.

**Aggregate joint estimation.** **Ho et al. (2023)** [2] — title: *Accounting for the Potential of Overdispersion in Estimation of the Time-varying Reproduction Number* — established offline Bayesian joint *R(t)*–*k(t)* estimation under a NB framework, with *k(t)* serving **primarily to improve *R(t)* accuracy**, validated by **NB vs Poisson simulation comparison**. Zhang et al. (2022) [3] monitor transmission heterogeneity from incidence. EpiEstim [4] estimates *R(t)* only.

**EpiRadar's gap.** Ho et al. did not quantify sparse-reporting failure, audit empirical interval coverage under known truth, provide online inference, or characterize preprocessing bias on *k(t)*. EpiRadar treats *k(t)* as an **independent monitoring object** and supplies an evidentiary standard for when to trust it (Table 1; Table 1A).

### 1.3 Three questions (manuscript spine)

- **Q1:** Is *k(t)* recoverable from aggregate data, and with what precision? → Fisher grid + simulation (a–c) + Japan
- **Q2:** Where does estimation fail, and are intervals honest? → simulation (d) + calibration (~1.4×)
- **Q3:** What operational value follows? → EAKF speed + identifiability gate + intervention triggers

### 1.4 Contributions

1. **Evidentiary standard:** four-scenario × 20-replicate simulation with recovery **and** empirical coverage; Fisher grid over incidence × *k*.
2. **Audited *k(t)* monitoring:** identifiability gate, `calibrated_interval()` (~1.4× widening), blocked K-fold model selection.
3. **Open pipeline:** https://github.com/jiayang-hao/EpiRadar; Japan primary validation; China sparse boundary case.

---

## 2. Methods

### 2.1 Data

**Japan (primary).** OWID daily → ISO weeks, 2022-W44–2023-W26 (35 weeks) [13]. **Weekly sums**, not OWID 7-day smoothed dailies (Section 2.8).

**China (boundary).** OWID China [13]: 86% zero-report days — failure-case documentation only.

**Supplementary:** ECDC ERVISS [14], WHO FluNet [15] — Supplement only (TAI methodology follows Bhatia et al. [8]).

### 2.2 Model

*C_t ~ NegBinomial2(μ_t, k_t),  μ_t = R_t · Λ_t,  Λ_t = Σ_s C_{t−s} w_s*

Gamma-discretized generation interval (mean 5 d, SD 3 d); log *R_t*, log *k_t* Gaussian random walks (σ = 0.2). M1: fixed *k*; M3: time-varying *k*.

### 2.3 Inference

- **NUTS (NumPyro):** authoritative *k(t)* under M3; ArviZ R̂, ESS.
- **EAKF** [5,6]: online *R(t)* only; compared to NUTS as **operational-feasibility evidence**, not *k* substitute.
- **Blocked 5-fold CV:** refit per contiguous block (PSIS-LOO fails for RW states [7]).

### 2.4 Ho-comparable offline baseline (Supplementary S1)

To isolate increments over Ho et al., we define a **Ho-comparable layer**: same NB renewal model, **offline NUTS M3 only** (no EAKF, no gate, no calibration). Full EpiRadar adds online *R(t)*, identifiability gating, calibrated reporting, and Fisher-grid diagnostics. Side-by-side metrics on Japan data and simulation coverage are reported in Supplementary Table S2.

### 2.5 Operational reporting

**Calibration.** Simulation *k* coverage 63–71% vs 95% nominal → `calibrated_interval()` widens bounds by factor **≈ 1.4** (95%/64% ≈ 1.48; conservative default 1.4).

**Identifiability gate.** Suppress *k(t)* when Λ_t = 0, zero-report weeks dominate, or grid Fisher |ρ(log *R*, log *k*)| exceeds threshold (default 0.5).

### 2.6 Fisher information (model-internal)

Expected Fisher information **I**(log *R*, log *k*) via Monte Carlo (300 replicates, JAX Hessians) at each grid point (mean weekly incidence Λ̄ ∈ {500, …, 500000}; *k* ∈ {0.1, …, 2}). Report ρ(log *R*, log *k*) and CR SD(log *k*) = √([**I**⁻¹]_{kk}).

**Conditional interpretation.** Fisher quantifies identifiability **under the correct NB working model** at the evaluation point; model misspecification is addressed by simulation scenarios (b)–(c). Grid results (Figure S4) link to simulation: scenarios (a–c) map to low-ρ regions; (d) crosses the sparse-reporting boundary Fisher alone does not encode.

### 2.7 Simulation study

Four scenarios × 20 seeds, T = 35 weeks: (a) ideal NB; (b) time-varying ascertainment; (c) confounded observation noise; (d) sparse/batch reporting. Metrics: log-RMSE; empirical 95% coverage.

### 2.8 Smoothing bias mechanism

*k* is identified from the variance-to-mean relationship in count data. A rolling *m*-day smoother yields smoothed counts C̃_t with Var(C̃_t)/E[C̃_t] < Var(C_t)/E[C_t], mimicking **inflated overdispersion** and upward-biased *k̂*. We compare raw daily, OWID 7-day smoothed, and weekly-aggregated inputs (Section 3.4).

### 2.9 Ethics

Aggregate public data only. Reporting follows ISPOR-SMDM Task Force guidance [12].

**Data and code availability.** All analysis code, pinned dependencies (`requirements.txt`), committed result files (`results/`), and processed surveillance inputs (`data/public/processed/`) are available at https://github.com/jiayang-hao/Epiradar (release tag **`v5.7-repro`**). A Zenodo archive with DOI will be minted from the same GitHub release for long-term citation. Raw OWID/ECDC/FluNet downloads are excluded from the repository (see `data/public/raw/` layout in README); processed series sufficient to reproduce every manuscript figure and table are included.

---

## 3. Results

### 3.1 Q1 — Recoverability

**Simulation (a–c):** log-*k* RMSE 0.70–0.81; *R* coverage 75–100% (Table 2). **Fisher grid:** at Japan-scale incidence, ρ(log *R*, log *k*) = **0.014**, CR SD(log *k*) = **0.25** (point estimate); grid confirms near-orthogonality across 500–500k/week (Figure S4). **Japan:** posterior *k(t)* **0.22–3.31**, early-wave lows consistent with Ho et al. [2] Hong Kong (*k* < 0.5 at onset) and with Adam et al. [10] (overall *k* = 0.43).

### 3.2 Q2 — Boundary and calibration

**Scenario (d):** 1/20 NaN; *k* coverage 89% (uninformative over-wide intervals). **Calibration:** empirical *k* coverage 63–71% → **1.4× widening** recommended before decision use.

### 3.3 Q3 — Deployment and preprocessing

Blocked K-fold: elpd M3−M1 = **+113.5 ± 89.4** (~1.3 SE; supportive, not decisive). EAKF vs NUTS *R*: Pearson 0.846, 0.007 s vs 21.8 s (Table 3) — **speed at preserved posterior agreement**, not accuracy gain. **Smoothing:** mean *k* **0.025** (raw) vs **38.9** (7-day smoothed) — **1560× inflation**; weekly aggregation avoids this bias.

---

## 4. Discussion

### 4.1 Ho et al. (2023) [2]

Ho et al. improved **R(t)** estimation by accounting for overdispersion; *k(t)* was a **supporting parameter**. EpiRadar **does not claim priority on joint NB estimation**. Our increment is **audited, independent monitoring of *k(t)*** with characterized failure modes (Table 1A). Japan–Hong Kong consistency is **external validation**, not a competing discovery.

### 4.2 modelSSE [1] — complementary toolchain

**With contact-tracing data:** modelSSE (individual-level, richer). **Without:** EpiRadar within quantified boundaries — responding to limitations modelSSE **explicitly states** (constant *k*; contact-tracing dependence), not replacing modelSSE.

### 4.3 Limitations

Single-country primary validation; weekly resolution; Fisher is model-conditional; calibrated widening is pragmatic — sequential Monte Carlo refinements [11] may close the residual coverage gap.

### 4.4 Public health

Use **calibrated *k(t)* medians** with ~1.4× intervals; trigger cluster-focused investigation when *k* falls and gate is green; **never smooth daily feeds** before *k* estimation.

---

## 5. Conclusions

We argue that known-truth simulation auditing, empirical coverage reporting, and Fisher-grid boundary mapping should be the **minimum evidence** required of any method claiming to recover transmission heterogeneity from aggregate counts. Ho et al. established offline feasibility for joint estimation oriented to *R(t)*; EpiRadar operationalizes **trustworthy *k(t)* monitoring** under that standard.

---

## Tables

**Table 1.** Tool comparison (verified references).

| Dimension | modelSSE [1] | Ho et al. [2] | EpiEstim [4] | EpiRadar |
|---|---|---|---|---|
| Primary target | Superspreading (CT) | **R(t)** | R(t) | **k(t) monitoring** |
| Data | Contact tracing | Aggregate | Aggregate | Aggregate |
| Time-varying *k* | No | Yes (offline) | No | Yes (NUTS + EAKF) |
| Identifiability audit | No | No | No | Yes |
| Coverage audit | No | No | No | Yes (63–71%) |
| Failure boundary | No | No | No | Yes |

**Table 1A. EpiRadar vs Ho et al. (2023) — primary differentiation** *(responds to advisor feedback)*

| Dimension | Ho et al. 2023 | EpiRadar |
|---|---|---|
| **Role of *k(t)*** | Parameter to improve **R(t)** estimation | **Independent monitoring / decision metric** |
| **Inference** | Offline Bayesian | EAKF online (0.007 s/35 wk) + NUTS reference |
| **Identifiability** | Not quantified | Fisher grid; ρ = 0.014 at Japan scale |
| **Interval calibration** | Not audited | Empirical 63–71%; **~1.4× operational widening** |
| **Failure boundary** | Not characterized | Sparse reporting: 1/20 NaN; 89% over-coverage |
| **Validation design** | NB vs Poisson comparison | 4-scenario known-truth + blocked K-fold |
| **Preprocessing** | Not reported | Rolling smooth inflates *k* **1560×** |

**Table 2.** Simulation (20/scenario; median [IQR]).

| Scenario | log *k* RMSE | *k* 95% cov. | log *R* RMSE | *R* 95% cov. |
|---|---|---|---|---|
| (a) Ideal NB | 0.81 [0.66–1.20] | 63% [32–77%] | 0.77 [0.33–1.29] | 75% [34–100%] |
| (b) Ascertainment | 0.80 [0.64–1.37] | 71% [34–85%] | 0.50 [0.27–1.11] | 100% |
| (c) Confounded noise | 0.70 [0.61–0.94] | 65% [59–78%] | 0.53 [0.40–0.92] | 87% |
| (d) Sparse reporting* | 0.77 [0.36–0.85] | 89%† | 0.53 [0.38–0.64] | 100% |

*d: 1/20 NaN. †Over-wide uninformative intervals.

**Table 3.** Runtime (`benchmark_timing.csv`).

| Method | Seconds (Japan 35 wk) | vs NUTS |
|---|---|---|
| EAKF | 0.007 | ~3100× |
| NUTS M3 | 21.8 | 1× |

---

## Figures

- **Figure 1.** Pipeline + identifiability gate + calibration.
- **Figure 2.** Japan *R(t)*, *k(t)* (`fig_kt_rt_jpn.png`).
- **Figure S4.** Fisher grid heatmaps (`fig_fisher_grid.png`).
- **Figure S3.** Smoothing bias (`fig_s3_raw_vs_smoothed.png`).
- **Supplement S1–S5.** Ho baseline, TAI, simulation detail.

---

## References

1. Zhao S, Guo Z, Wang K, et al. modelSSE: An R Package for Characterizing Infectious Disease Superspreading from Contact Tracing Data. *Bull Math Biol*, 2025, 87(4):47. DOI: 10.1007/s11538-025-01421-5.
2. Ho F, Parag KV, Adam DC, et al. Accounting for the Potential of Overdispersion in Estimation of the Time-varying Reproduction Number. *Epidemiology*, 2023, 34(2):201–205. DOI: 10.1097/EDE.0000000000001563.
3. Zhang Y, Britton T, Zhou X. Monitoring real-time transmission heterogeneity from incidence data. *PLoS Comput Biol*, 2022, 18(12):e1010078.
4. Cori A, Ferguson NM, Fraser C, Cauchemez S. A new framework and software to estimate time-varying reproduction numbers during epidemics. *Am J Epidemiol*, 2013, 178(9):1505–1512.
5. Anderson JL. An ensemble adjustment Kalman filter. *Mon Wea Rev*, 2001, 129(12):2884–2903.
6. Miyoshi T. Adaptive covariance inflation with LETKF. *Mon Wea Rev*, 2011, 139(5):1519–1535.
7. Vehtari A, Gelman A, Gabry J. LOO-CV and WAIC. *Stat Comput*, 2017, 27(5):1413–1432.
8. Bhatia S, Wardle J, Nash RK, et al. Extending EpiEstim for variant transmission advantage. *Epidemics*, 2023, 44:100692.
9. Lloyd-Smith JO, Schreiber SJ, Kopp PE, Getz WM. Superspreading and the effect of individual variation on disease emergence. *Nature*, 2005, 438(7066):355–359.
10. Adam DC, Wu P, Wong JY, et al. Clustering and superspreading potential of SARS-CoV-2 infections in Hong Kong. *Nat Med*, 2020, 26(11):1714–1719. DOI: 10.1038/s41591-020-1092-0.
11. Chopin N, Papaspiliopoulos O. *An Introduction to Sequential Monte Carlo*. Springer, 2020.
12. Eddy DM, Hollingworth W, Caro JJ, et al.; ISPOR-SMDM Modeling Good Research Practices Task Force. Model transparency and validation. *Med Decis Making*, 2012, 32(5):733–743. DOI: 10.1177/0272989X12454579.
13. Our World in Data. COVID-19 dataset. https://github.com/owid/covid-19-data (accessed 2026-07-24).
14. ECDC/WHO Europe. ERVISS data. https://github.com/EU-ECDC/Respiratory_viruses_weekly_data (accessed 2026-07-24).
15. WHO. FluNet. https://www.who.int/tools/flunet (accessed 2026-07-24).

---

*Revision plan: `docs/PAPER_REVISION_PLAN.md` ｜ Supplement: `docs/Supplementary_Material.md` ｜ v5.6 integrates advisor + Ho PubMed verification feedback.*
