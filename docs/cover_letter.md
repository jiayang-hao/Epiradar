# Cover Letter — Draft v1 (2026-07-25)

**Target journal:** *Epidemics* (first choice; alternatively *BMC Medicine*)
**Manuscript:** EpiRadar: Time-Varying Superspreading Potential from Aggregate Surveillance Data — Identifiability Limits and Real-Data Validation
**Authors:** Jiayang Hao, Shi Zhao (School of Public Health, Tianjin Medical University)
**Corresponding author:** zhao.shi@tmu.edu.cn

---

Dear Editor,

We submit our manuscript "EpiRadar: Time-Varying Superspreading Potential from Aggregate Surveillance Data — Identifiability Limits and Real-Data Validation" for consideration as a Methodology article in *Epidemics*.

**What this paper is about.** The dispersion parameter *k* of the offspring distribution quantifies superspreading, but estimating a *time-varying* *k(t)* has so far required either contact-tracing data or offline Bayesian fits, and the question of when the joint (*R(t)*, *k(t)*) problem is identifiable from aggregate counts at all has rarely been quantified. EpiRadar is an open-source pipeline that estimates *R(t)* and *k(t)* jointly from weekly aggregate surveillance counts, and — more importantly — maps the boundaries of when such estimation can be trusted.

**Why we believe it fits the journal and its readership.** Three contributions distinguish this work:

1. **Honest validation under known truth.** We run a four-scenario simulation study (20 replicates each; ideal negative-binomial generation; time-varying ascertainment; confounded observation noise; sparse/batch reporting) and report not only recovery error but *empirical credible-interval coverage*: 63–71% for *k(t)* and 75–100% for *R(t)* in informative scenarios (a–c) against a 95% nominal level. The sparse-reporting scenario — motivated by real 86% zero-report surveillance series — shows the method's failure mode transparently: intervals become uninformative (89% *k* coverage) rather than wrong. We believe this calibration-first reporting should be the evidentiary standard for methods of this kind, and we propagate it into all real-data interpretation.

2. **A concrete advance over the closest prior work.** Ho et al. (*Epidemiology* 2023) demonstrated offline joint *R(t)*–*k(t)* estimation from aggregate Hong Kong data, with *k(t)* entering as an adjunct to improve *R(t)* accuracy. EpiRadar inverts that priority — *k(t)* itself is the monitoring object — and adds (i) real-time capability via an ensemble adjustment Kalman filter with adaptive covariance inflation (0.007 s per 35-week fit, ~3,100× faster than our NUTS reference under the same model), (ii) Monte-Carlo Fisher-information quantification showing the *R*–*k* problem is near-orthogonal at high incidence — identifiability is a function of data volume, not a categorical barrier — (iii) empirical interval-calibration auditing, and (iv) characterization of the sparse-reporting failure boundary (a dimension-by-dimension comparison is given in Table 1 of the manuscript).

3. **Deployability where it is most needed.** The pipeline requires only aggregate weekly counts — no contact tracing, no individual-level data governance — and runs on a commodity server. We validate on Japan's XBB wave (OWID; blocked 5-fold CV favors time-varying *k*, elpd difference +113.5 ± 89.4, i.e., supportive but not decisive evidence; posterior *k(t)* 0.22–3.31, consistent with Ho et al.'s Hong Kong estimates) and document the sparse-data boundary with the China series rather than silently dropping it.

**Reporting and reproducibility.** The simulation-study reporting follows ISPOR-SMDM good-practice guidelines [Eddy et al., *Med Decis Making* 2012]. Every number in the Results traces to a committed output file, and the full codebase with reproducible seeds will be made public at https://github.com/jiayang-hao/EpiRadar upon submission. The study uses only publicly available, aggregate, de-identified surveillance data (OWID, ECDC/WHO-Europe ERVISS, WHO FluNet); no ethics approval was required.

**Declarations.** The authors declare no competing interests. This manuscript is original, has not been published previously, and is not under consideration elsewhere. All references were independently verified against publisher records.

We hope you find the manuscript suitable for *Epidemics* and look forward to the reviewers' comments.

Sincerely,

Shi Zhao, on behalf of the authors
School of Public Health, Tianjin Medical University, Tianjin 300070, China

---

*Notes for authors (delete before submission):*
- [x] Full 20×4 simulation grid completed; numbers aligned with `simulation_summary.csv`.
- [x] Adam et al. *Nat Med* 2020 verified (DOI 10.1038/s41591-020-1092-0; pp. 1714–1719).
- [ ] Insert suggested reviewers if the journal requires them (consider: researchers in renewal-equation estimation, SMC methods for epidemics, and ECDC-affiliated surveillance modellers).
- [ ] If submitting to *BMC Medicine* instead, reframe paragraph 3 point 3 toward clinical/public-health decision impact and add a "Declarations" section per BMC format.
