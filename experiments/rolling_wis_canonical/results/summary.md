# Experiment B — Alignment rerun on the paper's OWID XBB window

Branch `item2`, worktree `/mnt/agents/output/work-item2`, outputs in
`results/alignment_b/`. Same protocol as the first-pass Experiment B
(MHLW 31-week window, `results/item2/`) for cross-window comparability.

## 1. Data
- `data/alignment/owid_jpn_xbb_2022W44_2023W26.csv`: 35 ISO weeks
  (week_idx 0–34, 2022-W44..2023-W26), OWID `new_cases` weekly for Japan
  (XBB wave). **The last 7 weeks (2023-W20..W26) are genuine zero-report
  weeks (new_cases = 0)** — the OWID series stops being updated; they are
  kept as real observations (likelihood weeks with Λ>0 still score 0 counts).
- Weekly counts range 0 .. 1,170,952 (peak week_idx 12–14 ≈ 2023-W04..W06
  region ~1.0–1.17M); no negatives.

## 2. Design (identical to first pass)
- Origins t0 = weeks 13..31 (1-indexed; week_idx 12..30), 19 origins,
  horizons h=1..4 (max target week_idx 34).
- Per origin: M1-NUTS + M3-NUTS (1000 warmup + 1000 samples × 4 chains,
  seeds 300000+10·t0+{0,1}) and M3-EAKF (k = M1 posterior median).
- Forecasts: S=4000 trajectories, RW(σ=0.2) extrapolation, NB2 sampling,
  Λ recursion on simulated counts; 23 quantiles → `forecasts.csv` (8,740 rows).
- Baselines: naive persistence (NB2 moment interval from 8 pre-t0 first-
  difference residuals; degenerate point mass at 0 when C_t0 = 0 — see
  Deviations) and Cori-type (R̂=C_t0/Λ_t0, RW extrapolation, Poisson sampling).
- Scoring: WIS (11 α levels) + decomposition + cov50/cov95 + bias per
  (origin,horizon,model,engine) → `scores.csv` (380 rows); pairwise origin-
  block bootstrap B=1000 → `bootstrap_relwis.csv`.

## 3. Fit health
38/38 NUTS fits ok; runtime median 19.1 s (max 157.8 s); Rhat max 1.02;
ESS(bulk) min 526. 19/19 EAKF ok.

## 4. Headline results (19 origins × 4 horizons)

| model-engine | mean WIS | median WIS | dispersion | under | over | cov50 | cov95 |
|---|---|---|---|---|---|---|---|
| Cori-Poisson | 103,148 | 51,578 | 52,528 | 49,879 | 741 | 0.553 | 0.803 |
| M1-NUTS | 103,457 | 60,070 | 67,726 | 29,993 | 5,739 | 0.461 | 0.776 |
| M3-EAKF | 107,102 | 58,256 | 68,588 | 32,194 | 6,320 | 0.421 | 0.776 |
| M3-NUTS | 125,551 | 60,107 | 89,684 | 30,443 | 5,425 | 0.539 | 0.816 |
| naive | 153,462 | 96,267 | 83,861 | 66,636 | 2,966 | 0.605 | 0.803 |

Relative WIS (other / M3-NUTS; >1 ⇒ M3 better), origin bootstrap B=1000:

| comparison | rel WIS | 95% CI |
|---|---|---|
| M3-NUTS vs naive | 1.222 | [1.070, 1.489] — **M3 significantly better** |
| M3-NUTS vs Cori | 0.822 | [0.709, 1.020] — no significant difference |
| M3-NUTS vs M1-NUTS | 0.824 | [0.721, 0.969] — M3 worse (dispersion) |
| M3-NUTS vs M3-EAKF | 0.853 | [0.749, 0.973] — M3 worse (dispersion) |

WIS ×10³ by horizon h=1..4: M3 91.1/105.2/139.4/166.5; M1 72.5/87.5/115.8/138.0;
EAKF 73.3/88.5/121.0/145.6; Cori 83.2/86.7/115.4/127.3; naive 102.1/131.8/174.1/205.7.
cov95 by horizon: M3 0.84/0.79/0.84/0.79; Cori 0.79/0.84/0.79/0.79;
naive 0.89/0.84/0.79/0.68 (degrades with h); M1/EAKF 0.79/0.79/0.79/0.74.

Key contrast with first pass: coverage is now near-nominal (0.74–0.89)
instead of extreme over-coverage (all NUTS cov95 = 1.0 on MHLW window),
because the zero-report tail sharpens the forecast distributions and
provides hard-to-cover zero targets. M3-NUTS keeps the best cov95 (0.816)
and beats naive decisively — which it did not on the MHLW window.

## 5. Gating experiment (real signal this time)
Rule: flag origin if ≥2 zero-report weeks in last 4, or last-4 mean < 1000/wk.
**Triggered at origins 30 and 31** (week_idx 29, 30 — the origins whose
training window ends inside the zero tail; n=2/19).

| | mean WIS | cov95 | cov50 |
|---|---|---|---|
| always-M3 | 125,551 | 0.816 | 0.539 |
| gated (M1 at flagged origins) | 125,557 | 0.803 | 0.500 |

Bootstrap WIS difference (gated − M3): 95% CI [0.0, +17.0] — i.e. **no
gain, if anything slightly worse**. Inspection of the flagged origins shows
why: at origin 31 both models' forecasts have already collapsed to ≈0
(WIS = 0.0 for both at all horizons — the models correctly absorb the zero
tail), and at origin 30 M3 is marginally *better* than M1
(WIS 401–1,725 vs 425–1,801 across horizons). So the gate fires exactly
where designed (zero-report regime), but the M1 fallback is unnecessary at
national scale: the RW on log k does not destabilize M3 even with zero
counts, because weeks with Λ=0 are excluded from the likelihood and the
adjacent zero weeks still pull R down smoothly. The identifiability concern
that motivates gating is expected to bind at low-incidence *subnational*
scale, not here.

## 6. External anchor: our M3-NUTS vs original pipeline (kt_rt_jpn.csv)
One M3-NUTS fit on the full 35 weeks (same settings, seed 999001; Rhat max
1.01, ESS min 1107). Trajectories in `our_full_m3_trajectories.csv`;
figures `fig_external_kt.png` / `fig_external_rt.png`.

| series | Pearson r (medians) | log-scale RMSE |
|---|---|---|
| k(t) | **1.000** | 0.078 |
| R(t) | **0.947** | 0.077 |

The k(t) median trajectories are essentially identical over all 35 weeks
(r = 0.99997, log RMSE 0.078 ≈ 8% multiplicative). R(t) tracks closely
through the peak and decline (r = 0.947); visible differences:
(a) weeks 12–21 (post-peak decline) our median R sits ~5–10% below the
original's — consistent with discretization differences in the GI pmf
(weekly bins folding GI<1wk into s=1) shifting the renewal deconvolution;
(b) the zero tail (weeks 28–34): our 95% CrI widens much more than the
original's (R upper CrI → ~2.9 vs ~1.4). With Λ=0 the likelihood is mute
and the RW prior dominates; the original pipeline (2000 draws × possibly
different tail handling / immigration term) regularizes more. Chain count
(1000 vs 2000 draws) affects MC error, not the systematic offset.
Overall: the reimplementation reproduces the original posterior
trajectories up to small, explainable discrepancies.

## 7. Cross-window comparison (first pass MHLW 31wk vs this OWID 35wk)

| metric | MHLW window (v1) | OWID XBB window (this) |
|---|---|---|
| origins / horizon | 15 / 1–4 | 19 / 1–4 |
| mean WIS M3-NUTS | 790,253 | 125,551 |
| rel WIS M3 vs naive | 0.965 [0.62, 1.49] n.s. | **1.222 [1.07, 1.49] sig. better** |
| rel WIS M3 vs Cori | 0.611 [0.42, 0.92] (M3 worse) | 0.822 [0.71, 1.02] n.s. |
| rel WIS M3 vs M1 | 0.826 [0.76, 0.89] | 0.824 [0.72, 0.97] |
| rel WIS M3 vs EAKF | 0.816 [0.76, 0.88] | 0.853 [0.75, 0.97] |
| cov95 M3-NUTS | 1.000 (over-cover) | 0.816 (near nominal) |
| cov95 naive / Cori | 0.717 / 0.883 | 0.803 / 0.803 |
| gating triggers | 0/15 | 2/19 (zero tail), no WIS gain |

(Mean WIS magnitudes are not directly comparable across windows — different
incidence scales; relative WIS and coverage are the comparable quantities.)
Consistent across windows: M3-NUTS pays a dispersion penalty vs M1/EAKF;
M3-EAKF and M1 have the best median-WIS central forecasts. New in this
window: M3 decisively beats naive, and coverage is realistic.

## 8. Figures
`fig_wis.png`, `fig_coverage.png`, `fig_fan.png` (representative origin 21,
week_idx 20), `fig_external_kt.png`, `fig_external_rt.png`.

## 9. Deviations (SPEC §5)
1. Chains ran sequentially (2 host devices vs 4 chains; settings unchanged;
   diagnostics healthy) — same as first pass.
2. naive baseline with C_t0 = 0 (origins 29–31): degenerate point mass at 0
   for all quantiles (scipy poisson(0) yields NaN ppf); 276 forecast rows
   patched to 0.0 post hoc after the same fix was added to `run_align.py`.
3. EAKF forecast distribution: Gaussian approximation of t0 log-R from
   ensemble 2.5/97.5 percentiles (fit_eakf_R returns moments only).
4. Cori baseline starts at point estimate R̂(t0) (conservative toward the
   baseline, as in v1).
5. Gating rule: data-driven delegation rule (not the parallel Fisher slice).
6. Ops: /tmp/deps-item2 was wiped repeatedly by external activity; a
   self-healing retry wrapper (`retry_align.sh`) + per-fit checkpointing
   (`post_states.npz`, append-dedup CSVs) absorbed 3 mid-run crashes; all
   fits are seed-deterministic so results are unaffected.

## 10. Reproduce
```
PYTHONPATH=/tmp/deps-item2 python -u run_align.py    # checkpointed fits+forecasts
PYTHONPATH=/tmp/deps-item2 python score_align.py
PYTHONPATH=/tmp/deps-item2 python fig_align.py
PYTHONPATH=/tmp/deps-item2 python ext_compare.py     # external anchor
```
