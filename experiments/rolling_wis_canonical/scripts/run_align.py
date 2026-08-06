"""Item 2 Experiment B: rolling-origin forecasts on Japan MHLW weekly data.

For each origin week w0 in 12..26 (1-indexed within the 31-week window):
  - fit M1 and M3 with NUTS on weeks 1..w0 (checkpointed per origin/model)
  - EAKF on log R with k fixed at the M1 posterior median
  - forecast h=1..4 with S=4000 trajectories (RW extrapolation sigma=0.2,
    NB2 sampling, Lambda recursion on simulated counts)
  - baselines: naive persistence (NB interval from pre-t0 8-week residuals),
    Cori-type 7-week-window Poisson R(t) with RW extrapolation + Poisson sampling
Outputs appended incrementally:
  results/alignment_b/forecasts.csv  (origin,horizon,model,engine,quantile,value)
  results/alignment_b/fits_log.csv   (origin,model,engine,runtime,rhat_max,ess_min,status)
"""
import os
import time

import numpy as np
import pandas as pd
from scipy import stats as sps

from epiradar_core.model import gi_pmf
from epiradar_core.inference import fit_nuts, fit_eakf_R

OUT = "results/alignment_b"
os.makedirs(OUT, exist_ok=True)

W = gi_pmf(5.0, 3.0, 3)          # weekly GI pmf, s=1..3
SIGMA_RW = 0.2
S = 4000                          # forecast trajectories
H = 4
ALPHAS = np.array([0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40,
                   0.45, 0.50])
QUANTILES = np.concatenate([ALPHAS / 2, [0.5], 1 - ALPHAS[::-1] / 2])

weekly = pd.read_csv("data/alignment/owid_jpn_xbb_2022W44_2023W26.csv")
C = weekly["new_cases"].to_numpy(dtype=float)  # zero-report tail kept (2023-W20..W26)
T_all = len(C)

FC_PATH = f"{OUT}/forecasts.csv"
LOG_PATH = f"{OUT}/fits_log.csv"
STATE_PATH = f"{OUT}/post_states.npz"   # per-origin last-week posterior states

done_fc = set()
if os.path.exists(FC_PATH):
    done_fc = set(pd.read_csv(FC_PATH, usecols=["origin", "model", "engine"])
                  .itertuples(index=False, name=None))
done_log = set()
if os.path.exists(LOG_PATH):
    done_log = set(pd.read_csv(LOG_PATH, usecols=["origin", "model", "engine"])
                   .itertuples(index=False, name=None))

states = {}
if os.path.exists(STATE_PATH):
    z = np.load(STATE_PATH)
    states = {k: z[k] for k in z.files}


def nb2_rvs(mu, k, rng):
    """NB2 (mean mu, concentration k) samples; mu,k broadcastable arrays."""
    mu = np.asarray(mu, dtype=float)
    k = np.asarray(k, dtype=float)
    p = k / (k + mu)
    return sps.nbinom.rvs(k, p, random_state=rng).astype(float)


def forward_sim(logR_last, logk_last, hist, k_rw, rng, k_fixed=None):
    """Simulate S trajectories h=1..H. Returns (S, H) counts."""
    logR = logR_last.copy()
    logk = None if k_fixed is not None else logk_last.copy()
    prev = [np.full(S, hist[-s]) if s <= len(hist) else np.zeros(S)
            for s in (3, 2, 1)]  # prev[0]=C_{t-2? } -> keep list of last3
    last3 = [np.full(S, hist[-1]), np.full(S, hist[-2]), np.full(S, hist[-3])]
    sims = np.zeros((S, H))
    for h in range(H):
        logR = logR + rng.normal(0, SIGMA_RW, S)
        if k_fixed is not None:
            kh = np.full(S, k_fixed)
        else:
            if k_rw:
                logk = logk + rng.normal(0, SIGMA_RW, S)
            kh = np.exp(logk)
        lam = W[0] * last3[0] + W[1] * last3[1] + W[2] * last3[2]
        mu = np.exp(logR) * lam
        cnew = nb2_rvs(np.maximum(mu, 1e-9), kh, rng)
        sims[:, h] = cnew
        last3 = [cnew, last3[0], last3[1]]
    return sims


def quantile_rows(origin, model, engine, sims):
    qs = np.quantile(sims, QUANTILES, axis=0)  # (23, H)
    rows = []
    for h in range(H):
        for qi, q in enumerate(QUANTILES):
            rows.append((origin, h + 1, model, engine, float(q),
                         float(qs[qi, h])))
    return rows


def append_csv(path, cols, rows):
    df = pd.DataFrame(rows, columns=cols)
    df.to_csv(path, mode="a", header=not os.path.exists(path), index=False)


fc_cols = ["origin", "horizon", "model", "engine", "quantile", "value"]
log_cols = ["origin", "model", "engine", "runtime", "rhat_max", "ess_min",
            "status"]

ORIGINS = list(range(13, 32))  # 1-indexed week numbers (week_idx 12..30)
k_m1_median_by_origin = {}

for w0 in ORIGINS:
    i0 = w0 - 1
    hist = C[: w0]  # weeks 1..w0
    rng_fc = np.random.default_rng(800000 + w0)

    # ---------------- NUTS fits (checkpointed posterior last-week states) ----
    for model in ("M1", "M3"):
        key = f"o{w0}_{model}"
        log_key = (w0, model, "NUTS")
        if key + "_logR" not in states:
            t0t = time.perf_counter()
            try:
                idata = fit_nuts(hist, W, model=model, num_warmup=1000,
                                 num_samples=1000, chains=4,
                                 seed=300000 + w0 * 10 + (0 if model == "M1" else 1))
                import arviz as az
                summ = az.summary(idata, var_names=["logR", "logk"])
                rhat_max = float(summ["r_hat"].max())
                ess_min = float(summ["ess_bulk"].min())
                logR = idata.posterior["logR"].to_numpy().reshape(-1, w0)
                if model == "M1":
                    logk_arr = idata.posterior["logk"].to_numpy().reshape(-1)
                    logk_last = logk_arr
                else:
                    logk = idata.posterior["logk"].to_numpy().reshape(-1, w0)
                    logk_last = logk[:, -1]
                states[key + "_logR"] = logR[:, -1]
                states[key + "_logk"] = logk_last
                status = "ok"
            except Exception as e:  # noqa
                rhat_max, ess_min, status = np.nan, np.nan, f"fail:{e}"
            rt = time.perf_counter() - t0t
            if log_key not in done_log:
                append_csv(LOG_PATH, log_cols,
                           [(w0, model, "NUTS", rt, rhat_max, ess_min, status)])
                done_log.add(log_key)
            np.savez(STATE_PATH, **states)
            print(f"[fit] origin {w0} {model} NUTS {rt:.1f}s {status}",
                  flush=True)

        # forecast from posterior states
        fc_key = (w0, model, "NUTS")
        if fc_key not in done_fc and states.get(key + "_logR") is not None:
            logR_last = states[key + "_logR"]
            logk_last = states[key + "_logk"]
            idx = rng_fc.integers(0, len(logR_last), S)
            sims = forward_sim(logR_last[idx], logk_last[idx], hist,
                               k_rw=(model == "M3"), rng=rng_fc)
            append_csv(FC_PATH, fc_cols, quantile_rows(w0, model, "NUTS", sims))
            done_fc.add(fc_key)
            print(f"[fc ] origin {w0} {model} NUTS done", flush=True)

    # k from M1 posterior median (for EAKF)
    k_m1 = float(np.exp(np.median(states[f"o{w0}_M1_logk"])))
    k_m1_median_by_origin[w0] = k_m1

    # ---------------- EAKF (M3 engine with fixed k) -------------------------
    fc_key = (w0, "M3", "EAKF")
    if fc_key not in done_fc:
        t0t = time.perf_counter()
        try:
            res = fit_eakf_R(hist, W, k_fixed=k_m1, ensemble=300,
                             seed=400000 + w0)
            # Gaussian approx of log R at t0 from ensemble percentiles
            m = 0.5 * (np.log(res["R_lo"][-1]) + np.log(res["R_hi"][-1]))
            sd = max((np.log(res["R_hi"][-1]) - np.log(res["R_lo"][-1]))
                     / (2 * 1.96), 1e-6)
            logR_last = rng_fc.normal(m, sd, S)
            sims = forward_sim(logR_last, None, hist, k_rw=False, rng=rng_fc,
                               k_fixed=k_m1)
            append_csv(FC_PATH, fc_cols, quantile_rows(w0, "M3", "EAKF", sims))
            done_fc.add(fc_key)
            status = "ok"
        except Exception as e:  # noqa
            status = f"fail:{e}"
        rt = time.perf_counter() - t0t
        if (w0, "M3", "EAKF") not in done_log:
            append_csv(LOG_PATH, log_cols,
                       [(w0, "M3", "EAKF", rt, np.nan, np.nan, status)])
            done_log.add((w0, "M3", "EAKF"))
        print(f"[fc ] origin {w0} M3 EAKF {rt:.2f}s {status}", flush=True)

    # ---------------- naive persistence baseline ----------------------------
    fc_key = (w0, "naive", "point")
    if fc_key not in done_fc:
        resid = hist[-8:] - hist[-9:-1]  # 8 first-difference residuals
        mean = hist[-1]
        var = float(np.var(resid, ddof=1))
        if mean <= 0.0:
            # degenerate point mass at 0 (zero-report tail)
            rows = [(w0, h + 1, "naive", "point", float(q), 0.0)
                    for h in range(H) for q in QUANTILES]
        else:
            if var > mean + 1e-9:
                k_nb = mean**2 / (var - mean)
                dist = sps.nbinom(k_nb, k_nb / (k_nb + mean))
            else:
                dist = sps.poisson(mean)
            vals = dist.ppf(QUANTILES)
            rows = [(w0, h + 1, "naive", "point", float(q), float(vals[qi]))
                    for h in range(H) for qi, q in enumerate(QUANTILES)]
        append_csv(FC_PATH, fc_cols, rows)
        done_fc.add(fc_key)
        print(f"[fc ] origin {w0} naive done", flush=True)

    # ---------------- Cori-type sliding-window baseline ---------------------
    fc_key = (w0, "cori", "poisson")
    if fc_key not in done_fc:
        lam0 = sum(W[s - 1] * hist[-s] for s in range(1, 4))
        R_hat = hist[-1] / max(lam0, 1e-9)
        logR = np.full(S, np.log(R_hat))
        last3 = [np.full(S, hist[-1]), np.full(S, hist[-2]),
                 np.full(S, hist[-3])]
        sims = np.zeros((S, H))
        for h in range(H):
            logR = logR + rng_fc.normal(0, SIGMA_RW, S)
            lam = W[0] * last3[0] + W[1] * last3[1] + W[2] * last3[2]
            mu = np.exp(logR) * lam
            cnew = sps.poisson.rvs(np.maximum(mu, 1e-9), random_state=rng_fc)
            sims[:, h] = cnew.astype(float)
            last3 = [cnew.astype(float), last3[0], last3[1]]
        append_csv(FC_PATH, fc_cols, quantile_rows(w0, "cori", "poisson", sims))
        done_fc.add(fc_key)
        print(f"[fc ] origin {w0} cori done (R_hat={R_hat:.3f})", flush=True)

print("ALL DONE")
