"""RBPF: Rao-Blackwellized particle filter for joint online (log R_t, log k_t).

Design doc: EpiRadar_计算方案_观测模型联合估计_RBPF.md §4.2-4.3.

- Particle layer: log k_t (RW propagation, adaptive sigma_k in [0.05, 0.4]).
- Analytic layer: per-particle Gaussian posterior of log R_t, propagated by
  the RW prior (v += sigma_rw^2) and updated with the NB2 likelihood by
  201-point quadrature (same integrator validated in the EAKF). The NB2
  marginal likelihood (gamma-Poisson mixture integrated analytically) is the
  particle weight; the quadrature predictive Z_i (integral of prior x NB2
  likelihood over log R) is used for both weights and MH ratios.
- ESS diagnostics every week; systematic resampling when ESS < N/2, followed
  by random-walk Metropolis rejuvenation on log k (acceptance uses the
  quadrature predictive ratio, i.e. a particle marginal likelihood MH).
- Adaptive sigma_k: x1.5 (cap 0.4) after 3 consecutive weeks ESS < N/3;
  x0.8 (floor 0.05) after 5 consecutive weeks ESS > 0.8 N.
- Weeks with Lambda_t = 0 are propagated only (no likelihood), matching the
  likelihood masking of the batch model.

Pure NumPy. Per-week diagnostics: ess, mh acceptance, unique log-k count,
runtime.
"""

import numpy as np
from scipy.special import gammaln

SIGMA_RW = 0.2
GRID_Z = np.linspace(-8.0, 8.0, 201)
LOGPRIOR_Z = -0.5 * GRID_Z**2  # standard normal prior on z (up to const)


def _nb2_logpmf(x, mu, k):
    return (gammaln(x + k) - gammaln(k) - gammaln(x + 1.0)
            + k * np.log(k / (k + mu)) + x * np.log(mu / (k + mu)))


def _logsumexp(a, axis=1):
    m = a.max(axis=axis, keepdims=True)
    return (m[..., 0] + np.log(np.exp(a - m).sum(axis=axis)))


class RBPFState:
    """Particle set: logk (N,), Gaussian (m, v) for log R per particle."""

    def __init__(self, N, logk_init_mean=0.0, logk_init_sd=0.5,
                 m0=0.0, v0=0.25, seed=0):
        rng = np.random.default_rng(seed)
        self.N = N
        self.logk = rng.normal(logk_init_mean, logk_init_sd, N)
        self.m = np.full(N, m0)   # log R_1 ~ N(0, 0.5) per SPEC
        self.v = np.full(N, v0)
        self.w = np.full(N, 1.0 / N)


def _quadrature_update(m_prior, v_prior, logk, C, lam):
    """201-point grid update. Returns (m_post, v_post, logZ predictive)."""
    sd = np.sqrt(v_prior)
    x = m_prior[:, None] + sd[:, None] * GRID_Z[None, :]          # (N, 201)
    mu = np.exp(x) * lam
    k = np.exp(logk)[:, None]
    ll = _nb2_logpmf(C, mu, k)
    la = LOGPRIOR_Z[None, :] + ll
    logZ = _logsumexp(la, axis=1) + np.log(sd)                     # dx = sd*dz
    p = np.exp(la - _logsumexp(la, axis=1)[:, None])
    mp = (p * x).sum(axis=1)
    vp = (p * (x - mp[:, None]) ** 2).sum(axis=1)
    return mp, np.maximum(vp, 1e-12), logZ


def _systematic_resample(w, rng):
    N = len(w)
    u = (rng.random() + np.arange(N)) / N
    c = np.cumsum(w)
    return np.searchsorted(c, u)


def _weighted_quantile(values, weights, qs):
    idx = np.argsort(values)
    v, w = values[idx], weights[idx]
    cw = np.cumsum(w) - 0.5 * w
    cw /= cw[-1]
    return np.interp(qs, cw, v)


def rbpf_run(counts, w, N=2000, sigma_k0=0.2, seed=0, rejuvenate=True,
             mh_scale=1.0, rao_blackwellized=True, logk_init_sd=0.5,
             logk_init_mean=0.0):
    """Run the (RB)PF over a weekly count series. Returns dict of trajectories.

    rao_blackwellized=False degrades to a plain bootstrap PF on (logR, logk)
    (log R carried as particles, no analytic layer) — the ablation arm.
    rejuvenate=False disables the RW-MH move — the other ablation arm.
    """
    rng = np.random.default_rng(seed)
    counts = np.asarray(counts, dtype=float)
    T = len(counts)
    S = len(w)
    lam_full = np.convolve(np.concatenate([[0.0], counts]), w, mode="full")[:T]

    st = RBPFState(N, logk_init_mean=logk_init_mean,
                   logk_init_sd=logk_init_sd, seed=seed)
    if not rao_blackwellized:
        st.m = rng.normal(0.0, 0.5, N)  # log R particles, v unused
    sigma_k = sigma_k0
    sigma_mh = max(sigma_k0, 0.1)  # RW-MH proposal sd, adapted to acc ~0.3
    streak_lo, streak_hi = 0, 0

    logk_med = np.zeros(T); logk_lo = np.zeros(T); logk_hi = np.zeros(T)
    logR_med = np.zeros(T); logR_lo = np.zeros(T); logR_hi = np.zeros(T)
    ess_tr = np.zeros(T); acc_tr = np.zeros(T); uniq_tr = np.zeros(T)
    sig_tr = np.zeros(T)

    import time
    t_start = time.perf_counter()
    for t in range(T):
        # 1. propagate
        st.logk = st.logk + rng.normal(0, sigma_k, N)
        if rao_blackwellized:
            st.v = st.v + SIGMA_RW**2
        else:
            st.m = st.m + rng.normal(0, SIGMA_RW, N)

        lam = lam_full[t]
        if lam > 0:
            # 2/3. weight + analytic update
            if rao_blackwellized:
                m_pr, v_pr = st.m.copy(), st.v.copy()
                mp, vp, logZ = _quadrature_update(m_pr, v_pr, st.logk,
                                                  counts[t], lam)
                lw = logZ
                st.m, st.v = mp, vp
            else:
                lw = _nb2_logpmf(counts[t], np.exp(st.m) * lam,
                                 np.exp(st.logk))
            lw = lw - lw.max()
            st.w = np.exp(lw); st.w /= st.w.sum()
        ess = 1.0 / np.sum(st.w**2)

        # 5. resample + rejuvenate
        acc = np.nan
        if ess < N / 2:
            idx = _systematic_resample(st.w, rng)
            st.logk = st.logk[idx]
            st.m = st.m[idx]; st.v = st.v[idx]
            st.w = np.full(N, 1.0 / N)
            if rejuvenate and lam > 0:
                prop = st.logk + rng.normal(0, sigma_mh * mh_scale, N)
                if rao_blackwellized:
                    # MH ratio on the quadrature predictive with the
                    # PROPAGATED prior (before this week's update)
                    _, _, logZ_new = _quadrature_update(
                        m_pr[idx], v_pr[idx], prop, counts[t], lam)
                    logZ_old = logZ[idx]
                else:
                    logZ_new = _nb2_logpmf(counts[t],
                                           np.exp(st.m) * lam, np.exp(prop))
                    logZ_old = _nb2_logpmf(counts[t],
                                           np.exp(st.m) * lam,
                                           np.exp(st.logk))
                la = logZ_new - logZ_old
                accept = np.log(rng.random(N)) < la
                acc = float(accept.mean())
                if rao_blackwellized:
                    # recompute analytic update for accepted particles
                    ch = np.where(accept)[0]
                    if len(ch):
                        mp2, vp2, _ = _quadrature_update(
                            m_pr[idx][ch], v_pr[idx][ch], prop[ch],
                            counts[t], lam)
                        st.m[ch], st.v[ch] = mp2, vp2
                st.logk = np.where(accept, prop, st.logk)
                # Robbins-Monro adaptation of the MH proposal sd toward
                # acceptance ~0.3 (bounded).
                sigma_mh = float(np.clip(
                    sigma_mh * np.exp(0.5 * (acc - 0.3)), 0.02, 0.8))
            ess = N  # after uniform resampling (pre-rejuvenation)

        # 6. adaptive sigma_k
        ess_tr[t] = ess
        acc_tr[t] = acc if not np.isnan(acc) else -1.0
        uniq_tr[t] = len(np.unique(np.round(st.logk, 10)))
        sig_tr[t] = sigma_k
        if ess < N / 3:
            streak_lo += 1; streak_hi = 0
        elif ess > 0.8 * N:
            streak_hi += 1; streak_lo = 0
        else:
            streak_lo = streak_hi = 0
        if streak_lo >= 3:
            sigma_k = min(sigma_k * 1.5, 0.4); streak_lo = 0
        if streak_hi >= 5:
            sigma_k = max(sigma_k * 0.8, 0.05); streak_hi = 0

        # posterior summaries (mixture for logR via one draw per particle)
        qs = [0.025, 0.5, 0.975]
        lk = _weighted_quantile(st.logk, st.w, qs)
        logk_lo[t], logk_med[t], logk_hi[t] = lk
        if rao_blackwellized:
            z = st.m + np.sqrt(st.v) * rng.normal(0, 1, N)
        else:
            z = st.m
        lr = _weighted_quantile(z, st.w, qs)
        logR_lo[t], logR_med[t], logR_hi[t] = lr

    runtime = time.perf_counter() - t_start
    return dict(
        logk_med=logk_med, logk_lo=logk_lo, logk_hi=logk_hi,
        logR_med=logR_med, logR_lo=logR_lo, logR_hi=logR_hi,
        k_med=np.exp(logk_med), k_lo=np.exp(logk_lo), k_hi=np.exp(logk_hi),
        R_med=np.exp(logR_med), R_lo=np.exp(logR_lo), R_hi=np.exp(logR_hi),
        ess=ess_tr, mh_accept=acc_tr, uniq_logk=uniq_tr, sigma_k=sig_tr,
        runtime=runtime,
        # final-week particles for forecasting
        final_logk=st.logk.copy(), final_m=st.m.copy(), final_v=st.v.copy(),
        final_w=st.w.copy(),
    )
