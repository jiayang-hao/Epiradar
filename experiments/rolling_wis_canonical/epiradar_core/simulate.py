"""Outbreak simulation for EpiRadar validation (SPEC.md sections 1.4 and 3).

All randomness flows through numpy.random.default_rng(seed) so that a given
seed fully determines the output.
"""

import numpy as np


def simulate_outbreak(
    seed,
    T,
    R_true,
    k_true,
    w,
    lam_init=10.0,
    scenario="a",
    rho_range=(0.5, 0.9),
    noise_sigma=0.3,
    scale=None,
    imm_window=1,
):
    """Simulate a T-week NB2 renewal outbreak.

    Parameters
    ----------
    seed : int
    T : int                      number of weeks
    R_true, k_true : float or array-like of length T (broadcast if scalar)
    w : array-like               GI pmf (from gi_pmf)
    lam_init : float             immigration term: week 0 has Lambda_0 = lam_init
                                 (no history); later weeks use the renewal sum only.
    scenario : "a" | "b" | "c"
        a: perfect observation, C_obs = C_true.
        b: weekly reporting rate rho_t ~ Uniform(*rho_range);
           C_obs,t ~ Binomial(C_true,t, rho_t)  (thinning).
        c: multiplicative log-normal noise correlated with k(t):
           C_obs,t = round(C_true,t * exp(eps_t)), with
               eps_t = noise_sigma * (dir_t + z_t) / sqrt(2),
               dir_t = standardized(-log k_t)  (zero mean, unit sd over t),
               z_t ~ N(0,1) iid.
           Marginally eps_t has sd ~ noise_sigma (~N(0, 0.3^2) with the
           default) and is correlated with -log k_t. Simple implementation
           chosen per task instruction.
    noise_sigma : float          sd scale for scenario c (default 0.3)
    scale : float or None        target mean weekly incidence. If given, after
                                 simulation C_true is rescaled deterministically:
                                 C_true <- round(C_true * scale / mean(C_true)).

    Returns dict with keys:
        C        observed counts (np.int64 array, length T)
        C_true   true counts (after scaling, before observation process)
        R_true, k_true  length-T arrays
        lam_real realized Lambda_t used to draw C_true (pre-observation)
        rho_t    weekly reporting probabilities (ones for scenarios a/c)
    """
    rng = np.random.default_rng(seed)
    w = np.asarray(w, dtype=float)
    S = w.shape[0]
    R_true = np.broadcast_to(np.asarray(R_true, dtype=float), (T,)).copy()
    k_true = np.broadcast_to(np.asarray(k_true, dtype=float), (T,)).copy()

    C_true = np.zeros(T, dtype=np.int64)
    lam_real = np.zeros(T)
    for t in range(T):
        if t == 0:
            lam = float(lam_init)
        else:
            lo = max(0, t - S)
            lam = float(np.dot(C_true[lo:t][::-1], w[: t - lo]))
        if t < imm_window:
            # immigration floor over the seeding window (default: week 0 only,
            # unchanged legacy behavior). Prevents deterministic extinction
            # when a single early week draws zero at small k (branch item1).
            lam = max(lam, float(lam_init))
        lam_real[t] = lam
        mu = R_true[t] * lam
        k = k_true[t]
        # NB2: n = k, p = k / (k + mu) in numpy's negative_binomial
        C_true[t] = rng.negative_binomial(k, k / (k + mu)) if mu > 0 else 0

    if scale is not None:
        m = C_true.mean()
        factor = float(scale) / m if m > 0 else 0.0
        C_true = np.rint(C_true * factor).astype(np.int64)

    if scenario == "a":
        rho_t = np.ones(T)
        C_obs = C_true.copy()
    elif scenario == "b":
        rho_t = rng.uniform(rho_range[0], rho_range[1], size=T)
        C_obs = rng.binomial(C_true, rho_t).astype(np.int64)
    elif scenario == "c":
        rho_t = np.ones(T)
        direction = -np.log(k_true)
        sd = direction.std()
        dir_t = (direction - direction.mean()) / sd if sd > 0 else np.zeros(T)
        z_t = rng.normal(0.0, 1.0, size=T)
        eps_t = noise_sigma * (dir_t + z_t) / np.sqrt(2.0)
        C_obs = np.rint(C_true * np.exp(eps_t)).astype(np.int64)
    else:
        raise ValueError(f"unknown scenario {scenario!r}")

    return dict(
        C=C_obs,
        C_true=C_true,
        R_true=R_true,
        k_true=k_true,
        lam_real=lam_real,
        rho_t=rho_t,
    )
