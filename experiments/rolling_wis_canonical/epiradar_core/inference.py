"""Inference: NUTS (numpyro) and EAKF on log R_t (Anderson 2001)."""

import time

import numpy as np

import jax

jax.config.update("jax_enable_x64", True)

import numpyro

numpyro.set_host_device_count(2)

from numpyro.infer import MCMC, NUTS
from jax.scipy.special import gammaln

from .model import numpyro_model_M1, numpyro_model_M3

SIGMA_RW = 0.2


def fit_nuts(counts, w, model="M3", num_warmup=1000, num_samples=1000, chains=4,
             seed=0):
    """Fit M1 or M3 with NUTS; returns arviz.InferenceData.

    Uses chain_method="parallel" (numpyro.set_host_device_count(2)); with
    chains=4 this runs two sequential groups of 2 parallel chains (2x2).
    Default NUTS settings (diagonal mass matrix, dense_mass=False) are kept.
    """
    import arviz as az

    fn = {"M1": numpyro_model_M1, "M3": numpyro_model_M3}[model]
    kernel = NUTS(fn)
    mcmc = MCMC(
        kernel,
        num_warmup=num_warmup,
        num_samples=num_samples,
        num_chains=chains,
        chain_method="parallel",
        progress_bar=False,
    )
    mcmc.run(jax.random.PRNGKey(seed), counts=np.asarray(counts, dtype=float),
             w=np.asarray(w, dtype=float))
    return az.from_numpyro(mcmc)


def fit_eakf_R(counts, w, k_fixed, ensemble=300, seed=0):
    """Ensemble adjustment Kalman filter (Anderson 2001) on log R_t only.

    k is fixed (scalar or length-T). State: x_t = log R_t with random-walk
    dynamics x_t = x_{t-1} + N(0, sigma_rw^2). Weeks with Lambda_t = 0 are
    propagated without an update.

    Update step: the prior ensemble (Gaussian by construction) has mean m and
    variance v. The scalar posterior
        p(x | C_t) prop.to N(x; m, v) * NB2(C_t; mu = e^x Lambda_t, k)
    is computed by quadrature on a grid over m +/- 8*sqrt(v); its mean mp and
    variance vp define the deterministic EAKF adjustment
        x_i <- mp + sqrt(vp / v) * (x_i - m).
    Observation variance uses the NB2 variance evaluated at the ensemble mean,
    vo = mu_bar + mu_bar^2 / k.

    Simplified Miyoshi adaptive inflation: after adjustment, the spread is
    inflated by lambda_t = clip(sqrt(d^2 / pred_var), 0.9, 1.3), where
    d = C_t - mu_bar is the innovation at the prior mean and
    pred_var = vo + mu_bar^2 * v (delta-method forecast variance of C_t);
    applied as x_i <- mp + lambda_t * (x_i - mp). This is a deliberately
    simple scalar approximation of Miyoshi's adaptive inflation.

    Returns dict(R_mean, R_lo, R_hi, runtime): posterior mean and 2.5/97.5%
    ensemble percentiles of R_t (exp of state), and wall-clock seconds.
    """
    counts = np.asarray(counts, dtype=float)
    w = np.asarray(w, dtype=float)
    k_arr = np.broadcast_to(np.asarray(k_fixed, dtype=float), counts.shape)
    rng = np.random.default_rng(seed)
    T = counts.shape[0]
    S = w.shape[0]
    E = ensemble

    t0 = time.perf_counter()
    X = rng.normal(0.0, 0.5, size=E)  # log R_1 ~ N(0, 0.5)
    Xs = np.zeros((T, E))
    for t in range(T):
        if t > 0:
            X = X + rng.normal(0.0, SIGMA_RW, size=E)
        lo = max(0, t - S)
        lam = float(np.dot(counts[lo:t][::-1], w[: t - lo])) if t > 0 else 0.0
        if lam > 0.0:
            m, v = float(X.mean()), float(X.var())
            v = max(v, 1e-12)
            sd = np.sqrt(v)
            # quadrature grid for the scalar posterior
            grid = np.linspace(m - 8 * sd, m + 8 * sd, 801)
            logprior = -0.5 * ((grid - m) / sd) ** 2
            mu_g = np.exp(grid) * lam
            kg = k_arr[t]
            loglik = (
                gammaln(counts[t] + kg)
                - gammaln(kg)
                - gammaln(counts[t] + 1.0)
                + kg * np.log(kg / (kg + mu_g))
                + counts[t] * np.log(mu_g / (kg + mu_g))
            )
            logpost = logprior + np.asarray(loglik)
            logpost -= logpost.max()
            post = np.exp(logpost)
            post /= post.sum()
            mp = float(np.sum(post * grid))
            vp = max(float(np.sum(post * (grid - mp) ** 2)), 1e-12)
            # EAKF deterministic adjustment
            X = mp + np.sqrt(vp / v) * (X - m)
            # simplified adaptive inflation (NB2 obs var at ensemble mean)
            mu_bar = np.exp(m) * lam
            vo = mu_bar + mu_bar**2 / kg
            d = counts[t] - mu_bar
            pred_var = vo + mu_bar**2 * v
            lam_infl = np.clip(np.sqrt(max(d * d, 1e-12) / pred_var), 0.9, 1.3)
            X = mp + lam_infl * (X - mp)
        Xs[t] = X
    runtime = time.perf_counter() - t0

    R = np.exp(Xs)
    return dict(
        R_mean=R.mean(axis=1),
        R_lo=np.percentile(R, 2.5, axis=1),
        R_hi=np.percentile(R, 97.5, axis=1),
        runtime=runtime,
    )
