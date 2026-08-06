"""Core model definitions for EpiRadar validation (SPEC.md section 1).

Model: C_t ~ NB2(mu_t, k_t), mu_t = R_t * Lambda_t,
Lambda_t = sum_{s>=1} C_{t-s} w_s  (renewal equation).
NB2 parameterization: mean=mu, var = mu + mu^2/k, aligned with
numpyro.distributions.NegativeBinomial2(mean, concentration=k).
"""

import jax

jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp
import jax.scipy.special as jsp
import numpy as np
from scipy.stats import gamma as gamma_dist


def gi_pmf(mean, sd, max_s):
    """Discretized gamma generation-interval PMF on a weekly grid, s=1..max_s.

    Gamma(mean, sd) in days; weekly bins: s=1 absorbs all mass below 1.5 weeks
    (GI < 1 week folded into s=1, per SPEC), s>=2 gets mass in
    [(s-0.5), (s+0.5)) weeks. Truncated and renormalized to sum to 1.

    Returns np.array of length max_s.
    """
    shape = (mean / sd) ** 2
    scale = sd**2 / mean  # in days
    edges = np.arange(0, max_s + 1) * 7.0 - 3.5  # bin s: [7s-10.5, 7s-3.5)
    edges[0] = 0.0
    cdf = gamma_dist.cdf(edges, a=shape, scale=scale)
    w = np.diff(cdf)
    w = w / w.sum()
    return w


def _conv_lambda(counts, w):
    """Lambda_t = sum_{s=1..S} C_{t-s} w_s for t=0..T-1 (zero history before t=0)."""
    T = counts.shape[0]
    # With C' = [0, C_0, ..., C_{T-1}], full convolution gives
    # convolve(C', w)[t] = sum_m C'[m] w[t-m] = sum_{s=1..S} C[t-s] w_s,
    # i.e. Lambda_t for week t uses only counts strictly before t (zero history).
    padded = jnp.concatenate([jnp.zeros(1, dtype=counts.dtype), counts])
    return jnp.convolve(padded, w, mode="full")[:T]


def _nb2_logpmf(x, mu, k):
    """NB2 log-pmf: mean mu, concentration k; var = mu + mu^2/k."""
    return (
        jsp.gammaln(x + k)
        - jsp.gammaln(k)
        - jsp.gammaln(x + 1.0)
        + k * jnp.log(k / (k + mu))
        + x * jnp.log(mu / (k + mu))
    )


def negbin_loglik(counts, R, k, w):
    """Joint NB2 log-likelihood of the renewal model over T weeks (pure JAX).

    counts: (T,) array; R: scalar or (T,); k: scalar or (T,); w: GI pmf.
    Evaluated only on weeks with Lambda_t > 0 (SPEC section 1).
    Returns a jax scalar. This is the Hessian target for fisher.py.
    """
    counts = jnp.asarray(counts, dtype=jnp.float64)
    lam = _conv_lambda(counts, jnp.asarray(w, dtype=jnp.float64))
    mu = jnp.asarray(R, dtype=jnp.float64) * lam
    kk = jnp.asarray(k, dtype=jnp.float64)
    mask = lam > 0.0
    mu_safe = jnp.where(mask, mu, 1.0)
    ll = _nb2_logpmf(counts, mu_safe, kk)
    return jnp.sum(jnp.where(mask, ll, 0.0))


def _model_body(counts, w, sigma_rw, k_rw):
    import numpyro
    import numpyro.distributions as dist

    counts = jnp.asarray(counts, dtype=jnp.float64)
    w = jnp.asarray(w, dtype=jnp.float64)
    T = counts.shape[0]

    logR = numpyro.sample(
        "logR",
        dist.GaussianRandomWalk(scale=sigma_rw, num_steps=T),
    )
    # Implied prior on the first step: N(0, 0.5) per SPEC section 1.
    numpyro.sample("logR_init", dist.Normal(0.0, 0.5), obs=logR[0])

    if k_rw:
        logk = numpyro.sample(
            "logk",
            dist.GaussianRandomWalk(scale=sigma_rw, num_steps=T),
        )
        numpyro.sample("logk_init", dist.Normal(0.0, 1.5), obs=logk[0])
    else:
        logk0 = numpyro.sample("logk", dist.Normal(0.0, 1.5))
        logk = jnp.full(T, logk0)

    lam = _conv_lambda(counts, w)
    mask = lam > 0.0
    mu = jnp.exp(logR) * lam
    mu_safe = jnp.where(mask, mu, 1.0)
    kconc = jnp.exp(logk)
    with numpyro.handlers.mask(mask=mask):
        numpyro.sample(
            "obs",
            dist.NegativeBinomial2(mean=mu_safe, concentration=kconc),
            obs=counts,
        )


def numpyro_model_M1(counts, w, sigma_rw=0.2):
    """M1: log R_t ~ RW(sigma_rw) with logR_1 ~ N(0,0.5); single log k ~ N(0,1.5)."""
    _model_body(counts, w, sigma_rw, k_rw=False)


def numpyro_model_M3(counts, w, sigma_rw=0.2):
    """M3: log R_t and log k_t both RW(sigma_rw); inits N(0,0.5) / N(0,1.5)."""
    _model_body(counts, w, sigma_rw, k_rw=True)
