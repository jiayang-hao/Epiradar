"""Expected Fisher information for static (log R, log k) via exact Hessians.

For a point (lam_bar, k), simulate n_rep independent T-week datasets with
constant incidence (counts_t ~ NB2(lam_bar * R_const, k) iid; the renewal
feedback is ignored under the constant-incidence approximation), evaluate
the exact Hessian of the joint renewal NB2 log-likelihood at the true
(log R_const, log k) with jax.hessian, and average the negative Hessian over
replicates (vmapped batch).
"""

import numpy as np

import jax

jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp

from .model import negbin_loglik, gi_pmf


def fisher_info_point(lam_bar, k, w=None, T=35, R_const=1.0, n_rep=100, seed=0):
    """Expected 2x2 Fisher information for theta = (log R, log k).

    Returns dict with:
        I          2x2 expected Fisher information matrix
        inv        2x2 inverse (Cramer-Rao covariance bound)
        rho        CR correlation between log R and log k estimators
                   (inv[0,1] / sqrt(inv[0,0]*inv[1,1]))
        cr_sd_logk sqrt(inv[1,1])
        cr_sd_logR sqrt(inv[0,0])
    """
    if w is None:
        w = gi_pmf(5.0, 3.0, 3)
    w = np.asarray(w, dtype=float)

    rng = np.random.default_rng(seed)
    mu = float(lam_bar) * float(R_const)
    counts = rng.negative_binomial(k, k / (k + mu), size=(n_rep, T))

    counts_j = jnp.asarray(counts, dtype=jnp.float64)
    w_j = jnp.asarray(w, dtype=jnp.float64)
    theta0 = jnp.array([np.log(R_const), np.log(k)], dtype=jnp.float64)

    def loglik_theta(theta, c):
        return negbin_loglik(c, jnp.exp(theta[0]), jnp.exp(theta[1]), w_j)

    hess_fn = jax.jit(jax.vmap(jax.hessian(loglik_theta), in_axes=(None, 0)))
    H = hess_fn(theta0, counts_j)  # (n_rep, 2, 2)
    I = -np.asarray(H).mean(axis=0)

    inv = np.linalg.inv(I)
    rho = inv[0, 1] / np.sqrt(inv[0, 0] * inv[1, 1])
    return dict(
        I=I,
        inv=inv,
        rho=float(rho),
        cr_sd_logk=float(np.sqrt(inv[1, 1])),
        cr_sd_logR=float(np.sqrt(inv[0, 0])),
    )
