"""Unit tests for epiradar_core (SPEC section 2 test requirements)."""

import numpy as np
import pandas as pd
import pytest
from scipy.stats import nbinom

from epiradar_core.model import gi_pmf, negbin_loglik, _conv_lambda
from epiradar_core.scoring import weighted_interval_score, interval_coverage, ALPHAS
from epiradar_core.simulate import simulate_outbreak

import jax.numpy as jnp


# ---------------------------------------------------------------- WIS fixture
# Hand-computed fixture: symmetric three-point distribution on {-1, 0, 1}
# with probabilities {0.25, 0.5, 0.25}. Quantile function (inverted CDF):
#   q(tau) = -1 for tau <= 0.25, 0 for 0.25 < tau <= 0.75, 1 for tau > 0.75.
# For the 11 WIS alphas {0.02,...,0.50}:
#   alpha <  0.50: interval [q(a/2), q(1-a/2)] = [-1, 1]      width 2
#   alpha =  0.50: interval [-1, 0]                           width 1
#   median = 0
# Normalizer Z = 0.5 + sum(alpha/2) = 0.5 + 2.77/2 = 1.885.
# With y = 0 (always inside): under = over = 0,
#   WIS = dispersion = [sum_{a<0.5} (a/2)*2 + 0.25*1] / Z
#        = [sum_{a<0.5} a + 0.25] / 1.885 = (2.27 + 0.25) / 1.885 = 2.52/1.885.
# With y = 1.5: dispersion unchanged;
#   over = [0.5*1.5 + sum_a (1.5 - u_a)] / Z
#        = [0.75 + 10*0.5 + 1.5] / 1.885 = 7.25/1.885.

def _three_point_qdf():
    taus = sorted(set([0.5] + [a / 2 for a in ALPHAS] + [1 - a / 2 for a in ALPHAS]))
    vals = []
    for tau in taus:
        if tau <= 0.25 + 1e-12:
            vals.append(-1.0)
        elif tau <= 0.75 + 1e-12:
            vals.append(0.0)
        else:
            vals.append(1.0)
    return pd.DataFrame({"quantile": taus, "value": vals})


def test_wis_handcheck_three_point_inside():
    res = weighted_interval_score(_three_point_qdf(), y=0.0)
    assert res["wis"] == pytest.approx(2.52 / 1.885, rel=1e-10)
    assert res["dispersion"] == pytest.approx(2.52 / 1.885, rel=1e-10)
    assert res["under"] == pytest.approx(0.0, abs=1e-12)
    assert res["over"] == pytest.approx(0.0, abs=1e-12)


def test_wis_handcheck_three_point_above():
    res = weighted_interval_score(_three_point_qdf(), y=1.5)
    assert res["dispersion"] == pytest.approx(2.52 / 1.885, rel=1e-10)
    assert res["under"] == pytest.approx(0.0, abs=1e-12)
    assert res["over"] == pytest.approx(7.25 / 1.885, rel=1e-10)
    assert res["wis"] == pytest.approx(res["dispersion"] + res["over"], rel=1e-12)


def test_interval_coverage():
    qdf = _three_point_qdf()
    assert interval_coverage(qdf, 0.0, 0.95) == 1.0
    assert interval_coverage(qdf, 2.0, 0.95) == 0.0
    assert interval_coverage(qdf, -1.0, 0.50) == 1.0


# ------------------------------------------------------------- NB2 vs scipy
def test_negbin_loglik_matches_scipy():
    rng = np.random.default_rng(42)
    T = 12
    counts = rng.negative_binomial(1.0, 0.5, size=T).astype(float) + 5.0
    w = gi_pmf(5.0, 3.0, 3)
    R = np.linspace(0.8, 1.3, T)
    k = 0.7

    ll = float(negbin_loglik(counts, R, k, w))

    # scipy reference: NB2(n=k, p=k/(k+mu)), only Lambda_t > 0 weeks
    lam = np.asarray(_conv_lambda(jnp.asarray(counts), jnp.asarray(w)))
    mu = R * lam
    mask = lam > 0
    ll_ref = nbinom.logpmf(counts[mask], k, k / (k + mu[mask])).sum()
    assert ll == pytest.approx(ll_ref, rel=1e-10)


def test_negbin_loglik_time_varying_k():
    counts = np.arange(1, 9, dtype=float) * 3.0
    w = gi_pmf(5.0, 3.0, 3)
    R = 1.1
    k = np.linspace(0.3, 2.0, 8)
    ll = float(negbin_loglik(counts, R, k, w))
    lam = np.asarray(_conv_lambda(jnp.asarray(counts), jnp.asarray(w)))
    mask = lam > 0
    mu = R * lam[mask]
    ll_ref = nbinom.logpmf(counts[mask], k[mask], k[mask] / (k[mask] + mu)).sum()
    assert ll == pytest.approx(ll_ref, rel=1e-10)


def test_gi_pmf():
    w = gi_pmf(5.0, 3.0, 3)
    assert w.shape == (3,)
    assert w.sum() == pytest.approx(1.0, rel=1e-12)
    assert np.all(w > 0)


# ------------------------------------------------------ simulate reproducible
def test_simulate_reproducible():
    w = gi_pmf(5.0, 3.0, 3)
    a = simulate_outbreak(seed=7, T=20, R_true=1.1, k_true=0.5, w=w,
                          lam_init=10, scenario="b")
    b = simulate_outbreak(seed=7, T=20, R_true=1.1, k_true=0.5, w=w,
                          lam_init=10, scenario="b")
    for key in ("C", "C_true", "R_true", "k_true", "lam_real", "rho_t"):
        np.testing.assert_array_equal(a[key], b[key])


def test_simulate_scenario_b_thinning():
    w = gi_pmf(5.0, 3.0, 3)
    out = simulate_outbreak(seed=3, T=30, R_true=1.2, k_true=0.5, w=w,
                            lam_init=20, scenario="b")
    assert np.all(out["C"] <= out["C_true"])
    assert np.all(out["rho_t"] >= 0.5) and np.all(out["rho_t"] <= 0.9)


def test_simulate_scenario_c_noise_correlation():
    w = gi_pmf(5.0, 3.0, 3)
    k_true = np.concatenate([np.full(12, 0.5), np.full(12, 1.0)])
    out = simulate_outbreak(seed=0, T=24, R_true=1.2, k_true=k_true, w=w,
                            lam_init=100, scenario="c", scale=5000.0)
    ratio = np.log(np.maximum(out["C"], 0.5) / np.maximum(out["C_true"], 0.5))
    # eps_t correlated with -log k_t: corr(eps, -log k) should be positive
    corr = np.corrcoef(ratio, -np.log(k_true))[0, 1]
    assert corr > 0.0


def test_simulate_scale_hits_target():
    w = gi_pmf(5.0, 3.0, 3)
    out = simulate_outbreak(seed=5, T=30, R_true=1.1, k_true=0.5, w=w,
                            lam_init=20, scenario="a", scale=5000.0)
    assert out["C_true"].mean() == pytest.approx(5000.0, rel=0.05)
