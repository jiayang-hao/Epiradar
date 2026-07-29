"""EpiRadar test suite — unit, regression, and results-consistency tests.

Run from the repository root:
    pytest                    # fast suite (~1 min), skips slow integration tests
    pytest -m slow            # adds a small live NUTS fit
    pytest tests/test_suite.py -v

Consistency tests pin the committed `results/` files to the schema and bounds
documented in `results/data_dictionary.md`; they fail if a pipeline change
silently drifts the numbers quoted in the manuscript.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))

from epiradar_core import (  # noqa: E402
    EAKFResult,
    eakf_rt,
    renewal_potential,
    serial_interval_pmf,
)
from epiradar_utils import calibrated_interval, summarize_replicates  # noqa: E402

RESULTS = ROOT / "results"


# ------------------------------------------------------------------ helpers
def synthetic_epidemic(T: int = 35, seed: int = 0) -> np.ndarray:
    """Deterministic NB renewal series with known R(t) regimes (T=35 weeks)."""
    rng = np.random.default_rng(seed)
    w = serial_interval_pmf()
    r_true = np.array([1.25] * 10 + [0.90] * 10 + [1.15] * 8 + [0.85] * 7)
    cases = np.zeros(T)
    cases[0] = 100.0
    for t in range(1, T):
        lam = renewal_potential(cases, w)[t]
        mu = max(r_true[t] * lam, 1e-6)
        cases[t] = rng.negative_binomial(5.0, 5.0 / (5.0 + mu))
    return cases


# ------------------------------------------------------------------ unit: PMF
class TestSerialIntervalPMF:
    def test_normalised_and_nonnegative(self):
        w = serial_interval_pmf()
        assert w.sum() == pytest.approx(1.0, abs=1e-12)
        assert np.all(w >= 0)

    def test_length_and_resolution(self):
        assert len(serial_interval_pmf()) == 6
        assert len(serial_interval_pmf(n_steps=4)) == 4

    def test_mean_sensitivity_monotone(self):
        # longer generation interval -> more mass on later lags
        w3, w7 = serial_interval_pmf(3, 1.5), serial_interval_pmf(7, 3.5)
        assert w7[2:].sum() > w3[2:].sum()


# ------------------------------------------------------- unit: renewal Λ_t
class TestRenewalPotential:
    def test_manual_convolution(self):
        w = np.array([0.5, 0.25, 0.25])
        cases = np.array([10.0, 20.0, 40.0, 80.0])
        lam = renewal_potential(cases, w)
        assert lam[0] == 0.0
        assert lam[1] == pytest.approx(10.0 * 0.5)
        assert lam[2] == pytest.approx(20.0 * 0.5 + 10.0 * 0.25)
        assert lam[3] == pytest.approx(40.0 * 0.5 + 20.0 * 0.25 + 10.0 * 0.25)

    def test_zero_cases_give_zero_lambda(self):
        lam = renewal_potential(np.zeros(10), serial_interval_pmf())
        assert np.all(lam == 0.0)


# ------------------------------------------------------------- unit: EAKF
class TestEAKF:
    def test_smoke_fit_shape_and_finiteness(self):
        cases = synthetic_epidemic()
        res = eakf_rt(cases, serial_interval_pmf(), n_ens=100, seed=1)
        assert isinstance(res, EAKFResult)
        assert len(res.r_mean) == len(cases)
        informative = np.isfinite(res.r_mean)
        assert informative.sum() >= len(cases) - 5  # only early Λ=0 weeks may be NaN
        assert np.all(res.r_mean[informative] > 0)
        assert np.all(res.r_mean[informative] < 20)

    def test_interval_ordering(self):
        cases = synthetic_epidemic()
        res = eakf_rt(cases, serial_interval_pmf(), n_ens=100, seed=1)
        ok = np.isfinite(res.r_mean)
        assert np.all(res.r_lower[ok] <= res.r_mean[ok])
        assert np.all(res.r_mean[ok] <= res.r_upper[ok])

    def test_seed_reproducibility(self):
        cases = synthetic_epidemic()
        a = eakf_rt(cases, serial_interval_pmf(), n_ens=100, seed=7)
        b = eakf_rt(cases, serial_interval_pmf(), n_ens=100, seed=7)
        np.testing.assert_allclose(a.r_mean, b.r_mean, equal_nan=True)


# ------------------------------------------- unit: interval calibration utils
class TestCalibratedInterval:
    def test_widening_math(self):
        lo, hi = np.array([0.5]), np.array([1.5])
        nlo, nhi = calibrated_interval(lo, hi, empirical_coverage=0.5, target_coverage=1.0)
        # scale = 1.0/0.5 = 2 -> half-width doubles about mid 1.0
        assert nlo[0] == pytest.approx(0.0)
        assert nhi[0] == pytest.approx(2.0)

    def test_zero_coverage_passthrough(self):
        lo, hi = np.array([0.5]), np.array([1.5])
        nlo, nhi = calibrated_interval(lo, hi, empirical_coverage=0.0)
        assert nlo[0] == lo[0] and nhi[0] == hi[0]

    def test_midpoint_preserved(self):
        lo, hi = np.array([0.2, 1.0]), np.array([0.8, 3.0])
        nlo, nhi = calibrated_interval(lo, hi, empirical_coverage=0.64)
        np.testing.assert_allclose((nlo + nhi) / 2, (lo + hi) / 2)


class TestSummarizeReplicates:
    def test_median_iqr_columns(self):
        df = pd.DataFrame({
            "scenario": ["a"] * 4 + ["b"] * 4,
            "logk_rmse": [1.0, 2.0, 3.0, 4.0, 0.1, 0.2, 0.3, 0.4],
        })
        out = summarize_replicates(df, ["logk_rmse"])
        assert list(out["scenario"]) == ["a", "b"]
        assert out.loc[out.scenario == "a", "logk_rmse_median"].iloc[0] == pytest.approx(2.5)
        assert out.loc[out.scenario == "a", "n"].iloc[0] == 4
        assert out["logk_rmse_iqr"].str.startswith("[").all()


# --------------------------------------- consistency: committed results files
class TestResultsConsistency:
    """Pin the manuscript's authoritative numbers (docs/EpiRadar_v5_paper.md v5.2)."""

    REQUIRED = [
        "simulation_summary.csv", "simstudy_d.csv", "benchmark_timing.csv",
        "sensitivity_extended.csv", "kt_rt_jpn.csv", "tai_summary.csv",
        "fisher_info.json", "kfold_comparison.json",
    ]

    @pytest.mark.parametrize("fname", REQUIRED)
    def test_required_files_exist(self, fname):
        assert (RESULTS / fname).is_file(), f"missing authoritative output: {fname}"

    def test_simulation_summary_schema_and_bounds(self):
        df = pd.read_csv(RESULTS / "simulation_summary.csv")
        assert set(df["scenario"]) == {"a", "b", "c", "d"}
        for col in ["k_ci95_coverage_median", "r_ci95_coverage_median"]:
            assert df[col].between(0, 1).all()
        # informative scenarios: log-k RMSE within the ≈2x multiplicative claim
        informative = df[df.scenario.isin(list("abc"))]
        assert informative["logk_rmse_median"].between(0.3, 1.2).all()

    def test_scenario_d_is_boundary_not_success(self):
        d = pd.read_csv(RESULTS / "simstudy_d.csv")
        assert d["zero_frac"].median() >= 0.85, "scenario d must stay a sparse-reporting regime"
        assert (d["zero_frac"] >= 0.8).mean() >= 0.8, "≥80% of d replicates should have ≥80% zero weeks"
        assert d["logk_rmse"].isna().any(), "at least one unidentifiable replicate is kept, not excluded"

    def test_all_simstudy_converged(self):
        for f in RESULTS.glob("simstudy_*.csv"):
            df = pd.read_csv(f)
            assert (df["rhat_max"] <= 1.01).all(), f"Rhat regression in {f.name}"
            assert (df["ess_min"] >= 400).all(), f"ESS regression in {f.name}"

    def test_kfold_favors_time_varying_k(self):
        kf = json.loads((RESULTS / "kfold_comparison.json").read_text())
        diff = kf["M3_tv_k"]["elpd"] - kf["M1_fixed_k"]["elpd"]
        assert diff > 0, "blocked K-fold no longer favors time-varying k — manuscript claim broken"

    def test_fisher_near_orthogonality(self):
        fi = json.loads((RESULTS / "fisher_info.json").read_text())
        assert abs(fi["logR_logk_correlation"]) < 0.1
        assert 0.1 < fi["sd_logk_marginal"] < 0.5

    def test_benchmark_speedup_order_of_magnitude(self):
        bt = pd.read_csv(RESULTS / "benchmark_timing.csv")
        jpn = bt[bt.data.str.contains("Japan")]
        eakf = jpn.loc[jpn.method == "EAKF", "seconds"].iloc[0]
        nuts = jpn.loc[jpn.method == "NUTS M3", "seconds"].iloc[0]
        assert nuts / eakf > 100, "EAKF speedup claim (~3100x) degraded by >30x"

    def test_smoothing_biases_k_upward(self):
        se = pd.read_csv(RESULTS / "sensitivity_extended.csv").set_index("config")
        raw, smooth = se.loc["D7_raw_daily", "k_median_mean"], se.loc["D7_smoothed_7d", "k_median_mean"]
        assert smooth > 10 * raw, "raw-vs-smoothed k discrepancy claim broken"

    def test_japan_kt_range_matches_paper(self):
        kt = pd.read_csv(RESULTS / "kt_rt_jpn.csv")
        assert 0.1 < kt["k_median"].min() < 0.3   # paper: 0.22
        assert 2.5 < kt["k_median"].max() < 4.0   # paper: 3.31
        assert kt["r_median"].between(0.5, 1.3).all()

    def test_fisher_grid_near_orthogonality(self):
        """v5.6 Figure S4 claims: |rho| < 0.05 everywhere; CR SD(log k) ~0.19-0.25."""
        g = pd.read_csv(RESULTS / "fisher_grid.csv")
        assert len(g) == 30, "grid should be 6 incidence x 5 k points"
        assert g["logR_logk_correlation"].abs().max() < 0.05
        assert g["sd_logk_marginal"].between(0.15, 0.30).all()

    def test_ho_baseline_comparison(self):
        """v5.6 Supp S1: calibration factor ~1.4-1.5; gate suppresses only few weeks."""
        hb = pd.read_csv(RESULTS / "ho_baseline_comparison.csv")
        full = hb[hb.configuration.str.contains("EpiRadar full")].iloc[0]
        assert 1.3 < full["calibration_factor"] < 1.6
        assert full["weeks_gate_suppressed"] <= 6
        assert full["weeks_total"] == 35


# ------------------------------------------------- slow: live NUTS integration
@pytest.mark.slow
class TestNUTSIntegration:
    def test_small_fit_converges(self):
        import arviz as az

        from epiradar_core import run_nuts

        cases = synthetic_epidemic(T=20)
        _, idata = run_nuts(cases, serial_interval_pmf(), time_varying_k=True,
                            n_warmup=300, n_samples=300, n_chains=2, seed=3)
        summ = az.summary(idata)
        assert summ["r_hat"].max() < 1.1
        assert summ["ess_bulk"].min() > 50
