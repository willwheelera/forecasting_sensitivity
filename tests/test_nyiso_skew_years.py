import numpy as np
import pytest

from experiments.families import fit, skewt_ppf
from experiments.skew_years import daily, influence, se_factor


@pytest.mark.slow
def test_sandwich_se_matches_monte_carlo():
    """iid SkewT samples: the influence-based se of g and 1/nu matches the sd of the MLE over replications."""
    rng = np.random.default_rng(3)
    n, R = 4000, 60
    est, se = [], []
    for _ in range(R):
        x = skewt_ppf(rng.uniform(size=n), 0.0, 1.0, 7.0, 0.04)
        par, _ = fit("skewt", x)
        D, _ = daily(influence(x, par), np.arange(n) // 24)
        est.append([par["g"], 1 / par["nu"]])
        se.append(np.sqrt(((D - D.mean(0)) ** 2).sum(0))[[3, 4]])
    sd_mc = np.std(est, axis=0, ddof=1)
    se_rms = np.sqrt(np.mean(np.square(se), axis=0))
    # sd of a sd from R = 60 replications is about 9%; allow 25%
    np.testing.assert_allclose(se_rms, sd_mc, rtol=0.25)
    assert np.all(np.abs(np.mean(est, axis=0) - [0.04, 1 / 7]) < 3 * sd_mc / np.sqrt(R) + 0.005)


def test_influence_sums_to_zero_at_mle():
    rng = np.random.default_rng(4)
    x = skewt_ppf(rng.uniform(size=3000), 0.1, 1.2, 8.0, -0.03)
    par, _ = fit("skewt", x)
    psi = influence(x, par)
    assert np.all(np.abs(psi.sum(0)) < 1e-3 * np.sqrt((psi**2).sum(0)) * 10)


def test_se_factor_ar1():
    """AR(1) r_k = phi^k: f(n) -> (1 + phi) / (1 - phi) for large n; factor at r = 0 is n / (n - 1)."""
    phi = 0.5
    r = phi ** np.arange(1, 60)
    assert abs(se_factor(r, 59, 10_000) - 3.0) < 0.01
    assert abs(se_factor(np.zeros(5), 5, 100) - 100 / 99) < 1e-12


@pytest.mark.slow
def test_boot_refit_matches_sandwich_iid():
    """Interior iid case: the 1-day bootstrap se agrees with the sandwich se (itself checked against Monte Carlo)."""
    from experiments.skew_years import boot_refit
    rng = np.random.default_rng(5)
    n = 4800
    x = skewt_ppf(rng.uniform(size=n), 0.0, 1.0, 7.0, 0.04)
    day = np.arange(n) // 24
    par, _ = fit("skewt", x)
    D, _ = daily(influence(x, par), day)
    sw = np.sqrt(((D - D.mean(0)) ** 2).sum(0))[[3, 4]]
    bs = boot_refit(x, day, par, 150, np.random.default_rng(6))
    np.testing.assert_allclose(bs, sw, rtol=0.25)


@pytest.mark.slow
def test_boot_refit_leaves_gaussian_boundary():
    """Gaussian data: the MLE sits at the boundary (nu -> inf); the bootstrap must not stay stuck at the MLE."""
    from experiments.skew_years import boot_refit
    rng = np.random.default_rng(7)
    x = rng.standard_normal(2400)
    par, _ = fit("skewt", x)
    bs = boot_refit(x, np.arange(2400) // 24, par, 40, np.random.default_rng(8))
    assert bs[1] > 0.002   # sd of 1/nu over replicates: ~0.005 here, ~1e-5 when stuck at the MLE



def test_influence_near_shape_boundary():
    """Capped steps keep the Hessian stable (h vs h/2) at gap 2/nu - |g| = 1e-3; within BOUNDARY_GAP of the edge the
    influence is nan (left out of the pooled ACF), not a meaningless Hessian or a ValueError from a step across it."""
    from lmpsens.distributions import SkewT
    x = SkewT(0, 1, 10.0, 0.15).sample(500, np.random.default_rng(0))
    par = dict(mu=0.0, sigma=1.0, nu=10.0, g=0.2 - 1e-3)
    psi, psi2 = influence(x, par), influence(x, par, step=0.5)
    assert np.isfinite(psi).all()
    np.testing.assert_allclose(psi, psi2, rtol=2e-3, atol=1e-5 * np.abs(psi).max())  # uncapped near the edge: factor 2-4
    for g in [0.2 - 2e-6, -(0.2 - 2e-6)]:
        assert np.isnan(influence(x, dict(par, g=g))).all()


def test_influence_near_variance_edge():
    """At the variance edge min(a, b) -> 1 (vdist = 1/2 - 1/nu - |g|/2 -> 0) the steps are capped so H is stable
    (h vs h/2) at vdist 1e-3 although gap = 2/nu - |g| is ~0.5; at min(a, b) = 1 + 2e-6, as in the pinned NYISO
    cells, psi is nan, not the silent all-nan of a step across a or b = 1."""
    import pytest
    from lmpsens.distributions import SkewT
    from experiments.skew_years import edge_distances
    x = SkewT(0, 1, 3.0, -0.2).sample(500, np.random.default_rng(0))
    nu = 2.64
    par = dict(mu=0.0, sigma=1.0, nu=nu, g=-2 * (0.5 - 1 / nu - 1e-3))
    np.testing.assert_allclose(edge_distances(nu, par["g"])[1], 1e-3)
    psi, psi2 = influence(x, par), influence(x, par, step=0.5)
    assert np.isfinite(psi).all()
    np.testing.assert_allclose(psi, psi2, rtol=2e-3, atol=1e-5 * np.abs(psi).max())
    for nu, g in [(nu, -2 * (0.5 / 1.000002 - 1 / nu)), (2 * 1.000002, 0.0)]:  # min(a, b) = 1 + 2e-6
        uL, uR = 1 / nu - g / 2, 1 / nu + g / 2
        np.testing.assert_allclose(min(0.5 / uL, 0.5 / uR), 1 + 2e-6, rtol=1e-12)
        assert np.isnan(influence(x, dict(par, nu=nu, g=g))).all()
    with pytest.raises(ValueError):
        influence(x, par, step=21.0)


def test_acf_tau_nbar_counts_finite_cells(monkeypatch):
    """nbar (mean days per season cell and zone) is the plain mean cell length without nan cells, and leaves out a
    (cell, zone) whose influence is all nan."""
    import pandas as pd
    import experiments.skew_years as sy
    got = []
    monkeypatch.setattr(sy, "tau_int", lambda r, nbar: (got.append(nbar), (1.0, 1, r, None, None))[1])
    rng = np.random.default_rng(0)
    lens, start, infl = [90, 92, 91], 0, {}
    for y, n in enumerate(lens):
        for z in sy.ZONES:
            infl[("season", "winter", 2010 + y, z)] = (rng.normal(size=(n, 5)), np.arange(start, start + n))
        start += n + 200
    sy.acf_tau(infl, pd.Timestamp("2010-01-01"), 3)
    assert got[-1] == np.mean(lens)
    k = ("season", "winter", 2010, sy.ZONES[0])
    infl[k] = (np.full((90, 5), np.nan), infl[k][1])
    sy.acf_tau(infl, pd.Timestamp("2010-01-01"), 3)
    Z = len(sy.ZONES)
    assert np.isclose(got[-1], (sum(lens) * Z - 90) / (3 * Z - 1))
