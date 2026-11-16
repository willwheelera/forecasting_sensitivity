import numpy as np

from experiments.nyiso_families import fit, skewt_ppf
from experiments.nyiso_skew_years import daily, influence, se_factor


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


def test_boot_refit_matches_sandwich_iid():
    """Interior iid case: the 1-day bootstrap se agrees with the sandwich se (itself checked against Monte Carlo)."""
    from experiments.nyiso_skew_years import boot_refit
    rng = np.random.default_rng(5)
    n = 4800
    x = skewt_ppf(rng.uniform(size=n), 0.0, 1.0, 7.0, 0.04)
    day = np.arange(n) // 24
    par, _ = fit("skewt", x)
    D, _ = daily(influence(x, par), day)
    sw = np.sqrt(((D - D.mean(0)) ** 2).sum(0))[[3, 4]]
    bs = boot_refit(x, day, par, 150, np.random.default_rng(6))
    np.testing.assert_allclose(bs, sw, rtol=0.25)


def test_boot_refit_leaves_gaussian_boundary():
    """Gaussian data: the MLE sits at the boundary (nu -> inf); the bootstrap must not stay stuck at the MLE."""
    from experiments.nyiso_skew_years import boot_refit
    rng = np.random.default_rng(7)
    x = rng.standard_normal(2400)
    par, _ = fit("skewt", x)
    bs = boot_refit(x, np.arange(2400) // 24, par, 40, np.random.default_rng(8))
    assert bs[1] > 0.002   # sd of 1/nu over replicates: ~0.005 here, ~1e-5 when stuck at the MLE
