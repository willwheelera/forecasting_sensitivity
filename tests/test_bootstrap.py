"""lmpsens.bootstrap: zone-sum conditioning of bus errors and the two-level Bayesian bootstrap weights."""
import numpy as np

from lmpsens import bootstrap as bs


def toy(k=8, Z=3, seed=0):
    rng = np.random.default_rng(seed)
    zone = np.array([0, 0, 0, 1, 1, 2, 2, 2])
    sd = rng.uniform(1, 3, k)
    M = rng.standard_normal((k, k))
    C = M @ M.T + k * np.eye(k)
    d = np.sqrt(np.diag(C))
    return sd, C / d[:, None] / d[None, :], zone


def test_zone_sums_exact():
    sd, R, zone = toy()
    t = np.random.default_rng(1).normal(0, 5, (50, 3))
    x = bs.spread_zone_totals(np.random.default_rng(2), sd, R, zone, t)
    got = np.stack([x[:, zone == z].sum(1) for z in range(3)], 1)
    np.testing.assert_allclose(got, t, atol=1e-10)


def test_unconditional_zone_draws_reproduce_bus_covariance():
    sd, R, zone = toy()
    S = sd[:, None] * R * sd[None, :]
    W = (zone[:, None] == np.arange(3)).astype(float)
    n = 400_000
    rng = np.random.default_rng(3)
    t = rng.standard_normal((n, 3)) @ np.linalg.cholesky(W.T @ S @ W).T
    x = bs.spread_zone_totals(rng, sd, R, zone, t)
    err = np.abs(np.cov(x.T) - S).max() / S.max()
    assert err < 0.01, err


def test_two_level_weights():
    yr = np.repeat([2005, 2006, 2007], [4, 4, 4])
    w = bs.two_level_weights(np.random.default_rng(0), yr, 20000)
    np.testing.assert_allclose(w.sum(1), 1.0, atol=1e-12)
    assert (w >= 0).all()
    # equal days per year: E[w] = 1/12 per day, so E[E_w f] is the plain mean
    se = w.std(0, ddof=1) / np.sqrt(len(w))
    assert np.abs(w.mean(0) - 1 / 12).max() < 4 * se.max()
    f = np.random.default_rng(1).normal(size=12)
    assert abs((w @ f).mean() - f.mean()) < 4 * (w @ f).std() / np.sqrt(len(w))


def test_unequal_years_give_year_balanced_mean():
    yr = np.repeat([0, 1], [2, 6])
    w = bs.two_level_weights(np.random.default_rng(0), yr, 40000)
    expect = np.array([1 / 4, 1 / 4] + [1 / 12] * 6)
    assert np.abs(w.mean(0) - expect).max() < 0.003


def test_predictive_weights():
    yr = np.repeat([0, 1, 2], 4)
    w = bs.predictive_weights(np.random.default_rng(0), yr, 3000)
    np.testing.assert_allclose(w.sum(1), 1.0, atol=1e-12)
    assert ((w > 0).reshape(3000, 3, 4).any(2).sum(1) == 1).all()  # one year per replicate
    assert np.abs(w.mean(0) - 1 / 12).max() < 0.01
