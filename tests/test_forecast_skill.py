"""experiments/forecast_skill: grouped R^2 / correlation against direct formulas, and forecast_gas.filter_ll(paths=True)
returning the predictive mean and sd that give its log density."""

import numpy as np

from experiments import forecast_gas as fg
from experiments import forecast_skill as fs
from lmpsens import scoring


def test_grouped_r2_corr_single_group_matches_direct_formula():
    rng = np.random.default_rng(1)
    real = rng.normal(size=200)
    pred = 0.6 * real + rng.normal(scale=0.5, size=200) + 3.0
    r2, corr = fs.grouped_r2_corr(real, pred, np.zeros(200, int))
    assert np.isclose(r2, 1 - np.var(real - pred) / np.var(real), rtol=1e-12)
    assert np.isclose(corr, np.corrcoef(real, pred)[0, 1], rtol=1e-12)


def test_grouped_r2_corr_ignores_group_offsets_and_pools_sums():
    """Adding a different constant per group to real and pred changes nothing; pooled corr = sum cov / sqrt(sum var sum var)."""
    rng = np.random.default_rng(2)
    g = np.repeat([0, 1, 2], 50)
    real = rng.normal(size=150) * np.repeat([1.0, 3.0, 0.5], 50)
    pred = 0.5 * real + rng.normal(size=150)
    r2, corr = fs.grouped_r2_corr(real, pred, g)
    r2s, corrs = fs.grouped_r2_corr(real + 10.0 * g, pred - 7.0 * g, g)
    assert np.isclose(r2, r2s) and np.isclose(corr, corrs)
    dr = np.concatenate([real[g == k] - real[g == k].mean() for k in range(3)])
    dp = np.concatenate([pred[g == k] - pred[g == k].mean() for k in range(3)])
    assert np.isclose(r2, 1 - np.sum((dr - dp) ** 2) / np.sum(dr ** 2))
    assert np.isclose(corr, np.sum(dr * dp) / np.sqrt(np.sum(dr ** 2) * np.sum(dp ** 2)))


def test_grouped_r2_corr_zero_prediction():
    r2, corr = fs.grouped_r2_corr(np.arange(10.0), np.zeros(10), np.zeros(10, int))
    assert r2 == 0.0 and np.isnan(corr)


def test_filter_paths_give_the_scored_law():
    rng = np.random.default_rng(5)
    nd, Z = 40, 2
    day = np.repeat(np.arange(nd), Z)
    sd0 = np.full(nd * Z, 30.0)
    x = 20.0 + rng.normal(size=nd * Z) * sd0
    d = dict(day=day, zi=np.tile(np.arange(Z), nd), x=x, sd0=sd0, b=np.full(nd * Z, 0.1), u=np.full(nd * Z, 0.1))
    th = np.array([0.8, 0.2, 0.7, 0.1])
    tot, ll, mu, sd = fg.filter_ll(th, d, nd - 1, True, n_zones=Z, paths=True)
    tot0, ll0 = fg.filter_ll(th, d, nd - 1, True, n_zones=Z, full=True)
    np.testing.assert_array_equal(ll, ll0)
    assert tot == tot0
    np.testing.assert_allclose(scoring.t_logpdf(x, mu, sd, d["u"]), ll, rtol=0, atol=1e-13)
    assert np.allclose(mu[:2 * Z], sd0[:2 * Z] * 0.1) and np.allclose(sd[:2 * Z], 30.0)   # state 0 for the first two days
    assert not np.allclose(mu, sd0 * 0.1)


def test_mse_split_adds_up_to_mse():
    rng = np.random.default_rng(6)
    zi = np.repeat([0, 1, 0, 1], [30, 20, 25, 24])
    g = np.repeat([0, 1, 2, 3], [30, 20, 25, 24])
    e = rng.normal(size=len(zi)) + 3.0 * zi + g
    parts = fs.mse_split(e, zi, g)
    assert np.isclose(parts.sum(), np.mean(e ** 2), rtol=1e-12)
    assert np.isclose(parts[0], np.mean([e[zi == 0].mean() ** 2] * 55 + [e[zi == 1].mean() ** 2] * 44))


def test_year_metrics_synthetic():
    """True daily bias as mu gives bias R^2 ~ 1; the true Student-t law gives cover90 ~ 0.9; short days are dropped
    (they carry huge misses with mu = 0, which would wreck R^2 if kept)."""
    rng = np.random.default_rng(7)
    Z, D, H, u = 2, 60, 24, 0.1
    zi = np.repeat(np.tile(np.arange(Z), D), H)
    day = np.repeat(np.repeat(np.arange(D), Z), H)
    b = rng.normal(0, 50, Z * D)
    mu = np.repeat(b, H)
    sd = np.full(len(mu), 10.0)
    x = mu + sd * rng.standard_t(1 / u, len(mu)) * np.sqrt((1 / u - 2) / (1 / u))
    short = (day >= D - 3) & (np.tile(np.arange(H), Z * D) >= fs.MIN_HOURS - 5)   # last 3 days: keep only 15 hours
    keep = ~short
    x, mu = np.where(day >= D - 3, 1e4 + x, x)[keep], np.where(day >= D - 3, 0.0, mu)[keep]
    m, dd = fs.year_metrics(x, zi[keep], day[keep], mu, sd[keep], np.full(keep.sum(), u))
    assert m["bias_r2"] > 0.99 and m["bias_corr"] > 0.99
    assert abs(m["cover90"] - 0.9) < 0.03
    assert len(dd) == Z * D and (dd.n_hours < fs.MIN_HOURS).sum() == Z * 3
    assert np.isclose(m["mse_zoneyear"] + m["mse_day"] + m["mse_within"], m["mse"])
