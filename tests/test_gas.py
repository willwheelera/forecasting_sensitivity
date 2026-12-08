import numpy as np

from lmpsens import gas, scoring


def test_t_scores_match_finite_differences():
    rng = np.random.default_rng(7)
    x, mu, ls, u = rng.normal(size=200) * 2, rng.normal(size=200) * 0.3, rng.normal(size=200) * 0.3, rng.uniform(0.02, 0.4, 200)
    f = lambda m, l: scoring.t_logpdf(x, m, np.exp(l), u)
    h = 1e-5
    d_mu = (f(mu + h, ls) - f(mu - h, ls)) / (2 * h)
    d_ls = (f(mu, ls + h) - f(mu, ls - h)) / (2 * h)
    sd = np.exp(ls)
    sc_y, sc_ls, _, _ = gas.t_scores((x - mu) / sd, u)
    np.testing.assert_allclose(sc_y / sd, d_mu, rtol=1e-6, atol=1e-8)
    np.testing.assert_allclose(sc_ls, d_ls, rtol=1e-6, atol=1e-8)


def test_fisher_information_is_expected_squared_score():
    from scipy import stats
    u = 0.2
    nu = 1 / u
    y = stats.t.rvs(nu, size=2_000_000, random_state=np.random.default_rng(3)) * np.sqrt((nu - 2) / nu)
    sc_y, sc_ls, iy, il = gas.t_scores(y, np.full_like(y, u))
    np.testing.assert_allclose(np.mean(sc_y ** 2), iy[0], rtol=0.02)
    np.testing.assert_allclose(np.mean(sc_ls ** 2), il[0], rtol=0.02)


def test_filter_alpha_zero_reproduces_baseline():
    """With alpha = 0 the GAS state stays 0, so the filter's per-hour log density equals the baseline t density, for any
    baseline columns swapped in by with_baseline."""
    from experiments.forecast_gas import filter_ll, with_baseline
    from lmpsens import scoring
    rng = np.random.default_rng(7)
    n_days, Z = 6, 3
    day = np.repeat(np.arange(n_days), Z * 2)
    zi = np.tile(np.repeat(np.arange(Z), 2), n_days)
    n = len(day)
    data = dict(day=day, zi=zi, x=rng.normal(0, 50, n), sd0=np.full(n, 1.0), b=np.zeros(n), u=np.zeros(n),
                sd0_p=rng.uniform(30, 60, n), b_p=rng.normal(0, 0.3, n), u_p=rng.uniform(0, 0.2, n))
    d = with_baseline(data, "sd0_p", "b_p", "u_p")
    ll = filter_ll(np.array([0.9, 0.0, 0.8, 0.0]), d, n_days - 1, True, n_zones=Z, full=True)[1]
    assert np.array_equal(ll, scoring.t_logpdf(d["x"], d["sd0"] * d["b"], d["sd0"], d["u"]))
