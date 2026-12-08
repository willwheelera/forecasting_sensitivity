import numpy as np
from lmpsens.shrinkage import shrink, tau2_mom


def test_normal_normal_posterior_mean():
    theta, v, m, tau2 = 2.0, 0.5, 0.0, 1.5
    est, w = shrink(np.array([theta]), np.array([v]), np.array([[m]]), np.array([tau2]))
    # theta | mu ~ N(mu, v), mu ~ N(m, tau2): posterior mean m + tau2/(tau2+v) (theta-m)
    assert np.allclose(w, tau2 / (tau2 + v))
    assert np.allclose(est, m + tau2 / (tau2 + v) * (theta - m))


def test_two_priors_precision_weighted():
    est, w = shrink(np.array(1.0), np.array(1.0), np.array([3.0, -1.0]), np.array([1.0, 4.0]))
    assert np.allclose(est, (1 + 3 + -0.25) / (1 + 1 + 0.25)) and np.allclose(w, 1 / 2.25)


def test_zero_tau_gives_mean_and_mom():
    est, _ = shrink(np.array(5.0), np.array(1.0), np.array([2.0]), np.array([0.0]))
    assert abs(est - 2.0) < 1e-6
    rng = np.random.default_rng(0)
    x = rng.normal(0, 2.0, (50000, 3))
    assert abs(tau2_mom(x, np.full_like(x, 0.5), axis=1) - 3.5) < 0.1


def test_kalman_q0_is_precision_weighted_mean():
    from lmpsens.shrinkage import local_level_filter
    rng = np.random.default_rng(1)
    y, v = rng.normal(size=(4, 6)), rng.uniform(0.2, 1.0, (4, 6))
    h = 0.3
    m, _ = local_level_filter(y, v, 0.0, h)
    w = 1 / (v + h)
    assert np.allclose(m, (w * y).sum(1) / w.sum(1), atol=1e-5)


def test_kalman_h0_v0_is_last_year():
    from lmpsens.shrinkage import local_level_filter
    y = np.random.default_rng(2).normal(size=(4, 6))
    assert np.allclose(local_level_filter(y, np.zeros_like(y), 0.5, 0.0)[0], y[:, -1], atol=1e-6)


def test_local_level_recovers_q_h():
    from lmpsens.shrinkage import fit_local_level
    rng = np.random.default_rng(3)
    N, T, q, h = 400, 20, 0.04, 0.09
    mu = np.cumsum(rng.normal(0, np.sqrt(q), (N, T)), 1)
    v = np.full((N, T), 0.05)
    y = mu + rng.normal(0, np.sqrt(h), (N, T)) + rng.normal(0, np.sqrt(v))
    qh = fit_local_level(y, v)
    assert abs(qh[0] - q) < 0.01 and abs(qh[1] - h) < 0.02 and not qh[2] and qh[3]


def test_reml_recovers_components():
    from lmpsens.shrinkage import fit_reml_two_way
    rng = np.random.default_rng(4)
    G, Z, T = 6, 11, 14
    sa, sc, sd = 0.5, 0.2, 0.3
    x = (rng.normal(0, np.sqrt(sa), (G, Z, 1)) + rng.normal(0, np.sqrt(sc), (G, 1, T)) + rng.normal(0, np.sqrt(sd), (G, Z, T))
         + rng.normal(0, np.sqrt(0.1), (G, Z, T)) + 1.0)
    s, fl, ok = fit_reml_two_way(x, np.full_like(x, 0.1))
    assert np.allclose(s, [sa, sc, sd], atol=0.12) and not fl.any() and ok


def test_pooled_params_no_leakage():
    import pandas as pd
    from experiments.dataset import ZONES
    from experiments.forecast_pooling import pooled_params
    rng = np.random.default_rng(5)
    years = np.arange(2005, 2016)
    idx = pd.MultiIndex.from_product([["w", "s"], ["0-3", "4-7"], ZONES], names=["period", "block", "zone"])
    mk = lambda a: {"b": pd.DataFrame(a, index=idx, columns=years)}
    x = rng.normal(size=(len(idx), len(years)))
    v = rng.uniform(0.05, 0.2, x.shape)
    v[0, 3] = np.nan
    target = 2012
    import experiments.forecast_pooling as fp
    old = fp.SHRUNK
    fp.SHRUNK = ["b"]
    try:
        o1, d1, _ = pooled_params(mk(x), mk(v), years, target)
        x2, v2 = x.copy(), v.copy()
        x2[:, years >= target] = 1e3
        v2[:, years >= target] = np.nan
        o2, d2, _ = pooled_params(mk(x2), mk(v2), years, target)
    finally:
        fp.SHRUNK = old
    for k in o1:
        assert np.allclose(o1[k], o2[k])


def test_moment_qh_recovers():
    from lmpsens.shrinkage import moment_qh
    rng = np.random.default_rng(6)
    N, T, q, h = 3000, 12, 0.04, 0.09
    mu = np.cumsum(rng.normal(0, np.sqrt(q), (N, T)), 1)
    v = np.full((N, T), 0.05)
    y = mu + rng.normal(0, np.sqrt(h), (N, T)) + rng.normal(0, np.sqrt(v))
    qq, hh = moment_qh(y, v)
    assert abs(qq - q) < 0.01 and abs(hh - h) < 0.01


def test_local_level_fit_is_a_maximum():
    """The fitted (q, h) beat the moment estimates and every +-0.05 step in (log q, log h)."""
    from lmpsens.shrinkage import fit_local_level, local_level_nll, moment_qh
    rng = np.random.default_rng(5)
    N, T, q, h = 300, 12, 0.02, 0.06
    y = np.cumsum(rng.normal(0, np.sqrt(q), (N, T)), 1) + rng.normal(0, np.sqrt(h), (N, T))
    v = rng.uniform(0.01, 0.05, (N, T))
    y = y + rng.normal(0, np.sqrt(v))
    qf, hf, floor, ok = fit_local_level(y, v)
    assert ok and not floor
    best = local_level_nll(y, v, qf, hf)
    mq, mh = moment_qh(y, v)
    assert best <= local_level_nll(y, v, max(mq, 1e-8), max(mh, 1e-8))
    for dq, dh in [(0.05, 0), (-0.05, 0), (0, 0.05), (0, -0.05)]:
        assert best <= local_level_nll(y, v, qf * np.exp(dq), hf * np.exp(dh)) + 1e-6
