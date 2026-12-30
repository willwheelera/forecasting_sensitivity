"""Importance-sampled inner draws (lmpsens.importance weights, grid_cases.inner_is_draw), no OPF. Seeds recorded per test."""
import numpy as np
import pytest

import lmpsens.importance as li
from lmpsens import distributions
from tests.test_grid_cases import toy_model
from experiments import nested as nest
from lmpsens import copula as cop
from lmpsens import inner_is as iis
from lmpsens import nested as lnest
from lmpsens import opfpool as opool
from lmpsens import zone_theta as zth


def _setup(seed_model=3):
    _, m = toy_model(seed=seed_model)
    nu = np.linspace(5.0, 20.0, 9)
    g = 0.3 / nu * np.array([1, -1, 1, 1, -1, 1, -1, 1, 1])
    m = {**m, "nu": nu, "g": g, "family": "skewt"}
    S = np.array([0, 4])
    va = iis.common_direction(m["sd"], m["R"])
    prop = dict(S=S, loc=3.0, scale=0.7, va0=va)
    return m, prop


def test_common_mix_log_w_matches_sampler():
    """seed 5: log p0/g from (x, z_p) alone equals the lw the sampler returns for its own draws."""
    m, prop = _setup()
    x, lw, zp, _ = iis.sample_common_mix(np.random.default_rng(5), 2000, m, prop["S"], 4.0, 3.0, 0.7, iis.ALPHA_C, prop["va0"])
    lw2 = iis.common_mix_log_w(x, zp, m, prop["S"], 4.0, 3.0, 0.7, iis.ALPHA_C, prop["va0"])
    assert np.allclose(lw, lw2, atol=1e-8)


def test_copula_density_ratio_has_mean_one():
    """seed 6: E_p0[p_theta / p0] = 1 for a shifted, rescaled theta (copula_logdens, constants cancel)."""
    m, _ = _setup()
    Rinv = np.linalg.inv(m["R"])
    x = zth.draw_errors(np.random.default_rng(6), m, m["b"], 1.0, cop.shape_table(m["nu"], m["g"]), np.linalg.cholesky(m["R"]), 200_000)
    b1, s1 = m["b"] + 0.3, 1.2
    lp0, _ = li.copula_logdens(x, m["b"], 1.0, m["sd"], m["nu"], m["g"], Rinv)
    lp1, _ = li.copula_logdens(x, b1, s1, m["sd"], m["nu"], m["g"], Rinv)
    r = np.exp(lp1 - lp0)
    assert abs(r.mean() - 1) < 5 * r.std() / np.sqrt(len(r))


@pytest.mark.slow
@pytest.mark.parametrize("shift", ["bias_scale", "shapes"])
def test_inner_is_unbiased_shifted_theta_and_weight_bound(shift):
    """seed 7: at a shifted theta (proposal centre unchanged) E_q[w 1{A}] = P_theta(A) for the exact marginal tails of
    x_j = b_j sd_j + s sd_j e, e standardised JF(nu_j, g_j): P(e_j > t) = 1 - F_JF(m + st t) (distributions._jf_tails), at a bus in S (0),
    outside S (1, 4); shift 'bias_scale': b + 0.8, s = 1.3, shapes of p0; 'shapes': heavier tails and flipped skew (nu', g' != nu, g), b + 0.3,
    s = 0.9. Also w <= 1 / alpha, E_q[w] = 1 and the share of p_theta samples is alpha."""
    m, prop = _setup()
    alpha = 0.5
    if shift == "bias_scale":
        b, s, nu, g = m["b"] + 0.8, 1.3, m["nu"], m["g"]
    else:
        b, s, nu, g = m["b"] + 0.3, 0.9, 0.7 * m["nu"], -0.8 * m["g"]
    tab = cop.shape_table(nu, g)
    Lc = np.linalg.cholesky(m["R"])
    x, w, comp = iis.inner_is_draw(np.random.default_rng(7), m, (b, s, nu, g), tab, Lc, 400_000, prop, alpha)
    assert w.max() <= 1 / alpha + 1e-9
    assert abs((comp == 0).mean() - alpha) < 0.005
    e = (x - b * m["sd"]) / (s * m["sd"])
    for j, t in ((0, 1.5), (1, 2.0), (4, 2.5), (4, -2.0)):
        a_, b_, _, _ = li._jf_ab(nu[j], g[j])
        mm, st, _, _ = li.jf_moments(a_, b_)
        exact = 1 - distributions._jf_tails(mm + st * t, a_, b_)[0]
        h = w * (e[:, j] > t)
        assert abs(h.mean() - exact) < 5 * h.std(ddof=1) / np.sqrt(len(h)), (j, t)
    assert abs(w.mean() - 1) < 5 * w.std(ddof=1) / np.sqrt(len(w))


def test_inner_is_alpha_one_and_range():
    """seed 11: alpha = 1 draws only from p_theta (no g draws, weights 1; n = 0 of sample_common_mix); alpha outside (0, 1] raises."""
    m, prop = _setup()
    tab = cop.shape_table(m["nu"], m["g"])
    Lc = np.linalg.cholesky(m["R"])
    x, w, comp = iis.inner_is_draw(np.random.default_rng(11), m, (m["b"], 1.0, m["nu"], m["g"]), tab, Lc, 50, prop, 1.0)
    assert x.shape == (50, 9) and np.allclose(w, 1.0) and (comp == 0).all()
    for bad in (0.0, 1.2):
        with pytest.raises(ValueError):
            iis.inner_is_draw(np.random.default_rng(11), m, (m["b"], 1.0, m["nu"], m["g"]), tab, Lc, 50, prop, bad)


def test_weighted_tail_mean_exponential():
    """seed 9: lam ~ Exp(1) target, proposal Exp(rate 0.5) (heavier tail), w = p/q. T = E[lam | lam > c] = c + 1 and var of the
    ratio estimator from replicate runs (seed 10) matches s2 / n from the delta method."""
    c, n, reps = 2.0, 4000, 400
    rng = np.random.default_rng(9)
    lam = rng.exponential(2.0, (n, reps))
    w = np.exp(-lam) / (0.5 * np.exp(-0.5 * lam))
    T, s2, k = li.weighted_tail_mean(w, lam, c)
    assert abs(T.mean() - (c + 1.0)) < 5 * T.std() / np.sqrt(reps)
    assert abs(s2.mean() / n / T.var(ddof=1) - 1) < 0.2
    assert np.all(k == (lam > c).sum(0))
    # weights all 1: reduces to the plain exceeder mean and its sample variance / k
    T1, s21, _ = li.weighted_tail_mean(np.ones_like(lam[:, :1]), lam[:, :1], c)
    e = lam[lam[:, 0] > c, 0]
    n1, k1 = len(lam), len(e)
    assert np.isclose(T1[0], e.mean())
    # exact: sum (e_i - d) over exceeders = 0, so var_i(.) = (k - 1) s_k^2 / (n - 1) and s2 = that n^2 / k^2 (-> n s_k^2 / k for large n, k)
    assert np.isclose(s21[0], (k1 - 1) * (e - c).var(ddof=1) / (n1 - 1) * n1**2 / k1**2)
    assert abs(s21[0] / (n1 * (e - c).var(ddof=1) / k1) - 1) < 0.01


def test_log_p_exact_matches_direct_evaluation():
    """seed 21: log_p_exact (copula_logdens - log|R| / 2) of a draw with its own R and sd equals scipy's multivariate normal logpdf of the
    scores minus the normal marginals plus the JF marginal log density minus log(s sd)."""
    import scipy.stats

    m, _ = _setup()
    rng = np.random.default_rng(21)
    A = rng.normal(size=(9, 9)) * 0.1
    R2 = m["R"] + A @ A.T
    d = np.sqrt(np.diag(R2))
    R2 = R2 / np.outer(d, d)
    mi = {**m, "R": R2, "sd": m["sd"] * 1.3}
    b, s = m["b"] + 0.2, 1.1
    tab = cop.shape_table(m["nu"], m["g"])
    x = zth.draw_errors(rng, mi, b, s, tab, None, 500)
    lp, z = iis.log_p_exact(x, mi, b, s, m["nu"], m["g"])
    _, z2, lf = li.jf_parts((x - b * mi["sd"]) / (s * mi["sd"]), m["nu"], m["g"])
    z2 = np.clip(z2, -38.5, 38.5)
    direct = (scipy.stats.multivariate_normal(np.zeros(9), R2).logpdf(z2) - scipy.stats.norm.logpdf(z2).sum(1)
              + (lf - np.log(s * mi["sd"])).sum(1))
    assert np.allclose(lp, direct, atol=1e-8)


def test_tail_tilt_log_ratio_and_sampler():
    """seed 22: tail_tilt_w draws have s = u.w ~ the fitted t (mean, sd) and covariance I - u u^T + sd_s^2 u u^T; tail_log_ratio equals a direct
    1-D evaluation; E_g[p / g] = 1 (importance identity)."""
    import scipy.stats

    m, _ = _setup()
    X0 = zth.draw_errors(np.random.default_rng(22), m, m["b"], 1.0, cop.shape_table(m["nu"], m["g"]), None, 20_000)
    lam0 = X0.sum(1)
    prop = iis.tail_proposal(X0, (lam0 > np.quantile(lam0, 0.9))[:, None], m, 4.0)
    assert prop["U"].shape == (1, 9) and np.isclose(np.linalg.norm(prop["U"][0]), 1)
    rng = np.random.default_rng(23)
    w = iis.tail_tilt_w(rng, prop, rng.standard_normal((200_000, 9)))
    u = prop["U"][0]
    s = w @ u
    assert abs(s.mean() - prop["loc"][0]) < 0.02 and abs(s.std() - prop["scale"][0] * np.sqrt(2.0)) < 0.03  # t_4 sd = scale sqrt(2)
    assert np.allclose(np.cov(w - np.outer(s, u), rowvar=False), np.eye(9) - np.outer(u, u), atol=0.03)
    lr = iis.tail_log_ratio(w, prop)
    ref = scipy.stats.t.logpdf((s - prop["loc"][0]) / prop["scale"][0], 4.0) - np.log(prop["scale"][0]) - scipy.stats.norm.logpdf(s)
    assert np.allclose(lr, ref, atol=1e-8)
    r = np.exp(-lr)
    assert abs(r.mean() - 1) < 5 * r.std() / np.sqrt(len(r))


@pytest.mark.parametrize("own_R", [False, True])
def test_tail_is_weights_mean_one_and_match_plain(own_R):
    """seed 24 (plain, theta draw), 25 (IS draw): with lambda = sum of x, c the 0.9 quantile of plain theta0 draws, the tail proposal fitted
    to the theta0 exceeders: E_q[w] = 1 and the weighted P = E_q[w 1{lam > c}], E = E_q[w (lam - c)+], T agree with plain sampling at the draw's theta
    (shifted bias, scale, shapes; with own_R also its own correlation and sd) within 5 se."""
    m, _ = _setup()
    X0 = zth.draw_errors(np.random.default_rng(24), m, m["b"], 1.0, cop.shape_table(m["nu"], m["g"]), None, 40_000)
    lam0 = X0.sum(1)
    c = np.quantile(lam0, 0.9)
    prop = iis.tail_proposal(X0, (lam0 > c)[:, None], m, 4.0)
    mi, b, s, nu, g = m, m["b"] + 0.2, 1.15, 0.8 * m["nu"], m["g"]
    if own_R:
        rng = np.random.default_rng(26)
        A = rng.normal(size=(9, 9)) * 0.1
        R2 = m["R"] + A @ A.T
        d = np.sqrt(np.diag(R2))
        mi = {**m, "R": R2 / np.outer(d, d), "sd": m["sd"] * 1.2}
    tab = cop.shape_table(nu, g)
    xp = zth.draw_errors(np.random.default_rng(24), mi, b, s, tab, None, 400_000)
    lp = xp.sum(1)
    for alpha in (0.5, 0.8):
        x, w, comp = iis.inner_is_draw(np.random.default_rng(25), m, (b, s, nu, g), tab, np.linalg.cholesky(m["R"]), 400_000, prop, alpha, mi=mi)
        assert w.max() <= 1 / alpha + 1e-9
        assert abs(w.mean() - 1) < 5 * w.std(ddof=1) / np.sqrt(len(w))
        lam = x.sum(1)
        for h_is, h_pl in ((w * (lam > c), lp > c), (w * np.maximum(lam - c, 0), np.maximum(lp - c, 0))):
            se = np.hypot(h_is.std(ddof=1), h_pl.std(ddof=1)) / np.sqrt(len(h_is))
            assert abs(h_is.mean() - h_pl.mean()) < 5 * se, (alpha, h_is.mean(), h_pl.mean())


def test_tail_mixture_of_clusters_ratio_exact_and_matches_plain():
    """seeds 27 (theta0 draws, k-means), 28 (mixture sampler), 29 (plain), 30 (IS draw): K = 4 k-means tilts of the whitened theta0 exceeders of two
    overlapping events. g / p = mean_j f_t,j / phi at u_j.w equals the direct formula, E_g[p / g] = 1, and the weighted P, E at theta0 (alpha 0.5, 0.8)
    agree with plain sampling within 5 se."""
    import scipy.special
    import scipy.stats

    m, _ = _setup()
    X0 = zth.draw_errors(np.random.default_rng(27), m, m["b"], 1.0, cop.shape_table(m["nu"], m["g"]), None, 40_000)
    l0 = np.stack([X0.sum(1), X0[:, :4].sum(1)], 1)
    c = np.quantile(l0, 0.9, axis=0)
    prop = iis.tail_proposal(X0, l0 > c, m, 4.0, clusters=4, seed=27)
    J = len(prop["loc"])
    assert J == 4 and prop["U"].shape == (4, 9) and np.allclose(np.linalg.norm(prop["U"], axis=1), 1)
    rng = np.random.default_rng(28)
    w = iis.tail_tilt_w(rng, prop, rng.standard_normal((300_000, 9)))
    lr = iis.tail_log_ratio(w, prop)
    s = w @ prop["U"].T
    ref = scipy.special.logsumexp(scipy.stats.t.logpdf((s - prop["loc"]) / prop["scale"], 4.0) - np.log(prop["scale"]) - scipy.stats.norm.logpdf(s), axis=1) - np.log(J)
    assert np.allclose(lr, ref, atol=1e-8)
    r = np.exp(-lr)
    assert abs(r.mean() - 1) < 5 * r.std() / np.sqrt(len(r))
    xp = zth.draw_errors(np.random.default_rng(29), m, m["b"], 1.0, cop.shape_table(m["nu"], m["g"]), None, 400_000)
    lp = xp.sum(1)
    for alpha in (0.5, 0.8):
        x, wt, _ = iis.inner_is_draw(np.random.default_rng(30), m, (m["b"], 1.0, m["nu"], m["g"]), cop.shape_table(m["nu"], m["g"]), np.linalg.cholesky(m["R"]),
                                    400_000, prop, alpha, mi=m)
        lam = x.sum(1)
        assert wt.max() <= 1 / alpha + 1e-9 and abs(wt.mean() - 1) < 5 * wt.std(ddof=1) / np.sqrt(len(wt))
        for h_is, h_pl in ((wt * (lam > c[0]), lp > c[0]), (wt * np.maximum(lam - c[0], 0), np.maximum(lp - c[0], 0))):
            se = np.hypot(h_is.std(ddof=1), h_pl.std(ddof=1)) / np.sqrt(len(h_is))
            assert abs(h_is.mean() - h_pl.mean()) < 5 * se, (alpha, h_is.mean(), h_pl.mean())


def _mix_setup():
    """Toy model with the keys scan_directions needs, a random PTDF (seed 40) over 9 buses with 4 lines, and its candidate directions."""
    m, _ = _setup()
    m = {**m, "bus_ids": np.arange(9), "zones": ["A", "B", "C"], "loaded": np.arange(9)}
    P = np.random.default_rng(40).normal(size=(4, 9))
    U, names = iis.scan_directions(m, P, [0, 2])
    return m, U, names


def test_mix_gaussian_component_ratio_exact():
    """seed 41: with a normal component (nu = inf) g_k is exactly N(R u loc / sig^2, R - R u u'R / sig^2 (1 - scale^2 / sig^2)); mix_log_ratios
    (the 1-D ratio N(y; loc, scale^2) / N(y; 0, sig^2)) equals log g_k / p from the full 9-D densities, and mix_shift draws from g_k (mean of y,
    sd of y, and the orthogonal part unchanged)."""
    import scipy.stats

    m, U, names = _mix_setup()
    assert U.shape == (9 + 1 + 3 + 4, 9) and len(names) == len(U) and np.allclose(np.linalg.norm(U, axis=1), 1)
    R = m["R"]
    RU = U @ R
    sig = np.sqrt((RU * U).sum(1))
    loc, scale = np.linspace(1.0, 3.0, len(U)), 0.5 * sig
    rng = np.random.default_rng(41)
    z = rng.standard_normal((500, 9)) @ np.linalg.cholesky(R).T * 1.5
    L = iis.mix_log_ratios(z, U, sig, loc, scale, np.inf)
    lp = scipy.stats.multivariate_normal(np.zeros(9), R).logpdf(z)
    for k in (0, 9, 10, 13, 16):
        u, Ru = U[k], RU[k]
        cov = R - np.outer(Ru, Ru) / sig[k] ** 2 * (1 - scale[k] ** 2 / sig[k] ** 2)
        lg = scipy.stats.multivariate_normal(Ru * loc[k] / sig[k] ** 2, cov).logpdf(z)
        assert np.allclose(L[:, k], lg - lp, atol=1e-8), names[k]
        z0 = rng.standard_normal((200_000, 9)) @ np.linalg.cholesky(R).T
        zk = iis.mix_shift(rng, z0, np.full(len(z0), k), U, RU, sig, loc, scale, np.inf)
        y = zk @ u
        assert abs(y.mean() - loc[k]) < 5 * scale[k] / np.sqrt(len(y)) and abs(y.std() / scale[k] - 1) < 0.01
        assert np.allclose(zk - np.outer(y, Ru / sig[k] ** 2), z0 - np.outer(z0 @ u, Ru / sig[k] ** 2))


def test_mix_onesided_component_ratio_exact_and_weights_mean_one():
    """seed 46: a one-sided normal component (y = start + scale |N|) has the full 9-D density 2 N(R u start / sig^2, R - R u u'R / sig^2
    (1 - scale^2 / sig^2)) on u.z >= start, 0 below; mix_log_ratios(onesided) equals log g_k / p from it, and mix_shift puts every y at or above
    start with mean start + scale sqrt(2 / pi). seed 47: one-sided t_4 mixture (margin 0.5 sd below loc), alpha 0.5: w <= 1 / alpha, E_q[w] = 1
    and E_q[w 1{y_0 > 2}] = P_p(y_0 > 2) within 5 se."""
    import scipy.stats

    m, U, names = _mix_setup()
    R = m["R"]
    RU = U @ R
    sig = np.sqrt((RU * U).sum(1))
    start, scale = np.linspace(1.0, 3.0, len(U)) * sig, 0.5 * sig
    rng = np.random.default_rng(46)
    z = rng.standard_normal((500, 9)) @ np.linalg.cholesky(R).T * 1.5
    L = iis.mix_log_ratios(z, U, sig, start, scale, np.inf, onesided=True)
    lp = scipy.stats.multivariate_normal(np.zeros(9), R).logpdf(z)
    for k in (0, 9, 10, 13, 16):
        cov = R - np.outer(RU[k], RU[k]) / sig[k] ** 2 * (1 - scale[k] ** 2 / sig[k] ** 2)
        lg = np.log(2.0) + scipy.stats.multivariate_normal(RU[k] * start[k] / sig[k] ** 2, cov).logpdf(z)
        above = z @ U[k] >= start[k]
        assert 0 < above.sum() < len(z), names[k]
        assert np.allclose(L[above, k], lg[above] - lp[above], atol=1e-8) and np.all(np.isneginf(L[~above, k])), names[k]
        z0 = rng.standard_normal((200_000, 9)) @ np.linalg.cholesky(R).T
        y = iis.mix_shift(rng, z0, np.full(len(z0), k), U, RU, sig, start, scale, np.inf, onesided=True) @ U[k]
        assert y.min() >= start[k] - 1e-9
        assert abs(y.mean() - start[k] - scale[k] * np.sqrt(2 / np.pi)) < 5 * scale[k] / np.sqrt(len(y))
    omega = np.linspace(1.0, 2.0, len(U))
    omega /= omega.sum()
    loc = 2.0 * sig
    alpha, n = 0.5, 400_000
    z, comp, lw = iis.mix_sample_z(np.random.default_rng(47), n, np.linalg.cholesky(R), U, RU, sig, loc - 0.5 * sig, sig, 4.0, omega, alpha,
                                  onesided=True)
    w = np.exp(lw)
    assert w.max() <= 1 / alpha + 1e-9 and (comp > 0).any()
    assert abs(w.mean() - 1) < 5 * w.std(ddof=1) / np.sqrt(n)
    h = w * (z[:, 0] > 2.0)
    exact = scipy.stats.norm.sf(2.0)  # z_0 ~ N(0, 1): R is a correlation matrix
    assert abs(h.mean() - exact) < 5 * h.std(ddof=1) / np.sqrt(n)
    # pilot update with rows below every start (all L = -inf, left out of the hits) stays finite
    om = iis.pilot_weights(np.array([[-np.inf, -np.inf], [0.0, -1.0]]), np.zeros(2), np.array([False, True]), np.full(2, 0.5), 0.05)
    assert np.isfinite(om).all() and abs(om.sum() - 1) < 1e-12


def test_mix_scan_finds_threshold_of_linear_event():
    """Event sum(x) > c with Gaussian marginals: mix_scan's threshold y along each direction (bisection on the conditional-mean path) matches the
    closed form, sum of x on the path linear in y, within the bisection tolerance; directions that never reach c within cmax get inf."""
    m, U, _ = _mix_setup()
    m = {**m, "nu": np.full(9, 1e6), "g": np.zeros(9)}
    tab = cop.shape_table(m["nu"], m["g"])
    xz = lambda z: iis.x_from_z(z, m["b"], 1.0, m["sd"], tab)  # noqa: E731
    c = m["b"] @ m["sd"] + 2.0 * np.sqrt(m["sd"] @ m["R"] @ m["sd"])
    y, solves = iis.mix_scan(lambda x: x.sum(1) > c, U, m["R"], xz, cmax=8.0, iters=20)
    RU = U @ m["R"]
    sig = np.sqrt((RU * U).sum(1))
    slope = (RU / sig[:, None] ** 2) @ m["sd"]  # d sum(x) / dy on the path (x = b sd + sd z for nu -> inf)
    exact = (c - m["b"] @ m["sd"]) / slope
    exact = np.where((exact > 0) & (exact <= 8.0 * sig), exact, np.inf)
    fin = np.isfinite(exact)
    assert np.array_equal(np.isfinite(y), fin) and fin.any()
    assert np.allclose(y[fin], exact[fin], rtol=1e-3, atol=1e-4 * 8)
    assert solves == len(U) + 20 * fin.sum()


@pytest.mark.slow
def test_mix_is_weights_mean_one_and_match_plain():
    """seeds 42 (theta0 draws), 43 (plain at theta_b), 44 (IS draw), 45 (own R): mixture of t_4 components on all candidate directions, placed at the
    0.9 quantile scan points of lambda = sum x, omega uneven. At a shifted theta_b with its own R and sd: w <= 1 / alpha, E_q[w] = 1, and the
    weighted P, E agree with plain sampling within 5 se."""
    m, U, names = _mix_setup()
    tab0 = cop.shape_table(m["nu"], m["g"])
    X0 = zth.draw_errors(np.random.default_rng(42), m, m["b"], 1.0, tab0, None, 40_000)
    c = np.quantile(X0.sum(1), 0.9)
    xz = lambda z: iis.x_from_z(z, m["b"], 1.0, m["sd"], tab0)  # noqa: E731
    y, _ = iis.mix_scan(lambda x: x.sum(1) > c, U, m["R"], xz)
    keep = iis.mix_select(y, names, nbus=3)
    Uk, yk = U[keep], y[keep]
    omega = np.linspace(1.0, 2.0, len(keep))
    prop = dict(kind="mix", U=Uk, xs=iis.mix_points(Uk, yk, m["R"], xz), omega=omega / omega.sum(), nu=4.0, sc=0.5)
    rng = np.random.default_rng(45)
    A = rng.normal(size=(9, 9)) * 0.1
    R2 = m["R"] + A @ A.T
    d = np.sqrt(np.diag(R2))
    mi = {**m, "R": R2 / np.outer(d, d), "sd": m["sd"] * 1.2}
    b, s, nu, g = m["b"] + 0.2, 1.15, 0.8 * m["nu"], m["g"]
    tab = cop.shape_table(nu, g)
    lp = zth.draw_errors(np.random.default_rng(43), mi, b, s, tab, None, 400_000).sum(1)
    for alpha in (0.5, 0.8):
        x, w, comp = iis.inner_is_draw(np.random.default_rng(44), m, (b, s, nu, g), tab, None, 400_000, prop, alpha, mi=mi)
        assert w.max() <= 1 / alpha + 1e-9 and set(np.unique(comp)) <= {0, 1}
        assert abs(w.mean() - 1) < 5 * w.std(ddof=1) / np.sqrt(len(w))
        lam = x.sum(1)
        for h_is, h_pl in ((w * (lam > c), lp > c), (w * np.maximum(lam - c, 0), np.maximum(lp - c, 0))):
            se = np.hypot(h_is.std(ddof=1), h_pl.std(ddof=1)) / np.sqrt(len(h_is))
            assert abs(h_is.mean() - h_pl.mean()) < 5 * se, (alpha, h_is.mean(), h_pl.mean())


def test_mix_event_shed_option_and_scan_iters(monkeypatch):
    """mix_event default is lam > thr (any column, or one column); shed_event is shed > SHED_TOL or lam > lam_shed. mix_proposal with
    shed_event, scan_iters = 4 and a fake solver (lam = sum x at 2 columns, shed = 1 MW where sum x > c_s) uses 4 bisection steps per hit
    direction, places the thresholds at the shed crossing (not the lam > thr crossing), and the default call is unchanged."""
    lam = np.array([[1.0, 5.0], [4000.0, 0.0], [1.0, 1.0], [2.0, 3500.0]])
    shed = np.array([0.0, 0.0, 1.0, 0.0])
    thr = np.array([3.0, 3.0])
    assert iis.mix_event(lam, shed, thr).tolist() == [True, True, False, True]
    assert iis.mix_event(lam, shed, thr, bus=0).tolist() == [False, True, False, False]
    assert iis.mix_event(lam, shed, thr, shed_event=True).tolist() == [False, True, True, True]
    assert iis.mix_event(lam, shed, thr, bus=0, shed_event=True).tolist() == [False, True, True, False]
    m, U, names = _mix_setup()
    m = {**m, "nu": np.full(9, 1e6), "g": np.zeros(9)}
    c_lam, c_shed = 1.0, 3.0 * np.sqrt(m["sd"] @ m["R"] @ m["sd"]) + m["b"] @ m["sd"]

    def fake(task):
        x = task[0]
        s_ = x.sum(1)
        return np.stack([s_, s_], 1), np.where(s_ > c_shed, 1.0, 0.0), None, None

    monkeypatch.setattr(opool, "_solve_chunk", fake)
    kw = dict(pool=None, m=m, P=np.random.default_rng(40).normal(size=(4, 9)), lines=[0, 2], cols=np.array([0, 1]), thr=np.array([c_lam, c_lam]),
              seed=5, alpha=0.8, n_pilot=200, nbus=3)
    sd = iis.mix_proposal(**kw, scan_iters=4, shed_event=True)
    base = iis.mix_proposal(**kw)
    assert (sd["n_scan"] - sd["n_cand"]) % 4 == 0 and (base["n_scan"] - base["n_cand"]) % iis.MIX_ITERS == 0
    # the shed crossing is further out than the lam > c_lam crossing, direction by direction
    common = [n for n in sd["names"] if n in base["names"]]
    assert common
    for n in common:
        assert sd["y0"][sd["names"].index(n)] > base["y0"][base["names"].index(n)]
    assert base["n_scan"] > sd["n_scan"]


def _two_bus_gauss(d=40, c=2.5):
    """Synthetic two-bus Gaussian for the shared design: z ~ N(0, I_d), lambda_A = u_A.z, lambda_B = u_B.z (unit u, cos 0.3), thresholds c.
    Each bus has its own components: its own direction placed at c and a coordinate direction at 2 (weight 0.2). Exact: P = Phi(-c),
    T = c + E[(y - c)+] / P = phi(c) / Phi(-c)."""
    import scipy.stats

    uA = np.zeros(d)
    uA[:4] = 0.5
    uB = np.zeros(d)
    uB[0], uB[4:7] = 0.3, np.sqrt((1 - 0.09) / 3)
    places, omegas = [], []
    for u, e in ((uA, 10), (uB, 20)):
        U = np.stack([u, np.eye(d)[e]])
        places.append((U, U.copy(), np.ones(2), np.array([c, 2.0]), np.ones(2)))
        omegas.append(np.array([0.8, 0.2]))
    return np.stack([uA, uB]), places, omegas, scipy.stats.norm.sf(c), scipy.stats.norm.pdf(c) / scipy.stats.norm.sf(c)


def test_mix_bus_counts():
    """Fixed counts: n0 = round(alpha R), equal n_j = R - n0 by default, fractions split m (R - n0) with the remainder on the last bus."""
    n0, ns = iis.mix_bus_counts(1000, 0.5, 2)
    assert n0 == 500 and ns.tolist() == [500, 500]
    n0, ns = iis.mix_bus_counts(1000, 0.5, 2, [0.7, 0.3])
    assert n0 == 500 and ns.tolist() == [700, 300]
    n0, ns = iis.mix_bus_counts(101, 0.5, 3, [1, 1, 1])
    assert ns.sum() == 3 * (101 - n0)


def test_strat_tail_mean_one_stratum_matches_weighted_tail_mean():
    """seed 50: with one stratum, strat_tail_mean's T equals li.weighted_tail_mean's and N var(T) its per-sample s2."""
    rng = np.random.default_rng(50)
    W, lam, c = rng.exponential(size=(3, 400)), rng.normal(size=(3, 400, 2)), np.array([0.5, 1.0])
    T, vT, k = lnest.strat_tail_mean(W, lam, c, np.zeros(400, int))
    T2, s2, k2 = li.weighted_tail_mean(W.T[..., None], np.moveaxis(lam, 1, 0), c)
    assert np.allclose(T, T2) and np.allclose(400 * vT, s2) and np.array_equal(k, k2)


@pytest.mark.slow
def test_shared_design_unbiased_and_stratified_noise():
    """seeds [51, r], r < 1500 replicates of the shared design (n0 = 500, n_A = n_B = 500, two buses with their own components, d = 40):
    (a) w <= N / n0 and E[w] = 1; (b) P_j and T_j unbiased against the exact Gaussian values within 4 se; (c) the stratified noise
    estimate (strat_mean_var, strat_tail_mean) matches the replicate variance within 15%, while the iid formula var(f) / N exceeds it by >= 8%
    (about 15% here: the between-strata spread of w 1{lambda > c})."""
    Us, places, omegas, P_ex, T_ex = _two_bus_gauss()
    c, n0, ns, nrep = 2.5, 500, np.array([500, 500]), 1500
    N = n0 + ns.sum()
    P, T, vP, vT, viid, wm = [], [], [], [], [], []
    for r in range(nrep):
        z, strat, lw = iis.shared_sample_z(np.random.default_rng([51, r]), n0, ns, np.eye(40), places, omegas, 4.0)
        w = np.exp(lw)
        assert w.max() <= N / n0 * (1 + 1e-12) and np.array_equal(np.bincount(strat), [500, 500, 500])
        lam = z @ Us.T  # (N, 2)
        f = w[:, None] * (lam > c)
        P.append(f.mean(0)), vP.append(lnest.strat_mean_var(f[None], strat)[0]), viid.append(f.var(0, ddof=1) / N), wm.append(w.mean())
        t_, v_, _ = lnest.strat_tail_mean(w[None], lam[None], np.full(2, c), strat)
        T.append(t_[0]), vT.append(v_[0])
    P, T, vP, vT, viid, wm = map(np.array, (P, T, vP, vT, viid, wm))
    assert abs(wm.mean() - 1) < 4 * wm.std(ddof=1) / np.sqrt(nrep)
    for est, ex in ((P, P_ex), (T, T_ex)):
        assert np.all(np.abs(est.mean(0) - ex) < 4 * est.std(0, ddof=1) / np.sqrt(nrep)), (est.mean(0), ex)
    for v_est, est in ((vP, P), (vT, T)):
        ratio = v_est.mean(0) / est.var(0, ddof=1)
        assert np.all(np.abs(ratio - 1) < 0.15), ratio
    assert np.all(viid.mean(0) / vP.mean(0) > 1.08), viid.mean(0) / vP.mean(0)  # same draws: the gap is the between-strata spread, low noise


def _mix_bus_props(m, U, names, cs, nbus=3):
    """Per-bus props (seed 42 draws at theta0): bus j's event is lambda_j = x[:, S_j].sum() > c_j (S_0 all buses, S_1 the first three),
    c_j the 0.9 quantile; scan by mix_scan, kept by mix_select, omega uneven."""
    tab0 = cop.shape_table(m["nu"], m["g"])
    X0 = zth.draw_errors(np.random.default_rng(42), m, m["b"], 1.0, tab0, None, 40_000)
    xz = lambda z: iis.x_from_z(z, m["b"], 1.0, m["sd"], tab0)  # noqa: E731
    props, lams = [], [slice(None), slice(0, 3)]
    for sl in lams:
        c = np.quantile(X0[:, sl].sum(1), 0.9)
        cs.append(c)
        y, _ = iis.mix_scan(lambda x: x[:, sl].sum(1) > c, U, m["R"], xz)
        keep = iis.mix_select(y, names, nbus=nbus)
        om = np.linspace(1.0, 2.0, len(keep))
        props.append(dict(U=U[keep], xs=iis.mix_points(U[keep], y[keep], m["R"], xz), omega=om / om.sum(), nu=4.0, sc=1.0))
    return props, lams


@pytest.mark.slow
def test_mix_bus_is_draw_weights_mean_one_and_match_plain():
    """seeds 42 (theta0 draws), 43 (plain at theta_b), 44 (IS draw), 45 (own R): two buses' mixtures on the candidate directions, a draw with its
    own non-identity R_b, sd, shifted b, scale and shapes (the draw's own shape table), through mix_bus_is_draw and x_from_z. Fixed counts
    N = n0 + sum n_j, w <= N / n0, mean w = 1, and the weighted P and E of each bus's event agree with plain sampling within 5 se."""
    m, U, names = _mix_setup()
    cs = []
    props, lams = _mix_bus_props(m, U, names, cs)
    rng = np.random.default_rng(45)
    A = rng.normal(size=(9, 9)) * 0.1
    R2 = m["R"] + A @ A.T
    d = np.sqrt(np.diag(R2))
    mi = {**m, "R": R2 / np.outer(d, d), "sd": m["sd"] * 1.2}
    b, s, nu, g = m["b"] + 0.2, 1.15, 0.8 * m["nu"], 0.8 * m["g"]
    tab = cop.shape_table(nu, g)
    Rn, alpha = 100_000, 0.5
    prop = dict(kind="mix_bus", props=props, fracs=None)
    x, w, strat = iis.inner_is_draw(np.random.default_rng(44), m, (b, s, nu, g), tab, None, Rn, prop, alpha, mi=mi)
    n0, ns = iis.mix_bus_counts(Rn, alpha, 2)
    assert len(x) == n0 + ns.sum() and np.bincount(strat).tolist() == [n0, *ns.tolist()]
    assert w.max() <= len(x) / n0 + 1e-9
    assert abs(w.mean() - 1) < 5 * w.std(ddof=1) / np.sqrt(len(w))
    xp = zth.draw_errors(np.random.default_rng(43), mi, b, s, tab, None, 400_000)
    for sl, c in zip(lams, cs):
        lam, lp = x[:, sl].sum(1), xp[:, sl].sum(1)
        for h_is, h_pl in ((w * (lam > c), lp > c), (w * np.maximum(lam - c, 0), np.maximum(lp - c, 0))):
            se = np.hypot(h_is.std(ddof=1), h_pl.std(ddof=1)) / np.sqrt(len(h_is))
            assert abs(h_is.mean() - h_pl.mean()) < 5 * se, (h_is.mean(), h_pl.mean())


def test_mix_bus_counts_assertion():
    with pytest.raises(AssertionError, match="n0 >= 2"):
        iis.mix_bus_counts(3, 0.2, 2)
    with pytest.raises(AssertionError, match="n_j"):
        iis.mix_bus_counts(10, 0.5, 2, [1, 0.05])  # n_1 rounds to 0 or 1


def test_nested_inner_mix_bus_strat_scaling_and_columns():
    """seed 7 (draws), the one-latent t model on the three-bus OPF with two test buses, one component per bus: nested_inner with ist of kind
    mix_bus takes the stratified branch (S2 = R var_strat(mean of w (F - ref))), solves = B N, and frac has 1 + 2 columns summing to 1."""
    from tests.test_grid_cases import nested_toy

    m, rc, case = nested_toy()
    m = {**m, "family": "t"}
    B, R, alpha = 4, 20, 0.5
    xs = np.array([[270.0]])
    props = [dict(U=np.ones((1, 1)), xs=xs, omega=np.ones(1), nu=4.0, sc=1.0, names=["bus0"]) for _ in range(2)]
    ist = dict(prop=dict(kind="mix_bus", props=props, fracs=None), alpha=alpha, nu_q=4.0, ref=0.0)
    loaded, cols, thr = np.array([2]), np.array([0, 2]), np.array([0.0, 0.0])
    opool._pool_init(case)
    try:
        th = zth.zone_theta(np.random.default_rng([7, 11, 0]), m, rc, ("bias",), B)
        smp = []
        Qb, S2, n, ex = nest.nested_inner(None, m, th, ("bias",), [7, 12, 0], R, thr, loaded, cols, 2, ist=ist, samples=smp)
    finally:
        opool._W.clear()
    n0, ns = iis.mix_bus_counts(R, alpha, 2)
    N = n0 + ns.sum()
    assert n == B * N and ex["frac"].shape == (B, 3)
    np.testing.assert_allclose(ex["frac"].sum(1), 1.0)
    np.testing.assert_allclose(ex["frac"][0], np.array([n0, *ns]) / N)
    idx, lmp, up, dn, shed, lw = (np.concatenate([s_[k] for s_ in smp]) for k in range(6))
    strat = np.repeat(np.arange(3), [n0, *ns])
    W = np.exp(lw)
    F = np.stack([lnest.statistic_matrix(lmp[i], shed[i], up[i], dn[i], thr, excess=True) * W[i][:, None] for i in range(B)])
    np.testing.assert_allclose(S2, R * lnest.strat_mean_var(F, strat), rtol=1e-9)
    np.testing.assert_allclose(Qb, F.mean(1), rtol=1e-9)


@pytest.mark.parametrize("use_ist", [False, True])
def test_nested_inner_pool_matches_serial(use_ist):
    """seed 7 (draws), the one-latent t model on the three-bus OPF: nested_inner on a 2-process pool (ctx shipped once per worker
    through a pickle file) gives exactly the serial Qbar, s2, solves and saved samples, plain and with mix_bus inner IS."""
    from tests.test_grid_cases import nested_toy

    m, rc, case = nested_toy()
    m = {**m, "family": "t"}
    B, R = 5, 20
    props = [dict(U=np.ones((1, 1)), xs=np.array([[270.0]]), omega=np.ones(1), nu=4.0, sc=1.0, names=["bus0"]) for _ in range(2)]
    ist = dict(prop=dict(kind="mix_bus", props=props, fracs=None), alpha=0.5, nu_q=4.0, ref=0.0) if use_ist else None
    loaded, cols, thr = np.array([2]), np.array([0, 2]), np.array([0.0, 0.0])
    th = zth.zone_theta(np.random.default_rng([7, 11, 0]), m, rc, ("bias",), B)
    run = lambda pool, smp: nest.nested_inner(pool, m, th, ("bias",), [7, 12, 0], R, thr, loaded, cols, 2, ist=ist, samples=smp)  # noqa: E731
    opool._pool_init(case)
    pool = opool.make_pool(case, 2)
    try:
        s_ser, s_par = [], []
        ser, par = run(None, s_ser), run(pool, s_par)
    finally:
        pool.terminate()
        opool._W.clear()
    for a_, b_ in zip(ser[:2], par[:2]):
        np.testing.assert_array_equal(a_, b_)
    assert ser[2] == par[2] == B * (R if ist is None else sum(len(s_[1][0]) for s_ in s_ser[:1]))
    if use_ist:
        for k_ in ser[3]:
            np.testing.assert_array_equal(ser[3][k_], par[3][k_])
    for g_ser, g_par in zip(s_ser, s_par, strict=True):
        for a_, b_ in zip(g_ser, g_par):
            assert (a_ is None and b_ is None) or np.array_equal(a_, b_)


@pytest.mark.parametrize("use_ist", [False, True])
def test_nested_inner_per_draw_R_matches_scalar_runs(use_ist):
    """seed 7 (draws), the one-latent t model on the three-bus OPF: nested_inner with a per-draw R (20, 40, 20, 40) gives, draw by
    draw, exactly the Qbar and s2 of scalar-R runs at that draw's R (draw i keeps its seed [7, 12, 0, i]), and solves add up;
    plain and with mix_bus inner IS (ex["n"] = that draw's N)."""
    from tests.test_grid_cases import nested_toy

    m, rc, case = nested_toy()
    m = {**m, "family": "t"}
    B, Rd = 4, np.array([20, 40, 20, 40])
    props = [dict(U=np.ones((1, 1)), xs=np.array([[270.0]]), omega=np.ones(1), nu=4.0, sc=1.0, names=["bus0"]) for _ in range(2)]
    ist = dict(prop=dict(kind="mix_bus", props=props, fracs=None), alpha=0.5, nu_q=4.0, ref=0.0) if use_ist else None
    loaded, cols, thr = np.array([2]), np.array([0, 2]), np.array([0.0, 0.0])
    th = zth.zone_theta(np.random.default_rng([7, 11, 0]), m, rc, ("bias",), B)
    run = lambda R: nest.nested_inner(None, m, th, ("bias",), [7, 12, 0], R, thr, loaded, cols, 2, ist=ist)  # noqa: E731
    opool._pool_init(case)
    try:
        mix, r20, r40 = run(Rd), run(20), run(40)
    finally:
        opool._W.clear()
    for i, R in enumerate(Rd):
        ref = r20 if R == 20 else r40
        np.testing.assert_array_equal(mix[0][i], ref[0][i])
        np.testing.assert_array_equal(mix[1][i], ref[1][i])
    if use_ist:
        N = {R: sum(iis.mix_bus_counts(R, 0.5, 2)[0:1]) + iis.mix_bus_counts(R, 0.5, 2)[1].sum() for R in (20, 40)}
        np.testing.assert_array_equal(mix[3]["n"], [N[R] for R in Rd])
        assert mix[2] == sum(N[R] for R in Rd)
    else:
        assert mix[2] == Rd.sum()


@pytest.mark.parametrize("use_ist", [False, True])
def test_nested_inner_resume_matches_uninterrupted(use_ist, tmp_path):
    """Kill-free resume check: nested_inner over B = 6 draws with shard_dir; delete the last two group shards (a run killed after 2 of 3
    groups), rerun with resume=True: Qbar, s2, solves, extras and kept inner rows equal the uninterrupted run, and only the missing draws are solved."""
    from tests.test_grid_cases import nested_toy

    m, rc, case = nested_toy()
    m = {**m, "family": "t"}
    B, R = 6, 20
    props = [dict(U=np.ones((1, 1)), xs=np.array([[270.0]]), omega=np.ones(1), nu=4.0, sc=1.0, names=["bus0"]) for _ in range(2)]
    ist = dict(prop=dict(kind="mix_bus", props=props, fracs=None), alpha=0.5, nu_q=4.0, ref=0.0) if use_ist else None
    loaded, cols, thr = np.array([2]), np.array([0, 2]), np.array([0.0, 0.0])
    opool._pool_init(case)
    try:
        th = zth.zone_theta(np.random.default_rng([7, 11, 0]), m, rc, ("bias",), B)

        def run(keep, resume):
            return nest.nested_inner(None, m, th, ("bias",), [7, 12, 0], R, thr, loaded, cols, 2, ist=ist, keep=keep, counts={},
                                     shard_dir=tmp_path, resume=resume)
        k1, k2 = [], []
        full = run(k1, False)
        for f in sorted(tmp_path.glob("g*.pkl"))[1:]:
            f.unlink()
        part = run(k2, True)
    finally:
        opool._W.clear()
    for a, b in zip(full[:3], part[:3]):
        np.testing.assert_array_equal(a, b)
    if use_ist:
        for key in full[3]:
            np.testing.assert_array_equal(full[3][key], part[3][key])
    t1, t2 = (lmpsens_ot(k) for k in (k1, k2))
    for key in t1:
        np.testing.assert_array_equal(t1[key], t2[key])
    assert len(list(tmp_path.glob("inner_*.parquet"))) == 3


def lmpsens_ot(keep):
    import lmpsens.outer_strata

    return lmpsens.outer_strata.inner_long_table(keep)
