"""Jones-Faddy skew-t error family: density, tails, moments, scores, CDF gradients and velocities against
closed forms, quadrature, the Student-t and finite differences."""

import numpy as np
import pytest
from scipy import integrate, stats

from lmpsens.distributions import (GaussianCopulaSkewT, GaussianCopulaT, SkewT, StudentT, _jf_ab, _jf_logpdf,
                                   _jf_tails, jf_moments, jf_skewness, numerical_score, numerical_velocity)

DISTS = [SkewT(0.3, 1.7, 8.0, 0.0), SkewT(-0.2, 1.3, 6.0, 0.08), SkewT(1.0, 2.0, 12.0, -0.1)]


@pytest.mark.parametrize("a, b", [(2.0, 2.0), (3.0, 1.6), (1.4, 5.0)])
def test_density_integrates_to_one_and_cdf_matches(a, b):
    f = lambda t: np.exp(_jf_logpdf(np.atleast_1d(t), a, b)[0])[0]
    assert integrate.quad(f, -np.inf, np.inf, epsabs=1e-12)[0] == pytest.approx(1.0, abs=1e-9)
    for t in (-30.0, -1.0, 0.5, 4.0, 50.0):
        lo, hi = _jf_tails(np.array([t]), a, b)
        assert lo[0] == pytest.approx(integrate.quad(f, -np.inf, t, epsabs=1e-14)[0], rel=1e-7, abs=1e-13)
        assert hi[0] == pytest.approx(integrate.quad(f, t, np.inf, epsabs=1e-14)[0], rel=1e-7, abs=1e-13)


def test_tail_exponents():
    """Right tail ~ t^-(2b+1), left ~ |t|^-(2a+1): local log-log slope at |t| = 1e6."""
    a, b = 1.7, 3.2
    t = np.array([1e6, 2e6])
    lr = _jf_logpdf(t, a, b)[0]
    ll = _jf_logpdf(-t, a, b)[0]
    assert (lr[1] - lr[0]) / np.log(2) == pytest.approx(-(2 * b + 1), abs=1e-6)
    assert (ll[1] - ll[0]) / np.log(2) == pytest.approx(-(2 * a + 1), abs=1e-6)


def test_logpdf_partials_match_differences():
    t = np.linspace(-40, 40, 17)
    a, b, h = 2.3, 1.7, 1e-6
    _, ft, fa, fb = _jf_logpdf(t, a, b)
    np.testing.assert_allclose(ft, (_jf_logpdf(t + h, a, b)[0] - _jf_logpdf(t - h, a, b)[0]) / (2 * h), atol=1e-7)
    np.testing.assert_allclose(fa, (_jf_logpdf(t, a + h, b)[0] - _jf_logpdf(t, a - h, b)[0]) / (2 * h), atol=1e-7)
    np.testing.assert_allclose(fb, (_jf_logpdf(t, a, b + h)[0] - _jf_logpdf(t, a, b - h)[0]) / (2 * h), atol=1e-7)


def test_ab_map_and_jacobian():
    nu, g, h = 8.0, 0.05, 1e-6
    a, b, ja, jb = _jf_ab(nu, g)
    assert 1 / (2 * a) == pytest.approx(1 / nu - g / 2) and 1 / (2 * b) == pytest.approx(1 / nu + g / 2)
    for j, (dn, dg) in enumerate(((h, 0.0), (0.0, h))):
        up, dn_ = _jf_ab(nu + dn, g + dg), _jf_ab(nu - dn, g - dg)
        assert ja[j] == pytest.approx((up[0] - dn_[0]) / (2 * h), rel=1e-7)
        assert jb[j] == pytest.approx((up[1] - dn_[1]) / (2 * h), rel=1e-7)


@pytest.mark.parametrize("a, b", [(4.0, 4.0), (3.0, 6.0), (8.0, 2.5)])
def test_moments_match_quadrature_and_gradients_match_differences(a, b):
    f = lambda t, k: t**k * np.exp(_jf_logpdf(np.atleast_1d(t), a, b)[0])[0]
    M = [integrate.quad(f, -np.inf, np.inf, args=(k,), epsabs=1e-13, epsrel=1e-12)[0] for k in (1, 2, 3)]
    m, s, dm, ds = jf_moments(a, b)
    np.testing.assert_allclose([m, s], [M[0], np.sqrt(M[1] - M[0] ** 2)], rtol=1e-8, atol=1e-12)
    np.testing.assert_allclose(jf_skewness(a, b), (M[2] - 3 * M[0] * s**2 - M[0] ** 3) / s**3, rtol=1e-6, atol=1e-9)
    h = 1e-6
    for j, (da, db) in enumerate(((h, 0.0), (0.0, h))):
        up, dn = jf_moments(a + da, b + db), jf_moments(a - da, b - db)
        np.testing.assert_allclose(dm[j], (up[0] - dn[0]) / (2 * h), atol=1e-7)
        np.testing.assert_allclose(ds[j], (up[1] - dn[1]) / (2 * h), atol=1e-7)


def test_heavier_right_tail_skews_right():
    assert SkewT(0, 1, 8.0, 0.05).skewness > 0 > SkewT(0, 1, 8.0, -0.05).skewness
    assert SkewT(0, 1, 8.0, 0.0).skewness == pytest.approx(0.0, abs=1e-12)


def test_reduces_to_student_t_at_g0():
    x = np.linspace(-6, 6, 13)
    nu, sd = 6.0, 1.7
    d, t = SkewT(0.3, sd, nu, 0.0), StudentT(0.3, sd * np.sqrt((nu - 2) / nu), nu)
    np.testing.assert_allclose(d.logpdf(x), t.logpdf(x), rtol=1e-12)
    np.testing.assert_allclose(d.cdf(x), t.cdf(x), rtol=1e-12)
    # mu column identical; sigma (sd) and nu at fixed sd relate to the t's (scale, nu) by the chain rule
    st, sd_ = t.score(x), d.score(x)
    np.testing.assert_allclose(sd_[:, 0], st[:, 0], atol=1e-12)
    dscale = np.sqrt((nu - 2) / nu)
    np.testing.assert_allclose(sd_[:, 1], st[:, 1] * dscale, atol=1e-12)
    dscale_dnu = sd * 0.5 / np.sqrt((nu - 2) / nu) * 2 / nu**2
    np.testing.assert_allclose(sd_[:, 2], st[:, 2] + st[:, 1] * dscale_dnu, atol=1e-9)
    # multivariate: equals GaussianCopulaT, with the same scores and velocities along bias, spread, rho, nu
    cov = np.array([[900.0, 300.0], [300.0, 400.0]])
    X = np.random.default_rng(0).normal(0, 40, (20, 2))
    dk, tk = GaussianCopulaSkewT(np.array([1.0, -2.0]), cov, nu, 0.0), GaussianCopulaT(np.array([1.0, -2.0]), cov, nu)
    np.testing.assert_allclose(dk.logpdf(X), tk.logpdf(X), rtol=1e-10)
    W = np.random.default_rng(1).standard_normal((20, 2))
    np.testing.assert_allclose(dk.from_latent(W), tk.from_latent(W), rtol=1e-7, atol=1e-7)
    tan = [(np.array([1.0, 0.0]), np.zeros((2, 2)), 0.0), (np.zeros(2), 2 * cov, 0.0),
           (np.zeros(2), np.array([[0.0, 600.0], [600.0, 0.0]]), 0.0), (np.zeros(2), np.zeros((2, 2)), 1.0)]
    np.testing.assert_allclose(dk.scores(X, tan)[1], tk.scores(X, tan)[1], rtol=1e-5, atol=1e-7)
    np.testing.assert_allclose(dk.velocities(X, tan), tk.velocities(X, tan), rtol=1e-6, atol=1e-6)


@pytest.mark.parametrize("dist", DISTS)
def test_score_matches_numerical_derivative(dist):
    x = np.linspace(-6, 6, 13)
    for k, name in enumerate(dist.param_names):
        h = 1e-6
        up = dist.with_params(**{name: dist.params[k] + h}).logpdf(x)
        dn = dist.with_params(**{name: dist.params[k] - h}).logpdf(x)
        np.testing.assert_allclose(dist.score(x)[:, k], (up - dn) / (2 * h), atol=1e-7)


@pytest.mark.parametrize("dist", DISTS)
def test_cdf_grad_matches_numerical_derivative(dist):
    x = np.linspace(-6, 6, 13)
    for k, name in enumerate(dist.param_names):
        h = 1e-5
        up = dist.with_params(**{name: dist.params[k] + h}).cdf(x)
        dn = dist.with_params(**{name: dist.params[k] - h}).cdf(x)
        np.testing.assert_allclose(dist.cdf_grad(x)[:, k], (up - dn) / (2 * h), atol=1e-8)


@pytest.mark.parametrize("nu, g", [(16.0, 0.04), (16.0, -0.04), (20.0, 0.0)])
def test_sample_moments_match_closed_form(nu, g):
    """Mean, sd and skewness of 32 batches of 2^16 samples within 4 se of mu, sigma and the closed form
    (both tail indices > 6, so the sample skewness has finite variance)."""
    d = SkewT(5.0, 30.0, nu, g)
    x = d.sample(32 * 2**16, np.random.default_rng(1)).reshape(32, -1)
    stat = np.column_stack([x.mean(1), x.std(1), stats.skew(x, axis=1)])
    est, se = stat.mean(0), stat.std(0, ddof=1) / np.sqrt(len(stat))
    assert (np.abs(est - [5.0, 30.0, d.skewness]) < 4 * se).all(), (est, se, d.skewness)


def _model(k):
    """build(theta) for theta = (mu (k), log s, rho, nu (k), g (k)), theta_0, steps, tangents at theta_0."""
    std = np.array([36.0, 22.0, 22.0])[:k]

    def build(th):
        rho = th[k + 1]
        cov = np.exp(2 * th[k]) * np.outer(std, std) * ((1 - rho) * np.eye(k) + rho)
        return GaussianCopulaSkewT(th[:k], cov, th[k + 2:2 * k + 2], th[2 * k + 2:])

    th = np.r_[np.linspace(-3.0, 4.0, k), 0.1, 0.4, np.linspace(7.0, 11.0, k), np.linspace(-0.08, 0.06, k)]
    d = build(th)
    Z, I = np.zeros((k, k)), np.eye(k)
    tan = ([(I[j], Z, 0.0) for j in range(k)] + [(np.zeros(k), 2 * d.cov, 0.0)]
           + [(np.zeros(k), np.exp(2 * th[k]) * np.outer(std, std) * (1 - I), 0.0)]
           + [(np.zeros(k), Z, I[j]) for j in range(k)]
           + [(np.zeros(k), Z, 0.0, I[j]) for j in range(k)])
    steps = np.r_[np.full(k, 1e-4), 1e-5, 1e-5, np.full(k, 1e-4), np.full(k, 1e-6)]
    return build, th, steps, tan


@pytest.mark.parametrize("k", [1, 2, 3])
def test_copula_scores_velocities_and_continuity(k):
    """from_latent o to_latent = id; scores and velocities equal their finite differences; and
    d_theta p + div(p v) = 0 for bias, spread, rho, each nu_i and each g_i."""
    build, th, steps, tan = _model(k)
    if k == 1:
        th, steps, tan = np.delete(th, 2), np.delete(steps, 2), tan[:2] + tan[3:]
        b0 = build
        build = lambda t: b0(np.r_[t[:2], 0.0, t[2:]])
    d = build(th)
    rng = np.random.default_rng(2)
    x = np.r_[rng.normal(0, 50, (6, k)), rng.standard_t(2, (3, k)) * 200]
    assert np.allclose(d.from_latent(d.to_latent(x)), x, atol=1e-7)
    logp, sc = d.scores(x, tan)
    sn = numerical_score(build, th, x, steps)
    assert np.allclose(logp, d.logpdf(x)) and (np.abs(sc - sn).max(0) < 1e-5 * np.abs(sn).max(0)).all(), (sc - sn)
    vn = numerical_velocity(build, th, x, steps)
    assert (np.abs(d.velocities(x, tan) - vn).max((0, 2)) < 1e-5 * np.abs(vn).max((0, 2))).all()
    x = x[:6]
    dp = np.stack([(np.exp(build(th + e).logpdf(x)) - np.exp(build(th - e).logpdf(x))) / (2 * h)
                   for e, h in zip(np.diag(steps), steps)], 1)
    div = np.zeros_like(dp)
    for i, e in enumerate(1e-3 * np.eye(k)):
        div += (np.exp(d.logpdf(x + e))[:, None] * d.velocities(x + e, tan)[:, :, i]
                - np.exp(d.logpdf(x - e))[:, None] * d.velocities(x - e, tan)[:, :, i]) / 2e-3
    assert (np.abs(dp + div).max(0) < 1e-4 * np.abs(dp).max(0)).all()


def test_copula_common_tangents_are_sums_of_per_bus_ones():
    """A scalar eta or d_g moves every bus alike: its score and velocity are the sums over the per-bus tangents."""
    build, th, _, _ = _model(3)
    d = build(th)
    x = np.random.default_rng(4).normal(0, 40, (8, 3))
    Z, I = np.zeros((3, 3)), np.eye(3)
    per = [(np.zeros(3), Z, I[j]) for j in range(3)] + [(np.zeros(3), Z, 0.0, I[j]) for j in range(3)]
    common = [(np.zeros(3), Z, 1.0), (np.zeros(3), Z, 0.0, 1.0)]
    sp, sc = d.scores(x, per)[1], d.scores(x, common)[1]
    np.testing.assert_allclose(sc, np.column_stack([sp[:, :3].sum(1), sp[:, 3:].sum(1)]), rtol=1e-10, atol=1e-12)
    vp, vc = d.velocities(x, per), d.velocities(x, common)
    np.testing.assert_allclose(vc, np.stack([vp[:, :3].sum(1), vp[:, 3:].sum(1)], 1), rtol=1e-10, atol=1e-12)


def test_copula_scalar_nu_is_broadcast():
    cov = np.array([[900.0, 300.0], [300.0, 400.0]])
    x = np.random.default_rng(5).normal(0, 40, (10, 2))
    a, b = GaussianCopulaSkewT(np.zeros(2), cov, 6.0, 0.03), GaussianCopulaSkewT(np.zeros(2), cov, np.array([6.0, 6.0]), 0.03)
    np.testing.assert_allclose(a.logpdf(x), b.logpdf(x), rtol=1e-14)
    # per-bus nu: marginals are the 1-D SkewT with each bus's nu
    d = GaussianCopulaSkewT(np.zeros(2), np.diag([900.0, 400.0]), np.array([5.0, 12.0]), np.array([0.04, -0.05]))
    expect = SkewT(0.0, 30.0, 5.0, 0.04).logpdf(x[:, 0]) + SkewT(0.0, 20.0, 12.0, -0.05).logpdf(x[:, 1])
    np.testing.assert_allclose(d.logpdf(x), expect, rtol=1e-10)


def test_copula_marginals_are_univariate_skew_t():
    cov = np.diag([900.0, 400.0])
    d = GaussianCopulaSkewT(np.array([2.0, -1.0]), cov, 8.0, np.array([0.05, -0.1]))
    x = np.array([[-80.0, 5.0], [0.0, 0.0], [30.0, -70.0], [150.0, 120.0]])
    expect = SkewT(2.0, 30.0, 8.0, 0.05).logpdf(x[:, 0]) + SkewT(-1.0, 20.0, 8.0, -0.1).logpdf(x[:, 1])
    np.testing.assert_allclose(d.logpdf(x), expect, rtol=1e-10)
    s = d.sample(2**18, np.random.default_rng(3))
    assert (np.abs(s.mean(0) - [2.0, -1.0]) < 4 * np.array([30.0, 20.0]) / 2**9).all()
    np.testing.assert_allclose(s.std(0), [30.0, 20.0], rtol=0.02)
