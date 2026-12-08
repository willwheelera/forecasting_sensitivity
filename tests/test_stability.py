"""Large-nu stability of the Student-t and Jones-Faddy constants, scores and moments, against scipy at moderate nu
and the Gaussian limit with its 1/nu expansion at large nu; single-shape grid fallbacks; invalid JF shapes."""
import numpy as np
import pytest
from scipy import special, stats

from lmpsens import scoring
from lmpsens.distributions import (MvStudentT, SkewT, StudentT, _digamma_shift, _jf_ab, _jf_from_score, _jf_logf,
                                   _jf_normal_score, _jf_q, _lgamma_shift, _t_dnu_logpdf, _t_logpdf, jf_moments)
from lmpsens.quantile import JFGrid

Y = np.linspace(-4, 4, 9)
BIG_NU = [1e8, 1e10, 1e12, 1e14]


def test_shift_helpers_match_scipy_and_asymptotics():
    """R(x, h) = lnG(x+h) - lnG(x) - h ln x and psi(x+h) - psi(x) - h/x: scipy at moderate x (both sides of the
    series switch), the leading terms h(h-1)/(2x) and h(h-1)/(2x^2)... at large x."""
    x = np.array([0.7, 3.0, 19.0, 21.0, 150.0])
    for h in [0.5, -0.5, 1.5]:
        ref = special.gammaln(x + h) - special.gammaln(x) - h * np.log(x)
        tol = 4e-16 * (np.abs(special.gammaln(x + h)) + np.abs(special.gammaln(x)) + np.abs(h * np.log(x))) + 1e-15
        assert np.all(np.abs(_lgamma_shift(x, h) - ref) < tol)  # the reference itself loses ~eps lnG(x)
        ref = special.digamma(x + h) - special.digamma(x) - h / x
        assert np.allclose(_digamma_shift(x, h), ref, rtol=0, atol=1e-13)
    xb = np.array([1e8, 1e12, 1e15])
    assert np.abs(_lgamma_shift(np.append(x, xb), 1.0)).max() < 5e-15  # G(x + 1) = x G(x): R(x, 1) = 0
    assert np.allclose(_lgamma_shift(xb, 0.5), -1 / (8 * xb), rtol=1e-6, atol=0)
    assert np.allclose(_digamma_shift(xb, 0.5), 1 / (8 * xb**2), rtol=1e-6, atol=0)


def test_t_logpdf_scipy_and_gaussian_limit():
    for nu in [2.5, 5.0, 30.0, 1e3]:
        assert np.allclose(_t_logpdf(Y, nu), stats.t.logpdf(Y, nu), rtol=0, atol=1e-12)
    for nu in BIG_NU:  # log t_nu(y) = log phi(y) + (y^4 - 2y^2 - 1)/(4 nu) + O(nu^-2)
        exp1 = stats.norm.logpdf(Y) + (Y**4 - 2 * Y**2 - 1) / (4 * nu)
        assert np.abs(_t_logpdf(Y, nu) - exp1).max() < 1e-12


def test_t_dnu_logpdf_fd_and_expansion():
    for nu in [3.0, 10.0, 80.0]:
        h = 1e-5 * nu
        fd = (stats.t.logpdf(Y, nu + h) - stats.t.logpdf(Y, nu - h)) / (2 * h)
        assert np.allclose(_t_dnu_logpdf(Y, nu), fd, rtol=0, atol=1e-8)
        assert np.allclose(StudentT(0.0, 1.0, nu).score(Y)[:, 2], fd, rtol=0, atol=1e-8)
    for nu in BIG_NU:  # d/dnu log t_nu(y) = -(y^4 - 2y^2 - 1)/(4 nu^2) + O(nu^-3)
        ref = -(Y**4 - 2 * Y**2 - 1) / (4 * nu**2)
        assert np.abs(_t_dnu_logpdf(Y, nu) - ref).max() * nu**2 < 1e-3
        assert np.abs(StudentT(0.0, 1.0, nu).score(Y)[:, 2] - ref).max() * nu**2 < 1e-3


def test_mv_t_nu_score_fd_and_large_nu():
    """d log p / d nu at fixed covariance (tangent (0, 0, 1)): central difference of logpdf at moderate nu; O(nu^-2)
    at large nu (the old digamma difference left an absolute error ~1e-15, i.e. ~1e5 nu^-2 at nu = 1e10)."""
    cov = np.array([[1.0, 0.3], [0.3, 2.0]])
    x = np.array([[0.1, -0.4], [1.5, 2.0], [-2.0, 0.7]])
    tan = [(np.zeros(2), np.zeros((2, 2)), 1.0)]
    for nu in [4.0, 12.0]:
        h = 1e-5 * nu
        fd = (MvStudentT(np.zeros(2), cov, nu + h).logpdf(x) - MvStudentT(np.zeros(2), cov, nu - h).logpdf(x)) / (2 * h)
        assert np.allclose(MvStudentT(np.zeros(2), cov, nu).scores(x, tan)[1][:, 0], fd, rtol=0, atol=1e-8)
    for nu in [1e10, 1e12]:
        assert np.abs(MvStudentT(np.zeros(2), cov, nu).scores(x, tan)[1][:, 0]).max() * nu**2 < 50


def test_scoring_t_logpdf_scipy_and_roundoff_u():
    nu = 10.0
    s = np.sqrt((nu - 2) / nu)
    ref = stats.t.logpdf(Y / (1.3 * s), nu) - np.log(1.3 * s)
    assert np.allclose(scoring.t_logpdf(Y, 0.0, 1.3, np.full(9, 1 / nu)), ref, rtol=0, atol=1e-12)
    for u in [1e-8, 1e-12, 1e-17]:
        got = scoring.t_logpdf(Y, 0.0, 1.0, np.full(9, u))
        assert np.abs(got - scoring.t_logpdf(Y, 0.0, 1.0, np.zeros(9))).max() < 100 * u + 1e-13


def test_jf_logf_matches_scipy():
    t = np.linspace(-6, 6, 13)
    for a, b in [(1.5, 4.0), (3.0, 3.0), (6.0, 2.2), (40.0, 25.0)]:
        assert np.allclose(_jf_logf(t, a, b), stats.jf_skew_t.logpdf(t, a, b), rtol=0, atol=1e-12)


def test_skewt_zero_skew_gaussian_limit():
    for nu in BIG_NU:  # unit variance t: gap to the Gaussian is O(1/nu) with coefficient < 60 on |y| <= 4
        lp = SkewT(0.0, 1.0, nu, 0.0).logpdf(Y)
        assert np.abs(lp - stats.norm.logpdf(Y)).max() < 60 / nu + 1e-13


def test_jf_q_and_moments():
    for a, b in [(2.5, 4.0), (6.0, 3.0)]:
        for k in [1, -1]:
            v = special.gamma(a + k / 2) * special.gamma(b - k / 2) / (special.gamma(a) * special.gamma(b))
            assert np.isclose(_jf_q(k, a, b)[0], v, rtol=1e-13)
        m, s, _, _ = jf_moments(a, b)
        assert np.isclose(m, stats.jf_skew_t.mean(a, b), rtol=1e-12)
        assert np.isclose(s, stats.jf_skew_t.std(a, b), rtol=1e-12)
    for nu in BIG_NU:
        a, b, _, _ = _jf_ab(nu, 0.0)
        m, s, _, _ = jf_moments(a, b)
        assert m == 0.0 and abs(s / np.sqrt(nu / (nu - 2)) - 1) < 1e-14
        # Skewed, d = (a - b)/c = 0.25 at every nu. Laplace's method on log f = c(-log(1 + q^2)/2 + d asinh q) + ...
        # (q = T/sqrt(c)): mode q* = d/sqrt(1 - d^2), curvature c (1 - d^2)^2, so m = sqrt(c) q* + O(c^-1/2) and
        # s = 1/(1 - d^2) + O(1/c) (observed corrections 0.41/sqrt(c) and 1.25/nu).
        a, b, _, _ = _jf_ab(nu, 0.5 / nu)
        c, d = a + b, 0.25
        m, s, _, _ = jf_moments(a, b)
        assert abs(s - 1 / (1 - d * d)) < 2 / nu + 1e-12
        assert abs(m - np.sqrt(c) * d / np.sqrt(1 - d * d)) < 1 / np.sqrt(c) + 1e-14 * np.sqrt(c)


def test_grid_single_shape_fallback_cells():
    """One shape: col indexes cells (all 0..c-1); out-of-range z / T and out-of-grid shapes take the exact path."""
    gr = JFGrid(n_shape=9, n_z=61, order=4)  # small grid: only the fallback paths are under test
    sh = gr.for_shapes([6.0], [0.01])
    a, b, _, _ = _jf_ab(6.0, 0.01)
    z, col = np.array([0.3, 9.0, -8.0]), np.array([0, 1, 2])
    T, ex = sh.T_at(z, col), _jf_from_score(z, a, b)
    assert np.allclose(T[1:], ex[1:], rtol=1e-12) and abs(T[0] - ex[0]) < 1e-3  # fallback cells exact; cell 0 gridded
    Tq = np.array([0.1, 1e6, -1e6])
    Z, ex = sh.Z_at(Tq, col), _jf_normal_score(Tq, a, b)
    assert np.allclose(Z[1:], ex[1:], rtol=1e-12) and abs(Z[0] - ex[0]) < 1e-3
    out = gr.for_shapes([1000.0], [0.0])  # outside the grid's tail-weight range: exact everywhere
    a, b, _, _ = _jf_ab(1000.0, 0.0)
    assert np.allclose(out.T_at(z, col), _jf_from_score(z, a, b), rtol=1e-12)
    assert np.allclose(out.Z_at(Tq, col), _jf_normal_score(Tq, a, b), rtol=1e-12)


@pytest.mark.parametrize("nu, g", [(1e4, 1e-3), (5.0, 0.4), (5.0, -0.5), (np.nan, 0.0)])
def test_jf_ab_rejects_invalid_shape(nu, g):
    with pytest.raises(ValueError):
        _jf_ab(nu, g)


def test_jf_moments_infinite_variance_is_nan():
    """a or b == 1.0 (Python float, e.g. SkewT(nu=2, g=0)) used to raise ZeroDivisionError; the variance is infinite,
    so s is nan, while the mean (finite for a, b > 1/2) still matches scipy."""
    for a, b in [(1.0, 3.0), (3.0, 1.0), (0.8, 3.0)]:
        m, s, _, ds = jf_moments(a, b)
        assert np.isnan(s) and np.all(np.isnan(ds))
        assert np.isclose(m, stats.jf_skew_t.mean(a, b), rtol=1e-10)
    SkewT(0.0, 1.0, 2.0, 0.0)
