import numpy as np
from scipy import integrate

from experiments import pjm5_family as pf
from lmpsens import matched
from lmpsens.distributions import SkewT, _jf_ab, jf_skewness
from lmpsens.exact1d import PiecewiseConstant


def test_skewt_moments_match_closed_skewness_and_quadrature():
    nu, g = 8.0, 0.05
    sk, ek = matched.skewt_std_moments(nu, g)
    a, b, _, _ = _jf_ab(nu, g)
    assert abs(sk - jf_skewness(a, b)) < 1e-10
    d = SkewT(0.0, 1.0, nu, g)
    x, dx = np.linspace(-4000, 4000, 1_600_001), 0.005
    f = np.exp(d.logpdf(x)) * dx
    m = f @ x
    k = f @ (x - m) ** 4 / (f @ (x - m) ** 2) ** 2 - 3
    assert abs(k - ek) < 1e-3  # trapezoid on a finite range; tail beyond 4000 sd is ~1e-15


def test_matched_distributions_have_the_same_four_moments():
    sk, ek = matched.skewt_std_moments(8.0, 0.05)
    x, dx = pf.grid()
    ref = pf.quad_moments(SkewT(0.0, pf.SIGMA, 8.0, 0.05), x, dx)
    a, b = matched.match_johnson_su(sk, ek)
    m, s = matched.match_mixture(0.2, sk, ek)
    for d in (matched.JohnsonSU(0.0, pf.SIGMA, a, b), matched.GaussMixture(0.0, pf.SIGMA, 0.2, tuple(m), tuple(s))):
        q = pf.quad_moments(d, x, dx)
        np.testing.assert_allclose(np.array(q) / [pf.SIGMA, pf.SIGMA, 1, 1], np.array(ref) / [pf.SIGMA, pf.SIGMA, 1, 1], atol=1e-6)


def test_exact_expectation_matches_quadrature_and_monte_carlo():
    pc = PiecewiseConstant(np.array([-50.0, 40.0, 120.0]), np.array([[10.0], [20.0], [60.0], [1000.0]]))
    sk, ek = matched.skewt_std_moments(8.0, 0.05)
    a, b = matched.match_johnson_su(sk, ek)
    d = matched.JohnsonSU(0.0, 80.0, a, b)
    p = pc.region_probs(d)
    exact = pf.functionals(p, pc.levels)["excess>50"][0]
    quad = integrate.quad(lambda x: max(pc(x)[0] - 50, 0) * np.exp(d.logpdf(x)), -400, 3000, points=[-50, 40, 120], limit=200)[0]
    assert abs(exact - quad) < 1e-6 * exact
    x = d.sample(400_000, np.random.default_rng(1))
    y = np.maximum(pc(x)[:, 0] - 50, 0)
    assert abs(y.mean() - exact) < 4 * y.std() / np.sqrt(len(x))


def test_distance_quadrature_matches_gaussian_closed_forms():
    from lmpsens.distributions import Gaussian

    x, dx = pf.grid()
    m1, s1, m2, s2 = 0.0, 80.0, 30.0, 100.0
    a, b = Gaussian(m1, s1), Gaussian(m2, s2)
    d = pf.distances(a, b, x, dx)  # nu = a, eta = b
    kl = lambda ma, sa, mb, sb: np.log(sb / sa) + (sa**2 + (ma - mb) ** 2) / (2 * sb**2) - 0.5  # KL(N_a || N_b)
    assert abs(d["sqrt(2KL(nu||eta))"] ** 2 / 2 - kl(m1, s1, m2, s2)) < 1e-9
    assert abs(d["sqrt(2KL(eta||nu))"] ** 2 / 2 - kl(m2, s2, m1, s1)) < 1e-9
    bc = np.sqrt(2 * s1 * s2 / (s1**2 + s2**2)) * np.exp(-((m1 - m2) ** 2) / (4 * (s1**2 + s2**2)))
    assert abs(d["Hellinger"] - np.sqrt(1 - bc)) < 1e-6
    # L1 = 2 |F_a - F_b| summed over the two crossing points of the densities
    r = np.roots([1 / s1**2 - 1 / s2**2, -2 * (m1 / s1**2 - m2 / s2**2), m1**2 / s1**2 - m2**2 / s2**2 + 2 * np.log(s1 / s2)])
    r = np.sort(r.real)
    Fa, Fb = a.cdf(r), b.cdf(r)
    tv = (Fa[0] - Fb[0]) - (Fa[1] - Fb[1]) if s1 < s2 else -(Fa[0] - Fb[0]) + (Fa[1] - Fb[1])
    assert abs(d["L1"] - 2 * abs(tv)) < 1e-6
