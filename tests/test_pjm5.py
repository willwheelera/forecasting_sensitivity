import numpy as np
from scipy import stats

from lmpsens.dcopf import pjm5bus
from lmpsens.exact1d import find_breakpoints


def test_reproduces_li2007_900mw_case():
    # Li (2007), Section V-B
    r = pjm5bus().solve([0.0, 300.0, 300.0, 300.0, 0.0])
    np.testing.assert_allclose(r.gen, [40.0, 170.0, 0.0, 116.08, 573.92], atol=5e-3)
    np.testing.assert_allclose(r.lmp, [15.8256, 23.6798, 26.6985, 35.0, 10.0], atol=5e-5)
    np.testing.assert_allclose(r.flow[0], 379.75, atol=5e-3)


def test_reproduces_li2007_critical_load_levels():
    # Li (2007), Sections II and V: system load split equally over B, C, D
    net = pjm5bus()
    pc = find_breakpoints(lambda T: net.solve([0.0, T / 3, T / 3, T / 3, 0.0]).lmp, 500.0, 1000.0, n_grid=101)
    np.testing.assert_allclose(pc.breakpoints, [600.0, 640.0, 711.81, 742.80, 963.94], atol=5e-3)


from lmpsens.distributions import Gaussian, GaussianCopulaT, MvGaussian, MvStudentT, StudentT  # noqa: E402

COV = np.array([[900.0, 300.0], [300.0, 400.0]])


def test_mv_samples_have_requested_covariance():
    rng = np.random.default_rng(0)
    for d in (MvGaussian(np.zeros(2), COV), MvStudentT(np.zeros(2), COV, 6.0)):
        x = d.sample(400_000, rng)
        np.testing.assert_allclose(np.cov(x.T), COV, rtol=0.03)


def test_mv_reduce_to_univariate_in_1d():
    x = np.linspace(-90, 90, 7)[:, None]
    g, t = MvGaussian(np.zeros(1), np.array([[900.0]])), MvStudentT(np.zeros(1), np.array([[900.0]]), 4.0)
    np.testing.assert_allclose(g.logpdf(x), Gaussian(0.0, 30.0).logpdf(x[:, 0]), rtol=1e-10)
    np.testing.assert_allclose(t.logpdf(x), StudentT(0.0, 30.0 * np.sqrt(0.5), 4.0).logpdf(x[:, 0]), rtol=1e-10)
    u = np.random.default_rng(1).uniform(size=(50_000, 2))
    assert abs(np.mean(t.transform(u)[:, 0] > 60.0) - StudentT(0.0, 30.0 * np.sqrt(0.5), 4.0).cdf(-60.0)) < 0.004


def test_copula_t_independent_case_is_product_of_t():
    cov = np.diag([900.0, 400.0])
    x = np.array([[-80.0, 5.0], [0.0, 0.0], [30.0, -70.0], [150.0, 120.0]])
    d = GaussianCopulaT(np.zeros(2), cov, 4.0)
    s = np.sqrt(np.diag(cov) * 0.5)
    expect = StudentT(0.0, s[0], 4.0).logpdf(x[:, 0]) + StudentT(0.0, s[1], 4.0).logpdf(x[:, 1])
    np.testing.assert_allclose(d.logpdf(x), expect, rtol=1e-10)


def test_copula_t_tends_to_correlated_gaussian():
    # as nu -> inf the t marginals become Gaussian, so the density is N(0, COV)
    x = np.array([[-50.0, 10.0], [0.0, 0.0], [40.0, 35.0]])
    np.testing.assert_allclose(GaussianCopulaT(np.zeros(2), COV, 1e8).logpdf(x),
                               MvGaussian(np.zeros(2), COV).logpdf(x), rtol=1e-6)


def test_copula_t_samples_have_t_marginals_and_normal_score_correlation():
    d = GaussianCopulaT(np.zeros(2), COV, 6.0)
    x = d.sample(400_000, np.random.default_rng(2))
    np.testing.assert_allclose(x.std(0), np.sqrt(np.diag(COV)), rtol=0.02)
    t0 = StudentT(0.0, 30.0 * np.sqrt(4 / 6), 6.0)
    assert abs(np.mean(x[:, 0] > 75.0) - t0.cdf(-75.0)) < 0.001
    z = np.column_stack([stats.norm.ppf(StudentT(0.0, s * np.sqrt(4 / 6), 6.0).cdf(x[:, i]))
                         for i, s in enumerate(np.sqrt(np.diag(COV)))])
    np.testing.assert_allclose(np.corrcoef(z.T)[0, 1], 300.0 / (30.0 * 20.0), atol=0.005)


def test_t_tables_match_scipy():
    # from_latent and scores read the t and F special functions from interpolation tables
    from lmpsens.distributions import _dnu_sf, _t_from_score, _t_marginal

    rng = np.random.default_rng(3)
    for nu in (2.5, 4.0, 30.0):
        y = np.r_[0.0, rng.standard_t(nu, 20000), np.sinh(rng.uniform(0, 16, 2000)) * rng.choice([-1, 1], 2000)]
        z, dT = _t_marginal(y, nu, True)
        tail = stats.t.sf(np.abs(y), nu)
        np.testing.assert_allclose(z, -np.sign(y) * stats.norm.ppf(tail), rtol=1e-7, atol=1e-8)
        # error relative to the tail P(Y > |y|), which d/dnu of it falls like; the scipy central
        # difference itself loses accuracy where the tail is ~1e-100 and below
        dT = dT * stats.norm.pdf(z)  # _t_marginal returns d/dnu T / phi(z)
        err = np.abs(dT + np.sign(y) * _dnu_sf(stats.t.sf, np.abs(y), nu)) / tail
        assert err[np.abs(y) < 1e3].max() < 1e-5 and err.max() < 1e-4
        zz = np.r_[0.0, rng.standard_normal(20000), rng.uniform(-12, 12, 2000)]
        np.testing.assert_allclose(_t_from_score(zz, nu), -np.sign(zz) * stats.t.ppf(stats.norm.cdf(-np.abs(zz)), nu),
                                   rtol=1e-7, atol=1e-9)
    for k, nu in ((2, 4.0), (3, 4.0), (3, 8.0)):
        d = MvStudentT(np.zeros(k), np.eye(k), nu)
        w = np.vstack([np.zeros(k), rng.standard_normal((20000, k)) * rng.uniform(0, 2.5, (20000, 1))])
        np.testing.assert_allclose(d.to_latent(d.from_latent(w)), w, rtol=1e-7, atol=1e-9)


def test_fisher_information_matches_gaussian_closed_form():
    """Sampled Fisher information of a 3-D Gaussian along mean and covariance tangents is within 4 se
    of the closed form: S^-1 for mean pairs, tr(S^-1 C_a S^-1 C_b) / 2 for covariance pairs, 0 across."""
    from lmpsens.estimators import fisher_information

    std = np.array([36.0, 22.0, 22.0])
    S = np.outer(std, std) * (0.5 * np.eye(3) + 0.5)
    C = [2 * S, np.outer(std, std) * (np.ones((3, 3)) - np.eye(3))]  # log s, rho
    tan = [(np.eye(3)[j], np.zeros((3, 3)), 0.0) for j in range(3)] + [(np.zeros(3), c, 0.0) for c in C]
    I, se = fisher_information(MvGaussian(np.zeros(3), S), tan, 2**18, np.random.default_rng(0))
    Si = np.linalg.inv(S)
    exact = np.zeros((5, 5))
    exact[:3, :3] = Si
    exact[3:, 3:] = [[0.5 * np.trace(Si @ a @ Si @ b) for b in C] for a in C]
    assert (np.abs(I - exact) < 4 * se + 1e-15).all(), (I - exact) / se
