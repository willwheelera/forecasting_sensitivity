"""GaussianCopulaT with nu -> large approaches the Gaussian (MvGaussian with the same mean and covariance)."""

import numpy as np

from lmpsens.distributions import GaussianCopulaT, MvGaussian

MU = np.array([1.0, -2.0, 0.5])
SD = np.array([3.0, 1.5, 8.0])
R = np.array([[1, 0.5, 0.2], [0.5, 1, -0.3], [0.2, -0.3, 1]])
COV = np.outer(SD, SD) * R


def test_large_nu_copula_logpdf_and_samples_match_gaussian():
    g, c = MvGaussian(MU, COV), GaussianCopulaT(MU, COV, 1e6)
    x = g.sample(500, np.random.default_rng(1))
    np.testing.assert_allclose(c.logpdf(x), g.logpdf(x), atol=1e-4)
    u = np.random.default_rng(2).uniform(size=(500, 3))
    np.testing.assert_allclose(c.transform(u), g.transform(u), atol=1e-3 * SD.max())


def test_large_nu_copula_scores_match_gaussian():
    tan = [(np.array([1.0, 0, 0]), np.zeros((3, 3)), 0.0), (np.zeros(3), 2 * COV, 0.0),
           (np.zeros(3), np.diag([0, 0, 1.0]) * COV[2, 2] * 2, 0.0)]
    x = MvGaussian(MU, COV).sample(300, np.random.default_rng(3))
    lp_g, s_g = MvGaussian(MU, COV).scores(x, tan)
    lp_c, s_c = GaussianCopulaT(MU, COV, 1e6).scores(x, tan)
    np.testing.assert_allclose(lp_c, lp_g, atol=1e-4)
    np.testing.assert_allclose(s_c, s_g, atol=1e-3)


def test_from_latent_large_nu_matches_gaussian():
    w = np.random.default_rng(5).normal(size=(400, 3))
    ref = MvGaussian(MU, COV).from_latent(w)
    for nu in (100, 1e4, 1e6):
        x = GaussianCopulaT(MU, COV, nu).from_latent(w)
        assert np.isfinite(x).all()
        # t_nu quantile differs from the normal by O(z^3 / nu) in sd units, so the tolerance scales with 1/nu
        np.testing.assert_allclose(x, ref, atol=SD.max() * max(2e-3, 60 / nu))


def test_from_latent_round_trip():
    w = np.random.default_rng(6).normal(size=(400, 3))
    for nu in (5, 100, 1e4):
        c = GaussianCopulaT(MU, COV, nu)
        np.testing.assert_allclose(c.to_latent(c.from_latent(w)), w, atol=1e-6)


def test_t_marginal_large_nu_far_tail():
    from scipy import stats

    from lmpsens.distributions import _t_marginal
    y = np.array([-40.0, -8.0, -3.0, 0.0, 3.0, 8.0, 40.0])
    z, dT = _t_marginal(y, 1e5, True)
    assert np.isfinite(z).all() and np.isfinite(dT).all()  # dT = d/dnu T / phi(z), nonzero in the far tail
    assert np.all(dT[[0, -1]] != 0)
    ok = np.abs(y) < 20  # scipy's own sf underflows to 0 (z = inf) at |y| = 40
    np.testing.assert_allclose(z[ok], -np.sign(y[ok]) * stats.norm.ppf(stats.t.cdf(-np.abs(y[ok]), 1e5)), atol=1e-6, rtol=1e-6)
    # beyond that, the log tail gives the finite score, just below the normal limit |y| = 40
    assert np.all((np.abs(z[~ok]) > 39.5) & (np.abs(z[~ok]) < 40.0))


def test_nu_score_far_tail_matches_finite_difference():
    """scores with a d/dnu tangent at |y| = 40 (nu = 1e4, past sf underflow) against a central difference in nu of a
    reference log density built through the log tail (scipy's logpdf is -inf there)."""
    from scipy import special

    from lmpsens.distributions import _t_logpdf, _t_logsf
    nu, sd = 1e4, np.sqrt(np.diag(COV))
    x = (MU + sd * np.sqrt((nu - 2) / nu) * np.array([[40.0, 0.5, -0.3], [-0.2, 40.0, 1.0]]))

    def logp(n):
        scale = sd * np.sqrt((n - 2) / n)
        y = (x - MU) / scale
        z = -np.sign(y) * -special.ndtri_exp(_t_logsf(np.abs(y), n))
        corr = COV / np.outer(sd, sd)
        lphi = -0.5 * z**2 - 0.5 * np.log(2 * np.pi)
        return (-0.5 * np.einsum("ni,ij,nj->n", z, np.linalg.inv(corr), z) - 0.5 * np.linalg.slogdet(2 * np.pi * corr)[1]
                - lphi.sum(1) + (_t_logpdf(y, n) - np.log(scale)).sum(1))

    zero = (np.zeros(3), np.zeros((3, 3)), 1.0)
    _, s = GaussianCopulaT(MU, COV, nu).scores(x, [zero])
    h = 1e-2 * nu
    fd = (logp(nu + h) - logp(nu - h)) / (2 * h)
    assert np.isfinite(s).all()
    np.testing.assert_allclose(s[:, 0], fd, rtol=1e-3, atol=1e-9)


def test_from_latent_far_tail_finite():
    """w from -45 to 45 across the table edge (z ~ 34.5 or less): finite, sign of w, strictly increasing in w_0
    (others 0, so x_0 depends on w_0 alone), and to_latent(from_latent(w)) = w wherever to_latent is finite."""
    w0 = np.linspace(-45, 45, 1801)
    w = np.column_stack([w0, np.zeros_like(w0), np.zeros_like(w0)])
    for nu in (3.0, 1e4):
        c = GaussianCopulaT(MU, COV, nu)
        x = c.from_latent(w)
        assert np.isfinite(x).all()
        d = x[:, 0] - MU[0]
        assert np.all(np.sign(d[w0 != 0]) == np.sign(w0[w0 != 0]))
        assert np.all(np.diff(x[:, 0]) > 0)
        with np.errstate(all="ignore"):
            back = c.to_latent(x)
        ok = np.isfinite(back).all(1)
        assert ok.sum() > 1000
        np.testing.assert_allclose(back[ok], w[ok], atol=1e-6)
