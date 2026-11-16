"""experiments/case118_is: the tabulated (fixed-theta) mixture draws and weights against the exact path, the
reweighted settings variance against quadrature, and the restricted-multinomial bootstrap against a plain bootstrap."""

import numpy as np
import scipy.integrate

from experiments.case118_is import bootstrap_counts, heavy_shape, sample_mixture, setting_values
from lmpsens.distributions import SkewT

K = 5
COMPS = [np.array([0, 2]), np.array([3]), np.array([1, 2, 4])]
PI = np.array([0.5, 0.3, 0.2])
E_TOL = 1e-6  # relative |de| / max(1, |e|); achieved 8.9e-8 (abs 1.1e-6 at |e| = 17; nu_q ~ 3.03, heaviest in use)


def corr(seed):
    A = np.random.default_rng(seed).standard_normal((K, K + 3))
    C = A @ A.T
    d = np.sqrt(np.diag(C))
    return C / np.outer(d, d)


def test_table_draws_match_exact():
    """sample_mixture(table_scores=True) vs exact on 20k seeded draws (alpha 0.9, c 0.2, nu 7.708, g 0.0095): the
    target's columns are identical, the heavier components' draws agree to E_TOL, log w to 1e-6."""
    R = corr(0)
    nu, g = np.full(K, 7.708), np.full(K, 0.0095)
    args = (20_000, 0.0, 1.0, np.ones(K), R, nu, g, COMPS, PI, 0.9, 0.2)
    x0, lw0, c0 = sample_mixture(np.random.default_rng(1), *args)
    x1, lw1, c1 = sample_mixture(np.random.default_rng(1), *args, table_scores=True)
    np.testing.assert_array_equal(c1, c0)
    q = np.zeros(x0.shape, bool)  # cells drawn from a heavier component
    for mi, cols in enumerate(COMPS):
        q[np.ix_(c0 == mi + 1, cols)] = True
    assert q.sum() > 1000
    np.testing.assert_array_equal(x1[~q], x0[~q])
    rel = np.abs(x1[q] - x0[q]) / np.maximum(1.0, np.abs(x0[q]))
    assert rel.max() < E_TOL, rel.max()
    assert np.abs(lw1 - lw0).max() < 1e-6  # achieved 5.3e-7, mostly from the shifted draws themselves


def test_reweighted_variance_matches_quadrature():
    """1-D: samples from h = (1 - 0.95) p + 0.95 p_h (1/nu + 0.27), event e > 4. For settings q_s = (1 - alpha) p +
    alpha p_c (1/nu + c), mean over the h samples of (p/h)(p/q_s) f minus P^2 against the quadrature
    Var_s = int_4^inf p^2 / q_s de - P^2, within 4 se (se from the per-sample sd of (p/h)(p/q_s) f)."""
    nu, g, t = np.array([7.708]), np.array([0.0095]), 4.0
    comps, pi = [np.array([0])], np.array([1.0])
    n = 200_000
    x, lw, _, E, z = sample_mixture(np.random.default_rng(11), n, 0.0, 1.0, np.ones(1), np.eye(1), nu, g, comps, pi,
                                    0.95, 0.27, table_scores=True, latent=True)
    F = x > t
    i = np.flatnonzero(F[:, 0])
    settings = [(0.5, 0.12, pi), (0.9, 0.2, pi), (0.95, 0.27, pi), (0.8, 0.27, pi)]
    V, _ = setting_values(E[i], z[i], F[i], lw[i], np.eye(1), nu, g, comps, settings)
    p = SkewT(0.0, 1.0, nu[0], g[0])
    P = scipy.integrate.quad(lambda e: np.exp(p.logpdf(np.array([e]))[0]), t, np.inf, epsrel=1e-12)[0]
    for (alpha, c, _), Vs in zip(settings, V):
        pc = SkewT(0.0, 1.0, heavy_shape(nu, g, c)[0][0], g[0])

        def ratio(e):
            lp, lc = p.logpdf(np.array([e]))[0], pc.logpdf(np.array([e]))[0]
            return np.exp(2 * lp - np.logaddexp(np.log1p(-alpha) + lp, np.log(alpha) + lc))

        exact = scipy.integrate.quad(ratio, t, np.inf, epsrel=1e-12)[0] - P**2
        v = np.zeros(n)
        v[i] = Vs[:, 0]
        est, se = v.mean() - P**2, v.std(ddof=1) / np.sqrt(n)
        assert abs(est - exact) < 4 * se, (alpha, c, est, exact, se)
        assert se < 0.1 * exact  # the check has power: se 2-6 % of Var_s here


def test_bootstrap_counts_match_plain_bootstrap():
    """Counts drawn only for the nonzero rows give the same bootstrap distribution of the gain p (1 - p) / var as
    resampling all rows: means and sds of 2000 resamples each agree within Monte Carlo error."""
    rng = np.random.default_rng(2)
    n = 5000
    H = np.where(rng.random((n, 2)) < [0.01, 0.03], rng.exponential(1.0, (n, 2)), 0.0)
    p = np.array([0.01, 0.03])
    nz = np.flatnonzero((H != 0).any(1))
    C = bootstrap_counts(n, len(nz), 2000, np.random.default_rng(3))
    m1, m2 = C @ H[nz] / n, C @ H[nz] ** 2 / n
    gb = p * (1 - p) / ((m2 - m1**2) * n / (n - 1))
    r2 = np.random.default_rng(4)
    gp = np.array([p * (1 - p) / H[r2.integers(0, n, n)].var(0, ddof=1) for _ in range(2000)])
    se_mean = np.sqrt((gb.var(0) + gp.var(0)) / 2000)
    assert (np.abs(gb.mean(0) - gp.mean(0)) < 4 * se_mean).all()
    assert (np.abs(gb.std(0) / gp.std(0) - 1) < 0.15).all()  # sd of an sd over 2000 draws ~ 2-3 %
