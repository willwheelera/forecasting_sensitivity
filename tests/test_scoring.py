import numpy as np
import scipy.stats
from scipy.integrate import quad

from lmpsens import scoring


def test_logpdf_matches_scipy_and_normalised():
    mu, sd = 3.0, 2.0
    for u in (0.0, 0.1, 0.25):
        x = np.linspace(-20, 25, 7)
        got = scoring.t_logpdf(x, np.full(7, mu), np.full(7, sd), np.full(7, u))
        if u == 0:
            ref = scipy.stats.norm.logpdf(x, mu, sd)
        else:
            nu = 1 / u
            ref = scipy.stats.t.logpdf(x, nu, mu, sd * np.sqrt((nu - 2) / nu))
        assert np.allclose(got, ref)
        f = lambda v: np.exp(scoring.t_logpdf(np.array([v]), np.array([mu]), np.array([sd]), np.array([u]))[0])
        assert abs(quad(f, -np.inf, np.inf)[0] - 1) < 1e-6
        var = quad(lambda v: (v - mu) ** 2 * f(v), -np.inf, np.inf)[0]
        assert abs(var - sd**2) < 1e-4 * sd**2 or u == 0.25 and abs(var - sd**2) < 1e-2


def test_coverage_and_sums():
    rng = np.random.default_rng(0)
    n = 200000
    u = np.full(n, 0.2)
    mu, sd = np.full(n, 1.0), np.full(n, 5.0)
    x = scoring.t_ppf(rng.uniform(size=n), mu, sd, u)             # exact draws from the predictive law
    day = np.arange(n) % 10
    zone = np.zeros(n, int)
    sums, cnt = scoring.day_sums(x, mu, sd, u, day, zone, 10, 1)
    rmse, ld, cov = scoring.metrics(sums.sum(-1), cnt.sum(-1))
    assert abs(cov[0] - 0.9) < 0.005 and abs(rmse[0] - 5.0) < 0.1
    assert np.allclose(sums[1].sum(), scoring.t_logpdf(x, mu, sd, u).sum())


def test_logpdf_tiny_u_is_gaussian():
    """u > 0 from round-off (nu ~ 1e17) must give the Gaussian limit, not a cancelled gammaln difference."""
    x = np.array([0.0, 1.5, -3.0])
    ref = scipy.stats.norm.logpdf(x, 0.0, 2.0)
    for u in (1e-8, 1e-12, 1.4e-17, 1e-30):
        got = scoring.t_logpdf(x, np.zeros(3), np.full(3, 2.0), np.full(3, u))
        assert np.allclose(got, ref, atol=1e-6)
