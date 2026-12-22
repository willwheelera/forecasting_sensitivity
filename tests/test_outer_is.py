"""Outer-draw importance sampling: the latent path of zone_theta, and the weighted estimators against exact toy values."""
import numpy as np
import scipy.stats

from lmpsens import outer_is as oi
from tests.test_grid_cases import nested_toy
from lmpsens import zone_theta as zth


def toy_model():
    m = dict(nested_toy()[0], Z=3, zone=np.arange(3), nu=np.full(3, 8.0), g=np.zeros(3), b_zone=np.zeros(3), family="skewt")
    rc = dict(delta=dict(bias=0.4, spread=0.3, tail=0.05, skew=0.02), r=dict(spread=0.4, tail=0.2, skew=0.3),
              C=0.5 * np.eye(3) + 0.5, corr_pairs={("spread", "tail"): -0.45, ("bias", "tail"): -0.2})
    return m, rc


GROUPS = ("bias", "spread", "tail", "skew")


def test_default_zone_theta_unchanged():
    """Sums of the default (rng) path, recorded before the latent argument was added: the rng stream is untouched."""
    m, rc = toy_model()
    th = zth.zone_theta(np.random.default_rng(5), m, rc, GROUPS, 7)
    assert np.isclose(th["b_zone"].sum(), -1.6959441023351773, rtol=0, atol=1e-13)


def test_latent_reproduces_default():
    """The latent rows that the rng would have drawn (same stream order) give the same theta."""
    m, rc = toy_model()
    D = zth.latent_dim(m, GROUPS)
    assert D == 12
    th0 = zth.zone_theta(np.random.default_rng(5), m, rc, GROUPS, 7)
    z = np.random.default_rng(5).standard_normal((7, D))  # per draw the stream is Z normals per group in order
    th1 = zth.zone_theta(np.random.default_rng(99), m, rc, GROUPS, 7, latent=z)
    for k in ("b_zone", "log_s", "inv_nu", "g"):
        np.testing.assert_array_equal(th0[k], th1[k])


LEVEL = 36.0


def exact_lognormal(c, a_sd=1.0):
    """V = 32 + exp(c a), a ~ N(0, 1): mean, variance, P(V > 60), 95% quantile."""
    mean = 32 + np.exp(c**2 / 2)
    var = (np.exp(c**2) - 1) * np.exp(c**2)
    return np.array([mean, var, 1 - scipy.stats.norm.cdf(np.log(LEVEL - 32) / c), 32 + np.exp(c * scipy.stats.norm.ppf(0.95))])


def check_proposal(z, logq, u, c, tol_se=4.0):
    n, D = z.shape
    logw = oi.log_std_normal(z) - logq
    v = 32 + np.exp(c * (z @ u))
    se = np.zeros(n)
    est = oi.targets(v, se, oi.norm_weights(logw), level=LEVEL)
    boot = oi.boot_targets(v, se, logw, np.random.default_rng(1), nboot=200, level=LEVEL)
    ex = exact_lognormal(c)
    assert np.all(np.abs(est - ex) < tol_se * boot.std(0, ddof=1)), (est, ex, boot.std(0, ddof=1))
    return oi.ess_frac(oi.norm_weights(logw))


def test_mixture_and_inflated_toy():
    D, c = 45, 0.7
    u = np.random.default_rng(0).standard_normal(D)
    u /= np.linalg.norm(u)
    z, lq = oi.sample_mixture(np.random.default_rng(2), 40000, u, 1.0, 1.5)
    ess_m = check_proposal(z, lq, u, c)
    z, lq = oi.sample_inflated(np.random.default_rng(3), 40000, D, 1.1)
    ess_i = check_proposal(z, lq, u, c)
    assert 0.1 < ess_m < 1 and 0.1 < ess_i < 1
    # analytic E_q[w^2] of N(0, kappa^2 I): (kappa / sqrt(2 - 1 / kappa^2))^D, so ESS/n -> its inverse
    k = 1.1
    assert np.isclose(ess_i, (k / np.sqrt(2 - 1 / k**2)) ** -D, rtol=0.3)


def test_mixture_density_normalised():
    """sample_mixture draws follow log_mixture: component moments along u and orthogonal, 1-D integral of exp(log q) is 1."""
    u = np.ones(1)
    xs = np.linspace(-12, 14, 20001)[:, None]
    assert np.isclose(np.trapezoid(np.exp(oi.log_mixture(xs, u, 1.0, 1.5)), xs[:, 0]), 1.0, rtol=1e-6)
    u = np.zeros(3)
    u[0] = 1.0
    zs, _ = oi.sample_mixture(np.random.default_rng(4), 200000, u, 1.0, 1.5)
    assert abs(zs[:, 0].mean() - 0.5) < 0.02 and abs(zs[:, 0].var() - (0.5 * 1 + 0.5 * 2.25 + 0.25)) < 0.05
    assert abs(zs[:, 1].var() - 1) < 0.02


def test_truncated_nominal():
    """Self-normalised weights with a rejected region (zero weight) target the truncated nominal: z_0 < 1 gives E[z_0] = -phi(1)/Phi(1)."""
    D = 5
    u = np.eye(D)[0]
    z, lq = oi.sample_mixture(np.random.default_rng(6), 200000, u, 1.0, 1.5)
    logw = np.where(z[:, 0] < 1.0, oi.log_std_normal(z) - lq, -np.inf)
    w = oi.norm_weights(logw)
    exact = -scipy.stats.norm.pdf(1) / scipy.stats.norm.cdf(1)
    assert abs(oi.wmean(z[:, 0], w) - exact) < 0.02


def test_weighted_quantile_and_var():
    rng = np.random.default_rng(7)
    v = rng.standard_normal(2001)
    w = np.full(len(v), 1 / len(v))
    assert np.isclose(oi.wvar(v, w), v.var(ddof=1))
    assert abs(oi.wquantile(v, w, 0.5) - np.median(v)) < 1e-2
    v2 = np.concatenate([v, v])  # duplicating samples with halved weights leaves everything unchanged
    w2 = np.full(len(v2), 0.5 / len(v))
    assert np.isclose(oi.wmean(v2, w2), oi.wmean(v, w))
    assert abs(oi.wquantile(v2, w2, 0.95) - oi.wquantile(v, w, 0.95)) < 1e-2


def test_shrunk_quantiles_recover_true_spread():
    """V = theta + inner noise, theta ~ N(0, 2^2), noise sd 1.5: the shrunk 5-95% are the theta quantiles; with se = 0 they are the raw ones."""
    rng = np.random.default_rng(3)
    n, se0 = 40000, 1.5
    th = rng.normal(0, 2.0, n)
    v, se, w = th + rng.normal(0, se0, n), np.full(n, se0), np.full(n, 1 / n)
    q = oi.shrunk_quantiles(v, se, w, [0.05, 0.95])
    assert np.allclose(q, 2.0 * scipy.stats.norm.ppf([0.05, 0.95]), atol=0.1)
    assert np.abs(oi.wquantile(v, w, 0.95)) > np.abs(q[1]) + 0.3  # raw is wider
    q0 = oi.shrunk_quantiles(v, np.zeros(n), w, [0.05, 0.95])
    assert np.allclose(q0, [oi.wquantile(v, w, 0.05), oi.wquantile(v, w, 0.95)], atol=1e-3)
