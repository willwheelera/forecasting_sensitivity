import numpy as np
import scipy.integrate
import scipy.special
import pytest

from experiments.families import fit, ppf, shash_cdf, shash_logpdf, shash_ppf, shash_skewness, skewt_ppf
from lmpsens.distributions import SkewT

SH = (0.2, 1.3, 0.4, 0.7)  # xi, eta, eps, delta


def test_shash_density_cdf_ppf():
    tot = scipy.integrate.quad(lambda v: np.exp(shash_logpdf(np.array([v]), *SH))[0], -np.inf, np.inf)[0]
    assert abs(tot - 1) < 1e-7
    x = np.linspace(-15, 15, 61)
    h = 1e-5
    fd = (shash_cdf(x + h, *SH) - shash_cdf(x - h, *SH)) / (2 * h)
    np.testing.assert_allclose(fd, np.exp(shash_logpdf(x, *SH)), rtol=1e-6, atol=1e-12)
    p = np.array([1e-6, 1e-3, 0.3, 0.5, 0.9, 1 - 1e-6])
    np.testing.assert_allclose(shash_cdf(shash_ppf(p, *SH), *SH), p, rtol=1e-8)


def test_shash_skewness_monte_carlo():
    rng = np.random.default_rng(0)
    xs = shash_ppf(rng.uniform(size=2_000_000), 0, 1, 0.3, 0.8)
    m = xs - xs.mean()
    se = np.sqrt(6 / len(xs)) * 3  # loose: skewness se is larger than the Gaussian sqrt(6/n) under heavy tails
    assert abs((m**3).mean() / (m**2).mean() ** 1.5 - shash_skewness(0.3, 0.8)) < 5 * se


def test_skewt_ppf_inverts_cdf():
    d = SkewT(0.1, 1.2, 7.0, 0.08)
    p = np.array([1e-6, 1e-3, 0.2, 0.5, 0.8, 0.999, 1 - 1e-6])
    np.testing.assert_allclose(d.cdf(skewt_ppf(p, 0.1, 1.2, 7.0, 0.08)), p, rtol=1e-7)


@pytest.mark.slow
def test_fit_recovers_shash_and_skewt():
    rng = np.random.default_rng(1)
    u = rng.uniform(size=200_000)
    par, _ = fit("shash", shash_ppf(u, *SH))
    np.testing.assert_allclose([par["xi"], par["eta"], par["eps"], par["delta"]], SH, atol=0.03)
    par, _ = fit("skewt", skewt_ppf(u, 0.0, 1.0, 8.0, 0.06))
    np.testing.assert_allclose([par["mu"], par["sigma"], 1 / par["nu"], par["g"]], [0, 1, 1 / 8, 0.06], atol=0.02)
    q = ppf("skewt", par, np.array([0.5]))
    assert np.isfinite(q).all()
