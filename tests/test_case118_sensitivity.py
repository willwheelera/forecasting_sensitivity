"""Closed-form scores of experiments/case118_sensitivity against lmpsens.distributions and finite differences."""

import numpy as np
import pytest

from experiments.case118_sensitivity import band, scores
from lmpsens.distributions import GaussianCopulaT, MvGaussian
from lmpsens.estimators import score_function

K, NU = 4, 4.0
SD = np.array([1.0, 2.5, 0.4, 7.0])


def tangents():
    """(a, C, eta) per parameter in the column order of `scores`: b_i (mu_i = b_i sd_i), log s_i, rho, 1/nu."""
    D = np.diag(SD**2)
    tan = [(SD[i] * np.eye(K)[i], np.zeros((K, K)), 0.0) for i in range(K)]
    tan += [(np.zeros(K), 2 * SD[i] ** 2 * np.diag(np.eye(K)[i]), 0.0) for i in range(K)]
    tan.append((np.zeros(K), np.outer(SD, SD) - D, 0.0))
    tan.append((np.zeros(K), np.zeros((K, K)), -NU**2))  # d nu / d(1/nu) = -nu^2
    return tan


@pytest.mark.parametrize("model", ["gauss", "tcopula"])
def test_scores_match_library(model):
    rng = np.random.default_rng(0)
    x = rng.standard_t(3, size=(50, K)) * SD
    tan = tangents()
    if model == "gauss":
        ref = MvGaussian(np.zeros(K), np.diag(SD**2)).scores(x, tan[:-1])[1]
        np.testing.assert_allclose(scores(model, x, SD)[:, :-1], ref, rtol=1e-9, atol=1e-9)
        assert (scores(model, x, SD)[:, -1] == 0).all()
    else:
        ref = GaussianCopulaT(np.zeros(K), np.diag(SD**2), NU).scores(x, tan)[1]
        np.testing.assert_allclose(scores(model, x, SD), ref, rtol=1e-6, atol=1e-6)


def test_tcopula_scores_finite_difference():
    """Central differences of GaussianCopulaT.logpdf in each parameter, incl. 1/nu at fixed sd and rho."""
    rng = np.random.default_rng(1)
    x = rng.standard_t(3, size=(20, K)) * SD
    S = scores("tcopula", x, SD)
    h = 1e-5

    def logp(b=np.zeros(K), ls=np.zeros(K), rho=0.0, tau=1 / NU):
        sd = SD * np.exp(ls)
        cov = np.outer(sd, sd) * ((1 - rho) * np.eye(K) + rho)
        return GaussianCopulaT(b * SD, cov, 1 / tau).logpdf(x)

    for i in range(K):
        e = h * np.eye(K)[i]
        np.testing.assert_allclose(S[:, i], (logp(b=e) - logp(b=-e)) / (2 * h), rtol=1e-5, atol=1e-6)
        np.testing.assert_allclose(S[:, K + i], (logp(ls=e) - logp(ls=-e)) / (2 * h), rtol=1e-5, atol=1e-6)
    np.testing.assert_allclose(S[:, 2 * K], (logp(rho=h) - logp(rho=-h)) / (2 * h), rtol=1e-5, atol=1e-6)
    np.testing.assert_allclose(S[:, -1], (logp(tau=1 / NU + h) - logp(tau=1 / NU - h)) / (2 * h), rtol=1e-5, atol=1e-5)


def test_band_independent_and_common():
    """band() on exact (noise-free) derivatives: B^2 = |g|^2 (r = 0) and (sum g)^2 (r = 1); noise correction >= 0."""
    rng = np.random.default_rng(2)
    n = 4000
    S = rng.standard_normal((n, 3))
    f = (S @ np.array([1.0, -2.0, 0.5]))[:, None] + rng.standard_normal((n, 1))
    fc = (f - f.mean(0)) * n / (n - 1)
    g = 0.3 * S.T @ fc / n
    B0, Bn0, se0, _, g0, se_g = band(S, fc, 0.3, 0.0)
    B1, Bn1, _, _, _, _ = band(S, fc, 0.3, 1.0)
    est, se_ref = score_function(f, S)
    np.testing.assert_allclose(g0, 0.3 * est, rtol=1e-12)
    np.testing.assert_allclose(se_g, 0.3 * se_ref, rtol=1e-3)
    np.testing.assert_allclose(Bn0, np.sqrt((g**2).sum(0)))
    np.testing.assert_allclose(Bn1, np.abs(g.sum(0)))
    assert (B0 <= Bn0).all() and (B1 <= Bn1).all()
    assert abs(B0[0] - 0.3 * np.sqrt(1 + 4 + 0.25)) < 4 * se0[0]
