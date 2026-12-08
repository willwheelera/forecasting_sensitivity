"""Closed-form scores of experiments/case118_sensitivity against lmpsens.distributions and finite differences."""

import numpy as np
import pytest

from experiments.case118_sensitivity import band, common_bias, scores
from lmpsens.distributions import GaussianCopulaT, MvGaussian
from lmpsens.estimators import score_function

K, NU = 4, 4.0
SD = np.array([1.0, 2.5, 0.4, 7.0])


def tangents(b0=0.0):
    """(a, C, eta) per parameter in the column order of `scores`: b_i (mu_i = b_i sd_i), log s_i, rho, 1/nu."""
    D = np.diag(SD**2)
    tan = [(SD[i] * np.eye(K)[i], np.zeros((K, K)), 0.0) for i in range(K)]
    tan += [(b0 * SD[i] * np.eye(K)[i], 2 * SD[i] ** 2 * np.diag(np.eye(K)[i]), 0.0) for i in range(K)]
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
    o0, o1 = band(S, fc, 0.3, 0.0), band(S, fc, 0.3, 1.0)
    B0, Bn0, se0, g0, se_g = o0["B"], o0["B_naive"], o0["se_B"], o0["g"], o0["se_g"]
    B1, Bn1 = o1["B"], o1["B_naive"]
    est, se_ref = score_function(f, S)
    np.testing.assert_allclose(g0, 0.3 * est, rtol=1e-12)
    np.testing.assert_allclose(se_g, 0.3 * se_ref, rtol=1e-3)
    np.testing.assert_allclose(Bn0, np.sqrt((g**2).sum(0)))
    np.testing.assert_allclose(Bn1, np.abs(g.sum(0)))
    assert (B0 <= Bn0).all() and (B1 <= Bn1).all()
    assert abs(B0[0] - 0.3 * np.sqrt(1 + 4 + 0.25)) < 4 * se0[0]


def test_band_se_matches_replication_sd():
    """Both band functions (the sensitivity one wraps the nested one) report se(B) equal to the replication sd of
    the debiased B. Scores S = x ~ N(0, I_3), f = a.x + noise so g = delta a exactly; a = (0.5, 0.1, 0) puts one
    component near the noise floor (the chi-square term matters) and one at exactly 0."""
    from experiments import case118_nested as cn
    n, reps, delta, a = 1500, 600, 0.3, np.array([0.5, 0.1, 0.0])
    rng = np.random.default_rng(11)
    for r in (0.0, 0.5):
        Bs, ses, Bn = [], [], []
        for _ in range(reps):
            x = rng.standard_normal((n, 3))
            f = (x @ a + rng.standard_normal(n))[:, None]
            fc = (f - f.mean(0)) * n / (n - 1)
            o = band(x, fc, delta, r)
            o2 = cn.band(lambda lo, hi: x[lo:hi], n, fc, np.full(3, delta), r)
            np.testing.assert_allclose(o["se_B"], o2["se_B"])
            Bs.append(o["B"][0]), ses.append(o["se_B"][0]), Bn.append(o["B_naive"][0])
        true_B = delta * np.sqrt((1 - r) * (a**2).sum() + r * a.sum() ** 2)
        assert abs(np.mean(Bs) - true_B) < 4 * np.std(Bs) / np.sqrt(reps) + 0.1 * true_B  # sqrt of unbiased B^2 is slightly low
        assert 0.8 < np.mean(ses) / np.std(Bs, ddof=1) < 1.2, (r, np.mean(ses), np.std(Bs, ddof=1))


def _corr_scores(rng, n, k):
    """(n, k) scores with pairwise correlation 0.8 (a shared load factor), so V = cov(u)/n has large off-diagonals."""
    return np.sqrt(0.8) * rng.standard_normal((n, 1)) + np.sqrt(0.2) * rng.standard_normal((n, k))


def test_band_chi2_keeps_offdiagonals_and_probes():
    """S correlated (0.8) across k = 10, f independent N(0, 1) so g = 0 and the debiased B^2 is pure chi-square noise,
    var(B^2) = 2 tr((CV)^2). Mean reported chi2 must match the replication variance of B^2 (a diagonal-only version is
    2.4x too small at r = 0), for exact moments and for the Hutchinson path; chi2 also equals a brute-force
    2 tr((CV)^2), and a pooled two-block call equals the sum of the single-group B^2 and noise."""
    from experiments import case118_nested as cn
    n, reps, k, delta = 3000, 400, 10, 0.05
    rng = np.random.default_rng(5)
    for r in (0.0, 0.3):
        B2, chi, chiP = [], [], []
        for _ in range(reps):
            x = _corr_scores(rng, n, k)
            f = rng.standard_normal((n, 1))
            fc = (f - f.mean(0)) * n / (n - 1)
            o = band(x, fc, delta, r)
            oP = cn.band(lambda lo, hi: x[lo:hi], n, fc, np.full(k, delta), r, exact_max=0, n_probe=64, seed=len(B2))
            B2.append(o["B2"][0]), chi.append(o["chi2"][0]), chiP.append(oP["chi2"][0])
        v = np.var(B2, ddof=1)
        assert 0.8 < np.mean(chi) / v < 1.2, (r, np.mean(chi), v)
        assert 0.75 < np.mean(chiP) / v < 1.25, (r, np.mean(chiP), v)
    u = delta * x * fc
    C = (1 - r) * np.eye(k) + r
    MV = C @ np.cov(u.T, ddof=0) / n
    np.testing.assert_allclose(o["chi2"][0], 2 * np.trace(MV @ MV), rtol=1e-9)
    a, b = band(x[:, :4], fc, delta, 0.0), band(x[:, 4:], fc, delta, 0.6)
    p = band(x, fc, delta, None, blk=np.r_[np.zeros(4, int), np.ones(6, int)], rb=np.array([0.0, 0.6]))
    np.testing.assert_allclose(p["B2"], a["B2"] + b["B2"])
    np.testing.assert_allclose(p["noise"], a["noise"] + b["noise"])


def test_band_se_correlated_scores_signal():
    """Same correlated scores with a signal f = 0.5 mean(x) + noise (g != 0): se_B matches the replication sd of B."""
    n, reps, k, delta = 3000, 400, 10, 0.05
    rng = np.random.default_rng(6)
    B, se = [], []
    for _ in range(reps):
        x = _corr_scores(rng, n, k)
        f = (0.5 * x.mean(1) + rng.standard_normal(n))[:, None]
        fc = (f - f.mean(0)) * n / (n - 1)
        o = band(x, fc, delta, 0.0)
        B.append(o["B"][0]), se.append(o["se_B"][0])
    assert 0.85 < np.mean(se) / np.std(B, ddof=1) < 1.15, (np.mean(se), np.std(B, ddof=1))


def test_pooled_band_se_b2_matches_replication_sd():
    """Two groups pooled in one call (signal in both, shared f): mean reported se_B2 matches the replication sd of the
    pooled B^2 (the groups share f, so their influences are correlated)."""
    n, reps, k, delta = 3000, 400, 10, 0.05
    rng = np.random.default_rng(8)
    B2, se = [], []
    blk, rb = np.repeat([0, 1], k), np.array([0.3, 0.0])
    for _ in range(reps):
        x = np.concatenate([_corr_scores(rng, n, k), _corr_scores(rng, n, k)], 1)
        f = (0.5 * x[:, :k].mean(1) + 0.5 * x[:, k:].mean(1) + rng.standard_normal(n))[:, None]
        fc = (f - f.mean(0)) * n / (n - 1)
        o = band(x, fc, delta, None, blk=blk, rb=rb)
        B2.append(o["B2"][0]), se.append(o["se_B2"][0])
    sd = np.std(B2, ddof=1)
    assert 0.85 < np.mean(se) / sd < 1.15, (np.mean(se), sd)


def test_common_bias_cell_and_weights():
    import pandas as pd
    rows = [("season", "summer", "16-19", "A", "b", 1.0), ("season", "summer", "16-19", "B", "b", 3.0),
            ("season", "summer", "16-19", "A", "log_s", 9.0), ("season", "winter", "16-19", "A", "b", 7.0),
            ("season", "summer", "all", "A", "b", 5.0), ("month", "summer", "16-19", "A", "b", 8.0)]
    var = pd.DataFrame(rows, columns=["grouping", "period", "block", "zone", "parameter", "mean"])
    zl = pd.Series({"A": 300.0, "B": 100.0, "C": 50.0})
    assert common_bias(var, zl) == pytest.approx((300 * 1 + 100 * 3) / 400)
    assert common_bias(var, zl, "winter", "16-19") == pytest.approx(7.0)
    with pytest.raises(ValueError):
        common_bias(var, zl, "spring", "16-19")


@pytest.mark.parametrize("model", ["gauss", "tcopula"])
def test_scores_match_library_nonzero_bias(model):
    """mu0 = b0 sd; log s at fixed b (mean scales with sd), scores on the centred error x - mu0."""
    b0 = 0.31
    mu0 = b0 * SD
    rng = np.random.default_rng(2)
    x = mu0 + rng.standard_t(3, size=(50, K)) * SD
    tan = tangents(b0)
    if model == "gauss":
        ref = MvGaussian(mu0, np.diag(SD**2)).scores(x, tan[:-1])[1]
        np.testing.assert_allclose(scores(model, x - mu0, SD, b0=b0)[:, :-1], ref, rtol=1e-9, atol=1e-9)
    else:
        ref = GaussianCopulaT(mu0, np.diag(SD**2), NU).scores(x, tan)[1]
        np.testing.assert_allclose(scores(model, x - mu0, SD, b0=b0), ref, rtol=1e-6, atol=1e-6)
        h = 1e-5

        def logp(ls):
            return GaussianCopulaT(mu0 * np.exp(ls), np.diag((SD * np.exp(ls)) ** 2), NU).logpdf(x)
        e = h * np.eye(K)[1]
        np.testing.assert_allclose(scores(model, x - mu0, SD, b0=b0)[:, K + 1], (logp(e) - logp(-e)) / (2 * h),
                                   rtol=1e-5, atol=1e-6)


def test_common_bias_errors():
    import pandas as pd
    zl = pd.Series({"A": 300.0})
    var = pd.DataFrame([("season", "summer", "all", z, "b", v) for z, v in (("A", 1.0), ("B", 2.0))],
                       columns=["grouping", "period", "block", "zone", "parameter", "mean"])
    with pytest.raises(ValueError, match="without load"):
        common_bias(var, zl, "summer", "all")
    var.loc[0, "mean"] = np.nan
    with pytest.raises(ValueError, match="NaN"):
        common_bias(var, pd.Series({"A": 1.0, "B": 1.0}), "summer", "all")
