"""Gaussian scores of experiments/case118_nested (bias, spread, pair correlation) by finite differences, and the
noise-corrected band and toy gradients against closed forms."""

import numpy as np
import scipy.stats

from lmpsens.estimators import band, scores
from experiments.case118_nested import exact_band, toy_exact
from lmpsens.nested import nested_variance

K = 5
SD = np.array([1.0, 2.5, 0.4, 7.0, 3.0])


def corr(rng):
    A = rng.standard_normal((K, K + 2))
    C = A @ A.T
    d = np.sqrt(np.diag(C))
    return C / np.outer(d, d)


def logp(x, R, b=None, s=None):
    b = np.zeros(K) if b is None else b
    s = np.ones(K) if s is None else s
    ss = s * SD
    return scipy.stats.multivariate_normal.logpdf(x, b * SD, np.outer(ss, ss) * R)


def test_scores_finite_difference():
    """Central differences of the Gaussian log p in each b_i, s_i and rho_ij, at a non-base point (b, s != 0, 1)."""
    rng = np.random.default_rng(0)
    R = corr(rng)
    b0, s0 = 0.3 * rng.standard_normal(K), 1 + 0.2 * rng.random(K)
    x = rng.standard_normal((30, K)) * SD * 1.5
    ss = s0 * SD
    Sinv = np.linalg.inv(np.outer(ss, ss) * R)
    mu = b0 * SD
    h = 1e-6
    Sb, Ss, Sr = (scores(g, x, mu, SD, Sinv, s0) for g in ("bias", "spread", "rho"))
    for i in range(K):
        e = h * np.eye(K)[i]
        np.testing.assert_allclose(Sb[:, i], (logp(x, R, b0 + e, s0) - logp(x, R, b0 - e, s0)) / (2 * h), rtol=1e-5, atol=1e-6)
        np.testing.assert_allclose(Ss[:, i], (logp(x, R, b0, s0 + e) - logp(x, R, b0, s0 - e)) / (2 * h), rtol=1e-5, atol=1e-6)
    for p, (i, j) in enumerate(zip(*np.triu_indices(K, 1))):
        E = np.zeros((K, K))
        E[i, j] = E[j, i] = h
        np.testing.assert_allclose(Sr[:, p], (logp(x, R + E, b0, s0) - logp(x, R - E, b0, s0)) / (2 * h), rtol=1e-5, atol=1e-6)


def test_toy_gradient_finite_difference():
    rng = np.random.default_rng(1)
    R = corr(rng)
    w, c = rng.standard_normal(K), 2.0
    P0, grad = toy_exact(w, c, SD, R)
    h = 1e-6
    for i in range(K):
        e = h * np.eye(K)[i]
        fd_b = (toy_exact(w, c, SD, R, b=e)[0] - toy_exact(w, c, SD, R, b=-e)[0]) / (2 * h)
        fd_s = (toy_exact(w, c, SD, R, s=1 + e)[0] - toy_exact(w, c, SD, R, s=1 - e)[0]) / (2 * h)
        np.testing.assert_allclose(grad["bias"][i], fd_b, rtol=1e-6, atol=1e-9)
        np.testing.assert_allclose(grad["spread"][i], fd_s, rtol=1e-6, atol=1e-9)
    for p, (i, j) in enumerate(zip(*np.triu_indices(K, 1))):
        E = np.zeros((K, K))
        E[i, j] = E[j, i] = h
        fd = (toy_exact(w, c, SD, R + E)[0] - toy_exact(w, c, SD, R - E)[0]) / (2 * h)
        np.testing.assert_allclose(grad["rho"][p], fd, rtol=1e-6, atol=1e-9)


def test_band_matches_exact_and_removes_noise():
    """LR band on f = 1{w.x > c}: corrected B within a few se of the exact B for r = 0 and r = 0.4, and for a group
    whose true gradient is 0 (spread of a marginal statistic) the naive B sits on the noise floor, the corrected one not."""
    rng = np.random.default_rng(2)
    R = corr(rng)
    L = np.linalg.cholesky(np.outer(SD, SD) * R)
    Sinv = np.linalg.inv(np.outer(SD, SD) * R)
    n = 200_000
    x = rng.standard_normal((n, K)) @ L.T
    w, c = np.ones(K), 1.5 * np.sqrt(np.ones(K) @ (np.outer(SD, SD) * R) @ np.ones(K))
    f = (x @ w > c).astype(float)[:, None]
    fc = (f - f.mean(0)) * n / (n - 1)
    _, grad = toy_exact(w, c, SD, R)
    for g, P in (("bias", K), ("rho", K * (K - 1) // 2)):
        dvec = np.full(P, 0.3)
        for r in (0.0, 0.4):
            out = band(lambda lo, hi: scores(g, x[lo:hi], 0.0, SD, Sinv), n, fc, dvec, r, batch=50_000)
            Bx = exact_band({g: grad[g]}, {g: dvec}, {g: r})[g]
            assert abs(out["B2"][0] - Bx**2) < 4 * out["se_B2"][0]
            assert out["B"][0] <= out["B_naive"][0]
    # marginal of bus 0: d/d rho = 0 for every pair
    f = (x[:, 0] > 1.5 * SD[0]).astype(float)[:, None]
    fc = (f - f.mean(0)) * n / (n - 1)
    P = K * (K - 1) // 2
    out = band(lambda lo, hi: scores("rho", x[lo:hi], 0.0, SD, Sinv), n, fc, np.full(P, 0.3), 0.0, batch=50_000)
    floor = np.sqrt(out["noise"][0])
    assert out["B_naive"][0] > 0.5 * floor
    assert abs(out["B2"][0]) < 4 * out["se_B2"][0]


def test_nested_variance_unbiased():
    """sigma_I^2 estimator on Qbar_b = mu_b + noise: mean over replicates near the true between-draw variance."""
    rng = np.random.default_rng(3)
    Bn, Rn, tau, sig = 200, 50, 0.3, 2.0
    est = []
    for _ in range(300):
        mu = tau * rng.standard_normal(Bn)
        y = mu[:, None] + sig * rng.standard_normal((Bn, Rn))
        v, se, _, _ = nested_variance(y.mean(1)[:, None], y.var(1, ddof=1)[:, None], Rn)
        est.append((v[0], se[0]))
    est = np.array(est)
    assert abs(est[:, 0].mean() - tau**2) < 4 * est[:, 0].std() / np.sqrt(len(est))
    assert 0.8 < est[:, 1].mean() / est[:, 0].std() < 1.25


def test_band_cov_matches_equicorrelated_band():
    """band_cov with M = Delta^2 ((1 - r) I + r 11^T) gives the same B_naive, noise and B as band()."""
    from lmpsens.estimators import band_cov
    rng = np.random.default_rng(4)
    R = corr(rng)
    Sinv = np.linalg.inv(np.outer(SD, SD) * R)
    n = 20_000
    x = rng.standard_normal((n, K)) @ np.linalg.cholesky(np.outer(SD, SD) * R).T
    f = np.column_stack([x.sum(1) > 3.0, x[:, 1] > 2.0]).astype(float)
    fc = (f - f.mean(0)) * n / (n - 1)
    d, r = 0.3, 0.4
    sc = lambda lo, hi: scores("bias", x[lo:hi], 0.0, SD, Sinv)
    a = band(sc, n, fc, np.full(K, d), r, batch=7000)
    b = band_cov(sc, n, fc, d**2 * ((1 - r) * np.eye(K) + r), batch=7000)
    for key in ("B_naive", "noise", "B"):
        np.testing.assert_allclose(b[key], a[key], rtol=1e-8)


def test_nested_cv_unbiased_and_tighter():
    """Control-variate sigma_I^2 on Qbar_b = beta t_b + u_b + noise with Var(t) known: unbiased over replicates and
    with a smaller spread than the plain estimator."""
    from lmpsens.nested import nested_cv
    rng = np.random.default_rng(5)
    Bn, Rn, Vt, beta, tau_u, sig = 100, 50, 4.0, 0.5, 0.2, 1.0
    plain, cv = [], []
    for _ in range(200):
        t = np.sqrt(Vt) * rng.standard_normal(Bn)
        mu = beta * t + tau_u * rng.standard_normal(Bn)
        y = mu[:, None] + sig * rng.standard_normal((Bn, Rn))
        Qb, s2 = y.mean(1)[:, None], y.var(1, ddof=1)[:, None]
        plain.append(nested_variance(Qb, s2, Rn)[0][0])
        cv.append(nested_cv(Qb, s2, Rn, t, Vt, rng, n_boot=50)[0][0])
    true = beta**2 * Vt + tau_u**2
    cv, plain = np.array(cv), np.array(plain)
    assert abs(cv.mean() - true) < 4 * cv.std() / np.sqrt(len(cv))
    assert cv.std() < 0.5 * plain.std()


def _copula_setup(seed=6, nu=7.0, g=0.03):
    from experiments.case118_nested import QuantileTable
    from lmpsens.copula import copula_sample
    rng = np.random.default_rng(seed)
    R = corr(rng)
    nu_k, g_k = np.full(K, nu), np.full(K, g)
    tab = QuantileTable(nu_k[:1], g_k[:1], gradients=True)
    x, z, T = copula_sample(rng.standard_normal((40, K)), 0.0, 1.0, SD, R, tab)
    return R, nu_k, g_k, tab, x, z, T


def test_copula_scores_match_library_and_differences():
    """copula_score_parts (exact and tabulated dF) against GaussianCopulaSkewT.scores along the matching tangents,
    and the 1/nu_i and g_i columns against central differences of its logpdf."""
    from lmpsens.copula import copula_score_parts
    from lmpsens.distributions import GaussianCopulaSkewT
    R, nu_k, g_k, tab, x, z, T = _copula_setup()
    cov = np.outer(SD, SD) * R
    d = GaussianCopulaSkewT(np.zeros(K), cov, nu_k, g_k)
    np.testing.assert_allclose(d.to_latent(x) @ np.linalg.cholesky(R).T, z, atol=1e-6)
    E = np.eye(K)
    tan = ([(SD[i] * E[i], np.zeros((K, K)), 0.0, 0.0) for i in range(K)]
           + [(np.zeros(K), np.diag(E[i]) @ cov + cov @ np.diag(E[i]), 0.0, 0.0) for i in range(K)]  # log s_i
           + [(np.zeros(K), np.zeros((K, K)), -nu_k[i] ** 2 * E[i], 0.0) for i in range(K)]
           + [(np.zeros(K), np.zeros((K, K)), 0.0, E[i]) for i in range(K)])
    ref = d.scores(x, tan)[1]
    for qab in (None, tab.dF_over_phi(z)):
        P_ = copula_score_parts(z, T, R, nu_k, g_k, qab)
        got = np.column_stack([P_["bias"], P_["spread"], P_["tail"], P_["skew"]])
        np.testing.assert_allclose(got, ref, rtol=1e-5, atol=1e-6)
    # rho_ij: (R^-1 z)_i (R^-1 z)_j - (R^-1)_ij against the library along C = sd_i sd_j (E_ij + E_ji)
    i, j = 1, 3
    C = np.zeros((K, K))
    C[i, j] = C[j, i] = SD[i] * SD[j]
    Rinv = np.linalg.inv(R)
    np.testing.assert_allclose(P_["Rz"][:, i] * P_["Rz"][:, j] - Rinv[i, j],
                               d.scores(x, [(np.zeros(K), C, 0.0, 0.0)])[1][:, 0], rtol=1e-6, atol=1e-7)
    # 1/nu_i and g_i by central differences of the log density
    h = 1e-5
    for i in range(K):
        e = h * E[i]
        up = GaussianCopulaSkewT(np.zeros(K), cov, 1 / (1 / nu_k + e), g_k).logpdf(x)
        dn = GaussianCopulaSkewT(np.zeros(K), cov, 1 / (1 / nu_k - e), g_k).logpdf(x)
        np.testing.assert_allclose(P_["tail"][:, i], (up - dn) / (2 * h), rtol=1e-4, atol=1e-5)
        up = GaussianCopulaSkewT(np.zeros(K), cov, nu_k, g_k + e).logpdf(x)
        dn = GaussianCopulaSkewT(np.zeros(K), cov, nu_k, g_k - e).logpdf(x)
        np.testing.assert_allclose(P_["skew"][:, i], (up - dn) / (2 * h), rtol=1e-4, atol=1e-5)


def test_quantile_table_matches_exact():
    from experiments.case118_nested import QuantileTable
    from lmpsens.distributions import _jf_ab, _jf_from_score
    rng = np.random.default_rng(7)
    nu, g = np.array([5.0, 7.7, 20.0]), np.array([-0.05, 0.01, 0.0])
    tab = QuantileTable(nu, g)
    z = rng.standard_normal((500, 3)) * 2.5
    z[0] = [8.0, -9.0, 7.6]  # outside the grid: exact path
    a, b, _, _ = _jf_ab(nu, g)
    np.testing.assert_allclose(tab.T(z), _jf_from_score(z, a, b), rtol=1e-6, atol=1e-7)


def test_toy_exact_marginal_gradient():
    """Gradient of P(x_j > c) in (b, log s, 1/nu, g) against central differences of the closed form."""
    from experiments.case118_nested import toy_exact_marginal
    c, sdj, nu, g = 2.0, 1.5, 7.0, 0.03
    P0, grad = toy_exact_marginal(c, sdj, 0.0, 1.0, nu, g)
    h = 1e-5
    f = lambda b=0.0, ls=0.0, u=1 / nu, gg=g: toy_exact_marginal(c, sdj, b, np.exp(ls), 1 / u, gg)[0]
    fd = [(f(b=h) - f(b=-h)) / (2 * h), (f(ls=h) - f(ls=-h)) / (2 * h),
          (f(u=1 / nu + h) - f(u=1 / nu - h)) / (2 * h), (f(gg=g + h) - f(gg=g - h)) / (2 * h)]
    np.testing.assert_allclose(grad, fd, rtol=1e-4, atol=1e-8)
