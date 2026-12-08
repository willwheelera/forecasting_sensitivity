"""experiments.tail_band.ratio_band: gradient and linear-response range of the tail mean T against a closed form.

X ~ N(mu, sd), lambda a piecewise-constant price of X (as an LMP in net load), parameters (mu, log sd) with independent
changes (Delta_mu, Delta_ls). T(mu, ls) = c + E[(lambda - c)+] / P(lambda > c) is exact from normal cdfs; its gradient by a
central finite difference of the closed form; B_exact = sqrt(sum_j (dT/dtheta_j Delta_j)^2)."""
import numpy as np
from scipy import stats

from experiments import case118_nested as cn
from experiments.tail_band import ratio_band

EDGES, PRICES, C = np.array([0.0, 1.0]), np.array([30.0, 40.0, 100.0]), 35.0  # $/MWh


def exact_T(mu, ls):
    """Closed-form T for lambda = PRICES[searchsorted(EDGES, X)], X ~ N(mu, exp(ls))."""
    F = stats.norm.cdf((EDGES - mu) / np.exp(ls))
    p = np.diff(np.r_[0.0, F, 1.0])  # probability of each price step
    P = p[PRICES > C].sum()
    return C + (p * np.maximum(PRICES - C, 0)).sum() / P


def test_ratio_band_matches_closed_form():
    mu, ls, n = 0.3, np.log(0.8), 400_000
    dvec = np.array([0.15, 0.1])
    x = mu + np.exp(ls) * np.random.default_rng(1).standard_normal(n)
    lam = PRICES[np.searchsorted(EDGES, x)][:, None]
    z = (x - mu) / np.exp(ls)
    S = np.column_stack([z / np.exp(ls), z**2 - 1])  # scores d log phi / d mu, d / d log sd
    call = lambda fc, **kw: {"g": cn.band(lambda lo, hi: S[lo:hi], n, fc, dvec, 0.0, **kw)}
    r = ratio_band(call, lam, np.array([C]))["g"]
    h = 1e-5
    grad = np.array([(exact_T(mu + h, ls) - exact_T(mu - h, ls)) / (2 * h),
                     (exact_T(mu, ls + h) - exact_T(mu, ls - h)) / (2 * h)])
    B_exact = np.sqrt(((grad * dvec) ** 2).sum())
    assert abs(r["T"][0] - exact_T(mu, ls)) < 4 * r["se_T"][0]
    np.testing.assert_allclose(r["grad"][:, 0], grad, rtol=0.05)
    np.testing.assert_allclose(r["Sigma"], np.diag(dvec**2), atol=1e-15)
    np.testing.assert_allclose(np.sqrt(r["grad"][:, 0] @ r["Sigma"] @ r["grad"][:, 0]), r["B_naive"][0], rtol=1e-10)
    assert abs(r["B"][0] - B_exact) < 4 * r["se_B"][0]
    assert r["se_B"][0] < 0.05 * B_exact


def _rep_B2(seed, n, mu=0.3, ls=np.log(0.8), dvec=np.array([0.15, 0.1])):
    """One repeat of the closed-form case: (B2, se_B2, se_B2_noplugin)."""
    x = mu + np.exp(ls) * np.random.default_rng(seed).standard_normal(n)
    lam = np.array(PRICES)[np.searchsorted(EDGES, x)][:, None]
    z = (x - mu) / np.exp(ls)
    S = np.column_stack([z / np.exp(ls), z**2 - 1])
    call = lambda fc, **kw: {"g": cn.band(lambda lo, hi: S[lo:hi], n, fc, dvec, 0.0, **kw)}
    r = ratio_band(call, lam, np.array([C]))["g"]
    return r["B2"][0], r["se_B2"][0], r["se_B2_noplugin"][0]


def test_ratio_band_se_calibrated():
    """sd of B2 over 100 repeats (seeds 100-199, n = 2e4) matches mean se_B2; dropping the plug-in terms inflates it."""
    R = np.array([_rep_B2(100 + i, 20_000) for i in range(100)])
    sd = R[:, 0].std(ddof=1)
    # observed 0.92; the sd from 100 repeats has rel se ~0.07; without the plug-in terms the ratio is 1.21 and fails
    assert abs(R[:, 1].mean() / sd - 1) < 0.15
    assert R[:, 2].mean() / R[:, 1].mean() > 1.2  # plug-in terms shrink se by ~1.31 here
