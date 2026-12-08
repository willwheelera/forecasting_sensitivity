"""Estimators of experiments/departures against synthetic data with known answers.

- lag_models: annual offsets AR(1) over 11 years (phi = 0.6) in 11 units with correlated innovations, plus noise,
  drawn here independently of lag_sim. The raw lag-1 correlation is biased low; the bias-corrected phi_hat is not.
- kurtosis: Laplace (excess kurtosis 3) or Gaussian true changes plus Gaussian noise of varying size.
- net_corr: two series with true correlation 0.5 whose sampling errors correlate at -0.6.
- sampling_corr: iid skewed (gamma) hourly errors; the bootstrap correlation of the b and log_s estimates matches the
  delta-method value (gamma/2 - b (kappa + 2)/4) / sqrt((1 - b gamma + b^2 (kappa + 2)/4) (kappa + 2)/4).
"""

import numpy as np
import pandas as pd
import pytest

from experiments import departures as nd
from experiments.dataset import ZONES
from experiments.params import daily_sums


def ar1_panel(rng, phi, U=11, Y=11, c=0.3, s=1.0, noise=0.2):
    """True offsets AR(1) over Y years in U units (innovations correlated c across units), plus N(0, noise^2)."""
    e = np.sqrt(c) * rng.standard_normal((Y, 1)) + np.sqrt(1 - c) * rng.standard_normal((Y, U))
    a = np.empty((Y, U))
    a[0] = e[0]
    for y in range(1, Y):
        a[y] = phi * a[y - 1] + np.sqrt(1 - phi**2) * e[y]
    return s * a.T + noise * rng.standard_normal((U, Y)), np.full((U, Y), noise**2)


@pytest.mark.slow
def test_lag_models_removes_small_sample_bias():
    rng = np.random.default_rng(3)
    phi = 0.6
    raw, est = [], []
    for _ in range(150):
        A, nv = ar1_panel(rng, phi)
        r = nd.lag_models(A, nv, 300, rng)
        raw.append(r["raw"][0])
        est.append(r["phi"])
    raw, est = np.array(raw), np.array(est)
    assert raw.mean() < phi - 0.15                       # the raw estimate is badly biased with 11 years
    se = est.std(ddof=1) / np.sqrt(len(est))
    assert abs(np.median(est) - phi) < 0.08, (np.median(est), se)
    assert abs(est.mean() - phi) < 4 * se + 0.03, (est.mean(), se)


def test_kurtosis_deconvolution():
    rng = np.random.default_rng(4)
    U, n = 20, 4000
    se = rng.uniform(0.5, 1.5, (U, n))
    a = rng.laplace(0, np.sqrt(0.5), (U, n))             # unit variance, excess kurtosis 3, all moments finite
    kt, ka = nd.kurtosis(a + se * rng.standard_normal((U, n)), se)
    assert abs(ka - 3) < 0.3, ka
    assert kt < ka                                       # noise dilutes the kurtosis of the raw departures
    _, k0 = nd.kurtosis(rng.standard_normal((U, n)) + se * rng.standard_normal((U, n)), se)
    assert abs(k0) < 0.2, k0


def test_net_corr_removes_correlated_noise():
    rng = np.random.default_rng(5)
    U, n, r_true, r_noise = 10, 5000, 0.5, -0.6
    z1, z2 = rng.standard_normal((2, U, n))
    a1, a2 = z1, r_true * z1 + np.sqrt(1 - r_true**2) * z2
    se1, se2 = np.full((U, n), 0.8), np.full((U, n), 1.2)
    w1, w2 = rng.standard_normal((2, U, n))
    e1, e2 = se1 * w1, se2 * (r_noise * w1 + np.sqrt(1 - r_noise**2) * w2)
    net, raw = nd.net_corr(a1 + e1, a2 + e2, se1, se2, np.full((U, n), r_noise))
    assert abs(net - r_true) < 0.03, net
    assert raw < r_true - 0.2


def test_sampling_corr_b_log_s_matches_delta_method():
    rng = np.random.default_rng(6)
    t = pd.date_range("2020-01-01", "2020-12-31 23:00", freq="h")
    k, b = 4.0, -0.5                                     # gamma shape: skewness 2/sqrt(k) = 1, excess kurtosis 6/k
    g, kap = 2 / np.sqrt(k), 6 / k
    rows = []
    for z in ZONES:
        x = (rng.gamma(k, size=len(t)) - k) / np.sqrt(k)
        rows.append(pd.DataFrame({"t": t, "zone": z, "error": 100 * (b + x), "actual": 1000.0}))
    days, n, pw, A, C = daily_sums(pd.concat(rows))
    R, _, _ = nd.sampling_corr(days, n, pw, A, C, np.array([2020]), 300, np.random.default_rng(7))
    Z = len(ZONES)
    got = np.nanmean([R[0, m, z, Z + z] for m in range(12) for z in range(Z)])
    want = (g / 2 - b * (kap + 2) / 4) / np.sqrt((1 - b * g + b**2 * (kap + 2) / 4) * (kap + 2) / 4)
    assert abs(got - want) < 0.05, (got, want)


def test_step_var_recovers_random_walk_step():
    """Departures = random walk over years (step sd 0.3, same in every unit and month) + Gaussian noise of known,
    varying se: the pooled sigma_D is recovered within its bootstrap se, and is unbiased over replications."""
    rng = np.random.default_rng(6)
    U, Y, M, step = 11, 11, 12, 0.3
    est, ses = [], []
    for _ in range(40):
        walk = np.cumsum(step * rng.standard_normal((U, Y, M)), axis=1) + rng.standard_normal((U, 1, M))
        se = rng.uniform(0.1, 0.4, (U, Y, M))
        v = walk + se * rng.standard_normal((U, Y, M))
        q, c = nd.step_terms(v, se)
        s2 = nd.step_var(q, c)
        _, s2p, _ = nd.step_boot(q, c, 300, rng)
        est.append(np.sqrt(s2.mean()))
        ses.append(np.std(np.sqrt(np.maximum(s2p.mean(1), 0)), ddof=1))
    est, ses = np.array(est), np.array(ses)
    assert abs(est[0] - step) < 3 * ses[0], (est[0], ses[0])
    assert abs(est.mean() - step) < 3 * est.std(ddof=1) / np.sqrt(len(est)) + 0.005, est.mean()
    assert 0.6 < ses.mean() / est.std(ddof=1) < 1.6, (ses.mean(), est.std(ddof=1))   # bootstrap se roughly calibrated


def test_perm_test_calibrated_and_powerful():
    """perm_test on non-overlapping year pairs: random-walk departures (months correlated within a year, zone-specific
    noise) with equal step sd in 11 zones reject at 5% about 5% of the time; one zone with 2x the step sd is
    detected most of the time."""
    rng = np.random.default_rng(8)
    U, Y, M = 11, 11, 12

    def pval(ratio):
        e = rng.standard_normal((U, Y, M))
        for m in range(1, M):
            e[..., m] = 0.7 * e[..., m - 1] + np.sqrt(1 - 0.49) * e[..., m]
        sc = np.ones(U)
        sc[0] = ratio
        se = rng.uniform(0.1, 0.4, (U, 1, 1)) * np.ones((U, Y, M))
        v = np.cumsum(0.3 * sc[:, None, None] * e, axis=1) + se * rng.standard_normal((U, Y, M))
        q, c = nd.step_terms(v, se)
        s2 = max(nd.step_var(q, c).mean(), 1e-6)
        z = (np.diff(v, axis=1) / np.sqrt(s2 + se[:, 1:] ** 2 + se[:, :-1] ** 2))[:, ::2]
        return nd.perm_test(z, 200, rng)[1]

    null = np.array([pval(1.0) for _ in range(300)])
    alt = np.array([pval(2.0) for _ in range(60)])
    assert np.mean(null < 0.05) < 0.05 + 3 * np.sqrt(0.05 * 0.95 / 300), np.mean(null < 0.05)
    assert np.mean(alt < 0.05) > 0.4, np.mean(alt < 0.05)
