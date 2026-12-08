import numpy as np
from scipy import stats

from lmpsens import transform


def test_log_interval_exact_for_lognormal():
    mu, sig, floor = 1.3, 0.4, 2.0
    Q0 = floor + np.exp(mu)  # Q = floor + exp(theta), theta ~ N(mu, sig^2), at theta0 = mu
    B = np.exp(mu) * sig  # dQ/dtheta * sig
    lo, hi = transform.log_interval(Q0, B, floor)
    q = floor + stats.lognorm.ppf([0.05, 0.95], s=sig, scale=np.exp(mu))
    np.testing.assert_allclose([lo, hi], q, rtol=1e-12)


def test_logit_interval_exact_for_logistic_normal():
    mu, sig = -1.1, 0.7
    p0 = stats.logistic.cdf(mu)
    B = p0 * (1 - p0) * sig
    lo, hi = transform.logit_interval(p0, B)
    q = stats.logistic.cdf(stats.norm.ppf([0.05, 0.95], mu, sig))
    np.testing.assert_allclose([lo, hi], q, rtol=1e-12)


def test_small_B_recovers_linear_and_stays_in_range():
    lo, hi = transform.log_interval([5.0], [1e-4])
    np.testing.assert_allclose([lo[0], hi[0]], 5.0 + np.array([-1, 1]) * 1.645 * 1e-4, rtol=1e-3)
    lo, hi = transform.logit_interval([0.001], [0.01])
    assert lo[0] > 0 and hi[0] < 1
