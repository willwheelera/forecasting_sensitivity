import numpy as np
from scipy import stats

from experiments import noise_correction as nc
from lmpsens import outer_is as oi


def test_wquantile_rows_matches_wquantile():
    rng = np.random.default_rng(0)
    v, w = rng.exponential(size=(5, 300)), rng.random(300)
    w /= w.sum()
    assert np.allclose(nc.wquantile_rows(v, w, 0.95), [oi.wquantile(r, w, 0.95) for r in v])


def test_truth_closed_form():
    rng = np.random.default_rng(1)
    nh = np.full(4, 250000)
    V, _ = nc.synth_draws(rng, nh, **nc.TRUTH)
    t = nc.truth(**nc.TRUTH)
    assert abs(V.mean() - t[0]) < 0.15 and abs(V.std() - t[1]) < 0.3
    assert abs((V > 60).mean() - t[2]) < 0.002 and abs(np.quantile(V, 0.95) - t[3]) < 0.5


def test_corrections_gaussian_known_case():
    """V ~ N(50, 10^2), Gaussian inner noise with se 4 (R = 16, per-sample sd 16): exact truth P(V > 60) = 1 - Phi(1), q95 = 50 + 10 z95;
    the uncorrected bias is 0.018 in P and 1.27 in q95, and both corrections remove most of it."""
    rng = np.random.default_rng(2)
    n, R = 100000, 16
    V = 50 + 10 * rng.standard_normal(n)
    x = V[:, None] + 16 * rng.standard_normal((n, R))
    w = np.full(n, 1 / n)
    est, _ = nc.estimates(x, w, rng.standard_normal((10, n)))
    tp, tq = stats.norm.sf(1), 50 + 10 * stats.norm.ppf(0.95)
    assert est["none"][0] - tp > 0.012 and est["none"][1] - tq > 0.9
    for m in ("richardson", "simex"):
        assert abs(est[m][0] - tp) < 0.006 and abs(est[m][1] - tq) < 0.4, (m, est[m])
