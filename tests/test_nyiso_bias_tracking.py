"""Delta of experiments/bias_tracking against the exact value on synthetic data with a known bias.

synthetic(): beta = mean + seasonal + slow AR(1) (time constant 120 days), x = beta + AR(2) noise, 4 correlated
series. The recovered Delta^2 = MSE - noise + cov (no access to beta) must match the exact mean (beta_hat - beta)^2,
on average over realisations, for both targets; so must the between-series correlation of the estimation errors.
"""

import numpy as np
import pandas as pd
import pytest

from experiments import bias_tracking as nb


@pytest.mark.slow
def test_recovered_delta_matches_exact():
    rows = []
    for k in range(6):
        days, X, beta = nb.synthetic(seed=500 + k)
        d = nb.analyse(days, X, ["A", "B", "C", "T"], 3, 2, np.random.default_rng(k), beta=beta)["delta"]
        rows.append(d[d.series == "zones"])
    d = pd.concat(rows)
    for nm in ("trail 30", "curve+ewma 30", "blup", "kalman", "reg3"):
        for tg in ("i", "ii"):
            q = d[(d.estimator == nm) & (d.target == tg)]
            diff, se = q.diff_zones.mean(), q.diff_zones.std(ddof=1) / np.sqrt(len(q))
            assert abs(diff) < 0.003 + 3 * se, (nm, tg, diff, se)
            assert abs(diff) < 0.1 * q.exact_zones.mean(), (nm, tg, diff)          # Delta within ~5%
            dr = q.rbar - q.exact_rbar
            assert abs(dr.mean()) < 0.02 + 3 * dr.std(ddof=1) / np.sqrt(len(dr)), (nm, tg, dr.mean())


def test_kalman_weights_match_filter():
    """The steady-state lag weights used for the noise correction reproduce the filter's estimate (linearity)."""
    th = np.array([[0.99, 0.002, 0.45, -0.1, 0.4]])
    F, Q, P0 = nb.state_space(th)
    rng = np.random.default_rng(0)
    T = 3000
    d = rng.standard_normal((T, 1))
    sf, Pf, K = nb.kalman(d, F, Q, P0)
    ra = nb.kalman_rows(F, Q)["i"][0]
    L = (np.eye(3) - K[:, :, None] * np.array([1.0, 1, 0])[None, None, :]) @ F
    v, w = ra[0], []
    for _ in range(2000):
        w.append(v @ K[0])
        v = v @ L[0]
    t = T - 1
    direct = ra[0] @ sf[t - 2, 0]
    via_w = np.dot(w, d[t - 2::-1, 0][:2000])
    assert abs(direct - via_w) < 1e-6


def test_size_kappa_fixed_model_recovers_d0(monkeypatch):
    """The fixed-kappa size model exp(-d/d0) a_i a_j recovers d0 from noiseless data (kappa patched, not read)."""
    monkeypatch.setattr(nb, "kappa_hourly", lambda: 600.0)
    rng = np.random.default_rng(7)
    d = rng.uniform(20, 500, 40)
    li, lj = rng.uniform(300, 6000, 40), rng.uniform(300, 6000, 40)
    y = np.exp(-d / 250.0) / np.sqrt((1 + 600 / li) * (1 + 600 / lj))
    t = nb.wfit("size, kappa fixed", d, li, lj, y, np.ones(40))
    c0, d0, kappa = nb.natural("size, kappa fixed", t)
    assert (c0, kappa) == (1.0, 600.0)
    assert abs(d0 - 250.0) < 1.0
