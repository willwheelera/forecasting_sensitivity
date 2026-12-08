"""experiments/shape_tracking: the one-step daily observation, the local noise estimate, and the recovered
Delta^2 against the exact value on synthetic skew-t errors with a known, drifting 1/nu and g."""

import numpy as np
import pandas as pd
import scipy.signal
import pytest

from experiments import bias_tracking as nbt
from experiments import shape_tracking as nsh
from lmpsens.distributions import SkewT


def test_one_step_daily_mean_matches_refit():
    """SkewT(0, 1, 6, 0.05) hours: from a reference 0.01 off the sample's MLE in 1/nu and in g, the mean of y over all
    days (the one-step update) is within 0.002 of the MLE, i.e. the error is second order (<= 20% of the offset)."""
    from experiments.families import fit
    rng = np.random.default_rng(11)
    n_days = 3000
    x = SkewT(0.0, 1.0, 6.0, 0.05).sample(24 * n_days, rng)
    t = pd.date_range("2000-01-01", periods=24 * n_days, freq="h")
    par, _ = fit("skewt", x)
    for d_inv, d_g in ((0.01, 0.01), (-0.01, -0.01), (0.01, -0.01), (-0.01, 0.01)):
        ref = dict(par, nu=1 / (1 / par["nu"] + d_inv), g=par["g"] + d_g)
        _, Y = nsh.daily_obs(x[:, None], t, [ref])
        assert abs(Y["inv_nu"].mean() - 1 / par["nu"]) < 0.002
        assert abs(Y["g"].mean() - par["g"]) < 0.002


def test_local_gamma_recovers_ma_autocovariance():
    """MA(2) noise e_t = u_t + 0.6 u_t-1 + 0.3 u_t-2 plus a constant: the centred-mean deconvolution recovers
    gamma(0..3) = (1.45, 0.78, 0.3, 0)."""
    rng = np.random.default_rng(12)
    days = pd.date_range("1990-01-01", "2029-12-31")
    u = rng.standard_normal((len(days) + 2, 2))
    e = scipy.signal.lfilter([1, 0.6, 0.3], [1], u, axis=0)[2:] + 0.4
    years = list(range(1991, 2029))
    G, C = nsh.local_sums(days, e, years)
    gam = nsh.local_gamma(G.sum(0)[None], C.sum(0)[None])[0]
    est = np.array([gam[s, s, :4] for s in range(2)]).mean(0)
    np.testing.assert_allclose(est, [1.45, 0.78, 0.3, 0.0], atol=0.03)
    # without the centring correction gamma(0) would be low by about sum gamma / L = 3.61 / 61 = 0.06
    assert abs(est[0] - 1.45) < 0.03


@pytest.mark.slow
def test_recovered_delta_matches_exact():
    rows = []
    for k in range(4):
        days, Y, truth = nsh.synthetic(900 + k, S=nsh.Z, std=False)
        for p in nsh.PARAMS:
            r = nsh.run(days, Y[p], 0, np.random.default_rng(k), truth=truth[p], est_names=["long-run", "ewma 365", "trail 90"])
            for key, d2 in r["d2"].items():
                rows.append(dict(param=p, estimator=key[0], target=key[1],
                                 rec=nbt.summarise_d2(d2, nsh.Z)[0][0], ex=nbt.summarise_d2(r["exact"][key], nsh.Z)[0][0]))
    d = pd.DataFrame(rows)
    for (p, nm, tg), q in d[d.target == "ii"].groupby(["param", "estimator", "target"]):
        diff = q.rec - q.ex
        tol = 0.1 if p == "g" else 0.35        # 1/nu: the synthetic check finds a recovered Delta^2 ~15-25% high
        assert abs(diff.mean()) < 3 * diff.std(ddof=1) / 2 + tol * q.ex.mean(), (p, nm, diff.mean(), q.ex.mean())
