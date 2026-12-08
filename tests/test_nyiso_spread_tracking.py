"""Delta_s of experiments/spread_tracking against the exact value on synthetic hourly errors with a known,
slowly varying log s (zero bias). The daily observation log(mean_h x^2)/2 is log s plus noise with a constant mean c;
the recovered Delta^2 (MSE - noise + cov, no access to log s) must match the exact mean (estimate - log s - c)^2.
"""

import pytest
import numpy as np
import pandas as pd

from experiments import bias_tracking as nbt
from experiments import spread_tracking as nst


def test_daily_moments_give_log_sd():
    """obs_log from the daily means of x and x^2 equals the log sd computed from the hours directly."""
    rng = np.random.default_rng(0)
    x = rng.standard_normal((50, 24, 2)) * 1.3 + 0.4
    m = rng.standard_normal((50, 2)) * 0.1
    direct = np.log(((x - m[:, None, :]) ** 2).mean(1)) / 2
    assert np.allclose(nst.obs_log(x.mean(1), (x**2).mean(1), m), direct)


@pytest.mark.slow
def test_recovered_delta_s_matches_exact():
    rows = []
    for k in range(6):
        days, X, Q, truth, _ = nst.synthetic(seed=700 + k)
        d = nbt.analyse(days, nst.obs_log(X, Q, 0.0), ["A", "B", "C", "T"], 3, 2, np.random.default_rng(k),
                        beta=truth)["delta"]
        rows.append(d[d.series == "zones"])
    d = pd.concat(rows)
    for nm in ("ewma 60", "curve+ewma 30", "kalman", "trail 30"):
        for tg in ("i", "ii"):
            q = d[(d.estimator == nm) & (d.target == tg)]
            diff, se = q.diff_zones.mean(), q.diff_zones.std(ddof=1) / np.sqrt(len(q))
            assert abs(diff) < 0.002 + 3 * se, (nm, tg, diff, se)
            assert abs(diff) < 0.1 * q.exact_zones.mean(), (nm, tg, diff)
            dr = q.rbar - q.exact_rbar
            assert abs(dr.mean()) < 0.03 + 3 * dr.std(ddof=1) / np.sqrt(len(dr)), (nm, tg, dr.mean())


def test_light_delta_matches_analyse():
    """The chunked many-series path (light_delta, used for the 55 pairs and the 67-series gap) reproduces
    nyiso_bias_tracking.analyse on the same bootstrap draws."""
    days, X, _ = nbt.synthetic(seed=3)
    r = nbt.analyse(days, X, ["A", "B", "C", "T"], 3, 20, np.random.default_rng(0))
    est = nst.simple_estimators(days, X, [60])
    out, _, _ = nst.light_delta(days, X, est, 0, None, sel=r["sel"])
    for nm in ("ewma 60", "curve+ewma 60"):
        for tg in ("i", "ii"):
            W, CP, NP = r["errs"][(nm, tg)]
            ref = nbt.delta2(r["sel"], CP, NP, W, r["nts"][tg])[0]
            assert np.allclose(out[(nm, tg)], ref, atol=1e-12)
