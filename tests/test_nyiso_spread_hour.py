"""Block and single-hour spread tracking (experiments/spread_hour) against the exact Delta_s on synthetic data
with a known hour-dependent spread; includes the very noisy single-hour observation log(z^2)/2."""

import numpy as np
import pytest

from experiments import spread_hour as nsh


@pytest.mark.slow
def test_spread_hour_delta_close_to_exact():
    nms = {"block": ["day ewma60", "block ewma 60", "block var-ewma 90"],
           "hour": ["day ewma60", "block ewma 60", "hour ewma 90", "hour var-ewma 90", "kernel ewma 90"]}
    diffs = {(r, nm): [] for r in nms for nm in nms[r]}
    exact = {k: [] for k in diffs}
    for s in range(3):
        days, x, tru = nsh.synthetic(seed=600 + s)
        V_h = np.maximum(x**2, nsh.FLOOR**2)
        V_b = (x.reshape(nsh.NB, 4, *x.shape[1:]) ** 2).mean(1)
        sets = nsh.estimator_sets(days, np.log((x**2).mean(0)) / 2, np.log(V_b) / 2, V_b, np.log(V_h) / 2, V_h)
        sel = nsh.make_sel(1, np.random.default_rng(s))
        for r, n in (("block", nsh.NB), ("hour", nsh.H)):
            d2, ex = nsh.res_delta(days, sets[r], sel, truth=tru[r])
            for nm in nms[r]:
                diffs[(r, nm)].append(nsh.pool(d2, nm, n, 2)[0][0] - nsh.pool(ex, nm, n, 2)[0][0])
                exact[(r, nm)].append(nsh.pool(ex, nm, n, 2)[0][0])
    for k in diffs:
        assert abs(np.mean(diffs[k])) < 0.25 * np.mean(exact[k]), (k, np.mean(diffs[k]), np.mean(exact[k]))
