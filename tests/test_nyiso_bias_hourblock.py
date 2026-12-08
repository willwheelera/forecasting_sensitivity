"""Block-level bias tracking (experiments/bias_hourblock) against the exact Delta on synthetic data with a
known seasonal hour shape of the bias. Estimators that draw on the whole-day series use the cross noise
autocovariance between that series and the block; the recovered Delta^2 must match the exact one on average."""

import pytest
import numpy as np
import pandas as pd

from experiments import bias_hourblock as hb


@pytest.mark.slow
def test_block_delta_matches_exact():
    rows = []
    for s in range(6):
        days, Xb, X, f, beta = hb.synthetic_blocks(seed=900 + s)
        d2, ex, _ = hb.block_delta(days, Xb, X, f, 2, np.random.default_rng(s), beta=beta)
        nms = ["(a) day c+e30", "(b) block curve+day e30", "(c) block c+e 30", "(d) wd/we trail 91",
               "(e) block curve+day kalman"]
        pr, pe = hb.pooled(d2, nms, zones=3), hb.pooled(ex, nms, zones=3)
        rows += [dict(estimator=nm, diff=pr[nm][0][0] - pe[nm][0][0], exact=pe[nm][0][0]) for nm in nms]
    d = pd.DataFrame(rows)
    for nm, q in d.groupby("estimator"):
        se = q["diff"].std(ddof=1) / np.sqrt(len(q))
        assert abs(q["diff"].mean()) < 0.003 + 3 * se, (nm, q["diff"].mean(), se)
        assert abs(q["diff"].mean()) < 0.1 * q.exact.mean(), nm


def test_hour_shape_helps_on_synthetic():
    """With a block-specific bias shape and departures, the block tracker beats the whole-day one."""
    days, Xb, X, f, beta = hb.synthetic_blocks(seed=950)
    _, ex, _ = hb.block_delta(days, Xb, X, f, 1, np.random.default_rng(0), beta=beta)
    p = hb.pooled(ex, ["(a) day c+e30", "(c) block c+e 30"], zones=3)
    assert p["(c) block c+e 30"][0][0] < p["(a) day c+e30"][0][0]
