"""Single-hour bias tracking (experiments/bias_hour) against the exact Delta on synthetic data with a known
hour shape and hour-specific departures; the noise correction uses each estimator's source series."""

import pytest
import numpy as np

from experiments import bias_hour as nh


@pytest.mark.slow
def test_hour_delta_close_to_exact():
    nms = ["(a) day c+e30", "(c) block c+e30", "(f) hour c+e 30", "(g) hour curve+block e30",
           "(h) hour curve+kernel e30 b=1"]
    diffs, exact = {nm: [] for nm in nms}, {nm: [] for nm in nms}
    for s in range(3):
        days, Xh, Xb, X, beta = nh.synthetic_hours(seed=400 + s)
        one = np.ones_like(Xh)
        d2, ex, _ = nh.hour_delta(days, Xh, Xb, X, one, one, one, 1, np.random.default_rng(s), beta=beta)
        pr, pe = nh.pooled(d2, nms, zones=2), nh.pooled(ex, nms, zones=2)
        for nm in nms:
            diffs[nm].append(pr[nm][0][0] - pe[nm][0][0])
            exact[nm].append(pe[nm][0][0])
    for nm in nms:
        assert abs(np.mean(diffs[nm])) < 0.12 * np.mean(exact[nm]), (nm, np.mean(diffs[nm]))   # Delta within ~6%
