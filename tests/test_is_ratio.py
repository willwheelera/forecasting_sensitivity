import numpy as np
import pandas as pd

from experiments import is_ratio as ir


def test_shed_indicator():
    s = pd.DataFrame({"run": ["plain skewt"] * 3 + ["IS skewt"] * 3, "log_w": [0, 0, 0, np.log(2), np.log(3), 0],
                      "shed_mw": [0, 1.0, 5e-7, 1.0, 0.0, 2.0]})
    assert np.allclose(ir.shed_indicator(s, "plain skewt"), [0, 1, 0])
    assert np.allclose(ir.shed_indicator(s, "IS skewt"), [2, 0, 1])
    assert np.allclose(ir.shed_indicator(s, "IS skewt", 2), [2, 0])


def test_variance_ratio_analytic():
    # plain Bernoulli(p); IS: hit with prob q = 0.2 under the proposal, weight w = p / q, so z = w 1(hit), var = w^2 q (1 - q)
    rng = np.random.default_rng(0)
    p, q = 0.01, 0.2
    zp = (rng.random(1_000_000) < p).astype(float)
    zi = (p / q) * (rng.random(100_000) < q)
    exact = p * (1 - p) / ((p / q) ** 2 * q * (1 - q))
    r, se = ir.variance_ratio(zp, zi, B=200)
    assert abs(r - exact) < 3 * se and se / r < 0.1


def test_variance_ratio_self_analytic():
    rng = np.random.default_rng(1)
    p, q = 0.01, 0.2
    zi = (p / q) * (rng.random(200_000) < q)
    exact = p * (1 - p) / ((p / q) ** 2 * q * (1 - q))
    r, se = ir.variance_ratio_self(zi, B=200)
    assert abs(r - exact) < 3 * se and se / r < 0.1
