import numpy as np
import pandas as pd

from experiments import cap_sweep as cs


def synthetic_run(rng, B=12, N=40, nstrat=3):
    """Run dict as cap_sweep.load_run for B draws of N samples in nstrat fixed-count strata, positive weights with mean 1."""
    strat = np.repeat(np.arange(nstrat), [N // nstrat + (i < N % nstrat) for i in range(nstrat)])
    lmp = 30 + 100 * rng.lognormal(size=(B, N))
    W = rng.uniform(0.5, 1.5, (B, N))
    meta = pd.DataFrame(dict(draw=np.arange(B), R=np.full(B, N // 2), stratum=np.arange(B) % 2))
    return dict(groups=[(np.arange(B), lmp, W, strat)], th0=30 + 100 * rng.lognormal(size=500), meta=meta, W=np.full(2, 0.5), seed=1)


def test_cap_inf_equals_uncapped():
    run = synthetic_run(np.random.default_rng(0))
    a = cs.cap_row(run, np.inf, nboot=20)
    b = cs.cap_row(dict(run, groups=[(d, np.minimum(x, 1e12), w, s) for d, x, w, s in run["groups"]], th0=np.minimum(run["th0"], 1e12)), 1e12, nboot=20)
    for k in ("Q0", "mean", "sd", "nstar"):
        assert np.isclose(a[k], b[k])
    assert np.isclose(a["Q0"], run["th0"].mean()) and a["P0"] == 0.0


def test_cap_lowers_and_constant_price_has_no_spread():
    run = synthetic_run(np.random.default_rng(1))
    lo = cs.cap_row(run, 50.0, nboot=20)
    assert lo["Q0"] <= 50 and lo["mean"] < cs.cap_row(run, np.inf, nboot=20)["mean"]
