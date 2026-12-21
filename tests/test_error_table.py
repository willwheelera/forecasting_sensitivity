"""experiments.nested.error_table_rows on a synthetic stratified run with a known answer: Qbar_b = 10 + 2 z_b (z ~ N(0,1) in 2 equal strata,
sampled by quantile midpoints), zero inner noise, so the nested mean is 10, the nested sd 2, and the fixed-theta0 se is se_Q sqrt(n0 / solves)."""

import numpy as np
import pandas as pd
from scipy import stats

from experiments import nested as nst


def test_error_table_rows_known_answer():
    n = 2000
    p = (np.arange(n) + 0.5) / n
    z = stats.norm.ppf(p)
    h = (p >= 0.5).astype(int)  # strata by sign of z, weights 1/2 each; sampled uniformly in probability within each
    per = pd.DataFrame(dict(q="E[x]", draw=np.arange(n), Qbar=10 + 2 * z, s2=0.0, R=100, stratum=h))
    delta = pd.DataFrame(dict(q="E[x]", group=["bias", "spread"], B2=[1.0, 3.0], se_B2=[0.1, 0.1], Q0=10.0, se_Q=0.5))
    df = nst.error_table_rows(per, delta, np.array([0.5, 0.5]), n0=1000, solves=4000, rng=np.random.default_rng(0), nboot=50,
                              groups=("bias", "spread"))
    r = df.iloc[0]
    assert abs(r.nested_mean - 10) < 1e-3 and abs(r.nested_sd - 2) < 2e-2
    assert np.isclose(r.fixed_se, 0.5 * np.sqrt(1000 / 4000))
    assert np.isclose(r.B, 2.0)  # sqrt(1 + 3)
    assert r.Q0 == 10 and r.solves == 4000
