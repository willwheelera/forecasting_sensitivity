import numpy as np

from experiments import bias_tracking as nbt
from experiments.tracking_common import year_rows


def test_year_rows_matches_direct_mse():
    rng = np.random.default_rng(0)
    fold = np.repeat([0, 1, 2], 50)
    E = rng.normal(size=(150, 2))
    E[3, 0] = np.nan
    CP, NP = nbt.error_sums(E, fold, 3)
    df = year_rows(CP, NP, np.array([0.5, 0.25]), ["a", "b"], [2010, 2011, 2012], tag="x")
    assert len(df) == 6 and set(df.tag) == {"x"}
    r = df[(df.year == 2010) & (df.series == "a")].iloc[0]
    e = E[:50, 0][np.isfinite(E[:50, 0])]
    assert np.isclose(r.mse, np.mean(e**2)) and r.n == len(e) and r.noise == 0.5


def test_year_delta2_zero_weights_is_mse_minus_noise():
    from experiments.tracking_common import year_delta2, year_gamma
    rng = np.random.default_rng(1)
    Yn, S, K = 3, 2, nbt.SLOW_FIT[1]
    C = np.full((Yn, S, S, K + 1), 400.0)
    G = rng.normal(size=(Yn, S, S, K + 1)) * 400
    fold = np.repeat(np.arange(Yn), 50)
    CP, NP = nbt.error_sums(rng.normal(size=(150, S)), fold, Yn)
    gam = year_gamma((G, C))
    d2 = year_delta2(gam, 0, CP, NP, np.zeros((Yn, S, nbt.KW + 1)))
    want = np.diagonal(CP, axis1=1, axis2=2) / np.diagonal(NP, axis1=1, axis2=2) - gam[:, np.arange(S), np.arange(S), 0]
    assert np.allclose(d2, want)
