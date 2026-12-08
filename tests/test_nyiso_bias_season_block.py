import numpy as np
import pandas as pd
import pytest

from experiments import bias_season_block as sb
from experiments import bias_tracking as nbt
from experiments.period import season_year


def _data(seed=0, T=3000, S=3):
    rng = np.random.default_rng(seed)
    days = pd.date_range("2016-01-01", periods=T, freq="D")
    X = rng.standard_normal((T, S))
    X[rng.random((T, S)) < 0.05] = np.nan
    return days, X


def test_all_true_mask_matches_acov_sums():
    days, X = _data()
    G0, C0 = nbt.acov_sums(days, X)
    G1, C1 = sb.acov_masked(days, X, np.ones(len(days), bool), nbt.TEST_YEARS)
    np.testing.assert_allclose(G1, G0)
    np.testing.assert_allclose(C1, C0)


def test_mask_is_on_target_day():
    days, X = _data(T=1500)
    m = days.month.to_numpy() <= 3
    G, C = sb.acov_masked(days, X, m, nbt.TEST_YEARS, K=5)
    d = X - nbt.fit_curve(nbt.harmonics_doy(days), X, np.ones(len(days), bool))
    ok = np.isfinite(d)
    d0 = np.where(ok, d, 0)
    year = season_year(days)
    for i, y in enumerate(nbt.TEST_YEARS):
        for h in (0, 1, 5):
            t = np.array([u for u in np.flatnonzero(year == y) if u + h < len(days) and m[u + h]], int)
            np.testing.assert_allclose(G[i, :, :, h], d0[t].T @ d0[t + h], atol=1e-9)
            np.testing.assert_allclose(C[i, :, :, h], ok[t].T.astype(float) @ ok[t + h], atol=1e-9)


@pytest.mark.slow
def test_season_delta_matches_exact_on_synthetic():
    """Estimated Delta^2 on one season's target days vs the exact mean (P - beta)^2 from the known beta."""
    from experiments import bias_hourblock as nbh
    est, ex = [], []
    for seed in range(6):
        days, Xb, X, fac, beta = nbh.synthetic_blocks(seed)
        year = season_year(days)
        fold = np.full(len(days), -1)
        for i, y in enumerate(nbt.TEST_YEARS):
            fold[year == y] = i
        Yn = len(nbt.TEST_YEARS)
        ests = nbh.block_estimators(days, Xb, X, fac)
        tmask = np.isin(days.month.to_numpy(), [7, 8, 9])
        k = 2
        d2 = sb.cell_delta2(days, Xb, X, fac, ests, k, tmask, np.ones((1, Yn)), fold, Yn)
        est.append(np.diagonal(d2[0]).mean())
        P = ests[k][sb.EST][0]
        sel = tmask & (fold >= 0)
        ex.append(np.nanmean((P[sel] - beta[k][sel]) ** 2))
    est, ex = np.array(est), np.array(ex)
    se = (est - ex).std(ddof=1) / np.sqrt(len(est))
    assert abs((est - ex).mean()) < 0.003 + 3 * se
    assert abs((est - ex).mean()) < 0.15 * ex.mean()
