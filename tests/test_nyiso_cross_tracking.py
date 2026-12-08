"""experiments/cross_tracking: the correlated generator and the recovered between-parameter Delta^2 against the
exact value on a synthetic with known slow and noise correlations between parameters."""

import numpy as np

from experiments import bias_tracking as nbt
from experiments import cross_tracking as nct
from experiments import spread_tracking as nst


def test_kron_normal_correlation():
    """Sample correlation of kron_normal columns matches Rp x equicorrelation(r_s) within 0.02 (n = 200000)."""
    rng = np.random.default_rng(1)
    S = 3
    u = nct.kron_normal(rng, 200_000, nct.SYN_R_NOISE, 0.3, S)
    Rs = np.full((S, S), 0.3) + 0.7 * np.eye(S)
    np.testing.assert_allclose(np.corrcoef(u.T), np.kron(nct.SYN_R_NOISE, Rs), atol=0.02)


def test_cross_delta_matches_exact():
    """6 synthetic replicates (S = 6), target (ii). For every pair and both noise methods, the recovered cross
    Delta^2_pq (bias, log s, 1/nu, g; the pairs used on the data) is within 0.12 (or 2.5 se, for the noisy
    pairs with g) of the exact one in correlation units (/ sqrt(exact Delta_pp Delta_qq)) on average. The
    bias - log s correlation (both diagonals well determined) is within 0.1 of the exact one with the quadratic noise.
    Without the noise correction (raw cross MSE) bias - log s is far off, since the noise correlation (+0.4) has the
    opposite sign to the slow one (-0.5)."""
    S = 6
    i = np.arange(S)
    cross, corr, raw = {}, [], []
    for k in range(6):
        days, Ys, truth = nct.synthetic_cross(500 + k, S=S)
        Y, est = nct.stack(days, Ys, nct.SYN_TRACKER)
        sel = np.ones((1, len(nbt.TEST_YEARS)))
        ex = nst.light_exact(days, Y, np.hstack(list(truth.values())), est, sel)[("tracker", "ii")]
        dg = np.diagonal(ex[0])
        for m in nct.NOISE:
            d2, _ = nct.cross_delta(days, Y, est, sel, m)
            for p, q in ((0, 1), (0, 2), (1, 2), (0, 3), (1, 3)):
                den = np.sqrt(dg[p * S + i].mean() * dg[q * S + i].mean())
                cross.setdefault((m, p, q), []).append((d2["ii"][0, p * S + i, q * S + i].mean()
                                                        - ex[0, p * S + i, q * S + i].mean()) / den)
            if m == "quadratic":
                corr.append(nct.same_zone(d2["ii"], 0, 1, S, zones=S)[0][0] - nct.same_zone(ex, 0, 1, S, zones=S)[0][0])
        E = est["tracker"]["ii"][0] - nbt.forward(Y)
        a, b = E[:, :S], E[:, S:2 * S]
        ok = np.isfinite(a) & np.isfinite(b)
        raw.append(np.mean(a[ok] * b[ok]) / np.sqrt(np.mean(a[ok] ** 2) * np.mean(b[ok] ** 2))
                   - nct.same_zone(ex, 0, 1, S, zones=S)[0][0])
    for key, v in cross.items():
        se = np.std(v, ddof=1) / np.sqrt(len(v))
        assert abs(np.mean(v)) < max(0.12, 2.5 * se), (key, np.mean(v), se)
    assert abs(np.mean(corr)) < 0.1, np.mean(corr)
    assert abs(np.mean(raw)) > 0.15, np.mean(raw)
