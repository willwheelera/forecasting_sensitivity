"""Nested tail mean T = c + Ebar / Pbar (grid_cases.tail_mean_draws, exceeder_variance): the inner variance s_k^2 / k of the
conditional form against brute force, including a few-exceeder case, and the column slicing on a small known F."""

import numpy as np
import pytest

from lmpsens.nested import exceeder_variance, tail_mean_draws


def inner(lam, c):
    E = np.maximum(lam - c, 0.0)
    P = (lam > c).astype(float)
    F = np.stack([lam, P, E], axis=-1)  # L = 1: columns lam, P, E
    return F, E.mean(1), P.mean(1)


@pytest.mark.parametrize("R,c,draw,truth", [
    (400, 1.0, lambda r, s: r.gamma(2.0, 1.0, s), 2.5),   # P about 0.74; T = 2.5 exactly
    (1000, 5.0, lambda r, s: 1.0 + r.pareto(3.0, s), None),  # P(lam > 5) = 5^-3 = 0.008: k about 8 per draw
])
def test_inner_variance_matches_brute_force(R, c, draw, truth):
    rng = np.random.default_rng(5)
    reps = 20000
    lam = draw(rng, (reps, R))
    F, Eb, Pb = inner(lam, c)
    sk2 = exceeder_variance(F, 1)
    T, s2T = tail_mean_draws(Eb[:, None], Pb[:, None], sk2, R, np.array([c]))
    ok = ~np.isnan(T[:, 0])
    assert abs(np.nanmean(s2T[ok, 0] / R) / np.var(T[ok, 0], ddof=1) - 1) < 0.08
    if truth is not None:
        assert abs(T[ok, 0].mean() - truth) < 4 * T[ok, 0].std() / np.sqrt(ok.sum())
    else:  # classic Pareto(3), xm 1: E[lam | lam > c] = 1.5 c
        assert abs(T[ok, 0].mean() - 1.5 * c) < 4 * T[ok, 0].std() / np.sqrt(ok.sum())


def test_column_slicing_known_F():
    lam = np.array([[0.5, 2.0, 4.0, 1.0], [0.1, 0.2, 3.0, 0.3]])[..., None]
    c = 1.0
    F, Eb, Pb = inner(lam[..., 0], c)
    F = np.concatenate([F[..., :1], F[..., 1:2], F[..., 2:]], axis=-1)
    sk2 = exceeder_variance(F, 1)  # draw 0: exceeders 2, 4 (1.0 is not > c): var = 2; draw 1: one exceeder
    assert sk2[0, 0] == pytest.approx(2.0) and np.isnan(sk2[1, 0])
    T, s2T = tail_mean_draws(Eb[:, None], Pb[:, None], sk2, 4, np.array([c]))
    assert T[0, 0] == pytest.approx(3.0) and T[1, 0] == pytest.approx(3.0)
    assert s2T[0, 0] / 4 == pytest.approx(2.0 / 2)
    assert s2T[1, 0] / 4 == pytest.approx(2.0 / 1)  # k = 1: pooled variance 2 over 1


def test_zero_exceeders_is_nan():
    T, s2 = tail_mean_draws(np.array([[0.0]]), np.array([[0.0]]), np.array([[np.nan]]), 100, np.array([3.0]))
    assert np.isnan(T[0, 0]) and np.isnan(s2[0, 0])


def test_jackknife_tail_reduces_ratio_bias():
    """lam ~ Exp(1), weights w = 1 + lam / 2, c = 1: T = E[w lam 1{lam>c}] / E[w 1{lam>c}] = 2.25 exactly. With R = 40 samples per draw the plain
    ratio is biased; the 10-group jackknife (as in moderate_cap_stats.per_draw, nested.tail_corrected's engine) is closer and unbiased to the se."""
    from lmpsens.nested import group_tail_sums, jackknife_tail
    rng = np.random.default_rng(5)
    g, R, k = 20000, 40, 10
    lam = rng.exponential(1.0, (g, R))
    W = 1 + lam / 2
    T, Tjk, _ = jackknife_tail(*group_tail_sums(W, lam[..., None], np.array([1.0]), np.zeros(R, int), k))
    T, Tjk = T[:, 0], Tjk[:, 0]
    ok = np.isfinite(Tjk) & np.isfinite(T)
    bias, bias_jk = T[ok].mean() - 2.25, Tjk[ok].mean() - 2.25
    se = Tjk[ok].std() / np.sqrt(ok.sum())
    assert abs(bias_jk) < abs(bias) and abs(bias_jk) < 4 * se
