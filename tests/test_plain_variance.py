"""plain_variance_table / expected_plain_variance (experiments.nested): per-sample plain variances from weighted second moments."""
import numpy as np
import pandas as pd
from experiments import nested

NAMES = ["E[λ5]", "P(λ5>1.00)", "E[(λ5−1.00)+]", "T(λ5>1.00)"]


def per_from(lams, ws, c=1.0, strata=None, t_m2=True):
    """Per-draw long table (as nested.parquet, IS rows) from lams, ws (B, N): Qbar = mean(w F), m2 = mean(w F^2); T rows have m2 = mean(w 1{lam > c} (lam - T)^2) (NaN with t_m2=False, the older files)."""
    rows = []
    for b, (l, w) in enumerate(zip(lams, ws)):
        F = np.column_stack([l, l > c, np.maximum(l - c, 0.0)])
        Q, M2 = (w[:, None] * F).mean(0), (w[:, None] * F**2).mean(0)
        for q, a, m in zip(NAMES[:3], Q, M2):
            rows.append(dict(draw=b, q=q, Qbar=a, m2=m))
        T = c + Q[2] / Q[1]
        rows.append(dict(draw=b, q=NAMES[3], Qbar=T, m2=(w * (l > c) * (l - T) ** 2).mean() if t_m2 else np.nan))
    d = pd.DataFrame(rows)
    d["stratum"] = np.repeat(np.zeros(len(lams), int) if strata is None else strata, 4)
    return d


def test_plain_unit_weights_match_sample_variances():
    lam = np.random.default_rng(1).exponential(1.0, (1, 500))
    V = nested.plain_variance_table(per_from(lam, np.ones_like(lam))).iloc[0]
    l, c = lam[0], 1.0
    P, ex = (l > c).mean(), np.maximum(l - c, 0.0)
    T = c + ex.mean() / P
    assert np.isclose(V[NAMES[0]], l.var()) and np.isclose(V[NAMES[1]], P * (1 - P)) and np.isclose(V[NAMES[2]], ex.var())
    assert np.isclose(V[NAMES[3]], ((l > c) * (l - T) ** 2).mean() / P**2)


def test_weighted_exponential_closed_form():
    """lambda ~ Exp(1), c = 1, drawn from Exp(rate 1/2) with w = p / q: Var lam = 1, P(1 - P) with P = e^-1, Var (lam - 1)+ = 2/e - 1/e^2,
    Var of the tail-mean ratio = 1 / P = e."""
    rng = np.random.default_rng(2)
    x = rng.exponential(2.0, (1, 400_000))
    w = np.exp(-x) / (0.5 * np.exp(-x / 2))
    V = nested.plain_variance_table(per_from(x, w)).iloc[0]
    P = np.exp(-1)
    for q, v, tol in zip(NAMES, [1.0, P * (1 - P), 2 * P - P**2, np.e], [0.03, 0.02, 0.03, 0.04]):
        assert abs(V[q] / v - 1) < tol, (q, V[q], v)


def test_expected_plain_variance_stratum_weights():
    rng = np.random.default_rng(3)
    lam = rng.exponential(1.0, (4, 50))
    per = per_from(lam, np.ones_like(lam), strata=np.array([0, 0, 1, 1]))
    V = nested.plain_variance_table(per)
    W = np.array([0.25, 0.75])
    E = nested.expected_plain_variance(per, W)
    # n_h = 2 each, so weights are W_h / 2
    assert np.allclose(E[NAMES[0]], 0.125 * V[NAMES[0]].iloc[:2].sum() + 0.375 * V[NAMES[0]].iloc[2:].sum())


def test_tail_mean_variance_nonnegative_when_moments_inconsistent():
    """Qbar centred at a reference (mean w != 1) makes the old subtraction (m2_exc - E^2 / P) / P^2 go negative; the per-sample term m2_T / P^2
    is nonnegative by construction and equals the old value when Qbar = mean(w F)."""
    rng = np.random.default_rng(4)
    lam = rng.exponential(1.0, (3, 60))
    w = np.exp(rng.normal(0, 1.0, lam.shape))
    per = per_from(lam, w)
    assert (nested.plain_variance_table(per)[NAMES[3]] >= 0).all()
    assert np.allclose(nested.plain_variance_table(per)[NAMES[3]], nested.plain_variance_table(per_from(lam, w, t_m2=False))[NAMES[3]])
    bad = per.copy()
    bad.loc[bad.q == NAMES[2], "Qbar"] *= 3.0  # E inconsistent with m2: old formula negative
    assert nested.plain_variance_table(bad.assign(m2=bad.m2.where(bad.q != NAMES[3], np.nan)))[NAMES[3]].lt(0).any()
    assert (nested.plain_variance_table(bad)[NAMES[3]] >= 0).all()


def test_check_resume_meta(tmp_path):
    """grid_cases.check_resume_meta: a fresh run clears old parts, a matching resume keeps them, a changed seed is refused."""
    import pytest
    from experiments import grid_cases as gc
    d = tmp_path / "parts"
    gc.check_resume_meta(d, dict(seed=1, n=10), False)
    (d / "part_0.parquet").write_text("x")
    gc.check_resume_meta(d, dict(seed=1, n=10), True)
    assert (d / "part_0.parquet").exists()
    with pytest.raises(AssertionError):
        gc.check_resume_meta(d, dict(seed=2, n=10), True)
    gc.check_resume_meta(d, dict(seed=2, n=10), False)
    assert not (d / "part_0.parquet").exists()
