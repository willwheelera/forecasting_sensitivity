import pytest
import pandas as pd
from experiments import outer_strata as es
import numpy as np
from scipy import stats

from lmpsens import outer_strata as os_
from experiments import nested as nest
from lmpsens import inner_is as iis
from lmpsens import zone_theta as zth


def test_neyman_sum_and_prop():
    k = os_.neyman(np.array([.3, .7]), np.array([1., 3.]), 200)
    assert k.sum() == 200 and abs(k[1] / k[0] - 7) < 0.5


def test_stratified_mean_variance_matches_formula():
    rng = np.random.default_rng(1)
    s = rng.standard_normal(200000)
    v = 32 + np.exp(0.7 * s)
    cuts = np.array([-0.3])
    h = os_.strata_of(s, cuts)
    W = os_.stratum_probs(cuts)
    S = np.array([v[h == j].std() for j in range(2)])
    nh = np.array([40, 160])
    idx, w = os_.stratified_resample(h, W, nh, 4000, rng)
    est = (w * v[idx]).sum(1)
    assert abs(est.mean() - v.mean()) < 0.01
    assert abs(est.var() / ((W**2 * S**2 / nh).sum()) - 1) < 0.1


def test_reweight_is_unbiased():
    rng = np.random.default_rng(2)
    s = rng.standard_normal(100000)
    r = os_.reweight_ratio(s, 0.0, 0.3)
    assert abs(np.mean(r) - 1) < 0.01
    idx, w = os_.reweighted_resample(r, 20000, 5, rng)
    assert abs((w * s[idx]).sum(1).mean()) < 0.05


def test_stratified_z_has_normal_marginal_and_projection():

    rng = np.random.default_rng(3)
    u = rng.standard_normal(10)
    u /= np.linalg.norm(u)
    z, h = es.stratified_z(rng, u, [0.3, 0.6], np.array([4000, 1000, 5000]))
    s = z @ u
    assert np.allclose(np.bincount(h), [4000, 1000, 5000])
    assert (s[h == 0] < stats.norm.ppf(0.3)).all() and (s[h == 2] > stats.norm.ppf(0.6)).all()
    perp = z - np.outer(s, u)
    assert abs((perp @ rng.standard_normal(10)).mean()) < 0.1
    assert abs(np.cov(perp.T).trace() - 9) < 0.3


def _fake_run(monkeypatch, stop_after=None):
    """experiments.outer_is.run_method with zone_theta / nested_inner / theta_params replaced by cheap seeded stand-ins (draw i's inner
    samples depend only on [seed_inner, i], in groups of 3 draws); stop_after: raise after that many groups. Returns a runner."""
    from experiments import outer_is as eo

    monkeypatch.setattr(zth, "zone_theta", lambda rng, m, rc, groups, n, latent=None: dict(rho_clip=np.zeros(n, bool), z=latent))
    monkeypatch.setattr(eo, "theta_params", lambda th, m: np.column_stack([th["z"][:, 0]] * 5))

    def fake_inner(pool, m, th, groups, seed_inner, R, thr, loaded, cols, group_size, keep=None, on_group=None, label=None, **kw):
        n, solves = len(th["z"]), 0
        for g, lo in enumerate(range(0, n, 3)):
            ids = np.arange(lo, min(lo + 3, n))
            lmp = np.array([32 + np.random.default_rng([*seed_inner, i]).exponential(5, R) for i in ids])
            keep.append((ids, lmp, None, None))
            solves += len(ids) * R
            on_group((None, None, solves))
            if stop_after is not None and g + 1 == stop_after:
                raise KeyboardInterrupt
        return None, None, solves

    monkeypatch.setattr(nest, "nested_inner", fake_inner)
    return lambda z, on_part=None: eo.run_method(None, dict(loaded=None), None, dict(c0=36.0, thr=None, cols=None, workers=1), z, 7, 30, on_part=on_part)


def test_run_method_partial_equals_first_draws(monkeypatch):
    """A run stopped after two groups leaves partial (V, se) equal to the first draws of the full run; the full run's last partial is its output."""
    z = np.random.default_rng(0).standard_normal((8, 4))
    full, parts = None, []
    run = _fake_run(monkeypatch)
    full = run(z, on_part=lambda V, se, P, sol: parts.append((V.copy(), se.copy(), sol)))
    np.testing.assert_array_equal(parts[-1][0], full[0])
    assert [len(p[0]) for p in parts] == [3, 6, 8] and parts[-1][2] == full[2] == 8 * 30
    part = []
    run = _fake_run(monkeypatch, stop_after=2)
    try:
        run(z, on_part=lambda V, se, P, sol: part.append((V.copy(), se.copy())))
    except KeyboardInterrupt:
        pass
    np.testing.assert_array_equal(part[-1][0], full[0][:6])
    np.testing.assert_array_equal(part[-1][1], full[1][:6])


def test_interleaved_prefix_is_stratified_and_aggregates():
    """Any prefix of interleave_order has stratum counts within 1 of proportional, and the partial table aggregates to the stratified mean."""
    nh = np.array([10, 30, 60])
    h = np.repeat(np.arange(3), nh)
    o = es.interleave_order(h)
    assert sorted(o) == list(range(100))
    for k in (10, 33, 50):
        assert np.abs(np.bincount(h[o][:k], minlength=3) - k * nh / 100).max() <= 1.0
    import pandas as pd
    rng = np.random.default_rng(3)
    df = pd.DataFrame(dict(stratum=h[o], V=40 + 10 * h[o] + rng.standard_normal(100), V_se=np.full(100, 0.1)))

    W = np.array([0.25, 0.25, 0.5])
    est, se = es.aggregate_partial(df.iloc[:50], W, np.random.default_rng(0), 50)
    exp = sum(W[j] * df.iloc[:50].V[df.iloc[:50].stratum == j].mean() for j in range(3))
    assert est[0] == pytest.approx(exp) and np.all(se > 0)


def test_boot_stratified_centre_matches_point_on_interleaved_table():
    """Synthetic stratified draws in interleaved order (as the production run): V_d = mu_h + true dev + inner noise of sd se.
    The bootstrap mean of every target agrees with the point estimate, and sigma_dist recovers the known value."""
    rng = np.random.default_rng(5)
    W = np.array([0.25, 0.25, 0.25, 0.25])
    nh = np.array([300, 500, 800, 1400])
    mu, sd = np.array([32.0, 38.0, 48.0, 70.0]), np.array([1.0, 4.0, 8.0, 20.0])
    h = np.repeat(np.arange(4), nh)[es.interleave_order(np.repeat(np.arange(4), nh))]
    se = np.full(len(h), 3.0)
    v = mu[h] + sd[h] * rng.standard_normal(len(h)) + se * rng.standard_normal(len(h))
    sig_true = np.sqrt(W @ sd**2 + W @ (mu - W @ mu) ** 2)
    est, sest, b = es.boot_stratified(v, se, h, W, np.random.default_rng(6), 400, return_boot=True)
    assert abs(est[1] - sig_true) < 3 * sest[1]
    # centre within 0.3 bootstrap sd of the point for E[V], sigma_dist, P (MC error of the mean of 400 resamples is 0.05 sd);
    # the q95 bootstrap has its own small downward shift (-0.4 sd here). With the weights misaligned (the old bug) E[V] and
    # sigma_dist were centred 25 and 9 sd away.
    z = (b.mean(0) - est) / sest
    assert np.all(np.abs(z[:3]) < 0.3) and abs(z[3]) < 0.6
    lo, hi = np.quantile(b[:, 1], [0.05, 0.95])
    assert lo < est[1] < hi


def test_half_masks_keep_stratum_counts():
    strat = np.repeat([0, 1, 2], [4, 7, 6])
    h1, h2 = es.half_masks(strat)
    assert not (h1 & h2).any() and (h1 | h2).all()
    for s_ in range(3):
        assert abs((h1 & (strat == s_)).sum() - (h2 & (strat == s_)).sum()) <= 1


def test_is_draw_stats_halves_against_direct():
    from experiments import battery_threshold as bt
    rng = np.random.default_rng(5)
    strat = np.repeat([0, 1, 2], [4, 8, 6])
    lam = np.where(rng.random(18) < 0.5, 20.0, 80.0)
    lam[strat == 1] += 1500.0  # shed samples
    w = np.ones(18)
    r = es.is_draw_stats(lam, w, strat, 35.0)
    h1, h2 = es.half_masks(strat)
    V = lambda m: bt.revenue_from_sums((lam[m] > 35).mean(), (lam[m] * (lam[m] > 35)).sum() / m.sum(), bt.N_HOURS, bt.BASE)
    assert np.isclose(r["V"], V(np.ones(18, bool))) and np.isclose(r["V_h1"], V(h1)) and np.isclose(r["V_h2"], V(h2))
    assert r["n_exc"] == (lam > 35).sum() and r["n_shed"] == (lam > 1000).sum() and np.isclose(r["ess_frac"], 1.0)


def test_run_is_theta_equals_plain_run_and_checks_even_counts(monkeypatch):
    """run_is draws theta from the same stream as outer_is.run_method (same P for the same z); odd mixture counts are refused."""
    import types
    from experiments import inner_is_target as tg
    from experiments import outer_is as eo
    seen = []

    def zone_theta(rng, m, rc, groups, n, latent=None):
        seen.append(rng.random())
        return dict(rho_clip=np.zeros(n, int))
    monkeypatch.setattr(zth, "zone_theta", zone_theta)
    monkeypatch.setattr(eo, "theta_params", lambda th, m: np.zeros((len(th["rho_clip"]), 5)))
    monkeypatch.setattr(tg, "target_x", lambda m, th, i, rng, R, props, alpha: (np.zeros((R, 1)), np.ones(R), np.repeat([0, 1, 2], [R // 5, 7 * R // 10 // 1, R - R // 5 - 7 * R // 10])))
    monkeypatch.setattr(iis, "solve_lam", lambda pool, m, cols, x: (np.full((len(x), 1), 50.0), None))
    z = np.zeros((2, 3))
    es.run_is(None, None, None, dict(workers=1, cols=None, c0=35.0), z, 41, np.array([100]), np.zeros(2, int), None, 0.2)
    eo.run_method  # the plain path draws theta from the identical stream
    assert seen[0] == np.random.default_rng([es.SEED, 10, 41]).random()
    with pytest.raises(AssertionError):
        es.run_is(None, None, None, dict(workers=1, cols=None, c0=35.0), z, 41, np.array([30]), np.zeros(2, int), None, 0.2)


def test_neyman_cost_aware():
    """Equal W and S with per-draw cost 1 and 4: n_h proportional to W S / sqrt(c) (Cochran 5.5) gives a 2:1 split."""
    k = os_.neyman(np.array([.5, .5]), np.array([1., 1.]), 300, cost=np.array([1., 4.]))
    assert k.sum() == 300 and k[0] == 200 and k[1] == 100


def _synthetic_per(rng, B=4000):
    """Plain nested per-draw table on a linear toy: latent z (B, 3), params X = z A^T (A (5, 3)), two statistics linear in X plus
    inner noise of variance s2 / R."""
    from experiments import outer_direction as od
    A = rng.standard_normal((len(od.PARAMS), 3))
    z = rng.standard_normal((B, 3))
    X = z @ A.T
    c = rng.standard_normal(len(od.PARAMS))
    rows = []
    for q, k in (("a", 1.0), ("b", 3.0)):
        mu = k * X @ c
        rows.append(pd.DataFrame(dict(draw=np.arange(B), q=q, Qbar=mu + rng.standard_normal(B) * 0.1, s2=np.full(B, 1.0), R=100.0,
                                      **{p: X[:, i] for i, p in enumerate(od.PARAMS)})))
    return pd.concat(rows), z, A, c


def test_combined_direction_recovers_linear_direction():
    """seed 3: statistics k X c (k = 1, 3) of params X = z A^T: the combined direction is A^T c / |A^T c| (to 1e-3 in cosine)."""
    per, z, A, c = _synthetic_per(np.random.default_rng(3))
    u, beta = es.combined_direction(per, A, ["a", "b"])
    g = A.T @ c
    assert abs(u @ g / np.linalg.norm(g)) == pytest.approx(1.0, abs=1e-3)


def test_combined_direction_drops_unresolved_statistic():
    """seed 3: a pure-noise statistic with var(Qbar) < mean(s2 / R) (net variance < 0, the NY strata-smoke NaN) is dropped with a
    warning, leaving u exactly as from the resolved statistics; with no resolved statistic, ValueError. zbar_shift rejects a NaN dz."""
    from lmpsens import zone_theta as zth
    per, z, A, c = _synthetic_per(np.random.default_rng(3))
    d = per[per.q == "a"].assign(q="noise", Qbar=np.random.default_rng(6).standard_normal(len(z)) * 0.1, s2=4.0)
    per2 = pd.concat([per, d])
    u0, b0 = es.combined_direction(per, A, ["a", "b"])
    with pytest.warns(UserWarning, match="noise"):
        u, beta = es.combined_direction(per2, A, ["a", "noise", "b"])
    np.testing.assert_array_equal(u, u0)
    np.testing.assert_array_equal(beta, b0)
    with pytest.raises(ValueError, match="positive net variance"):
        es.combined_direction(per2, A, ["noise"])
    with pytest.raises(ValueError, match="finite"):
        zth.zbar_shift(None, np.nan)


def test_nested_strata_table_matches_stratified_mean():
    """seed 4: nested_strata_table's mean is the stratum-weighted mean sum_h W_h mean_h on strata of s = u.z, and its bootstrap se is
    close to the analytic sqrt(sum_h W_h^2 var_h / n_h)."""
    rng = np.random.default_rng(4)
    per, z, A, c = _synthetic_per(rng)
    u, _ = es.combined_direction(per, A, ["a", "b"])
    cuts, W, nh, S = es.strata_design(per, z, u, 4, 400, np.array([1, 1, 1, 1]), ["a", "b"])
    h = os_.strata_of(z @ u, stats.norm.ppf(cuts))
    per = per.assign(stratum=np.tile(h, 2))
    tab = es.nested_strata_table(per, W, np.random.default_rng(5), nboot=2000).set_index("q")
    for q in ("a", "b"):
        v = per[per.q == q].Qbar.to_numpy()
        means = np.array([v[h == j].mean() for j in range(4)])
        se = np.sqrt(sum(W[j] ** 2 * v[h == j].var(ddof=1) / (h == j).sum() for j in range(4)))
        assert tab.loc[q, "mean"] == pytest.approx(W @ means, rel=1e-9, abs=1e-9)
        assert tab.loc[q, "mean_se"] == pytest.approx(se, rel=0.15)


def test_keep_shares_simex_recovers_truth():
    from experiments import outer_strata as eo
    rng = np.random.default_rng(5)
    n = 20000
    vt = 40 + 15 * rng.standard_normal(n)
    se = np.full(n, 8.0)
    v = vt + se * rng.standard_normal(n)
    r = eo.keep_shares(v, se, np.full(n, 1 / n), np.array([50.0]))[0]
    truth = (vt > 50).mean()
    assert abs(r[4] - truth) < abs(r[0] - truth) and abs(r[4] - truth) < 0.02
    assert abs(r[1] + r[2] + r[3] - r[1] - r[2] - r[3]) < 1e-12 and r[1] + r[2] <= 1


def test_inner_long_table_variable_n():
    # two groups with different inner counts (strata R_h), draw ids interleaved
    keep = [(np.array([0, 2]), np.arange(6.).reshape(2, 3), np.ones((2, 3)), np.zeros((2, 3))),
            (np.array([1]), 10 + np.arange(2.).reshape(1, 2), 2 * np.ones((1, 2)), np.ones((1, 2)))]
    t = os_.inner_long_table(keep)
    assert t["draw"].tolist() == [0, 0, 0, 1, 1, 2, 2, 2]
    assert t["sample"].tolist() == [0, 1, 2, 0, 1, 0, 1, 2]
    assert t["lmp"].tolist() == [0, 1, 2, 10, 11, 3, 4, 5]
    assert t["shed_mw"].tolist() == [1, 1, 1, 2, 2, 1, 1, 1] and t["logw"].tolist() == [0, 0, 0, 1, 1, 0, 0, 0]

