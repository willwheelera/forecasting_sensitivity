"""experiments/case118_is: the tabulated (fixed-theta) and grid (any-theta) mixture draws and weights against the exact
path, E_q[w] = 1 on the grid path, the reweighted settings variance against quadrature, and the restricted-multinomial
bootstrap against a plain bootstrap."""

import numpy as np
import pytest
import scipy.integrate

from experiments.case118_is import bootstrap_counts, heavy_shape, sample_mixture, setting_values
from lmpsens.distributions import SkewT

K = 5
COMPS = [np.array([0, 2]), np.array([3]), np.array([1, 2, 4])]
PI = np.array([0.5, 0.3, 0.2])
E_TOL = 1e-6  # relative |de| / max(1, |e|); achieved 8.9e-8 (abs 1.1e-6 at |e| = 17; nu_q ~ 3.03, heaviest in use)


def corr(seed):
    A = np.random.default_rng(seed).standard_normal((K, K + 3))
    C = A @ A.T
    d = np.sqrt(np.diag(C))
    return C / np.outer(d, d)


def test_table_draws_match_exact():
    """sample_mixture(weights='table') vs exact on 20k seeded draws (alpha 0.9, c 0.2, nu 7.708, g 0.0095): the
    target's columns are identical, the heavier components' draws agree to E_TOL, log w to 1e-6."""
    R = corr(0)
    nu, g = np.full(K, 7.708), np.full(K, 0.0095)
    args = (20_000, 0.0, 1.0, np.ones(K), R, nu, g, COMPS, PI, 0.9, 0.2)
    x0, lw0, c0 = sample_mixture(np.random.default_rng(1), *args, weights="exact")
    x1, lw1, c1 = sample_mixture(np.random.default_rng(1), *args, weights="table")
    np.testing.assert_array_equal(c1, c0)
    q = np.zeros(x0.shape, bool)  # cells drawn from a heavier component
    for mi, cols in enumerate(COMPS):
        q[np.ix_(c0 == mi + 1, cols)] = True
    assert q.sum() > 1000
    np.testing.assert_array_equal(x1[~q], x0[~q])
    rel = np.abs(x1[q] - x0[q]) / np.maximum(1.0, np.abs(x0[q]))
    assert rel.max() < E_TOL, rel.max()
    assert np.abs(lw1 - lw0).max() < 1e-6  # achieved 5.3e-7, mostly from the shifted draws themselves


@pytest.mark.parametrize("weights", ["grid", "table"])
def test_reweighted_variance_matches_quadrature(weights):
    """1-D: samples from h = (1 - 0.95) p + 0.95 p_h (1/nu + 0.27), event e > 4. For settings q_s = (1 - alpha) p +
    alpha p_c (1/nu + c), mean over the h samples of (p/h)(p/q_s) f minus P^2 against the quadrature
    Var_s = int_4^inf p^2 / q_s de - P^2, within 4 se (se from the per-sample sd of (p/h)(p/q_s) f)."""
    nu, g, t = np.array([7.708]), np.array([0.0095]), 4.0
    comps, pi = [np.array([0])], np.array([1.0])
    n = 200_000
    x, lw, comp, E, z = sample_mixture(np.random.default_rng(11), n, 0.0, 1.0, np.ones(1), np.eye(1), nu, g, comps,
                                       pi, 0.95, 0.27, weights=weights, latent=True)
    F = x > t
    i = np.flatnonzero(F[:, 0])
    settings = [(0.5, 0.12, pi), (0.9, 0.2, pi), (0.95, 0.27, pi), (0.8, 0.27, pi)]
    V, _ = setting_values(E[i], z[i], comp[i], F[i], lw[i], np.eye(1), nu, g, comps, settings, weights)
    p = SkewT(0.0, 1.0, nu[0], g[0])
    P = scipy.integrate.quad(lambda e: np.exp(p.logpdf(np.array([e]))[0]), t, np.inf, epsrel=1e-12)[0]
    for (alpha, c, _), Vs in zip(settings, V):
        pc = SkewT(0.0, 1.0, heavy_shape(nu, g, c)[0][0], g[0])

        def ratio(e):
            lp, lc = p.logpdf(np.array([e]))[0], pc.logpdf(np.array([e]))[0]
            return np.exp(2 * lp - np.logaddexp(np.log1p(-alpha) + lp, np.log(alpha) + lc))

        exact = scipy.integrate.quad(ratio, t, np.inf, epsrel=1e-12)[0] - P**2
        v = np.zeros(n)
        v[i] = Vs[:, 0]
        est, se = v.mean() - P**2, v.std(ddof=1) / np.sqrt(n)
        assert abs(est - exact) < 4 * se, (alpha, c, est, exact, se)
        assert se < 0.1 * exact  # the check has power: se 2-6 % of Var_s here


def test_bootstrap_counts_match_plain_bootstrap():
    """Counts drawn only for the nonzero rows give the same bootstrap distribution of the gain p (1 - p) / var as
    resampling all rows: means and sds of 2000 resamples each agree within Monte Carlo error."""
    rng = np.random.default_rng(2)
    n = 5000
    H = np.where(rng.random((n, 2)) < [0.01, 0.03], rng.exponential(1.0, (n, 2)), 0.0)
    p = np.array([0.01, 0.03])
    nz = np.flatnonzero((H != 0).any(1))
    C = bootstrap_counts(n, len(nz), 2000, np.random.default_rng(3))
    m1, m2 = C @ H[nz] / n, C @ H[nz] ** 2 / n
    gb = p * (1 - p) / ((m2 - m1**2) * n / (n - 1))
    r2 = np.random.default_rng(4)
    gp = np.array([p * (1 - p) / H[r2.integers(0, n, n)].var(0, ddof=1) for _ in range(2000)])
    se_mean = np.sqrt((gb.var(0) + gp.var(0)) / 2000)
    assert (np.abs(gb.mean(0) - gp.mean(0)) < 4 * se_mean).all()
    assert (np.abs(gb.std(0) / gp.std(0) - 1) < 0.15).all()  # sd of an sd over 2000 draws ~ 2-3 %


# ---- grid draws and weights for arbitrary shapes (sample_mixture(weights='grid'), every run since 2026-11-17) --------
# Tolerances. The grid's T is within 2e-7 of exact relative to max(st, |T - m|) (tests/test_quantile.py), so heavier-
# component draws move by < E_TOL (achieved 8.9e-8). Weights at the same E: the scores come from inverting the grid,
# |dz| < 1e-6 (achieved 1.2e-7), and log w moves by about sum |z dz| over a component's columns: LW_TOL 1e-6
# (achieved 4.6e-7; 2.2e-7 with the grid before 2026-11-17, which left 1/nu_L,R < 0.03 exact). End to end (grid draws
# and weights against exact draws and weights from the same random numbers) log w also moves with the draw itself;
# where a heavy-component cell lies deep in a light target tail (1/nu_L = 0.002) d log w / de is large, so LW_END_TOL
# is looser: 1e-4 (achieved 1.7e-5 there, 2.7e-7 elsewhere).
LW_TOL, LW_END_TOL = 1e-6, 1e-4


def grid_test_shapes():
    """name -> (nu (K,), g (K,)): theta0; near the edges of the clip box (1/nu_L, 1/nu_R = 0.0301 / 0.029 / 0.002 /
    0.449; 0.029 and 0.002 were outside the grid before 2026-11-17);
    three draws as in case118_nested.draw_theta but wider (1/nu sd 0.1, g sd 0.06; seeds 100-102), clipped."""
    from experiments.case118_nested import clip_shape
    out = {"theta0": (np.full(K, 7.708), np.full(K, 0.0095))}
    uL, uR = np.array([0.0301, 0.029, 0.002, 0.44, 0.2]), np.array([0.0305, 0.04, 0.002, 0.449, 0.1])
    out["edges"] = (2 / (uL + uR), uR - uL)
    for s in range(3):
        r = np.random.default_rng(100 + s)
        u, g, _ = clip_shape(1 / 7.708 + 0.1 * r.standard_normal(K), 0.0095 + 0.06 * r.standard_normal(K))
        out[f"drawn{s}"] = (1 / u, g)
    return out


def test_grid_weights_match_exact():
    """20k seeded draws per shape vector (alpha 0.95, c 0.27, b 0.3, s 1.2), same random numbers: components and latent
    scores identical; heavier cells' draws within E_TOL of the exact draws; log w within LW_TOL of the exact weights
    (mixture_log_weight_sets) at the same E, and within LW_END_TOL of the exact path end to end, where the exact
    path's weight is finite (it is NaN where a score is -inf; the grid path clips scores to +-38.5 and stays finite)."""
    from experiments.case118_is import heavy_shape, sample_mixture
    from lmpsens.importance import mixture_log_weight_sets
    from lmpsens.quantile import quantile_method
    grid = quantile_method("grid")
    R = corr(0)
    for name, (nu, g) in grid_test_shapes().items():
        nu_q, g_q = heavy_shape(nu, g, 0.27)
        args = (20_000, 0.3, 1.2, np.ones(K), R, nu, g, COMPS, PI, 0.95, 0.27, grid.for_shapes(nu, g))
        _, lw0, c0, E0, z0 = sample_mixture(np.random.default_rng(1), *args, latent=True, weights="exact")
        _, lw1, c1, E1, z1 = sample_mixture(np.random.default_rng(1), *args, latent=True, weights="grid")
        np.testing.assert_array_equal(c1, c0)
        np.testing.assert_array_equal(z1, z0)
        rel = np.abs(E1 - E0) / np.maximum(1.0, np.abs(E0))
        assert rel.max() < E_TOL, (name, rel.max())
        assert np.isfinite(lw1).all(), name
        lwE = mixture_log_weight_sets(E1, z1, np.linalg.inv(R), COMPS, (nu, g), (nu_q, g_q), 0.95, PI)
        f = np.isfinite(lwE) & np.isfinite(lw0)
        assert f.mean() > 0.999, name
        assert np.abs(lw1 - lwE)[f].max() < LW_TOL, (name, np.abs(lw1 - lwE)[f].max())
        assert np.abs(lw1 - lw0)[f].max() < LW_END_TOL, (name, np.abs(lw1 - lw0)[f].max())


def test_grid_weights_have_unit_mean():
    """E_q[w] = 1 under the grid path: 200k draws (seed 12) at theta0 and at the edge shapes, |mean(w) - 1| < 4 se."""
    from experiments.case118_is import sample_mixture
    from lmpsens.quantile import quantile_method
    grid = quantile_method("grid")
    R = corr(3)
    shapes = grid_test_shapes()
    for name in ("theta0", "edges", "drawn0"):
        nu, g = shapes[name]
        _, lw, _ = sample_mixture(np.random.default_rng(12), 200_000, 0.0, 1.0, np.ones(K), R, nu, g, COMPS, PI, 0.95,
                                  0.27, grid.for_shapes(nu, g), weights="grid")
        w = np.exp(lw)
        assert w.max() <= 1 / (1 - 0.95) + 1e-9
        assert abs(w.mean() - 1) < 4 * w.std() / np.sqrt(len(w)), (name, w.mean(), w.std() / np.sqrt(len(w)))


def test_setting_values_grid_matches_exact():
    """The settings study's reweighting on the grid path (p's scores from the latent ones, each setting's by inverting
    the grid) against the exact scores (mixture_log_weight_sets) at the same samples: log (p/h)(p/q_s) within LW_TOL
    for settings with c below, at and (clipped) above h's, on 20k seeded draws from h per shape vector; R = corr(0)
    as in test_grid_weights_match_exact (achieved 2.1e-7; the error scales with R^-1, max |R^-1_ij| 2.8 here, and
    reaches 1.6e-6 at corr(3), max |R^-1_ij| 4.9)."""
    from lmpsens.quantile import quantile_method
    grid = quantile_method("grid")
    R = corr(0)
    settings = [(0.8, 0.12, PI), (0.95, 0.27, PI), (0.9, 0.35, np.array([0.2, 0.2, 0.6]))]
    for name, (nu, g) in grid_test_shapes().items():
        tab = grid.for_shapes(nu, g)
        _, lw, comp, E, z = sample_mixture(np.random.default_rng(7), 20_000, 0.3, 1.2, np.ones(K), R, nu, g, COMPS, PI,
                                           0.95, 0.27, tab, weights="grid", latent=True)
        F = np.ones((len(lw), 1), bool)
        _, LWg = setting_values(E, z, comp, F, lw, np.linalg.inv(R), nu, g, COMPS, settings, "grid", tab)
        _, LWe = setting_values(E, z, comp, F, lw, np.linalg.inv(R), nu, g, COMPS, settings, "exact")
        f = np.isfinite(LWe)
        assert f.mean() > 0.999, name
        assert np.isfinite(LWg).all(), name
        assert np.abs(LWg - LWe)[f].max() < LW_TOL, (name, np.abs(LWg - LWe)[f].max())


def test_latent_and_reweight_weights_match_exact_density_ratio():
    """mixture_log_weight_latent (the weights sample_mixture returns) and mixture_log_weight_reweight (other proposals
    from the same samples) against the exact density ratio p / q from GaussianCopulaSkewT.logpdf at x = E (b = 0, s = 1,
    sd = 1, so cov = R), q = (1 - alpha) p + alpha sum_m pi_m q_m; and a proposal equal to the target has weight 1."""
    from experiments.case118_is import heavy_shape
    from lmpsens.distributions import GaussianCopulaSkewT
    from lmpsens.importance import component_cells, latent_p_scores, mixture_log_weight_reweight, mixture_log_weight_sets
    from lmpsens.quantile import quantile_method
    R = corr(1)
    nu, g = np.full(K, 7.708), np.full(K, 0.0095)
    alpha, c = 0.8, 0.2
    grid = quantile_method("grid")
    tab = grid.for_shapes(nu, g)
    x, lw, comp, E, z = sample_mixture(np.random.default_rng(5), 300, 0.0, 1.0, np.ones(K), R, nu, g, COMPS, PI, alpha, c,
                                       tab, weights="grid", latent=True)

    def exact(alpha_, c_):
        nq, gq = heavy_shape(nu, g, c_)
        p = GaussianCopulaSkewT(np.zeros(K), R, nu, g)
        qs = [GaussianCopulaSkewT(np.zeros(K), R, np.where(np.isin(np.arange(K), cm), nq, nu),
                                  np.where(np.isin(np.arange(K), cm), gq, g)) for cm in COMPS]
        lq = np.log((1 - alpha_) + alpha_ * sum(pm * np.exp(q.logpdf(x) - p.logpdf(x)) for pm, q in zip(PI, qs)))
        return -lq
    np.testing.assert_allclose(lw, exact(alpha, c), atol=2e-6)                    # latent path, drawing mixture
    Rinv = np.linalg.inv(R)
    U, H = component_cells(comp, COMPS)
    zp, lp = latent_p_scores(E, z, U, H, tab.take(U))
    for alpha2, c2 in [(0.5, 0.12), (0.9, 0.3)]:
        nq, gq = heavy_shape(nu, g, c2)
        lr = mixture_log_weight_reweight(E, z, U, zp, lp, Rinv, COMPS, grid.for_shapes(nq[U], gq[U]), alpha2, PI)
        np.testing.assert_allclose(lr, exact(alpha2, c2), atol=2e-6)
    # q = p: every component equals the target, so log p / q = 0 exactly (exact scores) and to grid accuracy (grid scores)
    lw_same = mixture_log_weight_sets(E, z, Rinv, COMPS, (nu, g), (nu, g), alpha, PI)
    np.testing.assert_allclose(lw_same, 0.0, atol=1e-9)
    lr = mixture_log_weight_reweight(E, z, U, zp, lp, Rinv, COMPS, grid.for_shapes(nu[U], g[U]), alpha, PI)
    np.testing.assert_allclose(lr, 0.0, atol=1e-6)
