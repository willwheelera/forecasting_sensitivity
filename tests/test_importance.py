"""lmpsens.importance: copula skew-t density ratios against GaussianCopulaSkewT.logpdf, the joint density against
numerical integration (2-D marginal = the 1-D SkewT closed form), and E_q[w] = 1 by Monte Carlo."""

import numpy as np
import scipy.integrate
import pytest

from lmpsens.distributions import GaussianCopulaSkewT, SkewT
from lmpsens.importance import copula_log_ratio, jf_parts, mixture_log_weight

K = 5
SD = np.array([3.0, 1.5, 8.0, 2.0, 5.0])
MU = np.array([0.5, -0.2, 1.0, 0.0, -2.0])
NU = np.array([7.7, 6.0, 9.0, 7.7, 12.0])
G = np.array([0.01, -0.02, 0.0, 0.03, 0.01])
COLS = np.array([0, 2, 3])


def corr(seed=0):
    A = np.random.default_rng(seed).standard_normal((K, K + 3))
    C = A @ A.T
    d = np.sqrt(np.diag(C))
    return C / np.outer(d, d)


def model(nu, R):
    return GaussianCopulaSkewT(MU, np.outer(SD, SD) * R, nu, G)


def heavy(nu_cols):
    nu = NU.copy()
    nu[COLS] = nu_cols
    return nu


def test_log_ratio_matches_logpdf_difference():
    R = corr()
    p, q = model(NU, R), model(heavy(3.0), R)
    x = q.sample(200, np.random.default_rng(1)) * 1.5  # spread out, into the tails
    e = (x[:, COLS] - MU[COLS]) / SD[COLS]
    zq = q.to_latent(x) @ np.linalg.cholesky(R).T  # normal scores under q (any values at COLS are ignored)
    zq[:, COLS] = 99.0
    lw = copula_log_ratio(e, zq, np.linalg.inv(R), COLS, (NU[COLS], G[COLS]), (3.0, G[COLS]))
    np.testing.assert_allclose(lw, p.logpdf(x) - q.logpdf(x), rtol=1e-9, atol=1e-9)


def test_mixture_weight_matches_logpdf():
    R = corr(2)
    p = model(NU, R)
    x = model(heavy(3.0), R).sample(100, np.random.default_rng(3))
    alpha, pi = 0.7, np.array([0.5, 0.3, 0.2])
    qj = np.column_stack([model(np.where(np.arange(K) == c, 3.0, NU), R).logpdf(x) for c in COLS])
    expect =-np.log((1 - alpha) + alpha * np.exp(qj - p.logpdf(x)[:, None]) @ pi)
    e = (x[:, COLS] - MU[COLS]) / SD[COLS]
    zp = p.to_latent(x) @ np.linalg.cholesky(R).T
    lw = mixture_log_weight(e, zp, np.linalg.inv(R), COLS, (NU[COLS], G[COLS]), (3.0, G[COLS]), alpha, pi)
    np.testing.assert_allclose(lw, expect, rtol=1e-9, atol=1e-9)
    assert (lw <= -np.log(1 - alpha) + 1e-12).all()


@pytest.mark.slow
def test_copula_density_integrates_to_skewt_marginal():
    """2-D copula density with correlation 0.6: integral over x2 equals the 1-D SkewT pdf of x1; total mass 1."""
    R = np.array([[1.0, 0.6], [0.6, 1.0]])
    d = GaussianCopulaSkewT(np.array([1.0, -1.0]), np.outer([2.0, 3.0], [2.0, 3.0]) * R, np.array([5.0, 8.0]),
                            np.array([0.04, -0.02]))
    m1 = SkewT(1.0, 2.0, 5.0, 0.04)
    f = lambda x2, x1: np.exp(d.logpdf(np.array([[x1, x2]]))[0])
    for x1 in (-6.0, 0.0, 2.5, 9.0):
        val = scipy.integrate.quad(f, -np.inf, np.inf, args=(x1,), epsabs=1e-12, epsrel=1e-9)[0]
        np.testing.assert_allclose(val, np.exp(m1.logpdf(np.array([x1]))[0]), rtol=1e-6)
    tot = scipy.integrate.dblquad(lambda x2, x1: f(x2, x1), -60, 60, -80, 80, epsabs=1e-9)[0]
    np.testing.assert_allclose(tot, 1.0, atol=1e-5)


@pytest.mark.slow
def test_weights_have_unit_mean_under_proposal():
    """E_q[w] = 1 (product and mixture proposals) and the IS estimate of P(x_0 > c) against the SkewT tail."""
    R = corr(4)
    Rinv, L = np.linalg.inv(R), np.linalg.cholesky(R)
    rng = np.random.default_rng(5)
    n = 400_000
    q = model(heavy(3.5), R)
    x = q.sample(n, rng)
    e = (x[:, COLS] - MU[COLS]) / SD[COLS]
    zq = q.to_latent(x) @ L.T
    w = np.exp(copula_log_ratio(e, zq, Rinv, COLS, (NU[COLS], G[COLS]), (3.5, G[COLS])))
    assert abs(w.mean() - 1) < 4 * w.std() / np.sqrt(n)
    c = 5.0 * SD[0] + MU[0]
    exact = 1 - SkewT(MU[0], SD[0], NU[0], G[0]).cdf(np.array([c]))[0]
    h = w * (x[:, 0] > c)
    assert abs(h.mean() - exact) < 4 * h.std() / np.sqrt(n)
    # defensive mixture: draw the component, then x from it
    alpha, pi = 0.6, np.array([0.5, 0.25, 0.25])
    comp = rng.choice(len(COLS) + 1, n, p=np.r_[1 - alpha, alpha * pi])
    xm = np.empty((n, K))
    for j in range(len(COLS) + 1):
        nu = NU if j == 0 else np.where(np.arange(K) == COLS[j - 1], 3.5, NU)
        xm[comp == j] = model(nu, R).sample(int((comp == j).sum()), rng)
    em = (xm[:, COLS] - MU[COLS]) / SD[COLS]
    p = model(NU, R)
    zp = p.to_latent(xm) @ L.T
    np.testing.assert_allclose(zp[:, COLS], jf_parts(em, NU[COLS], G[COLS])[1], rtol=1e-8, atol=1e-8)
    wm = np.exp(mixture_log_weight(em, zp, Rinv, COLS, (NU[COLS], G[COLS]), (3.5, G[COLS]), alpha, pi))
    assert abs(wm.mean() - 1) < 4 * wm.std() / np.sqrt(n)


def test_set_mixture_weight_matches_logpdf_and_has_unit_mean():
    """Components that make several buses heavier at once: weight against GaussianCopulaSkewT.logpdf, E_q[w] = 1."""
    from lmpsens.importance import mixture_log_weight_sets
    R = corr(6)
    Rinv, L = np.linalg.inv(R), np.linalg.cholesky(R)
    comps = [np.array([0, 2]), np.array([3]), np.array([1, 2, 4])]
    nu_q = 1 / (1 / NU + 0.15)
    alpha, pi = 0.8, np.array([0.5, 0.3, 0.2])
    p = model(NU, R)
    qs = [model(np.where(np.isin(np.arange(K), c), nu_q, NU), R) for c in comps]
    x = qs[0].sample(50, np.random.default_rng(7)) * 1.3
    expect = -np.log((1 - alpha) + alpha * sum(pm * np.exp(q.logpdf(x) - p.logpdf(x)) for pm, q in zip(pi, qs)))
    E = (x - MU) / SD
    zp = p.to_latent(x) @ L.T
    zp[:, [0, 1, 2, 3, 4]] = 99.0  # every column is in some component, so all are recomputed from E
    lw = mixture_log_weight_sets(E, zp, Rinv, comps, (NU, G), (nu_q, G), alpha, pi)
    np.testing.assert_allclose(lw, expect, rtol=1e-9, atol=1e-9)
    rng = np.random.default_rng(8)
    n = 200_000
    comp = rng.choice(len(comps) + 1, n, p=np.r_[1 - alpha, alpha * pi])
    xm = np.empty((n, K))
    for j, d in enumerate([p] + qs):
        xm[comp == j] = d.sample(int((comp == j).sum()), rng)
    w = np.exp(mixture_log_weight_sets((xm - MU) / SD, p.to_latent(xm) @ L.T, Rinv, comps, (NU, G), (nu_q, G),
                                       alpha, pi))
    assert w.max() <= 1 / (1 - alpha) + 1e-9
    assert abs(w.mean() - 1) < 4 * w.std() / np.sqrt(n)


# ---- normal-score tables (ScoreTable) -----------------------------------------------------------------------------
# Shapes: the zone-median target (nu 7.708, g 0 or 0.0095), its heaviest proposal in use (1/nu + 0.2, nu ~ 3.03;
# experiments/case118_is.heavy_shape with c = 0.2, where the clip does not bind) and a strongly skewed shape.
TABLE_SHAPES = [(7.708, 0.0), (7.708, 0.0095), (1 / (1 / 7.708 + 0.2), 0.0), (1 / (1 / 7.708 + 0.2), 0.0095),
                (4.0, 0.15)]
Z_TOL = 2e-7  # achieved: max |dz| 1.1e-7 at nu = 3.03, 8e-9 at nu = 7.7 (cubic Hermite, node spacing 0.025 in z)


def test_score_table_matches_exact_normal_score():
    """Tabulated z(e) against the exact Phi^-1(F(T)) on 60k points uniform in z over the whole table, tails included."""
    from lmpsens.distributions import _jf_ab, _jf_from_score, _jf_normal_score, jf_moments
    from lmpsens.importance import ZGRID, score_table
    zz = np.linspace(ZGRID[0], ZGRID[-1], 60001)
    for nu, g in TABLE_SHAPES:
        a, b, _, _ = _jf_ab(nu, g)
        m, st, _, _ = jf_moments(a, b)
        e = (_jf_from_score(zz, a, b) - m) / st
        tab = score_table(nu, g)
        assert tab.lo <= e[1] and e[-2] <= tab.hi
        e = np.clip(e, tab.lo, tab.hi)
        dz = np.abs(tab(e) - _jf_normal_score(m + st * e, a, b))
        assert dz.max() < Z_TOL, (nu, g, dz.max())


def test_score_table_falls_back_to_exact_beyond_grid():
    """jf_parts(table=True) is bitwise equal to the exact path beyond the table ends, and T, log f always."""
    from lmpsens.importance import score_table
    nu, g = np.array([7.708, 7.708, 3.03]), np.array([0.0, 0.0095, 0.0095])
    lo = np.array([score_table(n_, g_).lo for n_, g_ in zip(nu, g)])
    hi = np.array([score_table(n_, g_).hi for n_, g_ in zip(nu, g)])
    f = np.array([1.0001, 1.5, 4.0, 50.0])[:, None]
    e = np.vstack([lo * f, hi * f, np.zeros((1, 3))])  # 8 rows beyond the ends, one inside
    T0, z0, l0 = jf_parts(e, nu, g)
    T1, z1, l1 = jf_parts(e, nu, g, table=True)
    np.testing.assert_array_equal(T1, T0)
    np.testing.assert_array_equal(l1, l0)
    np.testing.assert_array_equal(z1[:-1], z0[:-1])
    assert np.isfinite(z1).all() and abs(z1[-1] - z0[-1]).max() < Z_TOL


def test_set_mixture_weight_table_matches_exact():
    """mixture_log_weight_sets with tables vs exact on 10k seeded draws from the mixture (proposal 1/nu + 0.2)."""
    from lmpsens.importance import mixture_log_weight_sets
    R = corr(9)
    Rinv, L = np.linalg.inv(R), np.linalg.cholesky(R)
    nu_p, g_p = np.full(K, 7.708), np.full(K, 0.0095)
    nu_q = 1 / (1 / nu_p + 0.2)
    comps = [np.array([0, 2]), np.array([3]), np.array([1, 2, 4])]
    alpha, pi = 0.9, np.array([0.5, 0.3, 0.2])
    p = GaussianCopulaSkewT(MU, np.outer(SD, SD) * R, nu_p, g_p)
    qs = [GaussianCopulaSkewT(MU, np.outer(SD, SD) * R, np.where(np.isin(np.arange(K), c), nu_q, nu_p), g_p)
          for c in comps]
    rng = np.random.default_rng(10)
    n = 10_000
    comp = rng.choice(len(comps) + 1, n, p=np.r_[1 - alpha, alpha * pi])
    x = np.empty((n, K))
    for j, d in enumerate([p] + qs):
        x[comp == j] = d.sample(int((comp == j).sum()), rng)
    E, zp = (x - MU) / SD, p.to_latent(x) @ L.T
    args = (E, zp, Rinv, comps, (nu_p, g_p), (nu_q, g_p), alpha, pi)
    lw0, lw1 = mixture_log_weight_sets(*args), mixture_log_weight_sets(*args, table=True)
    assert np.abs(lw1 - lw0).max() < 1e-6  # achieved ~1e-7 (Z_TOL times |z| ~ a few)


def test_closed_form_log_density_matches_logpdf():
    """_jf_logf (log f only, two logs) against _jf_logpdf's log f, tails and skewed shapes included."""
    from lmpsens.distributions import _jf_ab, _jf_logf, _jf_logpdf
    rng = np.random.default_rng(11)
    uL, uR = rng.uniform(0.002, 0.45, 40), rng.uniform(0.002, 0.45, 40)
    a, b, _, _ = _jf_ab(2 / (uL + uR), uR - uL)
    t = np.vstack([rng.standard_normal((200, 40)) * 5, np.full((1, 40), 1e5), np.full((1, 40), -1e5),
                   np.full((1, 40), 1e-12), np.zeros((1, 40))])
    ref = _jf_logpdf(t, a, b)[0]
    assert np.abs(_jf_logf(t, a, b) - ref).max() < 1e-10 * np.maximum(1, np.abs(ref)).max()


def test_component_cells():
    from lmpsens.importance import component_cells
    comps = [np.array([4, 2]), np.array([7]), np.array([2, 9])]
    comp = np.array([0, 1, 2, 3, 1])
    U, H = component_cells(comp, comps)
    np.testing.assert_array_equal(U, [2, 4, 7, 9])
    np.testing.assert_array_equal(H, [[0, 0, 0, 0], [1, 1, 0, 0], [0, 0, 1, 0], [1, 0, 0, 1], [1, 1, 0, 0]])


def test_log_weight_from_components_edges():
    """No active component: log p/q = -log(1 - alpha); alpha = 1 with every component at -inf: +inf, not nan."""
    from lmpsens.importance import _log_weight_from_components
    assert np.allclose(_log_weight_from_components(np.empty((3, 0)), 0.3), -np.log(0.7))
    out = _log_weight_from_components(np.full((2, 2), -np.inf), 1.0)
    assert np.all(out == np.inf)
