"""Jones-Faddy quantile methods (lmpsens.quantile) against the exact inverse _jf_from_score."""
import numpy as np
import pytest

from lmpsens.distributions import _jf_ab, _jf_from_score, jf_moments
from lmpsens.quantile import JFGrid, QuantileTable, quantile_method

NU0, G0 = 7.708248935128919, 0.009488158599972743  # base shape: median nu and g of the NYISO zone fits
LO, HI = 0.002, 0.45  # clip_shape range of 1/nu_L, 1/nu_R


@pytest.fixture(scope="module")
def grid():
    return quantile_method("grid")


def shapes_uLR(seed=0):
    """(2, k) test shapes (1/nu_L, 1/nu_R): base, clip corners and edge midpoints, random in the box, near u = 0."""
    rng = np.random.default_rng(seed)
    base = [1 / NU0 - G0 / 2, 1 / NU0 + G0 / 2]
    mid = (LO + HI) / 2
    fixed = [base, [LO, LO], [HI, HI], [LO, HI], [HI, LO], [LO, mid], [mid, HI], [HI, mid], [mid, LO]]
    rand = rng.uniform(LO, HI, (16, 2))
    small = np.exp(rng.uniform(np.log(LO), np.log(0.06), (12, 2)))
    return np.vstack([fixed, rand, small]).T


def nu_g(uL, uR):
    return 2 / (uL + uR), uR - uL


def rel_err(T, Te, a, b):
    """|T - Te| / max(st, |Te - m|): relative error of the standardised error, floored at 1 sd."""
    m, s, _, _ = jf_moments(a, b)
    return np.abs(T - Te) / np.maximum(s, np.abs(Te - m))


def test_direct_is_exact():
    uL, uR = shapes_uLR()
    nu, g = nu_g(uL, uR)
    z = np.random.default_rng(1).standard_normal((50, len(nu))) * 3
    a, b, _, _ = _jf_ab(nu, g)
    np.testing.assert_array_equal(quantile_method("direct").for_shapes(nu, g).T(z), _jf_from_score(z, a, b))


def test_table_method_is_quantile_table():
    from experiments import case118_nested as cn
    assert cn.QuantileTable is QuantileTable
    uL, uR = shapes_uLR()
    nu, g = nu_g(uL, uR)
    z = np.random.default_rng(2).standard_normal((50, len(nu))) * 3
    np.testing.assert_array_equal(quantile_method("table").for_shapes(nu, g).T(z), QuantileTable(nu, g).T(z))


def test_grid_accuracy(grid):
    uL, uR = shapes_uLR()
    nu, g = nu_g(uL, uR)
    a, b, _, _ = _jf_ab(nu, g)
    assert grid.for_shapes(nu, g).inside.all()  # the whole clip box is on the grid
    z = np.tile(np.linspace(-7.5, 7.5, 3001)[:, None], (1, len(nu)))
    err = rel_err(grid.for_shapes(nu, g).T(z), _jf_from_score(z, a, b), a, b)
    assert err.max() < 2e-7, err.max()  # achieved 9.5e-8


def light_shapes(seed=7):
    """(2, k) shapes with one or both of 1/nu_L, 1/nu_R in [0.002, 0.03] (the range added on 2026-11-17): both small
    (log-uniform), one small and the other uniform on the box, and the corners."""
    rng = np.random.default_rng(seed)
    sm = lambda n: np.exp(rng.uniform(np.log(LO), np.log(0.03), n))
    both = np.column_stack([sm(40), sm(40)])
    one = np.column_stack([sm(20), rng.uniform(LO, HI, 20)])
    fixed = [[LO, LO], [LO, 0.03], [0.03, LO], [LO, HI], [HI, LO], [0.0021, 0.0022], [0.03, 0.03]]
    return np.vstack([fixed, both, one, one[:, ::-1]]).T


def test_grid_accuracy_light_tails(grid):
    """T and Z_at against exact for 1/nu_L or 1/nu_R in [0.002, 0.03], |z| <= 7.5 (z every 0.005): T within 2e-7
    of exact relative to max(st, |T - m|) (achieved 7.0e-8), Z_at within Z_FWD_TOL (achieved 1.2e-7)."""
    from lmpsens.distributions import _jf_normal_score
    nu, g = nu_g(*light_shapes())
    a, b, _, _ = _jf_ab(nu, g)
    ev = grid.for_shapes(nu, g)
    assert ev.inside.all()
    zs = np.linspace(-7.5, 7.5, 3001)
    Te = _jf_from_score(zs[:, None], a, b)
    assert rel_err(ev.T(np.tile(zs[:, None], (1, len(nu)))), Te, a, b).max() < 2e-7
    z, col = cells(nu, zs)
    Tc = Te.ravel()
    dz = np.abs(ev.Z_at(Tc, col) - _jf_normal_score(Tc, a[col], b[col]))[np.abs(z) < 7.5]
    assert dz.max() < Z_FWD_TOL, dz.max()


def test_grid_exact_outside(grid):
    """|z| > z_max and shapes outside [lo, hi]^2 come from _jf_from_score itself."""
    uL = np.array([0.001, 0.2, 0.3, 0.46])
    uR = np.array([0.2, 0.0015, 0.3, 0.1])
    nu, g = nu_g(uL, uR)
    a, b, _, _ = _jf_ab(nu, g)
    z = np.column_stack([np.linspace(-9, 9, 41)] * 4)
    T, Te = grid.for_shapes(nu, g).T(z), _jf_from_score(z, a, b)
    out = (np.abs(z) > 7.5) | np.array([True, True, False, True])
    np.testing.assert_array_equal(T[out], Te[out])
    assert rel_err(T, Te, a, b)[~out].max() < 2e-7


def test_grid_one_shape_broadcasts(grid):
    z = np.random.default_rng(3).standard_normal((30, 5)) * 2
    one = grid.for_shapes(np.array([NU0]), np.array([G0]))
    many = grid.for_shapes(np.full(5, NU0), np.full(5, G0))
    np.testing.assert_allclose(one.T(z), many.T(z), rtol=1e-14, atol=1e-14)


@pytest.mark.parametrize("name", ["direct", "grid"])
def test_gradients_match_table(name, grid):
    z = np.random.default_rng(4).standard_normal((40, 3)) * 3
    meth = grid if name == "grid" else quantile_method(name)
    got = meth.for_shapes(np.array([NU0]), np.array([G0]), gradients=True).dF_over_phi(z)
    ref = QuantileTable(np.array([NU0]), np.array([G0]), gradients=True).dF_over_phi(z)
    for x, y in zip(got, ref):
        np.testing.assert_array_equal(x, y)


def test_grid_variants_run():
    """The comparison options build and stay finite (accuracy is measured in experiments/jf_quantile.py)."""
    g = JFGrid(n_shape=8, n_z=41, order=4, c=0.0, standardise="moment", transform="none")
    T = g.for_shapes(np.array([NU0]), np.array([G0])).T(np.linspace(-3, 3, 7)[:, None])
    assert np.isfinite(T).all()


def test_copula_sample_switches_by_name(grid):
    from experiments.case118_nested import copula_sample
    k = 6
    rng = np.random.default_rng(5)
    nu, g = nu_g(rng.uniform(0.05, 0.3, k), rng.uniform(0.05, 0.3, k))
    R = 0.3 + 0.7 * np.eye(k)
    w = rng.standard_normal((200, k))
    xs = [copula_sample(w, 0.1, 1.2, np.ones(k), R, m.for_shapes(nu, g))[0]
          for m in (quantile_method("direct"), quantile_method("table"), grid)]
    np.testing.assert_allclose(xs[1], xs[0], rtol=0, atol=1e-5)
    np.testing.assert_allclose(xs[2], xs[0], rtol=0, atol=1e-6)


# ---- flat-cell evaluation and the forward map (GridShapes.T_at, Z_at, take) -----------------------------------------
Z_FWD_TOL = 1e-6  # |z_grid - z_exact| inside the grid; achieved 1.2e-7 (3.5e-7 with the grid before 2026-11-17)


def cells(nu, zs):
    """Flat cells (z (c,), column (c,)) of every z in zs at every column."""
    return np.repeat(zs, len(nu)), np.tile(np.arange(len(nu)), len(zs))


def test_T_at_matches_T(grid):
    uL, uR = shapes_uLR()
    nu, g = nu_g(uL, uR)
    z = np.random.default_rng(6).standard_normal((40, len(nu))) * 3
    ev = grid.for_shapes(nu, g)
    zc, col = z.ravel(), np.tile(np.arange(len(nu)), len(z))
    np.testing.assert_allclose(ev.T_at(zc, col), ev.T(z).ravel(), rtol=1e-14, atol=1e-14)


def test_forward_map_inverts_grid_and_matches_exact(grid):
    """Z_at(T_at(z)) = z to rounding (2 Newton steps); Z_at against the exact Phi^-1(F(T)) on the exact T(z) within
    Z_FWD_TOL; bitwise exact for shapes outside [lo, hi]^2 and T beyond T(+-z_max)."""
    from lmpsens.distributions import _jf_normal_score
    uL, uR = shapes_uLR()
    uL = np.r_[uL, 0.002, 0.45, 0.0021, 0.4499, 0.001, 0.2, 0.46]  # grid edges, just inside, outside
    uR = np.r_[uR, 0.45, 0.002, 0.4499, 0.0021, 0.2, 0.0015, 0.2]
    nu, g = nu_g(uL, uR)
    a, b, _, _ = _jf_ab(nu, g)
    ev = grid.for_shapes(nu, g)
    z, col = cells(nu, np.linspace(-9.0, 9.0, 2401))
    inside = ev.inside[col] & (np.abs(z) < 7.5)  # at z = +7.5 exactly v is the last node, which Z_at does exactly
    rt = ev.Z_at(ev.T_at(z, col), col)
    assert np.abs(rt - z)[inside].max() < 1e-12
    Te = _jf_from_score(z, a[col], b[col])
    ze, zg = _jf_normal_score(Te, a[col], b[col]), ev.Z_at(Te, col)
    assert np.abs(zg - ze)[inside].max() < Z_FWD_TOL, np.abs(zg - ze)[inside].max()
    out = ~ev.inside[col] | (np.abs(ze) > 7.5 + 1e-6)
    np.testing.assert_array_equal(zg[out], ze[out])


def test_take_slices_evaluator(grid):
    uL, uR = shapes_uLR()
    nu, g = nu_g(np.r_[uL, 0.001], np.r_[uR, 0.2])  # last shape outside the grid
    ev = grid.for_shapes(nu, g)
    cols = np.array([3, 0, len(nu) - 1, 7])
    sub, ref = ev.take(cols), grid.for_shapes(nu[cols], g[cols])
    z, col = cells(cols, np.linspace(-8, 8, 161))
    np.testing.assert_array_equal(sub.T_at(z, col), ref.T_at(z, col))
    T = ref.T_at(z, col)
    np.testing.assert_array_equal(sub.Z_at(T, col), ref.Z_at(T, col))
    one = grid.for_shapes(np.array([NU0]), np.array([G0])).take(np.arange(4))  # one shape repeated
    np.testing.assert_array_equal(one.T_at(z, col), grid.for_shapes(np.full(4, NU0), np.full(4, G0)).T_at(z, col))
