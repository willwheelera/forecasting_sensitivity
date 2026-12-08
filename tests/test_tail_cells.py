import numpy as np
import pytest

from experiments import tail_cells as tc
from lmpsens.distributions import SkewT


@pytest.mark.parametrize("u, g", [(0.1, 0.0), (0.2, -0.15), (0.49, 0.0), (0.44, 0.1), (0.34, -0.3), (0.005, 0.0), (0.3, 0.4)])
def test_jf_std_logpdf_matches_skewt(u, g):
    x = np.linspace(-6, 6, 41).reshape(-1, 1) * np.ones((1, 3))
    np.testing.assert_allclose(tc.jf_std_logpdf(x, u, g), SkewT(0.0, 1.0, 1 / u, g).logpdf(x.ravel()).reshape(x.shape), rtol=1e-9, atol=1e-9)


def test_feasible_upper_edge_and_edge_mask():
    assert tc.U[-1] > 0.48 and tc.feasible(0.49, 0.0) and not tc.feasible(0.49, 0.1)
    assert tc.edge_mask(np.array([tc.U[0], 0.1, tc.U[-1]]), np.zeros(3)).tolist() == [True, False, True]
    assert not tc.edge_mask(np.array(0.2), np.array(0.1))


def test_grid_shortcut_reproduces_cv_tables():
    """tail_regions' per-zone / shared partition scores equal cv_tables' summer|16-19 own / all-zones CV exactly."""
    from experiments import tail_regions as tr
    rng = np.random.default_rng(7)
    Y, Z, nU, nG = 6, 3, len(tc.U), len(tc.G)
    YM = -rng.gamma(5, 5, size=(Y, 12, tc.H, Z, nU * nG))
    YM[..., ~tc.feasible(tc.U[:, None], tc.G[None, :]).ravel()] = tc.NEG
    sea = np.array([0, 0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 3])
    _, tcv = tc.cv_tables(YM.reshape(Y, 12, tc.H, Z, nU, nG), ["a", "b", "c"], sea)
    LY = tr.summer_cell(YM.reshape(Y, 12, tc.H, Z, nU, nG), sea)
    zs = ["a", "b", "c"]
    blocks = [(0,), (1,), (2,), (0, 1, 2)]
    H = tr.block_scores(LY, blocks)
    own = tr.cv_by_year(H, blocks, ((0,), (1,), (2,)))
    d, se = tr.paired(tr.cv_by_year(H, blocks, ((0, 1, 2),)) - own)
    ref = tcv[(tcv.estimator == "summer|16-19 / all zones") & (tcv.zone == "sum")].iloc[0]
    np.testing.assert_allclose(d, ref.d_loglik, rtol=1e-10)
    np.testing.assert_allclose(se, ref.se, rtol=1e-10)
