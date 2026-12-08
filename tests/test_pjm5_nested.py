import numpy as np
import pytest
from scipy import spatial

from lmpsens.distributions import MvGaussian

from experiments import pjm5_flux as fx
from experiments import pjm5_models as pm
from experiments import pjm5_nested as pn


def test_band_equals_finite_difference_band_and_exact_total_mass():
    ext, sign, W, keys, std = pn.setup()
    C = np.array([[1.0, pn.RHO0], [pn.RHO0, 1.0]])
    S, Q0, var1 = pn.sensitivities(ext, sign, W, std)
    S_fd = pn.fd_sensitivities(ext, sign, W, std)
    delta = {"b": 0.3, "log_s": 0.18, "rho": 0.11}
    for v in pn.VARIANTS:
        np.testing.assert_allclose(pn.band(S, delta, v, std, C), pn.band(S_fd, delta, v, std, C), rtol=2e-3, atol=1e-6)
    assert pn.band(S, delta, "all", std, C)[0] > 0  # E[lam_B] responds
    # signed regions tile the plane under a shifted, rescaled model
    np.testing.assert_allclose(pn.masses(ext, sign, std, [20.0, -10.0, 0.2, 0.3]).sum(), 1.0, atol=1e-8)
    assert np.all(var1 >= 0)


@pytest.mark.parametrize("forecast", [None, np.array([0.0, 383.0, 220.0, 196.0, 0.0])])  # base; near a corner
def test_nested_values_match_grid_integration(forecast):
    """E[lam_B] at drawn theta (polar-quadrature region masses) vs a brute-force grid integral of the Gaussian density
    over the signed regions (point-in-polygon by Delaunay), at the base forecast and at
    the forecast shifted next to a corner (regions explored again)."""
    ext, sign, W, keys, std = pn.setup(forecast)
    C = np.array([[1.0, pn.RHO0], [pn.RHO0, 1.0]])
    delta = {"b": 0.9, "log_s": 0.2, "rho": 0.1}
    th = pn.draw_theta(np.random.default_rng(1).standard_normal((4, 4)), delta, "all", std, C)
    lo, hi = np.full(2, -300.0), np.full(2, 300.0)  # the explored box is +-200 sd; the density is negligible beyond 300 MW
    n = 1200
    ax = [lo[i] + (np.arange(n) + 0.5) * (hi[i] - lo[i]) / n for i in range(2)]
    pts = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 2)
    cell = np.prod((hi - lo) / n)
    inside = [spatial.Delaunay(r.vertices).find_simplex(pts) >= 0 for r in ext.regions]
    wE = W[[i for i, k in enumerate(keys) if k[1] == "E"][0]]
    price = (sign * wE) @ np.array(inside, float)  # (n^2,) signed price at each point
    exact = np.array([wE @ pn.masses(ext, sign, std, t) for t in th])
    grid = np.array([cell * np.sum(price * np.exp(MvGaussian(t[:2], pn.cov_of(std, t[2], t[3])).logpdf(pts)))
                     for t in th])
    np.testing.assert_allclose(exact, grid, rtol=3e-3)


def test_shifted_forecast_geometry_and_scaled_deltas():
    rm, ext, sign, std = pn.explore_at(np.array([0.0, 383.0, 220.0, 196.0, 0.0]))
    v, m, prices = pn.nearest_corner(rm, std)
    assert 0.5 < m < 1.2 and len(prices) >= 3  # a corner about 1 error sd away
    assert rm.locate(np.zeros((1, 2)))[0] == 0
    np.testing.assert_allclose(pn.same_region_share(rm, np.zeros((5, 2))), 1.0)
    D = pn.deltas(["ERCOT", "ERCOT*4"])
    k = pn.scaled_label("ERCOT", 4)
    for key in ("b", "log_s", "rho"):
        np.testing.assert_allclose(D[k][key], 4 * D["ERCOT"][key])


SHIFTED = np.array([0.0, 383.0, 220.0, 196.0, 0.0])


@pytest.mark.parametrize("forecast", [None, SHIFTED])
def test_region_prices_match_direct_opf_and_mass_is_one(forecast):
    """rm.locate prices vs a direct OPF solve at seeded random xi (independent of the exploration), and the signed
    region masses of a shifted, rescaled model sum to 1."""
    rm, ext, sign, std = pn.explore_at(forecast)
    f = pm.FORECAST if forecast is None else forecast
    P = fx.setup(2)[0]
    net = pm.network()
    xi = np.random.default_rng(7).normal(0.0, 1.5 * std, (12, 2))
    idx = rm.locate(xi)
    assert np.all(idx >= 0)
    direct = np.array([net.solve(f + P @ x).lmp[pm.PRICE_BUS] for x in xi])
    np.testing.assert_allclose([rm.regions[i].lmp[pm.PRICE_BUS] for i in idx], direct, atol=1e-6)
    np.testing.assert_allclose(pn.masses(ext, sign, std, [20.0, -10.0, 0.2, 0.3]).sum(), 1.0, atol=1e-8)


def test_deltas_accepts_x2():
    D = pn.deltas(["X2"])
    assert list(D) == [pn.X2]
    np.testing.assert_allclose(D[pn.X2]["b"], 2 * pn.deltas(["ERCOT"])["ERCOT"]["b"])
