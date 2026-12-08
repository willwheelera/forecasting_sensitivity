"""params.cell_stats -> forecast_test.base_sd round trip on synthetic cells with a known error sd."""

import numpy as np
import pytest

from experiments import forecast_test as ft, params
from experiments.params import cell_stats

Z = 3
PAIRS = [(i, j) for i in range(Z) for j in range(i + 1, Z)]


@pytest.fixture(autouse=True)
def three_zones(monkeypatch):
    monkeypatch.setattr(params, "PAIRS", PAIRS)     # cell_stats reads the module's zone pairs (11 zones)


def _totals(e, act):
    """Summed totals of cell_stats from errors e (N, Z) and actual loads act (N, Z)."""
    pw = np.stack([(e ** (k + 1)).sum(0) for k in range(4)])
    i, j = np.array(PAIRS).T
    return np.array(len(e)), pw, act.sum(0), (e[:, i] * e[:, j]).sum(0)


def test_cell_stats_recovers_known_sd_bias_and_rho():
    rng = np.random.default_rng(20261125)
    N = 400_000
    sd, b = np.array([30.0, 80.0, 200.0]), np.array([-0.4, 0.0, 0.6])
    R = np.array([[1, 0.5, 0.2], [0.5, 1, -0.3], [0.2, -0.3, 1]])
    e = b * sd + sd * (rng.standard_normal((N, Z)) @ np.linalg.cholesky(R).T)
    F = np.array([1000.0, 2500.0, 6000.0])                                  # constant forecast per zone, MW
    st = cell_stats(*_totals(e, F + e))
    np.testing.assert_allclose(st["b"], b, atol=0.01)
    np.testing.assert_allclose(st["exkurt"], 0, atol=0.05)
    i, j = np.array(PAIRS).T
    np.testing.assert_allclose(st["rho"], R[i, j], atol=0.01)
    # base_sd from the cell's (b, log_s) and the forecast returns the true sd (the load balance L = F + b sd)
    sd_back = ft.base_sd(F, st["b"], st["log_s"])
    np.testing.assert_allclose(sd_back, sd, rtol=0.01)


def test_cell_stats_exact_on_four_row_data():
    """Exact moments from a finite sample (no sampling error): sd from the summed totals equals np.std, and
    base_sd inverts log_s exactly."""
    e = np.array([[1.0, -2.0, 0.5], [3.0, 4.0, -1.0], [-2.0, 0.0, 2.0], [0.0, 1.0, 1.5]]) * 10
    F = np.array([300.0, 400.0, 500.0])
    st = cell_stats(*_totals(e, F + e))
    np.testing.assert_allclose(st["b"], e.mean(0) / e.std(0), rtol=1e-12)
    np.testing.assert_allclose(np.exp(st["log_s"]), e.std(0) / (F + e).mean(0), rtol=1e-12)
    np.testing.assert_allclose(ft.base_sd(F, st["b"], st["log_s"]), e.std(0), rtol=1e-12)
