import numpy as np

from lmpsens.dcopf import pjm5bus, three_bus
from lmpsens.matpower import pglib_case
from lmpsens.monitored import MonitoredOPF


def _direct(net, D):
    r = [net.solve(d) for d in D]
    return (np.array([x.lmp for x in r]), np.array([x.shed.sum() for x in r]),
            np.array([x.spill.sum() for x in r]), np.array([x.cost for x in r]))


def _agree(net, D, monitored=(), lmp_tol=1e-6):
    lmp, shed, spill, cost = _direct(net, D)
    out = MonitoredOPF(net, monitored).solve_batch(D)
    np.testing.assert_allclose(out["cost"], cost, rtol=1e-8, atol=1e-6)
    np.testing.assert_allclose(out["shed"], shed, atol=1e-6)
    np.testing.assert_allclose(out["spill"], spill, atol=1e-6)
    np.testing.assert_allclose(out["lmp"], lmp, atol=lmp_tol)
    return out


def test_three_bus_all_regions_empty_start():
    D = np.zeros((7, 3))
    D[:, 2] = [-30.0, 20.0, 100.0, 170.0, 250.0, 300.0, 200.0]  # spill, 0, 20, 20, 80, VOLL (shed), 80
    out = _agree(three_bus(), D)
    np.testing.assert_allclose(out["lmp"][:, 2], [-1000.0, 0.0, 20.0, 20.0, 80.0, 1000.0, 80.0])
    assert out["monitored"] == 1 and out["lines_added"] == 1  # line 1-3 caught by the flow check
    assert out["rounds"] == 1 and out["resolves"] == 3


def test_three_bus_line_just_over_limit():
    """Line 1-3 carries 2/3 of the bus-3 load from bus 1, so it reaches its 120 MW limit at D = 180 MW. 1e-4 MW above,
    it is 6.7e-5 MW over (under a relative threshold 1e-6 F = 1.2e-4 MW it would be missed, LMP 20 not 80)."""
    net = three_bus()
    opf = MonitoredOPF(net)
    below = opf.solve_batch(np.array([[0.0, 0.0, 180.0 - 1e-4], [0.0, 0.0, 180.0]]))
    assert below["monitored"] == 0
    np.testing.assert_allclose(below["lmp"][0], [20.0, 20.0, 20.0])
    np.testing.assert_allclose(below["cost"], [20 * (130 - 1e-4), 20 * 130], rtol=1e-12)
    over = _agree(net, np.array([[0.0, 0.0, 180.0 + 1e-4]]))
    assert over["lines_added"] == 1
    np.testing.assert_allclose(over["lmp"][0], [20.0, 50.0, 80.0])


def test_lmp_cols():
    rng = np.random.default_rng(3)
    D = np.zeros((100, 5))
    D[:, 1:4] = rng.uniform(-150.0, 450.0, (100, 3))
    net = pjm5bus()
    full = MonitoredOPF(net).solve_batch(D)
    part = MonitoredOPF(net).solve_batch(D, lmp_cols=[3, 1])
    assert part["lmp"].shape == (100, 2) and full["resolves"] > 0
    np.testing.assert_allclose(part["lmp"], full["lmp"][:, [3, 1]], atol=1e-9)


def test_pjm5_random_loads_and_seeded_set():
    rng = np.random.default_rng(20261130)
    D = np.zeros((300, 5))
    D[:, 1:4] = rng.uniform(-150.0, 450.0, (300, 3))  # covers spill, shed and both binding lines
    net = pjm5bus()
    out = _agree(net, D)
    assert out["monitored"] == 2
    seeded = _agree(net, D, monitored=[0, 5])
    assert seeded["resolves"] == 0 and seeded["lines_added"] == 0


def test_case118_matches_direct():
    case, net = pglib_case()
    rng = np.random.default_rng(7)
    pd = case.pd.astype(float)
    D = pd * rng.uniform(0.6, 1.6, (60, len(pd)))
    out = _agree(net, D, lmp_tol=1e-5)
    assert out["solves"] == 60


def test_direct_fallback_and_reset():
    """K = 3 sends every sample with more than three violated lines to the full-network solve: results still equal the direct solve,
    those samples' lines stay out of the monitored set (smaller than with K unbounded), and max_extra = 0 resets it to the seed."""
    case, net = pglib_case()
    rng = np.random.default_rng(11)
    pd = case.pd.astype(float)
    D = pd * rng.uniform(0.6, 1.6, (60, len(pd)))
    lmp, shed, spill, cost = _direct(net, D)
    small = MonitoredOPF(net, K=3)
    out = small.solve_batch(D)
    full = MonitoredOPF(net, K=10**9).solve_batch(D)
    assert out["direct"] > 0 and full["direct"] == 0
    assert out["monitored"] < full["monitored"]
    np.testing.assert_allclose(out["cost"], cost, rtol=1e-8, atol=1e-6)
    np.testing.assert_allclose(out["shed"], shed, atol=1e-6)
    np.testing.assert_allclose(out["spill"], spill, atol=1e-6)
    np.testing.assert_allclose(out["lmp"], lmp, atol=1e-5)
    again = small.solve_batch(D[:5], return_inj=True)  # warm set, inj also right for direct samples
    flow_ok = np.abs(again["inj"] @ small.P[small.limited].T) <= net.flow_limit[small.limited] + 1e-5
    assert flow_ok.all()
    r = MonitoredOPF(net, [0], max_extra=0)
    o2 = r.solve_batch(D)
    assert o2["reset"] and o2["monitored"] == 1 and r.mon == [0] and len(r._rows) == 1
    np.testing.assert_allclose(r.solve_batch(D[:10])["cost"], cost[:10], rtol=1e-8, atol=1e-6)
