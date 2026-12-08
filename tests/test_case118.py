from pathlib import Path

import numpy as np
import pytest

from lmpsens.matpower import from_matpower, read_matpower

CASE118 = Path(__file__).resolve().parents[1] / "data" / "pglib" / "pglib_opf_case118_ieee.m"
needs_case118 = pytest.mark.skipif(not CASE118.exists(), reason="data/pglib/pglib_opf_case118_ieee.m not downloaded")

TINY = """
function mpc = tiny
mpc.version = '2';
mpc.baseMVA = 100.0;
mpc.bus = [
	1	 3	 0.0	 0	 0	 0	 1	 1	 0	 138	 1	 1.1	 0.9;
	2	 1	 90.0	 0	 0	 0	 1	 1	 0	 138	 1	 1.1	 0.9;  % load bus
	3	 1	 60.0	 0	 0	 0	 1	 1	 0	 138	 1	 1.1	 0.9;
];
mpc.gen = [
	1	 0	 0	 0	 0	 1	 100	 1	 200	 0;
	3	 0	 0	 0	 0	 1	 100	 1	 50	 5;
	3	 0	 0	 0	 0	 1	 100	 0	 50	 0;
];
mpc.gencost = [
	2	 0	 0	 3	 0.01	 20	 7;
	2	 0	 0	 2	 40	 0	 0;  % n = 2: last column unused
	2	 0	 0	 3	 0	 1	 0;
];
mpc.branch = [
	1	 2	 0	 0.1	 0	 0	 0	 0	 0	 0	 1	 -30	 30;
	2	 3	 0	 0.1	 0	 30	 0	 0	 0.5	 0	 1	 -30	 30;
	1	 3	 0	 0.1	 0	 0	 0	 0	 0	 0	 0	 -30	 30;
];
"""


def test_reads_matpower_cost_order_taps_and_status(tmp_path):
    p = tmp_path / "tiny.m"
    p.write_text(TINY)
    case = read_matpower(p)
    np.testing.assert_allclose(case.poly_cost(), [[7, 20, 0.01], [0, 40, 0], [0, 1, 0]])
    np.testing.assert_allclose(case.pd, [0, 90, 60])
    net = from_matpower(case)
    assert net.lines == [(0, 1), (1, 2)]  # out-of-service 1-3 dropped
    np.testing.assert_allclose(net.reactance, [0.1, 0.05])  # x * tap
    np.testing.assert_allclose(net.flow_limit, [np.inf, 30])  # rate_a 0 = unlimited
    np.testing.assert_allclose(net.gen_cost, [20, 40])  # c1; the off-line unit dropped
    np.testing.assert_allclose(net.gen_pmin, [0, 5])
    # radial: line 2-3 carries bus 3's deficit, at most 30 MW, so bus 3 needs 30 MW from its $40 unit
    r = net.solve(case.pd)
    np.testing.assert_allclose(r.gen, [120, 30], atol=1e-6)
    np.testing.assert_allclose(r.lmp, [20, 20, 40], atol=1e-6)


@needs_case118
def test_case118_size():
    case = read_matpower(CASE118)
    net = from_matpower(case)
    assert (net.n_bus, len(net.lines), len(net.gen_bus)) == (118, 186, 54)
    assert (case.pd > 0).sum() == 99
    assert (net.gen_pmax > 0).sum() == 19


@needs_case118
def test_case118_matches_egret_dcopf():
    # independent parser and model: Egret's B-theta DC-OPF, same (linear) costs since PGLib's c2 = 0
    from egret.models.dcopf import solve_dcopf
    from egret.parsers.matpower_parser import create_ModelData

    case = read_matpower(CASE118)
    assert (case.poly_cost()[:, 2] == 0).all()
    r = from_matpower(case).solve(case.pd)
    md = solve_dcopf(create_ModelData(str(CASE118)), "gurobi_direct", solver_tee=False)
    el = md.data["elements"]
    lmp = np.array([el["bus"][str(b)]["lmp"] for b in case.bus_ids])
    gen = np.array([el["generator"][str(g + 1)]["pg"] for g in range(len(case.gen))])
    flow = np.array([el["branch"][str(l + 1)]["pf"] for l in range(len(case.branch))])
    assert r.shed.sum() == 0
    np.testing.assert_allclose(r.lmp, lmp, atol=1e-6)
    np.testing.assert_allclose(r.gen, gen, atol=1e-5)
    np.testing.assert_allclose(r.flow, flow, atol=1e-5)
    np.testing.assert_allclose(r.cost, md.data["system"]["total_cost"], rtol=1e-9)


@needs_case118
def test_case118_region_contains_forecast_and_keeps_prices():
    case = read_matpower(CASE118)
    net = from_matpower(case)
    pr = net.region(case.pd)
    assert (pr.G @ case.pd <= pr.h + 1e-7).all()
    # a load change halfway to the region's boundary along a random direction keeps every LMP
    rng = np.random.default_rng(118)
    d = np.where(case.pd > 0, rng.normal(size=net.n_bus) * case.pd * 0.1, 0.0)
    Gd, slack = pr.G @ d, pr.h - pr.G @ case.pd
    t = np.min(slack[Gd > 1e-12] / Gd[Gd > 1e-12])
    assert t > 0
    np.testing.assert_allclose(net.solve(case.pd + 0.5 * t * d).lmp, pr.lmp, atol=1e-6)
    np.testing.assert_raises(AssertionError, np.testing.assert_allclose,
                             net.solve(case.pd + 1.5 * t * d).lmp, pr.lmp, atol=1e-6)


def test_cubic_cost_with_zero_c3_reads_as_quadratic():
    from lmpsens.matpower import MatpowerCase
    gc = np.array([[2, 0, 0, 4, 0.0, 0.01, 20, 7], [2, 0, 0, 4, 1.0, 0, 0, 0]])
    case = MatpowerCase(100.0, np.zeros((1, 13)), np.zeros((2, 10)), np.zeros((0, 11)), gc)
    with pytest.raises(ValueError):
        case.poly_cost()
    case.gencost = gc[:1]
    np.testing.assert_allclose(case.poly_cost(), [[7, 20, 0.01]])


def test_pwl_segments_match_quadratic_at_breakpoints():
    from lmpsens.matpower import pwl_segments
    c1, c2 = np.array([10.0, 5.0]), np.array([0.02, 0.0])
    pmin, pmax = np.array([20.0, 0.0]), np.array([100.0, 50.0])
    owner, cost, lo, hi = pwl_segments(c1, c2, pmin, pmax, 4)
    assert list(owner) == [0, 0, 0, 0, 1]
    assert np.allclose(hi[:4] - lo[:4], [20.0, 20.0, 20.0, 20.0]) and lo[0] == 20.0  # first carries pmin
    # cumulative pwl cost from pmin equals the quadratic at each breakpoint
    width = np.r_[20.0, 20.0, 20.0, 20.0]
    q = lambda p: c1[0] * p + c2[0] * p**2
    assert np.allclose(np.cumsum(cost[:4] * width), [q(p) - q(20.0) for p in (40, 60, 80, 100)])
    assert np.all(np.diff(cost[:4]) > 0) and cost[4] == 5.0 and hi[4] == 50.0
