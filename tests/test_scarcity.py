"""Scarcity pricing in lmpsens.dcopf.Network on the 3-bus triangle (hand-derived prices)."""
import numpy as np
import pytest

from lmpsens import dcopf
from lmpsens.dcopf import Scarcity

LOAD = lambda d: np.array([0.0, 0.0, d])


def test_features_off_equal_plain():
    plain = dcopf.three_bus()
    for sc in (None, Scarcity()):
        net = plain.with_scarcity(sc)
        assert net.scarcity is None
        for d in (-10.0, 30.0, 150.0, 200.0, 290.0):
            a, b = plain.solve(LOAD(d)), net.solve(LOAD(d))
            assert np.array_equal(a.lmp, b.lmp) and a.cost == b.cost


@pytest.mark.parametrize("curve,mu", [(((100.0, 30.0), (np.inf, 60.0)), 30.0), (((5.0, 30.0), (np.inf, 60.0)), 60.0)])
def test_line_penalty_price(curve, mu):
    """D = 200 at bus 3: the 1-3 limit (120 MW) is violated by 2D/3 - 120 = 13.33 MW. Hard limit: LMPs 20, 50, 80 (shadow
    price 90 > mu). Penalised: gen A stays marginal (swapping 1 MW A -> B costs 30, saves mu / 3 < 30), so
    LMP_i - LMP_1 = mu x shift factor of bus i on line 1-3 (1/3 at bus 2, 2/3 at bus 3)."""
    net = dcopf.three_bus().with_scarcity(Scarcity(line_penalty=curve))
    r = net.solve(LOAD(200.0))
    assert np.allclose(r.lmp, [20.0, 20.0 + mu / 3, 20.0 + 2 * mu / 3], atol=1e-6)
    assert r.line_slack[1] == pytest.approx(200 * 2 / 3 - 120, abs=1e-6)
    assert r.flow[1] == pytest.approx(200 * 2 / 3, abs=1e-6)
    assert np.allclose(dcopf.three_bus().solve(LOAD(200.0)).lmp, [20, 50, 80], atol=1e-6)


def _uncongested(sc):
    return dcopf.Network(n_bus=3, lines=[(0, 1), (0, 2), (1, 2)], reactance=[1.0] * 3, flow_limit=[np.inf] * 3,
                         gen_bus=[0, 1], gen_cost=[20.0, 50.0], gen_pmax=[400.0, 200.0], scarcity=sc)


def test_reserve_price():
    """Fleet pmax 600 MW, R = 100, shortage curve (60 MW at 20, 100 MW at 200). Spare = 600 - D. D = 450: spare 150 >= R,
    LMP 50 (gen B marginal). D = 520: spare 80, shortage 20 in step 1, every LMP 50 + 20 = 70, reserve price 20.
    D = 570: spare 30, shortage 70 = 60 (step 1) + 10 (step 2), price 200, LMP 250."""
    sc = Scarcity(reserve_req=100.0, reserve_curve=((60.0, 20.0), (100.0, 200.0)))
    net, plain = _uncongested(sc), _uncongested(None)
    for d, short, price in ((450.0, 0.0, 0.0), (520.0, 20.0, 20.0), (570.0, 70.0, 200.0)):
        r = net.solve(LOAD(d))
        assert np.allclose(r.lmp, 50.0 + price, atol=1e-6)
        assert r.reserve_price == pytest.approx(price, abs=1e-6)
        assert r.reserve_short == pytest.approx(short, abs=1e-6) and r.reserve + r.reserve_short >= 100.0 - 1e-6
        assert r.reserve <= 600 - d + 1e-6  # r_g <= spare capacity
        assert np.allclose(plain.solve(LOAD(d)).lmp, 50.0, atol=1e-6)


@pytest.mark.parametrize("sc", [Scarcity(line_penalty=((100.0, 30.0), (np.inf, 60.0))),
                                Scarcity(reserve_req=100.0, reserve_curve=((60.0, 20.0), (100.0, 200.0))),
                                Scarcity(line_penalty=((5.0, 30.0), (np.inf, 60.0)), reserve_req=150.0,
                                         reserve_curve=((60.0, 20.0), (100.0, 200.0)))])
def test_monitored_matches_network(sc):
    """MonitoredOPF (PTDF form, constraint generation) equals the full Network solve with scarcity pricing."""
    from lmpsens.monitored import MonitoredOPF
    net = dcopf.three_bus().with_scarcity(sc)
    D = np.array([[0.0, 0.0, d] for d in (30.0, 150.0, 200.0, 250.0, 290.0)])
    for mon in ((), (1,)):
        m = MonitoredOPF(net, monitored=mon).solve_batch(D)
        for i, d in enumerate(D):
            r = net.solve(d)
            assert np.allclose(m["lmp"][i], r.lmp, atol=1e-6) and m["cost"][i] == pytest.approx(r.cost, abs=1e-6)
            if "rprice" in m:
                assert m["rprice"][i] == pytest.approx(r.reserve_price or 0.0, abs=1e-6)


def test_top_step_at_voll_rejected_and_valid_step_sheds_nothing():
    """Uncongested toy, VOLL 1000, max cost 50, D = 570 (30 MW spare, R = 100, 70 MW short). A top step at VOLL makes
    shedding 1 MW (saves the 1 MW reserve shortfall at 1000 and the 50 MW generation, costs 1000) profitable, so Network
    raises ValueError; with the top step at VOLL - 50 - 1 = 949 nothing is shed and the energy price is 50 + 949."""
    bad = Scarcity(reserve_req=100.0, reserve_curve=((60.0, 20.0), (100.0, 1000.0)))
    with pytest.raises(ValueError):
        _uncongested(bad)
    good = Scarcity(reserve_req=100.0, reserve_curve=((60.0, 20.0), (100.0, 949.0)))
    r = _uncongested(good).solve(LOAD(570.0))
    assert r.shed.sum() == pytest.approx(0.0, abs=1e-9)
    assert r.reserve_price == pytest.approx(949.0, abs=1e-6)
    assert np.allclose(r.lmp, 50.0 + 949.0, atol=1e-6)
