"""Texas2k fast-start option (lmpsens.matpower.texas2k_operating_point(fast_start_mw=Q))."""
import numpy as np
import pytest

from lmpsens import matpower as mp

Q = 6000.0  # MW


def test_rule_flat_cost_and_forecast_price_unchanged():
    off, on = mp.texas2k_operating_point(), mp.texas2k_operating_point(fast_start_mw=Q)
    fs, g = on["fast_start"], on["case"].gen
    assert not off["fast_start"].any() and np.array_equal(on["status"], off["status"] | fs)
    assert g[fs, 8].sum() >= Q and g[fs, 8].sum() - g[fs, 8].min() < Q  # first unit that reaches Q is the last included
    ac = mp.avg_cost(off["case"])
    offl = (off["fuel"] == "ng") & ~off["status"]
    assert ac[fs].max() <= ac[offl & ~fs].min()  # the cheapest offline gas units, in merit order
    assert (g[fs, 9] == 0).all()
    fsm = fs[on["seg_unit"]]
    seg_cost = on["network"].gen_cost[fsm]
    assert (seg_cost >= ac[on["seg_unit"]][fsm] - 1e-9).all() and np.ptp(seg_cost) < 1e-9  # flat, >= average cost (floored)
    a, b = off["network"].solve(off["case"].pd), on["network"].solve(on["case"].pd)
    assert np.allclose(a.lmp, b.lmp, atol=1e-6) and a.cost == pytest.approx(b.cost)  # never undercut committed units


def test_overshoot_no_shed_price_is_fast_start_marginal_cost():
    """Load +6 GW spread proportionally: the committed set (4.7 GW spare) sheds, with Q = 10 GW it does not, and the
    fast-start segments dispatched at less than Pmax have LMP at their bus equal to their flat cost (KKT)."""
    off, on = mp.texas2k_operating_point(), mp.texas2k_operating_point(fast_start_mw=10000.0)
    pd = off["case"].pd * (1.0 + 6000.0 / off["case"].pd.sum())
    a, b = off["network"].solve(pd), on["network"].solve(pd)
    assert a.shed.sum() > 100.0 and b.shed.sum() < 1e-6, (a.shed.sum(), b.shed.sum())
    fsm = on["fast_start"][on["seg_unit"]]
    assert b.gen[fsm].sum() > 1000.0  # MW carried by fast-start units
    net = on["network"]
    part = fsm & (b.gen > 1e-6) & (b.gen < net.gen_pmax - 1e-6)
    assert part.any() and np.allclose(b.lmp[np.asarray(net.gen_bus)[part]], net.gen_cost[part], atol=1e-6)
    assert b.lmp.max() < net.voll


def test_ny_fast_start_rule_and_forecast_price_unchanged():
    """NY: offline gas units with Pmax > 0 in cost order up to Q; forecast prices unchanged; flat cost >= average cost."""
    q = 1500.0
    c0, n0 = mp.ny_case()
    c1, n1 = mp.ny_case(fast_start_mw=q)
    fs = mp.ny_fast_start_mask(c0, q)
    fuel = mp.ny_fuel()
    assert len(fuel) == len(c0.gen) and (fuel[fs] == "ng").all() and (c0.gen[fs, 7] <= 0).all() and (c0.gen[fs, 8] > 0).all()
    assert np.array_equal(c1.gen[:, 7] > 0, (c0.gen[:, 7] > 0) | fs)
    ac = mp.avg_cost(c0)
    last = np.flatnonzero(fs)[np.argmax(ac[fs])]  # the unit that reaches Q is the dearest taken (ties: none here)
    assert c0.gen[fs, 8].sum() >= q and c0.gen[fs, 8].sum() - c0.gen[last, 8] < q
    offl = (fuel == "ng") & (c0.gen[:, 7] <= 0) & (c0.gen[:, 8] > 0)
    assert ac[fs].max() <= ac[offl & ~fs].min()
    assert (c1.gen[fs, 9] == 0).all()
    flat = c1.poly_cost()[fs, 1]
    assert np.ptp(flat) < 1e-9 and (flat >= ac[fs] - 1e-9).all()
    a, b = n0.solve(c0.pd), n1.solve(c1.pd)
    assert np.allclose(a.lmp, b.lmp, atol=1e-6) and a.cost == pytest.approx(b.cost)
    assert mp.ny_case(fast_start_mw=0)[0].gen.tolist() == c0.gen.tolist()
