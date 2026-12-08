import numpy as np
import pytest

from lmpsens import matpower as mp

pytestmark = pytest.mark.skipif(not mp.TEXAS2K.exists(), reason="Texas2k data not present")


@pytest.fixture(scope="module")
def tx():
    case = mp.read_matpower(mp.TEXAS2K)
    return case, mp.texas2k_fuel()


def test_gas_factor(tx):
    case, fuel = tx
    new, F = mp.scale_gas_cost(case, fuel, 26.5)
    gas = fuel == "ng"
    assert np.median(mp.avg_cost(new)[gas]) == pytest.approx(26.5)
    assert F == pytest.approx(5.31, abs=0.01)
    assert np.allclose(mp.avg_cost(new)[~gas], mp.avg_cost(case)[~gas])
    assert np.array_equal(new.gen, case.gen)


def test_pmin_unchanged_and_renewable_scaling(tx):
    case, fuel = tx
    new = mp.scale_renewables(case, fuel, wind=0.5, solar=0.0)
    ren = np.isin(fuel, ("wind", "solar"))
    assert (new.gen[ren, 9] == 0).all()
    other = ~np.isin(fuel, ("wind", "solar"))
    assert np.array_equal(new.gen[other], case.gen[other])
    assert new.gen[fuel == "solar", 8].sum() == 0
    st = mp.commit_merit(case, fuel, 40e3, 0.0)
    assert np.array_equal(mp.with_status(case, st).gen[:, 9], case.gen[:, 9])


def test_commitment_covers_and_orders(tx):
    case, fuel = tx
    case = mp.scale_renewables(mp.scale_gas_cost(case, fuel)[0], fuel, wind=0.2, solar=0.0)
    nl = mp.net_load_mw(case, fuel)
    cost = mp.avg_cost(case)
    st = mp.commit_merit(case, fuel, nl, 2000.0)
    assert st[np.isin(fuel, mp.TEXAS2K_MUST_RUN)].all()
    disp = st & ~np.isin(fuel, ("wind", "solar"))
    assert case.gen[disp, 8].sum() >= nl + 2000.0
    assert case.gen[disp, 9].sum() <= nl
    m = np.isin(fuel, mp.TEXAS2K_MERIT)
    assert (m & st).any() and (m & ~st).any()
    # an off merit unit cheaper than the dearest on unit must have been skipped for Pmin
    skipped = m & ~st & (cost < cost[m & st].max())
    assert (case.gen[disp, 9].sum() + case.gen[skipped, 9] > nl).all()
    assert mp.commit_merit(case, fuel, nl, 0.0).sum() < st.sum()


def test_status_used_by_from_matpower(tx):
    case, fuel = tx
    st = mp.commit_merit(case, fuel, mp.net_load_mw(case, fuel), 0.0)
    net = mp.from_matpower(mp.with_status(case, st), cost="linear")
    assert len(net.gen_cost) == st.sum()


def test_merit_engages_in_cost_order(tx):
    case, fuel = tx
    case = mp.scale_renewables(mp.scale_gas_cost(case, fuel)[0], fuel, wind=0.3, solar=0.3)
    nl = mp.net_load_mw(case, fuel)
    cost = mp.avg_cost(case)
    dispatchable = ~np.isin(fuel, ("wind", "solar"))
    sets = {b: mp.commit_merit(case, fuel, nl, b) for b in (0.0, 2000.0, 5000.0)}
    for b, st in sets.items():
        assert (st & (fuel == "ng")).any() or (st & (fuel == "coal")).any()
        assert case.gen[st & dispatchable, 8].sum() >= nl + b
        assert case.gen[st & dispatchable, 9].sum() <= nl
        m = np.isin(fuel, mp.TEXAS2K_MERIT)
        skipped = m & ~st & (cost < cost[m & st].max())
        assert (case.gen[st & dispatchable, 9].sum() + case.gen[skipped, 9] > nl).all()
    assert sets[0.0].sum() < sets[2000.0].sum() < sets[5000.0].sum()


NL_B = 60001.44  # MW, deterministic: 85.8 GW load minus B-scaled wind+solar Pmax


def test_operating_point_default_b():
    op = mp.texas2k_operating_point()
    net, case, st, fuel = op["network"], op["case"], op["status"], op["fuel"]
    r = net.solve(case.pd)
    nl = case.pd.sum() - case.gen[np.isin(fuel, ("wind", "solar")), 8].sum()
    assert abs(op["net_load"] - nl) < 1.0 and abs(nl - NL_B) < 1.0
    assert r.shed.sum() < 1.0
    assert np.median(r.lmp) == pytest.approx(35.2, abs=1.0)  # regression value from scratch tx_cf.py, 2026-11-24
    # network holds only committed units; wind/solar not curtailed at the base point
    assert np.array_equal(np.unique(op["seg_unit"]), np.flatnonzero(st))
    assert len(op["seg_unit"]) == len(net.gen_pmax) == len(op["seg_fuel"])
    ren = np.isin(op["seg_fuel"], ("wind", "solar"))
    assert (net.gen_pmin[ren] == 0).all()
    assert net.gen_pmax[ren].sum() - r.gen[ren].sum() < 100.0  # 41 MW (0.16%) curtailed by congestion
    # spill at 30 $/MWh relieves congestion at bus 7213 (65 MW, 2026-11-30); with spill at 1000 it was 0
    assert 0.0 <= r.gen.sum() - (case.pd.sum() - r.shed.sum()) < 100.0 and r.lmp.min() >= -30.0 - 1e-6
