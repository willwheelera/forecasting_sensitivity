import numpy as np
import pytest

from lmpsens import matpower as mp

pytestmark = pytest.mark.skipif(not mp.NY_ONPEAK.exists(), reason="UW PERFORM NY data not present")


def test_ny_case_solves():
    case, net = mp.ny_case()
    assert case.bus.shape[0] == 1576 and len(net.lines) == 2366
    assert case.gen.shape[0] == 649 and int((case.gen[:, 7] > 0).sum()) == 411
    res = net.solve(case.pd)
    assert res.shed.sum() == pytest.approx(0, abs=1e-6)
    assert 20.5 < res.lmp.min() and res.lmp.max() < 33.5
    assert case.pd.sum() == pytest.approx(29800, rel=0.01)


def test_bus_zones_cover_buses():
    import pandas as pd

    z = pd.read_csv(mp.NY_ONPEAK.parents[1] / "bus_zones.csv").set_index("bus").zone
    case = mp.read_matpower(mp.NY_ONPEAK)
    assert z.index.is_unique and set(z.index) == set(case.bus_ids)
    assert (z.loc[[1500, 1501, 1502]] == "DUNWOD").all() and z.loc[897] == "MILLWD"
