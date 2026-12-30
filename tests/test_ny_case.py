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


def test_ny_merit_commit_summer_is_file_status_and_winter_meets_ratio():
    from lmpsens import matpower as mp

    file = mp.read_matpower(mp.NY_ONPEAK)
    c0, _ = mp.ny_case()
    assert (c0.gen[:, 7] == file.gen[:, 7]).all()  # default: the file's own commitment
    k = mp.ny_reserve_ratio()
    assert abs(k - file.gen[file.gen[:, 7] > 0, 8].sum() / file.pd.sum()) < 1e-12
    for scale in (0.85, 1.0):
        c, _ = mp.ny_case(load_scale=scale, merit_commit=True)
        assert c.gen[c.gen[:, 7] > 0, 8].sum() >= k * c.pd.sum() - 1e-6
    lo = mp.scale_load(file, 0.8)
    on = mp.ny_commit_merit(lo)
    assert lo.gen[on, 8].sum() >= k * lo.pd.sum()


def test_ny_winter_commit_subset_of_file_on_and_shortfall_raises():
    from lmpsens import matpower as mp

    file = mp.read_matpower(mp.NY_ONPEAK)
    fuel = mp.ny_fuel()
    on = mp.ny_commit_merit(mp.scale_load(file, 0.8))
    assert not (on & (file.gen[:, 7] <= 0)).any()  # file-off (unavailable) units are never switched on
    thermal = np.isin(fuel, mp.NY_MERIT)
    assert not (on & ~(file.gen[:, 7] > 0) & thermal).any()
    with pytest.raises(ValueError, match="short"):  # more load than the file-on units can cover
        mp.ny_commit_merit(mp.scale_load(file, 1.4))


def test_ny_case_pmax_is_eia860_nameplate():
    """The case Pmax is the EIA-860 2019 nameplate (season-neutral), so no seasonal rating is applied."""
    import pandas as pd

    if not mp.NY_EIA860.exists():
        pytest.skip("data/eia860/ny_ratings_2019.parquet missing (data_prep/eia860_ratings.py)")
    file, t = mp.read_matpower(mp.NY_ONPEAK), pd.read_csv(mp.NY_UNITS_TABLE)
    e = pd.read_parquet(mp.NY_EIA860)
    e = e.assign(kg=e.plant_code.astype(str) + "-" + e.generator_id, ku=e.plant_code.astype(str) + "_" + e.unit_code)
    byg, byu = e.groupby("kg").nameplate_mw.sum(min_count=1), e[e.unit_code.notna()].groupby("ku").nameplate_mw.sum(min_count=1)
    key = t["EIAPC-IDorPC-UC"].astype(str)
    name = key.map(byg).fillna(key.map(byu)).to_numpy(float)
    pmax = file.gen[mp.ny_fuel() != "none", 8]
    m = np.isfinite(name) & (name > 0) & (pmax > 0)
    assert m.sum() > 500 and (np.abs(pmax[m] / name[m] - 1) <= 0.01).mean() > 0.99
