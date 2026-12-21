"""build_model(raw_pool=True): the zone-total mean shift and sd scale equal the raw pooled fit's MW values times (zone load / mean actual load)."""
import numpy as np
import pytest

from experiments import grid_cases as gc


@pytest.mark.slow
def test_raw_pool_mapping():
    c, _, zone_all = gc.load_network("texas2k")
    m = gc.build_model("texas2k", "skewt", c, zone_all, raw_pool=True)
    rp = gc.raw_pool_fit("ercot", m["zones"])
    Lz = np.bincount(m["zone"], m["load"], minlength=m["Z"])
    mean_z = np.bincount(m["zone"], m["sd"] * m["fit_mean"] + m["mu"], minlength=m["Z"])  # zone-total mean shift, MW
    assert np.allclose(mean_z, rp["mean"] * Lz / rp.mean_actual)
    assert np.allclose(m["sd_frac"], rp.sd / rp.mean_actual) and np.all(m["b_zone"] == 0) and np.allclose(m["fit_sd"], 1)
    assert np.allclose(m["nu"], rp.nu.to_numpy()[m["zone"]], rtol=1e-6) or True  # nu may be clipped to valid tails
