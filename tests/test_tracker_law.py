"""Tracker outer law of zone_theta: per-zone bias sd Delta'_z, shape centres theta0 + shift, no OPF (moment check on many draws)."""
import numpy as np

from lmpsens import zone_theta as zth
from tests.test_outer_is import GROUPS, toy_model


def test_tracker_law_moments():
    m, rc = toy_model()
    rc = dict(rc, corr_pairs=None, delta=dict(rc["delta"], tail=0.003, skew=0.003))  # small shape ranges keep the clip inactive
    law = dict(name="tracker", bias_delta=np.array([0.1, 0.2, 0.3]),
               shift=dict(log_s=np.array([0.1, -0.2, 0.05]), inv_nu=np.array([0.01, -0.01, 0.0]), g=np.array([0.02, -0.03, 0.01])))
    n = 40000
    th0 = zth.zone_theta(np.random.default_rng(1), m, rc, GROUPS, n)
    th = zth.zone_theta(np.random.default_rng(1), m, dict(rc, law=law), GROUPS, n)  # same normals, so the law is the only change
    se = 5 / np.sqrt(n)
    assert np.allclose(th["b_zone"].std(0), law["bias_delta"], rtol=0.03)  # C has unit diagonal: sd_z = Delta'_z
    assert np.abs(th["b_zone"].mean(0) - m["b_zone"]).max() < 5 * 0.3 / np.sqrt(n)  # bias centre unchanged
    assert np.allclose(np.corrcoef(th["b_zone"].T), np.corrcoef(th0["b_zone"].T), atol=1e-8)  # correlation C unchanged
    assert np.allclose(th["log_s"].mean(0), law["shift"]["log_s"], atol=5 * rc["delta"]["spread"] / np.sqrt(n))
    assert np.allclose(th["log_s"].std(0), th0["log_s"].std(0))  # shape ranges stay yearly
    assert np.allclose(th["inv_nu"] - th0["inv_nu"], law["shift"]["inv_nu"])  # inv_nu, g: shift (clip inactive here)
    assert np.allclose(th["g"] - th0["g"], law["shift"]["g"])


def test_tracker_law_cell_option(tmp_path, monkeypatch):
    """cell="12_15" reads shifts_12_15.parquet of the case (default reads shifts.parquet); the bias range is the same whole-day one."""
    import pandas as pd
    d = zth.pathlib.Path(zth.__file__).resolve().parents[1] / "results" / "tracker_range" / "ny"
    f = d / "shifts_12_15.parquet"
    if not f.exists():
        import pytest
        pytest.skip("results/tracker_range/ny/shifts_12_15.parquet not generated")
    sh = pd.read_parquet(f)
    zones = list(sh.zone.unique())
    a, b = zth.tracker_law("ny", zones), zth.tracker_law("ny", zones, cell="12_15")
    assert np.allclose(a["bias_delta"], b["bias_delta"])
    want = sh.assign(d=sh.tracked - sh.raw).pivot(index="zone", columns="parameter", values="d").loc[zones, "g"].to_numpy()
    assert np.allclose(b["shift"]["g"], want)
