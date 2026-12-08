"""param_table: generalised case118_nested readers keep the NYISO default and work for ERCOT."""
import numpy as np
import pandas as pd
import pytest

import experiments.case118_nested as cn
import experiments.param_table as pt


def test_nyiso_tracking_matches_frozen_sweep_values():
    t = pt.tracking("nyiso", pt.cells("nyiso")).set_index("parameter")
    nu = pt.inv_nu_candidates("nyiso", t.reset_index())
    assert t.delta["b, region total (hour's sd units)"] == pytest.approx(0.2329, abs=1e-3)
    assert t.delta["log_s, zones pooled"] == pytest.approx(0.1793, abs=1e-3)
    assert t.r["log_s, zones pooled"] == pytest.approx(0.0738, abs=1e-3)
    assert t.delta["rho, Fisher z (level as z)"] == pytest.approx(0.1126, abs=1e-3)
    assert nu.delta.iloc[1] == pytest.approx(0.017, abs=1e-3)


def test_sweep_name_default_unchanged():
    rc = cn.sweep_reference_changes("nyiso")
    e = rc["delta"]
    assert (e["bias"], e["spread"], e["rho"]) == pytest.approx((0.2988, 0.1793, 0.1126), abs=1e-3)
    assert (rc["r"]["spread"], rc["r"]["rho"]) == pytest.approx((0.0738, 0.291), abs=1e-3)


def test_family_defaults_are_tracked_shape_rows():
    rc = cn.family_reference_changes("skewt")
    assert (rc["delta"]["tail"], rc["r"]["tail"]) == pytest.approx((0.0601, 0.291), abs=1e-3)
    assert (rc["delta"]["skew"], rc["r"]["skew"]) == pytest.approx((0.0239, 0.352), abs=1e-3)
    assert "tail" not in cn.family_reference_changes("gauss")["delta"]


def test_run_rc_record_roundtrip_and_mismatch(tmp_path):
    rc = cn.family_reference_changes("t")
    with pytest.raises(FileNotFoundError):
        cn.load_run_rc(tmp_path, "t")
    cn.rc_record(rc, "t").to_parquet(tmp_path / "rc.parquet", index=False)
    assert cn.load_run_rc(tmp_path, "t")["delta"]["bias"] == pytest.approx(rc["delta"]["bias"])
    with pytest.raises(ValueError, match="family"):
        cn.load_run_rc(tmp_path, "gauss")
    rc["delta"]["bias"] = 0.23
    cn.rc_record(rc, "t").to_parquet(tmp_path / "rc.parquet", index=False)
    with pytest.raises(ValueError, match="bias"):
        cn.load_run_rc(tmp_path, "t")


def test_ercot_reads_own_files():
    e, n = cn.sweep_reference_changes("ercot"), cn.sweep_reference_changes()
    assert all(np.isfinite(e["delta"][k]) for k in ["bias", "spread", "rho"])
    assert e["delta"]["spread"] != n["delta"]["spread"]


def test_bias_hour_matches_hand_bootstrap(tmp_path, monkeypatch):
    # rep 0 is the point estimate; se is the sd over reps >= 1 of sqrt(delta2)
    d = tmp_path / "results" / "x_bias_hour"
    d.mkdir(parents=True)
    v = np.array([0.04, 0.0625, 0.0256, 0.09])
    pd.DataFrame({"estimator": "(h) hour curve+kernel e30 b=1", "rep": [0, 1, 2, 3], "zones": v, "total": v}
                 ).to_parquet(d / "hour_boot.parquet")
    monkeypatch.setattr(pt, "ROOT", tmp_path)
    z, z_se, t, t_se = pt.bias_hour("x", "(h) hour curve+kernel e30 b=1")
    assert (z, t) == pytest.approx((0.2, 0.2))
    assert (z_se, t_se) == pytest.approx((np.std([0.25, 0.16, 0.3], ddof=1),) * 2)
