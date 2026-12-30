"""Tests for experiments.forecast_lag: lag-feature rows and the target-row construction."""

import numpy as np

from experiments import forecast_lag as fl
from lmpsens import scoring


def _rows(n=500, seed=0):
    rng = np.random.default_rng(seed)
    sd0 = rng.uniform(50, 100, n)
    b = rng.normal(0, 0.3, n)
    u = rng.choice([0.0, 0.1, 0.2], n)
    x = sd0 * rng.normal(0, 1, n)
    return x, sd0, b, u


def test_zero_coefficients_reproduce_default():
    x, sd0, b, u = _rows()
    m, a = np.random.default_rng(1).normal(size=(2, len(x)))
    ref = scoring.t_logpdf(x, sd0 * b, sd0, u)
    assert np.array_equal(fl.logscore(x, sd0, b, u, m, a, 0.3, 0.0, 0.0), ref)
    np.testing.assert_allclose(fl.Fast(x, sd0, b, u).ll(m, a, 0.0, 0.0), ref, rtol=1e-12)


def test_fast_matches_logpdf_with_coefficients():
    x, sd0, b, u = _rows()
    m, a = np.random.default_rng(1).normal(size=(2, len(x)))
    np.testing.assert_allclose(fl.Fast(x, sd0, b, u).ll(m, a, 0.4, -0.2), scoring.t_logpdf(x, sd0 * (b + 0.4 * m), sd0 * np.exp(-0.2 * a), u), rtol=1e-12)


def test_ewma_skips_nan_and_lags():
    v = np.array([[1.0], [np.nan], [3.0], [5.0], [7.0]])
    e = fl.ewma(v, 1.0, 2)
    assert np.isnan(e[:2]).all() and e[2, 0] == 1.0
    # at t=3, k=2: EWMA over hours <=1: only v[0]=1 finite -> 1
    assert e[3, 0] == 1.0
    # at t=4, hours <=2: weights 0.25 (v0), 1 (v2) -> (0.25 + 3)/1.25
    np.testing.assert_allclose(e[4, 0], (0.25 * 1 + 3) / 1.25)


def test_pacf_ar1():
    rho = 0.6 ** np.arange(1, 6)
    p = fl.pacf(rho)
    np.testing.assert_allclose(p, [0.6, 0, 0, 0, 0], atol=1e-12)


def test_centred_feature_matches_logscore():
    x, sd0, b, u = _rows()
    m, a = np.random.default_rng(1).normal(size=(2, len(x)))
    abar = 0.3
    np.testing.assert_allclose(fl.Fast(x, sd0, b, u).ll(m, a - abar, 0.4, 0.25), fl.logscore(x, sd0, b, u, m, a, abar, 0.4, 0.25), rtol=1e-12)


def test_ewma_age_array_matches_scalar():
    v = np.random.default_rng(2).normal(size=(30, 2))
    np.testing.assert_array_equal(fl.ewma(v, 3.0, np.full(30, 5)), fl.ewma(v, 3.0, 5))


def test_fast_tiny_u_matches_logpdf():
    x, sd0, b, _ = _rows()
    u = np.full(len(x), 1e-15)
    np.testing.assert_allclose(fl.Fast(x, sd0, b, u).ll(0 * x, 0 * x, 0.0, 0.0), scoring.t_logpdf(x, sd0 * b, sd0, u), rtol=1e-12)


def test_build_grid_synthetic(monkeypatch):
    """build_grid on a synthetic target_rows: (T, Z) arrays on the continuous hourly grid, NaN at missing hours (including
    the gap between season-years), r = (x - b sd0) / sd0, sd0 from the closed-form base sd."""
    import pandas as pd
    from experiments import forecast_test as ft
    monkeypatch.setattr(fl, "FIRST_TRAIN", 2001)
    monkeypatch.setattr(fl, "LAST_Y", 2002)
    zones = ["za", "zb", "zc"]
    b0, ls0 = 0.2, np.log(0.04)

    def target_rows(y):
        t = pd.date_range(f"{y}-03-01", periods=6, freq="h")
        r = pd.DataFrame({"t": np.repeat(t, 3), "zone": np.tile(zones, 6)})
        r["forecast"] = 500.0 + 7 * r.zone.map({z: i for i, z in enumerate(zones)})
        r["error"] = np.arange(len(r), dtype=float) + 1000 * (y - 2001)
        return r[~((r.zone == "zb") & (r.t.dt.hour == 2))]                      # one missing zone-hour per year

    monkeypatch.setattr(ft, "target_rows", target_rows)
    monkeypatch.setattr(ft, "prediction_params",
                        lambda w, spec, rows, y: (np.full(len(rows), b0), np.full(len(rows), ls0), np.full(len(rows), 0.1)))
    g = fl.build_grid(None, zones)
    T = len(pd.date_range("2001-03-01", "2002-03-01 05:00", freq="h"))
    assert g["index"].equals(pd.date_range("2001-03-01", "2002-03-01 05:00", freq="h"))
    for k in ["x", "sd0", "b", "u", "year", "r"]:
        assert g[k].shape == (T, 3)
    assert np.isnan(g["x"][2, 1]) and not np.isnan(g["x"][2, 0])                   # the dropped zone-hour
    assert np.isnan(g["x"][10, :]).all()                                            # between the years
    assert g["year"][0, 0] == 2001 and g["year"][-1, 0] == 2002
    s = np.exp(ls0)
    np.testing.assert_allclose(g["sd0"][0], s * np.array([500.0, 507.0, 514.0]) / (1 - s * b0), rtol=1e-12)
    np.testing.assert_allclose(g["x"][1], [3.0, 4.0, 5.0])
    ok = np.isfinite(g["x"])
    np.testing.assert_allclose(g["r"][ok], ((g["x"] - g["b"] * g["sd0"]) / g["sd0"])[ok])


def test_season_lag_table_matches_manual():
    """Per-season lag-1 correlation of a random series equals np.corrcoef on the target hours of that season; per-year dict paired difference is exact."""
    import pandas as pd
    rng = np.random.default_rng(0)
    idx = pd.date_range("2010-03-01", "2013-02-28 23:00", freq="h")
    r = rng.normal(size=(len(idx), 1))
    year = (idx.year - (idx.month < 3)).to_numpy().astype(float)[:, None]
    t, per = fl.season_lag_table(r, year, idx, [1])
    m = np.isin(idx.month, [6, 7, 8])[1:]
    want = np.corrcoef(r[1:, 0][m], r[:-1, 0][m])[0, 1]
    got = t[(t.season == "summer") & (t.lag_h == 1)]["corr"].iloc[0]
    assert abs(got - want) < 1e-12
    tw, _ = fl.season_lag_table(r, year, idx, [1], within=True)
    assert np.all(np.abs(tw["corr"]) < 0.05)   # iid noise: no correlation
    d, se = fl.paired_diff({1: 0.5, 2: 0.3}, {1: 0.1, 2: 0.3})
    assert abs(d - 0.2) < 1e-12 and abs(se - 0.2) < 1e-12
