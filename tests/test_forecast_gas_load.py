"""experiments/forecast_gas: load_all on a synthetic target_rows / prediction_params (shape, columns, sort order, closed-form
sd0), and the GAS filter with alpha != 0 against a hand-computed recursion and its direction on a shifted series."""

import numpy as np
import pandas as pd

from experiments import forecast_gas as fg
from experiments import forecast_test as ft
from lmpsens import gas, scoring

Y0, Y1, Z = 2001, 2002, 3
B0, LS0, U0 = 0.1, np.log(0.03), 0.1


def _patch(monkeypatch, n_days=3):
    """Two season-years of n_days days x Z zones x 2 hours (a gap between years); constant cell parameters."""
    def target_rows(y):
        t = pd.date_range(f"{y}-01-01", periods=n_days * 24, freq="h")[::12]          # hours 0 and 12 of each day
        r = pd.DataFrame({"t": np.repeat(t, Z), "zi": np.tile(np.arange(Z), len(t))})
        r["zone"] = r.zi.map(lambda i: f"z{i}")
        n = len(r)
        r["forecast"] = 1000.0 + 10 * r.zi + (y - Y0) * 5.0
        r["error"] = np.arange(n, dtype=float) + 100 * (y - Y0)
        return r

    def prediction_params(wide, spec, rows, target=ft.TARGET):
        n = len(rows)
        mem = 0.0 if spec.get("memory") != "last3" else 0.05
        return np.full(n, B0 + mem), np.full(n, LS0), np.full(n, U0)

    monkeypatch.setattr(ft, "target_rows", target_rows)
    monkeypatch.setattr(ft, "prediction_params", prediction_params)
    monkeypatch.setattr(fg, "FIRST_TRAIN", Y0)
    monkeypatch.setattr(fg, "LAST_Y", Y1)
    return n_days


def test_load_all_shape_columns_and_closed_form(monkeypatch):
    n_days = _patch(monkeypatch)
    d = fg.load_all(None, extra={"k": lambda y: None})
    n = 2 * n_days * 2 * Z
    assert set(d) == {"x", "zi", "t", "year", "sd0", "b", "u", "sd03", "b3", "u3", "sd0_k", "b_k", "u_k", "day"}
    assert all(v.shape == (n,) for v in d.values())
    # sorted by (day, zone)
    key = d["day"] * Z + d["zi"]
    assert (np.diff(key) >= 0).all()
    # day counts calendar days since the first day of FIRST_TRAIN; the second year starts 365 days later
    assert d["day"].min() == 0 and d["day"].max() == 365 + n_days - 1
    assert set(np.unique(d["year"])) == {Y0, Y1}
    F = 1000.0 + 10 * d["zi"] + (d["year"] - Y0) * 5.0
    s = np.exp(LS0)
    np.testing.assert_allclose(d["sd0"], s * F / (1 - s * B0), rtol=1e-12)           # closed-form base sd
    np.testing.assert_allclose(d["sd03"], s * F / (1 - s * (B0 + 0.05)), rtol=1e-12)
    np.testing.assert_array_equal(d["sd0_k"], d["sd0"])
    np.testing.assert_array_equal(d["u"], U0)


def _filter_data(x, sd0, n_days, Z_=1):
    day = np.repeat(np.arange(n_days), Z_)
    return dict(day=day, zi=np.tile(np.arange(Z_), n_days), x=x, sd0=sd0, b=np.zeros(len(x)), u=np.full(len(x), 0.1))


def test_gas_location_filter_matches_hand_recursion():
    """One zone, one hour a day, location state only: m_d = phi m_{d-1} + alpha s_{d-2}, with s the Fisher-scaled score of
    day d-2 (the two-day delay of the day-ahead information); the filter's log density equals the t density at that mu."""
    rng = np.random.default_rng(3)
    nd, phi, alpha = 40, 0.8, 0.3
    sd0 = np.full(nd, 50.0)
    x = rng.standard_t(8, nd) * 50 + 20
    d = _filter_data(x, sd0, nd)
    ll = fg.filter_ll(np.array([phi, alpha]), d, nd - 1, False, n_zones=1, full=True)[1]
    m, s_hist, ref = 0.0, [0.0, 0.0], np.zeros(nd)
    for k in range(nd):
        m = phi * m + alpha * s_hist[0]
        mu = sd0[k] * m
        ref[k] = scoring.t_logpdf(x[k:k + 1], mu, sd0[k], 0.1)[0]
        sc_y, _, iy, _ = gas.t_scores((x[k] - mu) / sd0[k], np.array(0.1))
        s_hist = [s_hist[1], float(sc_y / iy)]
    np.testing.assert_allclose(ll, ref, rtol=1e-12)


def test_gas_nonzero_alpha_moves_state_toward_shift_and_alpha_zero_is_static():
    """Errors persistently +2 sd above the baseline mean: with alpha > 0 the state m rises, so the filter's log density
    after the warm-up beats the static baseline (alpha = 0); the static run equals the t density at mean 0."""
    rng = np.random.default_rng(4)
    nd = 60
    sd0 = np.full(nd, 40.0)
    x = 2 * sd0 + rng.normal(0, 1, nd) * sd0
    d = _filter_data(x, sd0, nd)
    static = fg.filter_ll(np.array([0.9, 0.0]), d, nd - 1, False, n_zones=1, full=True)[1]
    np.testing.assert_array_equal(static, scoring.t_logpdf(x, np.zeros(nd), sd0, np.full(nd, 0.1)))
    gas_ll = fg.filter_ll(np.array([0.9, 0.2]), d, nd - 1, False, n_zones=1, full=True)[1]
    assert gas_ll[10:].mean() > static[10:].mean() + 0.5


def test_add_harmonic_aligns_by_zone_and_time_and_alpha_zero_reproduces_it(tmp_path, monkeypatch):
    """A shuffled baseline_pred table with one row missing: columns land on the right rows (b = mu / sd), the missing row
    keeps the default cell and is counted; the GAS filter at alpha = 0 on that baseline equals its own t log density."""
    rng = np.random.default_rng(5)
    zones = ["z0", "z1"]
    monkeypatch.setattr(fg, "ZONES", zones)
    nd = 30
    t = np.repeat(pd.date_range("2001-01-01", periods=nd, freq="D").to_numpy(), 2)
    data = dict(day=np.repeat(np.arange(nd), 2), zi=np.tile([0, 1], nd), t=t, year=np.full(2 * nd, Y0),
                x=rng.normal(0, 30, 2 * nd), sd0=np.full(2 * nd, 40.0), b=np.full(2 * nd, 0.1), u=np.full(2 * nd, 0.1))
    mu, sd = rng.normal(0, 10, 2 * nd), rng.uniform(20, 50, 2 * nd)
    hb = pd.DataFrame(dict(zone=np.asarray(zones)[data["zi"]], t=t, year=Y0, variant="harm_ewma", mu=mu, sd=sd, u=0.1))
    hb = hb.drop(index=7).sample(frac=1, random_state=1)
    hb.to_parquet(tmp_path / "b.parquet")
    out, nfill = fg.add_harmonic(data, tmp_path / "b.parquet")
    assert nfill == {"harm_ewma": 1}
    keep = np.arange(2 * nd) != 7
    np.testing.assert_allclose(out["sd0_harm_ewma"][keep], sd[keep])
    np.testing.assert_allclose((out["sd0_harm_ewma"] * out["b_harm_ewma"])[keep], mu[keep], rtol=1e-12)
    assert out["sd0_harm_ewma"][7] == 40.0 and out["b_harm_ewma"][7] == 0.1
    base = fg.with_baseline(out, "sd0_harm_ewma", "b_harm_ewma", "u_harm_ewma")
    l0 = fg.filter_ll(np.array([0.9, 0.0, 0.9, 0.0]), base, nd - 1, True, n_zones=2, full=True)[1]
    ref = scoring.t_logpdf(base["x"], base["sd0"] * base["b"], base["sd0"], base["u"])
    np.testing.assert_array_equal(l0, ref)
    assert not np.array_equal(fg.filter_ll(np.array([0.9, 0.3, 0.9, 0.3]), base, nd - 1, True, n_zones=2, full=True)[1], ref)


def test_fit_mask_keeps_burn_in_hours_out_of_the_objective_but_filters_them():
    """With data["fit"] the summed log density is the sum of the full per-hour output over fit hours only, and the
    per-hour output (the filter path) is unchanged by the mask."""
    rng = np.random.default_rng(6)
    nd = 20
    data = dict(day=np.repeat(np.arange(nd), 2), zi=np.tile([0, 1], nd), x=rng.normal(0, 30, 2 * nd),
                sd0=np.full(2 * nd, 40.0), b=np.full(2 * nd, 0.1), u=np.full(2 * nd, 0.1))
    th = np.array([0.8, 0.2, 0.7, 0.1])
    tot, ll = fg.filter_ll(th, data, nd - 1, True, n_zones=2, full=True)
    fit = data["day"] >= 5
    tot_m, ll_m = fg.filter_ll(th, {**data, "fit": fit}, nd - 1, True, n_zones=2, full=True)
    np.testing.assert_array_equal(ll_m, ll)
    np.testing.assert_allclose(tot, ll.sum(), rtol=1e-12)
    np.testing.assert_allclose(tot_m, ll[fit].sum(), rtol=1e-12)
