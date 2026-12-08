"""Leakage checks for the hold-out forecast scripts on synthetic errors: changing the target season-year Y's errors must not
move anything predicted for Y (parameters, predictive mean and sd, autocorrelations); changing Y-1's errors must."""

import numpy as np
import pandas as pd
import pytest

from experiments import error_autocorr as ea
from experiments import forecast_holdout as fh
from experiments import forecast_pooling as fp
from experiments import forecast_test as ft
from experiments.dataset import ZONES
from experiments.period import SEASONS, season_year

Y = 2024
SPECS = [{}, dict(memory="last3"), dict(memory="all"), dict(zones="nyca"), dict(blocks="all")]


@pytest.fixture(scope="module")
def errors():
    """Hourly errors (t, zone, forecast, actual, error) in MW for season-years Y-2 .. Y, all ZONES, seed 0."""
    rng = np.random.default_rng(0)
    t = pd.date_range(f"{Y - 2}-03-01", f"{Y + 1}-03-01", freq="h", inclusive="left")
    T, Z = len(t), len(ZONES)
    fc = 1000 + 300 * np.sin(2 * np.pi * t.hour.to_numpy() / 24)[:, None] + 50 * np.arange(Z)
    err = rng.standard_t(6, (T, Z)) * 40 + rng.standard_normal((T, 1)) * 30
    df = pd.DataFrame({"t": np.repeat(t, Z), "zone": np.tile(ZONES, T), "forecast": fc.ravel(), "error": err.ravel()})
    return df.assign(actual=df.forecast + df.error)


def shifted(df, year, seed=1):
    """Copy of df with independent N(0, 30^2) MW noise added to the errors of season-year `year` (actual follows)."""
    m = np.asarray(season_year(df.t) == year)
    e = df.error.to_numpy().copy()
    e[m] += np.random.default_rng(seed).normal(0, 30, m.sum())
    return df.assign(error=e, actual=df.forecast + e)


def synthetic_wide(seed=2):
    """Wide season-level parameter table (grouping, period, block, zone, year) x (b, log_s, inv_nu_k, inv_nu), years Y-3 .. Y."""
    rng = np.random.default_rng(seed)
    idx = pd.MultiIndex.from_product([["season"], SEASONS, ft.BLOCKS + ["all"], ZONES, range(Y - 3, Y + 1)],
                                     names=["grouping", "period", "block", "zone", "year"])
    return pd.DataFrame(rng.normal(0, 0.1, (len(idx), len(ft.PARAMS))) + [0, -3, 0.1, 0.1], index=idx, columns=ft.PARAMS)


def bump_year(wide, year):
    w = wide.copy()
    w.loc[w.index.get_level_values("year") == year, :] += 0.05
    return w


def test_prediction_params_use_years_before_target():
    wide = synthetic_wide()
    rows = pd.DataFrame([(s, "1", b, z) for s in SEASONS for b in ft.BLOCKS for z in ZONES],
                        columns=["period_season", "period_month", "block4", "zone"])
    for spec in SPECS:
        s = {**ft.DEFAULT, **spec}
        ref = np.stack(ft.prediction_params(wide, s, rows, Y))
        np.testing.assert_array_equal(np.stack(ft.prediction_params(bump_year(wide, Y), s, rows, Y)), ref)
        assert not np.allclose(np.stack(ft.prediction_params(bump_year(wide, Y - 1), s, rows, Y)), ref)


def test_sameday_bias_uses_years_before_rows(errors, monkeypatch):
    monkeypatch.setattr(ft, "load_errors", lambda: errors)
    rows = ft.target_rows(Y)
    ref = ft.sameday_bias(rows)
    monkeypatch.setattr(ft, "load_errors", lambda: shifted(errors, Y))
    np.testing.assert_array_equal(ft.sameday_bias(rows), ref)
    monkeypatch.setattr(ft, "load_errors", lambda: shifted(errors, Y - 1))
    assert not np.allclose(ft.sameday_bias(rows), ref)


@pytest.mark.parametrize("target", [Y, Y - 1])          # Y - 1 = 2023 ends on 2024-02-29: the leap-day lookup
def test_sameday_bias_reads_previous_season_year(errors, monkeypatch, target):
    """Each error set to the season-year it belongs to, so the returned 'bias' names the season-year that was read:
    it must be target - 1 for every row, with or without the season-year filter (the one-year lookup and its 1-2 day
    fallback never reach the target season-year, so the filter is defensive)."""
    tagged = errors.assign(error=np.asarray(season_year(errors.t), float))
    monkeypatch.setattr(ft, "load_errors", lambda: tagged)
    rows = ft.target_rows(target)
    assert (rows.t.dt.strftime("%m-%d") == "02-29").any() == (target == 2023)
    np.testing.assert_array_equal(ft.sameday_bias(rows), target - 1)


def test_holdout_predictive_law_uses_years_before_target(errors, monkeypatch):
    """score_year's predictive mean and sd per grouping (captured at scoring.day_sums), including the refitted 'year' cell."""
    groupings = {"default": {}, "mem3": dict(memory="last3"), "year": dict(level="year", blocks="all")}
    seen = {}

    def capture(x, mu, sd, u, *a, **k):
        seen.setdefault("law", []).append(np.stack([mu, sd, u]))
        return day_sums(x, mu, sd, u, *a, **k)

    day_sums = fh.scoring.day_sums
    monkeypatch.setattr(fh.scoring, "day_sums", capture)

    def laws(df):
        monkeypatch.setattr(ft, "load_errors", lambda: df)
        monkeypatch.setattr(fh, "load_errors", lambda: df)
        seen["law"] = []
        fh.score_year(fh.with_year_level(synthetic_wide()), Y, 5, np.random.default_rng(3), groupings)
        assert len(seen["law"]) == len(groupings)
        return dict(zip(groupings, seen["law"]))

    ref = laws(errors)
    same = laws(shifted(errors, Y))
    for g in groupings:
        np.testing.assert_array_equal(same[g], ref[g])
    moved = laws(shifted(errors, Y - 1))
    assert not np.allclose(moved["year"], ref["year"])


def test_pooled_params_use_years_before_target():
    rng = np.random.default_rng(4)
    years = np.arange(Y - 9, Y + 1)
    idx = pd.MultiIndex.from_product([SEASONS, ft.BLOCKS[:2], ZONES], names=["period", "block", "zone"])
    th = {p: pd.DataFrame(rng.normal(m, 0.1, (len(idx), len(years))), index=idx, columns=years)
          for p, m in zip(fp.SHRUNK, (0.0, -3.0, 0.1))}
    var = {p: pd.DataFrame(np.full((len(idx), len(years)), 0.01 ** 2), index=idx, columns=years) for p in fp.SHRUNK}

    def bumped(year):
        out = {p: t.copy() for p, t in th.items()}
        for t in out.values():
            t[year] += rng.normal(0, 0.05, len(t))
        return out

    ref = fp.pooled_params(th, var, years, Y)[0]
    same = fp.pooled_params(bumped(Y), var, years, Y)[0]
    moved = fp.pooled_params(bumped(Y - 1), var, years, Y)[0]
    for k in ref:
        np.testing.assert_array_equal(same[k], ref[k])
    assert all(not np.allclose(moved[k], ref[k]) for k in ref)


def test_autocorr_uses_years_up_to_last(errors):
    def summary(df):
        out = ea.estimate(df, Y - 1, 20)
        return np.concatenate([np.r_[o["r"].ravel(), o["r_all"], o["levels"].se.to_numpy()] for o in out.values()])

    ref = summary(errors)
    np.testing.assert_array_equal(summary(shifted(errors, Y)), ref)
    assert not np.allclose(summary(shifted(errors, Y - 1)), ref)


def test_block_weights():
    rng = np.random.default_rng(5)
    w = ea.block_weights(rng, 10, 4000, block=4)
    assert w.shape == (4000, 10) and (w.sum(1) == 10).all()
    np.testing.assert_allclose(w.mean(0), 1.0, atol=0.06)         # circular: every day drawn once per resample on average
    np.testing.assert_array_equal(ea.block_weights(rng, 7, 3, block=7), np.ones((3, 7)))   # one block = the whole series
    assert ea.block_weights(rng, 0, 3).shape == (3, 0)                                     # empty stratum

    class Starts:                                   # fixed block starts: blocks (5, 0, 1) twice, then (4, 5, 0) and (1, 2, 3)
        def integers(self, lo, hi, size):
            return np.array([[5, 5], [4, 1]])[: size[0]]

    np.testing.assert_array_equal(ea.block_weights(Starts(), 6, 2, block=3),
                                  [[2, 2, 0, 0, 0, 2], [1, 1, 1, 1, 1, 1]])


def test_load_scale_uses_forecasts_of_day_only(errors, monkeypatch):
    """Predicted (mu, sd) (MW) of day D are unchanged when every forecast after D (and before D) is altered."""
    wide = synthetic_wide()
    monkeypatch.setattr(ft, "load_errors", lambda: errors)
    base = ft.target_rows(Y)
    day = pd.Timestamp(f"{Y}-07-15")
    other = errors.t.dt.normalize() != day
    moved = errors.assign(forecast=errors.forecast.where(~other, errors.forecast * 1.7 + 200))
    monkeypatch.setattr(ft, "load_errors", lambda: moved)
    alt = ft.target_rows(Y)
    on = base.t.dt.normalize() == day
    assert on.sum() == 24 * len(ZONES)
    p0, p1 = np.stack(ft.predict(wide, {}, base)[:2]), np.stack(ft.predict(wide, {}, alt)[:2])
    np.testing.assert_array_equal(p0[:, on], p1[:, on])
    assert not np.allclose(p0[:, ~on], p1[:, ~on])


def test_base_sd_solves_load_balance():
    """sd = exp(log_s) L with L = F + b sd (predicted actual load), checked by substitution."""
    F, b, ls = np.array([800.0, 1500.0, 20000.0]), np.array([-1.0, 0.3, 2.0]), np.log([0.02, 0.05, 0.03])
    sd = ft.base_sd(F, b, ls)
    np.testing.assert_allclose(sd, np.exp(ls) * (F + b * sd), rtol=1e-12)
    with pytest.raises(ValueError):
        ft.base_sd(F, b, np.log([0.02, 0.05, 0.3]))


def test_dayahead_lag_values():
    """Lead from hour h of day D to hour 23 of D-2 is 25 + h: 25 at h = 0, 48 at h = 23."""
    from experiments.period import dayahead_lag
    np.testing.assert_array_equal(dayahead_lag(np.array([0, 1, 23])), [25, 26, 48])


def test_dayahead_correction_uses_errors_through_d_minus_2_only():
    """The 'da' correction of every hour of day D uses the error at hour 23 of D-2 (reference exactly 25 + h hours earlier); rows of
    D-2 and D-1 have no reference in the data and get zero."""
    day = pd.Timestamp("2024-07-10")
    t = pd.date_range(day - pd.Timedelta(days=2), day + pd.Timedelta(days=1), freq="h", inclusive="left")   # D-2, D-1, D
    n = len(t)
    rows = pd.DataFrame({"zone": ZONES[0], "t": t, "error": np.arange(n, dtype=float), "zi": 0,
                         "period_season": "summer", "block4": "0-3"})
    mu0, sd0 = np.zeros(n), np.ones(n)
    r = np.ones((len(ZONES), 4, 6, 1))
    shift = ft.correction(rows, mu0, sd0, "da", r)
    on = np.asarray(t >= day)
    ref_hours = np.arange(n) - (25 + t.hour.to_numpy())
    np.testing.assert_array_equal(shift[on], rows.error.to_numpy()[ref_hours[on]])   # ref index 23 (hour 23 of D-2)
    assert np.all(ref_hours[on] == 23)
    assert np.all(shift[~on] == 0)                                                    # D-2, D-1 have no reference in rows


def test_gas_day_d_density_ignores_day_before():
    """GAS state for day D uses scores through D-2: per-hour log density of D is unchanged when D-1's errors change; D+1's is not."""
    from experiments import forecast_gas as fg
    rng = np.random.default_rng(3)
    Zn, days, per = 2, 6, 4
    day = np.repeat(np.arange(days), Zn * per)
    n = len(day)
    data = dict(day=day, zi=np.tile(np.repeat(np.arange(Zn), per), days), sd0=np.full(n, 2.0), b=np.full(n, 0.1),
                u=np.full(n, 0.1), x=rng.standard_normal(n) * 2)
    theta = np.array([0.5, 0.4, 0.5, 0.4])
    D = 3
    alt = dict(data, x=np.where(day == D - 1, data["x"] + 5.0, data["x"]))
    l0 = fg.filter_ll(theta, data, days - 1, True, n_zones=Zn, full=True)[1]
    l1 = fg.filter_ll(theta, alt, days - 1, True, n_zones=Zn, full=True)[1]
    np.testing.assert_array_equal(l0[day == D], l1[day == D])
    assert not np.allclose(l0[day == D + 1], l1[day == D + 1])


def test_lag_ewma_day_ahead_age_ignores_day_before():
    """ewma(r, H, 25 + h) at day D is unchanged when D-1 values change, and is changed by a change at hour 23 of D-2."""
    from experiments import forecast_lag as fl
    from experiments.period import dayahead_lag
    rng = np.random.default_rng(4)
    t = pd.date_range("2024-07-01", periods=24 * 6, freq="h")
    r = rng.standard_normal((len(t), 2))
    D = 3
    k = dayahead_lag(t.hour.to_numpy())
    on = np.asarray(t.normalize() == t[0] + pd.Timedelta(days=D))
    base = fl.ewma(r, 12, k)
    r1 = r.copy()
    r1[np.asarray(t.normalize() == t[0] + pd.Timedelta(days=D - 1))] += 5
    np.testing.assert_array_equal(fl.ewma(r1, 12, k)[on], base[on])
    r2 = r.copy()
    r2[24 * (D - 1) - 1] += 5                                            # hour 23 of D-2
    assert not np.allclose(fl.ewma(r2, 12, k)[on], base[on])


def test_pair_stats_da_pairs_t_with_25_plus_h_earlier():
    """pair_stats(.., 'da') pairs d at t with d at t - (25 + hour(t)): with d = index, the cross product is d_t d_(t-lag)."""
    grid = pd.date_range("2024-07-01", periods=24 * 4, freq="h")
    d = (np.arange(len(grid), dtype=float) + 1)[None, :]
    xy, xx, yy = ea.pair_stats(d, grid, "da")
    lag = 25 + grid.hour.to_numpy()
    ref = np.arange(len(grid)) - lag
    ok = ref >= 0
    np.testing.assert_allclose(xy[0][ok], d[0][ok] * d[0][ref[ok]])
    assert np.all(xy[0][~ok] == 0)


def test_dayahead_correction_first_days_use_previous_season_year(errors, monkeypatch):
    """Day 0 of the target season-year gets a shift from hour 23 of the previous season-year's second-to-last day (D-2), not later."""
    monkeypatch.setattr(ft, "load_errors", lambda: errors)
    wide = synthetic_wide()
    prev = ft.previous_tail(wide, target=Y)
    last = prev.t.max().normalize()
    assert prev.t.min() == last - pd.Timedelta(days=2)
    rows = ft.target_rows(Y)
    rows = rows[rows.t < rows.t.min().normalize() + pd.Timedelta(days=3)].reset_index(drop=True)
    mu0, sd0, _ = ft.predict(wide, {}, rows)
    r = np.ones((len(ZONES), 4, 6, 1))
    s0 = ft.correction(rows, mu0, sd0, "da", r, prev)
    day0 = np.asarray(rows.t.dt.normalize() == rows.t.min().normalize())
    assert np.all(s0[day0] != 0)
    # change the last day (D-1 of day 0) of the previous year: day 0 shift unchanged; change its D-2 hour 23: day 0 shift changes
    p1 = prev.assign(e=prev.e + np.where(prev.t >= last, 50.0, 0.0))
    np.testing.assert_array_equal(ft.correction(rows, mu0, sd0, "da", r, p1)[day0], s0[day0])
    p2 = prev.assign(e=prev.e + np.where(prev.t == last - pd.Timedelta(days=1) + pd.Timedelta(hours=23), 50.0, 0.0))
    assert not np.allclose(ft.correction(rows, mu0, sd0, "da", r, p2)[day0], s0[day0])


def test_previous_tail_uses_years_before_previous(errors, monkeypatch):
    """The tail's mu, sd (MW) come from years <= Y-2: bumping Y-1 or Y leaves them unchanged, bumping Y-2 changes them."""
    monkeypatch.setattr(ft, "load_errors", lambda: errors)
    wide = synthetic_wide()
    ref = ft.previous_tail(wide, Y)[["mu", "sd"]].to_numpy()
    for y in (Y - 1, Y):
        np.testing.assert_array_equal(ft.previous_tail(bump_year(wide, y), Y)[["mu", "sd"]].to_numpy(), ref)
    assert not np.allclose(ft.previous_tail(bump_year(wide, Y - 2), Y)[["mu", "sd"]].to_numpy(), ref)


def test_dayahead_correction_day1_lag_is_exact(errors, monkeypatch):
    """Last tail day 23:00 is the D-2 reference of day 1 only (not day 0): changing it moves day-1 shifts and leaves day 0 alone."""
    monkeypatch.setattr(ft, "load_errors", lambda: errors)
    wide = synthetic_wide()
    prev = ft.previous_tail(wide, Y)
    rows = ft.target_rows(Y)
    rows = rows[rows.t < rows.t.min().normalize() + pd.Timedelta(days=3)].reset_index(drop=True)
    mu0, sd0, _ = ft.predict(wide, {}, rows)
    r = np.ones((len(ZONES), 4, 6, 1))
    s0 = ft.correction(rows, mu0, sd0, "da", r, prev)
    p1 = prev.assign(e=prev.e + np.where(prev.t == prev.t.max(), 50.0, 0.0))     # last tail day, hour 23
    s1 = ft.correction(rows, mu0, sd0, "da", r, p1)
    d = (rows.t.dt.normalize() - rows.t.min().normalize()).dt.days.to_numpy()
    np.testing.assert_array_equal(s1[d == 0], s0[d == 0])
    assert np.all(s1[d == 1] != s0[d == 1])
    np.testing.assert_array_equal(s1[d == 2], s0[d == 2])


@pytest.fixture
def clean_fallbacks():
    ft.FALLBACKS.clear()
    yield
    ft.FALLBACKS.clear()


def test_prediction_params_fall_back_to_earlier_year(clean_fallbacks):
    wide = synthetic_wide()
    rows = pd.DataFrame([("winter", "1", ft.BLOCKS[0], ZONES[0])],
                        columns=["period_season", "period_month", "block4", "zone"])
    idx = wide.index
    cell = (idx.get_level_values("period") == "winter") & (idx.get_level_values("block") == ft.BLOCKS[0]) & \
           (idx.get_level_values("zone") == ZONES[0]) & (idx.get_level_values("year") == Y - 1)
    for mem in ("last", "last3"):
        b, ls, u = ft.prediction_params(wide, {**ft.DEFAULT, "memory": mem}, rows, Y)       # year Y-1 present: no fallback
    assert len(ft.FALLBACKS) == 0
    cut = wide[~cell]
    b, ls, u = ft.prediction_params(cut, {**ft.DEFAULT, "memory": "last"}, rows, Y)
    ref = wide.xs(("season", "winter", ft.BLOCKS[0], ZONES[0], Y - 2))
    assert b[0] == ref.b and ls[0] == ref.log_s
    assert list(ft.FALLBACKS.values()) == [Y - 2]
    # a NaN parameter in Y-1 counts as missing; nyca falls back per zone before the zone mean
    nan = wide.copy()
    nan.loc[cell, "log_s"] = np.nan
    assert np.isfinite(ft.prediction_params(nan, {**ft.DEFAULT, "memory": "last"}, rows, Y)[1]).all()
    ny = {**ft.DEFAULT, "memory": "last", "zones": "nyca"}
    got = ft.prediction_params(cut, ny, rows, Y)[0][0]
    at = lambda z, y: wide.xs(("season", "winter", ft.BLOCKS[0], z, y)).b
    exp = np.mean([at(z, Y - 2) if z == ZONES[0] else at(z, Y - 1) for z in ZONES])
    np.testing.assert_allclose(got, exp)
