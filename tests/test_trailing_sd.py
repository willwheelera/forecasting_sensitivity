"""trailing_sd of experiments/bias_tracking: expanding equal-weight sd over earlier season-years, no future data."""
import numpy as np
import pandas as pd
import pytest

from experiments import bias_tracking as nbt
from experiments.period import YEAR_START, season_year


def frame(seed=0, years=(1990, 1991, 1992, 1993), S=2):
    t = pd.date_range(f"{years[0]}-{YEAR_START:02d}-01", f"{years[-1] + 1}-{YEAR_START:02d}-01", freq="D", inclusive="left")
    return pd.DataFrame(np.random.default_rng(seed).standard_normal((len(t), S)) * 5, index=t, columns=["a", "b"])


def test_matches_hand_computation():
    w = frame()
    sd = nbt.trailing_sd(w)
    sy, mo = season_year(w.index), w.index.month
    cell = lambda y, m: w[(sy == y) & (mo == m)].std(ddof=0).to_numpy()
    m = 7
    np.testing.assert_allclose(sd.loc[(1990, m)], cell(1990, m))                       # first year: own sd
    np.testing.assert_allclose(sd.loc[(1991, m)], cell(1990, m))
    np.testing.assert_allclose(sd.loc[(1993, m)], np.sqrt(np.mean([cell(y, m) ** 2 for y in (1990, 1991, 1992)], 0)))


def test_no_future_leakage():
    w = frame()
    w2 = w.copy()
    w2[season_year(w.index) >= 1992] *= 3.0
    a, b = nbt.trailing_sd(w), nbt.trailing_sd(w2)
    old = a.index.get_level_values(0) <= 1992      # year 1992 uses only 1990-91, unchanged
    np.testing.assert_allclose(a[old], b[old])
    assert not np.allclose(a.loc[1993], b.loc[1993])
    x = nbt.sd_at(a, w.index)
    assert x.shape == w.shape and np.isfinite(x).all()


def test_jan_feb_belong_to_previous_season_year():
    w = frame()
    sd = nbt.trailing_sd(w)
    sy = season_year(w.index)
    assert set(sy[w.index.month == 1])  == {1990, 1991, 1992, 1993}                       # Jan 1991 is season-year 1990 (YEAR_START > 1)
    # Jan of season-year 1992 = trailing over Jan of 1990, 1991 (calendar 1991, 1992)
    cell = lambda y: w[(sy == y) & (w.index.month == 1)].std(ddof=0).to_numpy()
    np.testing.assert_allclose(sd.loc[(1992, 1)], np.sqrt((cell(1990) ** 2 + cell(1991) ** 2) / 2))


def test_raises_for_test_year_without_past(monkeypatch):
    w = frame()
    monkeypatch.setattr(nbt, "TEST_YEARS", [1990, 1991])
    with pytest.raises(ValueError):
        nbt.trailing_sd(w)
    w2 = w[~((season_year(w.index) < 1992) & (w.index.month == 5))]                    # May exists only from 1992
    monkeypatch.setattr(nbt, "TEST_YEARS", [1992])
    with pytest.raises(ValueError):
        nbt.trailing_sd(w2)


def test_missing_month_and_nan_cells():
    w = frame()
    sy = season_year(w.index)
    w = w[~((sy == 1991) & (w.index.month == 7))]                                      # July missing in 1991
    w.loc[(sy[w.index.get_indexer(w.index)] == 1992) & (w.index.month == 8), "b"] = np.nan   # b all NaN in Aug 1992
    sd = nbt.trailing_sd(w)
    assert (1991, 7) not in sd.index
    cell = lambda y, m: w[(season_year(w.index) == y) & (w.index.month == m)].std(ddof=0).to_numpy()
    np.testing.assert_allclose(sd.loc[(1992, 7)], cell(1990, 7))                       # skips the missing year
    np.testing.assert_allclose(sd.loc[(1993, 8)].to_numpy()[1], np.sqrt(np.mean([cell(1990, 8)[1] ** 2, cell(1991, 8)[1] ** 2])))
    np.testing.assert_allclose(sd.loc[(1992, 8)].to_numpy()[1], np.sqrt(np.mean([cell(1990, 8)[1] ** 2, cell(1991, 8)[1] ** 2])))   # NaN own cell: still the trailing value


def test_sd_at_cell_of_alignment_with_missing_day(monkeypatch):
    monkeypatch.setattr(nbt, "TEST_YEARS", [1992, 1993])
    w = frame()
    sd = nbt.trailing_sd(w)
    days = pd.date_range(w.index[0], w.index[-1], freq="D")
    days = days.delete(100)                                                           # a missing day
    x = nbt.sd_at(sd, days)
    c = nbt.cell_of(sd, days)
    np.testing.assert_allclose(x, sd.to_numpy()[c])
    assert x.shape == (len(days), 2)
    cw = nbt.cell_weights(c, days, len(sd))
    assert np.isclose(cw.sum(), 1.0)
    assert cell_zero(cw, sd, [1992, 1993])


def cell_zero(cw, sd, test_years):
    """Warm-up (non-test) cells get zero weight."""
    yrs = sd.index.get_level_values(0)
    return bool(np.all(cw[~np.isin(yrs, test_years)] == 0))
