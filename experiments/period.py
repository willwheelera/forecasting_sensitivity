"""Study period, season-years and meteorological seasons shared by the analysis scripts.

The period (START, END) comes from the selected dataset (dataset.py) and covers whole season-years.
Seasons are meteorological: winter = Dec-Feb, spring = Mar-May, summer = Jun-Aug, autumn = Sep-Nov.
A season-year runs 12 months from the dataset's YEAR_START month (Mar for NYISO: Mar-Feb; Sep for ERCOT: Sep-Aug) and is
labelled by the year it starts: with Mar, season-year 2005 is 2005/06 and its winter is Dec 2005 - Feb 2006.
'Year' in every analysis script means season-year.
"""
import numpy as np
import pandas as pd

from experiments.dataset import END, START, YEAR_START   # study period of the selected dataset (see dataset.py)
MONTHS = pd.period_range(START, END, freq="M")
YEARS = list(range(START.year - (START.month < YEAR_START), END.year - (END.month < YEAR_START) + 1))   # season-years touched by the period (the first/last may be partial)
WARMUP = 3                                          # first season-years used only to start the trackers
TEST_YEARS = YEARS[WARMUP:]
SEASONS = ["winter", "spring", "summer", "autumn"]
BLOCKS = ["0-3", "4-7", "8-11", "12-15", "16-19", "20-23"]   # four-hour blocks of the local hour of day
SEASON = {12: "winter", 1: "winter", 2: "winter", 3: "spring", 4: "spring", 5: "spring",
          6: "summer", 7: "summer", 8: "summer", 9: "autumn", 10: "autumn", 11: "autumn"}
_M = ["Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec"]
YEAR_SPAN = f"{_M[YEAR_START - 1]}-{_M[YEAR_START - 2]}"      # e.g. 'Mar-Feb' (NYISO), 'Sep-Aug' (ERCOT)
COVID_YEAR = 2020 - (YEAR_START > 3)               # the season-year containing Mar 2020


def season_year(t):
    """Season-year (N,) int of times t (DatetimeIndex or datetime Series, N): calendar year - 1 for months before YEAR_START."""
    t = pd.DatetimeIndex(t)
    return t.year.to_numpy() - (t.month.to_numpy() < YEAR_START)


def season_of(t):
    """Meteorological season name (N,) of times t (N,)."""
    return np.array([SEASON[m] for m in pd.DatetimeIndex(t).month])


def year_label(y):
    """'2005/06' for season-year 2005."""
    return f"{y}/{(y + 1) % 100:02d}"


def calendar(years):
    """Daily DatetimeIndex covering season-years (consecutive ints): first day of the first to last day of the last."""
    return pd.date_range(f"{min(years)}-{YEAR_START:02d}-01", pd.Timestamp(f"{max(years) + 1}-{YEAR_START:02d}-01") - pd.Timedelta(days=1))


def season_cell(t):
    """Cell id (N,) int of times t (N,): the (season, season-year) pairs factorized in order of first appearance."""
    t = pd.DatetimeIndex(t)
    return pd.factorize(pd.MultiIndex.from_arrays([season_of(t), season_year(t)]))[0]


def fold_index(days, test_years):
    """Fold (T,) int of days (T,): k where season_year(day) == test_years[k], -1 outside the test years."""
    hit = season_year(days)[:, None] == np.asarray(test_years)[None, :]     # (T, K)
    return np.where(hit.any(1), hit.argmax(1), -1)


# Day-ahead information rule (user decision 2026-11-24): the simulated forecast for day D uses errors through the end of
# day D-2 only (hour-beginning 23:00 of D-2 is the newest known error); full days, no partial-day splicing.
# NYISO's own forecast is issued ~07:30 on D-1, so this is conservative; forecast_gas and forecast_lag use the same rule.
DAYAHEAD_CUTOFF = "end of day D-2 (newest known error: hour 23 of D-2)"


def dayahead_lag(hour):
    """Lag in hours (same shape as hour, int) from target hour h (0-23) of day D back to the newest known error, hour 23 of D-2: 25 + h."""
    return 25 + np.asarray(hour, dtype=int)
