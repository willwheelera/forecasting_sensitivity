"""Dataset config shared by the error-model scripts: which region's day-ahead load errors to analyse.

Select with the environment variable DATASET (default nyiso; also ercot, nyiso_2002), e.g.  DATASET=ercot uv run python experiments/params.py
Common format of `load_errors()`: long table (t, zone, forecast, actual, error), MW, hourly, one row per
(hour-beginning local time, zone); `zone == TOTAL` is the region-wide load; `ZONES` lists the other zones.
Study period: whole season-years (12 months from month `year_start`, see period.py), START to END.
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
CONFIG = {
    "nyiso": dict(errors="data/nyiso_errors.parquet", total=None, start="2005-03-01", end="2026-02-28", year_start=3, highlight="MHKVL", coords="data/nyiso_zone_coords.csv"),
    "nyiso_2002": dict(errors="data/nyiso_errors_2002.parquet", total=None, start="2002-03-01", end="2026-02-28", year_start=3, highlight="MHKVL", coords="data/nyiso_zone_coords.csv"),
    "ercot": dict(errors="data/ercot_errors_inuse.parquet", total="ERCOT", start="2017-09-01", end="2026-08-31", year_start=9, coords="data/ercot_zone_coords.csv",
                  # Winter Storm Uri: daily total error leaves its normal range (|mean| < ~2.5 GW) from 9 to 26 Feb 2021
                  # (+8 GW before the outages, -21 GW during load shed); a rare event, kept out of the fitted model
                  exclude=[("2021-02-09", "2021-02-26")]),
}
NAME = os.environ.get("DATASET", "nyiso")
_c = CONFIG[NAME]
TOTAL = "total"
HIGHLIGHT = _c.get("highlight")   # zone labelled in the overview figures (None: no label)
YEAR_START = _c["year_start"]   # first month of a season-year
START, END = pd.Timestamp(_c["start"]), pd.Timestamp(_c["end"])
ERRORS = ROOT / _c["errors"]
PARAMS_DIR = ROOT / "results" / f"{NAME}_params"


def season_steps(path):
    """Pooled one-year change rows of a step_sizes.parquet (grouping season, block all, unit pooled), indexed by
    parameter; columns sigma, se, upper, separable, ... The single filter every consumer of the step sizes uses."""
    st = pd.read_parquet(path)
    return st[(st.grouping == "season") & (st.block == "all") & (st.unit == "pooled")].set_index("parameter")
STATS_DIR = ROOT / "results" / f"{NAME}_errors"   # error_summary.py output
EXCLUDE = [(pd.Timestamp(a), pd.Timestamp(b)) for a, b in _c.get("exclude", [])]   # rare events, whole days inclusive
ZONES = [z for z in pd.read_parquet(ERRORS, columns=["zone"]).zone.unique() if z != _c["total"]]


def zone_coords():
    """DataFrame indexed by ZONES with lat, lon (degrees) of each zone's load centre, from the config's coords csv
    (NYISO: hand-picked cities; ERCOT: load-weighted from Texas2k by data_prep/texas2k_zones.py)."""
    return pd.read_csv(ROOT / _c["coords"], index_col="zone").reindex(ZONES)


def excluded(t):
    """(N,) bool: hour stamps t inside an EXCLUDE window."""
    day = pd.DatetimeIndex(t).normalize()
    out = np.zeros(len(day), dtype=bool)
    for a, b in EXCLUDE:
        out |= np.asarray((day >= a) & (day <= b))
    return out


def load_errors(exclude=True):
    """Errors table (t, zone, forecast, actual, error) over START..END with a TOTAL zone: the source's own total
    series if it has one, else the sum of ZONES (missing wherever any zone is missing). exclude=True sets
    forecast, actual and error to NaN on EXCLUDE days (rows kept, so the days count as missing)."""
    df = pd.read_parquet(ERRORS, columns=["t", "zone", "forecast", "actual", "error"])
    df = df[(df.t >= START) & (df.t < END + pd.Timedelta(days=1))]
    if exclude and EXCLUDE:
        df.loc[excluded(df.t), ["forecast", "actual", "error"]] = float("nan")
    if _c["total"]:
        return df.assign(zone=df.zone.replace(_c["total"], TOTAL))
    tot = df.groupby("t")[["forecast", "actual"]].sum(min_count=len(ZONES)).reset_index().assign(zone=TOTAL)
    tot["error"] = tot.actual - tot.forecast
    return pd.concat([df, tot], ignore_index=True)
