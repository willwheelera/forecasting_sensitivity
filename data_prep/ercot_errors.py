"""ERCOT day-ahead load forecast errors by weather zone, paired with native load.

Forecast: NP3-565-CD archive (data/ERCOT_history/load_forecast_archive/), MW. ERCOT posts a 7-day forecast every hour;
the day-ahead forecast for delivery day d is the posting at about 07:30 on day d-1 (the NYISO rule in
data_prep/nyiso_download_errors.py). Each posting carries several models; --model picks one:
  inuse (default)  the rows ERCOT flags InUseFlag == 'Y' (the model in use changes over time)
  A3, A6, E, E1, E2, E3, M, X   one fixed model (not every model exists in every month)
Actual: Native Load files data/ERCOT_history/parquet/load_hist/*[Nn]ative_[Ll]oad_<year>.parquet, MW.

Times are hour-beginning, US/Central local clock, naive (hour-ending stamps minus one hour, as 24:00 -> hour 23).
Days with a daylight-saving change (23 or 25 hours) are dropped. Gaps are set to NaN: missing, <= 0, or actual below
20% of the zone-month median. (NYISO's filled-run and outage rules are not applied yet.)

Writes data/ercot_errors_<model>.parquet: one row per (t, zone): forecast, actual, error = actual - forecast (MW), gap.
Zones: COAST EAST FWEST NORTH NCENT SOUTH SCENT WEST ERCOT (ERCOT = system total).

Run:  uv run python data_prep/ercot_errors.py [--model inuse]
"""

import argparse
import glob
from pathlib import Path

import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parents[1] / "data"
FC_DIR = DATA / "ERCOT_history" / "load_forecast_archive"
ACT_GLOB = str(DATA / "ERCOT_history" / "parquet" / "load_hist" / "*ative_[Ll]oad_*.parquet")
ZONE_ACT = ["COAST", "EAST", "FWEST", "NORTH", "NCENT", "SOUTH", "SCENT", "WEST", "ERCOT"]
ZONE_MAP = {"Coast": "COAST", "East": "EAST", "FarWest": "FWEST", "North": "NORTH", "NorthCentral": "NCENT",
            "Southern": "SOUTH", "SouthCentral": "SCENT", "West": "WEST", "SystemTotal": "ERCOT"}


def hour_begin(date, he):
    """Hour-beginning stamps (N,) from date strings 'MM/DD/YYYY' and hour-ending strings 'H:MM' (1:00 .. 24:00)."""
    return pd.to_datetime(date, format="%m/%d/%Y") + pd.to_timedelta(he.str.split(":").str[0].astype(int) - 1, unit="h")


def day_ahead_forecast(model):
    """Tidy (t, zone, forecast) from the postings at hour 07 of day d-1 for delivery day d."""
    parts = []
    for p in sorted(FC_DIR.glob("lf_by_weather_zone_*.parquet")):
        d = pd.read_parquet(p)
        d = d[d.PostedDatetime.dt.hour == 7]
        d = d[d.InUseFlag == "Y"] if model == "inuse" else d[d.Model == model]
        d = d.assign(t=hour_begin(d.DeliveryDate, d.HourEnding))
        d = d[d.t.dt.normalize() == d.PostedDatetime.dt.normalize() + pd.Timedelta("1D")]
        parts.append(d)
    fc = pd.concat(parts)
    n_dup = fc.duplicated(["t"], keep=False).sum()
    if n_dup:
        print(f"{n_dup} rows share an hour (several postings or in-use models); keeping the latest posting")
    fc = fc.sort_values("PostedDatetime").drop_duplicates("t", keep="last")
    fc = fc.melt(id_vars=["t", "Model"], value_vars=list(ZONE_MAP), var_name="zone", value_name="forecast")
    fc["zone"] = fc.zone.map(ZONE_MAP)
    return fc


def actual_load():
    """Tidy (t, zone, actual) from the Native Load files."""
    parts = []
    for p in sorted(glob.glob(ACT_GLOB)):
        d = pd.read_parquet(p)
        he = d.columns[0]  # 'Hour Ending' or 'HourEnding'
        # one 2022 row is ISO ("2022-12-01 01:00:00") instead of "MM/DD/YYYY HH:00"
        iso = d[he].astype(str).str.contains("-")
        txt = d[he].astype(str).where(~iso, pd.to_datetime(d[he].astype(str).where(iso)).dt.strftime("%m/%d/%Y %H:%M"))
        parts_ = txt.str.split(" ", n=1, expand=True)
        d = d.assign(t=hour_begin(parts_[0], parts_[1])).drop(columns=[he], errors="ignore")
        d = d.drop(columns=[c for c in d.columns if c not in ZONE_ACT and c != "t"])
        parts.append(d.melt(id_vars="t", var_name="zone", value_name="actual"))
    return pd.concat(parts).drop_duplicates(["t", "zone"])


def dst_days(first, last):
    """Dates (set) in [first, last] whose US/Central local day is not 24 hours long."""
    h = pd.date_range(first, last + pd.Timedelta("1D"), freq="h", tz="UTC").tz_convert("US/Central")
    n = pd.Series(1, index=h.tz_localize(None).normalize()[: len(h)]).groupby(level=0).sum()
    return set(n.index[n != 24])


def build(model):
    df = day_ahead_forecast(model).merge(actual_load(), on=["t", "zone"], how="inner")
    bad = dst_days(df.t.min().normalize(), df.t.max().normalize())
    df = df[~df.t.dt.normalize().isin(bad)]
    per_day = df.groupby(df.t.dt.normalize()).t.nunique()
    df = df[df.t.dt.normalize().isin(per_day.index[per_day == 24])]
    df = df.sort_values(["zone", "t"]).reset_index(drop=True)
    gap = pd.Series("", index=df.index)
    gap[df.actual.isna() | df.forecast.isna()] = "missing in source"
    gap[(gap == "") & ((df.actual <= 0) | (df.forecast <= 0))] = "actual or forecast <= 0"
    med = df.actual.where(gap == "").groupby([df.zone, df.t.dt.to_period("M")]).transform("median")
    gap[(gap == "") & (df.actual < 0.2 * med)] = "actual < 20% of month median"
    df.loc[gap != "", ["actual", "forecast"]] = np.nan
    df["error"] = df.actual - df.forecast
    df["gap"] = gap
    return df


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", default="inuse")
    args = ap.parse_args()
    df = build(args.model)
    out = DATA / f"ercot_errors_{args.model}.parquet"
    df.to_parquet(out)
    print(f"{len(df)} rows, {df.t.min()} .. {df.t.max()} -> {out}")
    print(df.groupby("zone").error.agg(["count", "mean", "std"]).round(1).to_string())
    print(df.gap.value_counts().to_string())
    print(df[df.zone == "ERCOT"].groupby(df.t.dt.year).error.agg(["count", "mean", "std"]).round(0).to_string())
