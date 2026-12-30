"""Merge the ERCOT price files in data/ERCOT_history/prices/ into one tidy parquet.

Inputs (one file per sampled day, real-time only; no day-ahead files present):
    lmp_node_zone_hub_<date>.parquet  SCED 5-min LMP, $/MWh, local (Central) timestamps
    spp_node_zone_hub_<date>.parquet  RT 15-min settlement point price, $/MWh,
                                      DeliveryHour 1-24 = hour ending, DeliveryInterval 1-4

Output data/ERCOT_history/prices.parquet, columns:
    time (UTC, interval start; for LMP the SCED run time), market ("RT"),
    price_type ("LMP" | "SPP"), interval_minutes (~5 for LMP, 15 for SPP),
    location, location_type (SPP type code; HU hub, LZ zone, RN resource node, ...),
    price ($/MWh)

Full-year download (data_prep/fetch_ercot_prices.py) in data/ERCOT_history/prices_<year>/:
    rt_spp_<point>.parquet, dam_spp_<point>.parquet (HourEnding "HH:00"), system_lambda.parquet
  -> data/ERCOT_history/prices_<year>.parquet, same schema; price_type "SPP" (RT 15 min, DA 60 min)
  or "lambda" (SCED system lambda, time = SCED run time, location "SYSTEM", capped; UncappedSystemLambda is all null).
  RT zones carry both location_type LZ and LZEW (differ by up to ~11 $/MWh): filter by
  location_type to avoid double counting. DA zones are LZ; DA hubs take HU/SH/AH from RT.
  Missing intervals are not filled.

Usage: uv run python data_prep/ercot_prices.py [--year 2025]   (no --year: the sampled days)
"""

import argparse
import glob
import os

import numpy as np
import pandas as pd


ERCOT_DATA = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "ERCOT_history")

IN_DIR = os.path.join(ERCOT_DATA, "prices")
OUT = os.path.join(ERCOT_DATA, "prices.parquet")
TZ = "America/Chicago"


def to_utc(local: pd.Series, repeat: pd.Series) -> pd.Series:
    """Naive Central timestamps (n,) -> UTC; repeat flag marks the second 1-2am hour in fall."""
    # pandas ambiguous=True means the first (DST) occurrence, so the repeated hour is ~repeat
    ts = pd.to_datetime(local).dt.tz_localize(TZ, ambiguous=~repeat.to_numpy(dtype=bool), nonexistent="shift_forward")
    return ts.dt.tz_convert("UTC")


def read_lmp() -> pd.DataFrame:
    d = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(f"{IN_DIR}/lmp_*.parquet"))], ignore_index=True)
    return pd.DataFrame({
        "time": to_utc(d["SCEDTimestamp"], d["RepeatHourFlag"]),
        "market": "RT", "price_type": "LMP", "interval_minutes": 5,
        "location": d["SettlementPoint"], "price": d["LMP"],
    })


def read_spp() -> pd.DataFrame:
    d = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(f"{IN_DIR}/spp_*.parquet"))], ignore_index=True)
    return pd.DataFrame({
        "time": to_utc(hour_ending_start(d["DeliveryDate"], d["DeliveryHour"], d["DeliveryInterval"]), d["DSTFlag"]),
        "market": "RT", "price_type": "SPP", "interval_minutes": 15,
        "location": d["SettlementPoint"], "location_type": d["SettlementPointType"], "price": d["SettlementPointPrice"],
    })


def build() -> pd.DataFrame:
    lmp, spp = read_lmp(), read_spp()
    lmp["location_type"] = point_types(lmp["location"], spp)
    return finish(pd.concat([lmp, spp], ignore_index=True))


def point_types(location: pd.Series, spp: pd.DataFrame) -> pd.Series:
    """Settlement point type (n,): LZ_* -> "LZ"; other points take the type from the SPP file
    (hubs and nodes have one type per point); no match -> "UNKNOWN"."""
    types = spp[~spp["location"].str.startswith("LZ_")].drop_duplicates("location").set_index("location")["location_type"]
    return location.map(types).where(~location.str.startswith("LZ_"), "LZ").fillna("UNKNOWN")


def finish(out: pd.DataFrame) -> pd.DataFrame:
    """UTC times, categorical labels, canonical column order."""
    out["time"] = out["time"].dt.tz_convert("UTC")
    for c in ("market", "price_type", "location", "location_type"):
        out[c] = out[c].astype("category")
    return out[["time", "market", "price_type", "interval_minutes", "location", "location_type", "price"]]


def hour_ending_start(date: pd.Series, he: pd.Series, interval: pd.Series | None = None) -> pd.Series:
    """Hour-ending 1-24 (+ optional quarter 1-4) -> naive local interval start (n,)."""
    mins = (he - 1) * 60 + (0 if interval is None else (interval - 1) * 15)
    return pd.to_datetime(date) + pd.to_timedelta(mins, unit="min")


def read_year(year: int) -> pd.DataFrame:
    """Merge prices_<year>/ into the tidy schema (RT/DA SPP and system lambda)."""
    d = os.path.join(ERCOT_DATA, f"prices_{year}")
    rt = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(f"{d}/rt_spp_*.parquet"))], ignore_index=True)
    da = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(f"{d}/dam_spp_*.parquet"))], ignore_index=True)
    lam = pd.read_parquet(f"{d}/system_lambda.parquet")
    rt_out = pd.DataFrame({
        "time": to_utc(hour_ending_start(rt["DeliveryDate"], rt["DeliveryHour"], rt["DeliveryInterval"]), rt["DSTFlag"]),
        "market": "RT", "price_type": "SPP", "interval_minutes": 15,
        "location": rt["SettlementPoint"], "location_type": rt["SettlementPointType"], "price": rt["SettlementPointPrice"],
    })
    he = da["HourEnding"].str.slice(0, 2).astype(int)
    rt_loc = rt.rename(columns={"SettlementPoint": "location", "SettlementPointType": "location_type"})
    da_out = pd.DataFrame({
        "time": to_utc(hour_ending_start(da["DeliveryDate"], he), da["DSTFlag"]),
        "market": "DA", "price_type": "SPP", "interval_minutes": 60,
        "location": da["SettlementPoint"], "location_type": point_types(da["SettlementPoint"], rt_loc), "price": da["SettlementPointPrice"],
    })
    lam_out = pd.DataFrame({
        "time": to_utc(lam["SCEDTimestamp"], lam["RepeatedHourFlag"]),
        "market": "RT", "price_type": "lambda", "interval_minutes": 5,
        "location": "SYSTEM", "location_type": "SYSTEM", "price": lam["CappedSystemLambda"],
    })
    out = finish(pd.concat([rt_out, da_out, lam_out], ignore_index=True))
    return out.sort_values(["market", "price_type", "location", "location_type", "time"], ignore_index=True)


def check_year(df: pd.DataFrame) -> None:
    """Assert unique keys and strictly increasing time per (market, price_type, location, type)."""
    keys = ["market", "price_type", "location", "location_type"]
    assert not df.duplicated(keys + ["time"]).any(), "duplicate keys"
    dt = df.groupby(keys, observed=True)["time"].diff().dropna()
    assert (dt > pd.Timedelta(0)).all(), "time not strictly increasing"


def report_gaps(df: pd.DataFrame) -> None:
    """Print missing RT 15-min intervals (HB_BUSAVG) and the largest lambda gap; nothing is filled."""
    rt = df[(df.market == "RT") & (df.price_type == "SPP") & (df.location == "HB_BUSAVG")]
    full = pd.date_range(rt["time"].min(), rt["time"].max(), freq="15min")
    print("missing RT HB_BUSAVG UTC intervals:", [str(t) for t in full.difference(pd.DatetimeIndex(rt["time"]))])
    lam = df[df.price_type == "lambda"].sort_values("time")["time"].diff()
    print("largest system lambda gap:", lam.max(), "ending", df[df.price_type == "lambda"].sort_values("time")["time"].iloc[int(np.argmax(lam.to_numpy()))])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", type=int, default=None, help="merge prices_<year>/ instead of the sampled days")
    year = ap.parse_args().year
    if year is None:
        df = build()
        df.to_parquet(OUT, index=False)
        print(df.groupby("price_type", observed=True).size(), "rows ->", OUT)
        print("unmapped LMP locations:", (df.location_type == "UNKNOWN").sum())
    else:
        df = read_year(year)
        check_year(df)
        out = os.path.join(ERCOT_DATA, f"prices_{year}.parquet")
        df.to_parquet(out, index=False)
        print(df.groupby(["market", "price_type", "location_type"], observed=True).size(), "rows ->", out)
        lines = [f"# ERCOT {year} price quantiles ($/MWh)", "",
                 "Source: ERCOT public API (data_prep/fetch_ercot_prices.py): RT settlement point prices np6-905-cd/spp_node_zone_hub (15 min),",
                 "DAM settlement point prices np4-190-cd/dam_stlmnt_pnt_prices (hourly), SCED system lambda np6-322-cd/sced_system_lambda.",
                 f"Written by data_prep/ercot_prices.py --year {year}.", "", "| market | price | location | n | median | p95 | p99 | max |", "|---|---|---|---|---|---|---|---|"]
        for m, t, loc in [("RT", "SPP", "HB_BUSAVG"), ("DA", "SPP", "HB_BUSAVG"), ("RT", "lambda", "SYSTEM")]:
            p = df[(df.market == m) & (df.price_type == t) & (df.location == loc)]["price"]
            print(m, t, loc, "median %.2f p95 %.2f p99 %.2f max %.2f $/MWh" % (p.median(), p.quantile(.95), p.quantile(.99), p.max()))
            lines.append(f"| {m} | {t} | {loc} | {len(p)} | {p.median():.1f} | {p.quantile(.95):.1f} | {p.quantile(.99):.1f} | {p.max():.0f} |")
        with open(os.path.join(ERCOT_DATA, f"prices_{year}_summary.md"), "w") as f:
            f.write("\n".join(lines) + "\n")
        rt = df[(df.market == "RT") & (df.location == "HB_BUSAVG") & (df.price_type == "SPP")]
        n = rt.groupby(rt["time"].dt.tz_convert("America/Chicago").dt.date).size()
        print("RT intervals on DST/odd days:", n[n != 96].to_dict())
        report_gaps(df)
