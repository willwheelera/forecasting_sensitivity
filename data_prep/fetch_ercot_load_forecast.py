"""Fetch ERCOT's seven-day load forecast by weather zone (NP3-565-CD) via the public API.

Uses the bearer token written by `ercot_auth.py` (run that first; it lasts about an hour, so a long
fetch may need a re-authentication and can then simply be restarted: finished months are skipped).
The username and subscription key come from the environment:
    ERCOT_API_USERNAME, ERCOT_PUBLIC_API_SUBSCRIPTION_KEY

ERCOT posts a new forecast every hour, each covering the next 168 hours, so a row is one
(posted time, delivery hour, model). All lead times are kept; the day-ahead forecast is chosen later,
when the forecast is paired with actual load. The InUseFlag column is kept; filter on it when pairing with actual load.
MW, hour-ending, US/Central.

Writes data/ERCOT_history/load_forecast/lf_by_weather_zone_<YYYY-MM>.parquet, one file per month of
posting time (the API's history is limited, so check the earliest month with --dry-run).

Run:  uv run python data_prep/fetch_ercot_load_forecast.py [--start 2023-12] [--end 2026-10] [--dry-run] [--probe] [--find-start]
"""

import argparse
import json
import os
import time
from pathlib import Path

import pandas as pd
from gridstatus.ercot_api.ercot_api import ErcotAPI

ENDPOINT = "/np3-565-cd/lf_by_model_weather_zone"
TOKEN_PATH = os.path.expanduser("~/.ercot_token.json")
OUT_DIR = Path(__file__).resolve().parents[1] / "data" / "ERCOT_history" / "load_forecast"
FMT = "%Y-%m-%dT%H:%M:%S"


def build_client():
    """ErcotAPI client backed by the cached token, with no password."""
    with open(TOKEN_PATH) as f:
        cached = json.load(f)
    if time.time() >= cached["expiry"]:
        raise RuntimeError("Cached token expired; re-run data_prep/ercot_auth.py.")
    client = ErcotAPI(password="unused")
    client.token, client.token_expiry = cached["token"], cached["expiry"]
    return client


def fetch_month(client, month, max_pages=None):
    """All forecasts posted during `month` (a pd.Period), as a DataFrame."""
    start = month.start_time.tz_localize("US/Central")
    end = (month + 1).start_time.tz_localize("US/Central") - pd.Timedelta(seconds=1)
    return client.hit_ercot_api(
        endpoint=ENDPOINT, verbose=True, max_pages=max_pages,
        postedDatetimeFrom=start.strftime(FMT), postedDatetimeTo=end.strftime(FMT),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--start", default="2023-12")
    ap.add_argument("--end", default=str(pd.Timestamp.now().to_period("M")))
    ap.add_argument("--dry-run", action="store_true", help="one page of the first month, saves nothing")
    ap.add_argument("--probe", action="store_true", help="one page per month in --start..--end, newest first; saves nothing")
    ap.add_argument("--find-start", action="store_true", help="bisect for the earliest month with data; saves nothing")
    args = ap.parse_args()

    client = build_client()
    months = pd.period_range(args.start, args.end, freq="M")
    if args.find_start:
        has = lambda m: len(fetch_month(client, m, max_pages=1)) > 0
        lo, hi = 0, len(months) - 1  # assumes data is continuous from some month to the end
        if has(months[lo]):
            print(f"FIRST {months[lo]} (the start month already has data)")
            raise SystemExit
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if has(months[mid]):
                hi = mid
            else:
                lo = mid
            print(f"BISECT empty up to {months[lo]}, data from {months[hi]}")
        print(f"FIRST {months[hi]} (last empty month {months[lo]})")
        raise SystemExit
    if args.probe:
        for m in reversed(months):
            df = fetch_month(client, m, max_pages=1)
            first = df["PostedDatetime"].min() if len(df) else None
            print(f"PROBE {m}: {len(df)} rows, earliest posted {first}")
        raise SystemExit
    if args.dry_run:
        df = fetch_month(client, months[0], max_pages=1)
        print(f"{months[0]}: {len(df)} rows in one page; columns {list(df.columns)}")
        print(df.head(3).to_string())
        raise SystemExit
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for m in months:
        path = OUT_DIR / f"lf_by_weather_zone_{m}.parquet"
        if path.exists():
            print(f"skip {m} (saved)")
            continue
        df = fetch_month(client, m)
        df.to_parquet(path)
        print(f"{m}: {len(df)} rows -> {path.name}")
