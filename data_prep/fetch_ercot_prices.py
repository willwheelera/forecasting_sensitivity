"""Fetch ERCOT real-time price and shadow-price datasets via the public API.

Uses the short-lived bearer token written by `ercot_auth.py` (run that first), so
no password is needed. If the token is missing or expired, this errors and asks
you to re-authenticate.

Datasets fetched (saved as parquet under OUT_DIR):
    /np6-787-cd/lmp_electrical_bus         LMP by electrical bus (SCED, 5-min)
    /np6-788-cd/lmp_node_zone_hub          LMP by node/zone/hub (SCED, 5-min)
    /np6-86-cd/shdw_prices_bnd_trns_const  Shadow prices on binding constraints (SCED)
    /np6-905-cd/spp_node_zone_hub          Settlement point prices (RT 15-min)

Username and subscription key are read from the environment:
    ERCOT_API_USERNAME
    ERCOT_PUBLIC_API_SUBSCRIPTION_KEY

Usage (after `uv run python data_prep/ercot_auth.py`):
    uv run python data_prep/fetch_ercot_prices.py [prices|shadow] [--year 2025] [--dry-run]
"""

import argparse
import json
import os
import time

import pandas as pd

from gridstatus.ercot_api.ercot_api import ErcotAPI

from data_prep.data_paths import ERCOT_DATA

TOKEN_PATH = os.path.expanduser("~/.ercot_token.json")
OUT_DIR = str(ERCOT_DATA)

# Each dataset: a save name, its endpoint, and which date filter the endpoint
# accepts. "sced" uses SCEDTimestampFrom/To (ISO datetimes); "delivery" uses
# deliveryDateFrom/To (calendar dates).
DATASETS = [
    ("lmp_electrical_bus", "/np6-787-cd/lmp_electrical_bus", "sced"),
    ("lmp_node_zone_hub", "/np6-788-cd/lmp_node_zone_hub", "sced"),
    ("shadow_prices", "/np6-86-cd/shdw_prices_bnd_trns_const", "sced"),
    ("spp_node_zone_hub", "/np6-905-cd/spp_node_zone_hub", "delivery"),
]

# Phase 1 scan: shadow prices are the congestion signal and small enough to pull
# for a whole year at once. The LMP/SPP tables (per-bus/point, 5-15 min) are
# drill-down-scale and reserved for targeted critical-day windows.
SCAN_DATASETS = [d for d in DATASETS if d[0] == "shadow_prices"]

# Phase 2 drill-down: settled/SCED prices for individual flagged days. Cheap
# node/zone/hub LMP + settlement-point prices; the ~19k-bus np6-787 feed is left
# out (reserved for targeted spatial-gradient work, not whole days).
PHASE2_DATASETS = [d for d in DATASETS
                   if d[0] in ("lmp_node_zone_hub", "spp_node_zone_hub")]


def load_token():
    """Read (token, expiry) from TOKEN_PATH; error if the token is expired."""
    with open(TOKEN_PATH) as f:
        cached = json.load(f)
    if time.time() >= cached["expiry"]:
        raise RuntimeError("Cached token expired; re-run data_prep/ercot_auth.py.")
    return cached["token"], cached["expiry"]


def build_client():
    """Build an ErcotAPI client backed by the cached token (no password used)."""
    token, expiry = load_token()
    client = ErcotAPI(password="unused")
    client.token = token
    client.token_expiry = expiry
    return client


def date_filters(time_kind, start, end):
    """Build the endpoint-specific date filter params for [start, end]."""
    format_str = "%Y-%m-%dT%H:%M:%S" if time_kind == "sced" else "%Y-%m-%d"
    key_prefix = "SCEDTimestamp" if time_kind == "sced" else "deliveryDate"
    return {
        f"{key_prefix}From": start.strftime(format_str),
        f"{key_prefix}To": end.strftime(format_str),
    }


def fetch_dataset(client, endpoint, time_kind, start, end, max_pages=None):
    """Fetch one dataset over [start, end] and return it as a DataFrame.

    If max_pages is set, pagination stops early (the result may be partial).
    """
    params = date_filters(time_kind, start, end)
    return client.hit_ercot_api(
        endpoint=endpoint, verbose=True, max_pages=max_pages, **params
    )


def save_dataset(df, name, tag):
    """Write a fetched dataset to OUT_DIR as parquet, tagged by the caller."""
    os.makedirs(OUT_DIR, exist_ok=True)
    path = os.path.join(OUT_DIR, f"{name}_{tag}.parquet")
    df.to_parquet(path)
    print(f"  saved {len(df)} rows -> {path}")


def fetch_window(client, datasets, start, end, tag):
    """Fetch the given datasets over [start, end], saving one parquet per
    dataset tagged by `tag`. Skips datasets already saved for this tag.
    """
    for name, endpoint, time_kind in datasets:
        path = os.path.join(OUT_DIR, f"{name}_{tag}.parquet")
        if os.path.exists(path):
            print(f"Skipping {name} {tag} (already saved)")
            continue
        print(f"Fetching {name} [{start} .. {end}]")
        df = fetch_dataset(client, endpoint, time_kind, start, end)
        save_dataset(df, name, tag)


def fetch_window_dryrun(client, datasets, start, end, max_pages=1):
    """Fetch a capped slice of each dataset and report sizes; saves nothing.

    A plumbing check for auth, the date filter, and rough row counts before a
    real fetch.
    """
    for name, endpoint, time_kind in datasets:
        df = fetch_dataset(client, endpoint, time_kind, start, end, max_pages)
        print(f"  dry run {name}: {len(df)} rows in <= {max_pages} page(s)")


def window(date, duration):
    """[start, end] Timestamps spanning one calendar `duration` from `date`.

    duration is "day" or "year"; the window runs from midnight US/Central to one
    second before the next period begins.
    """
    start = pd.Timestamp(date, tz="US/Central")
    span = pd.DateOffset(days=1) if duration == "day" else pd.DateOffset(years=1)
    return start, start + span - pd.Timedelta(seconds=1)


def scan_year(year=2025, dry_run=False):
    """Fetch the Phase 1 scan datasets for a full year in a single window.

    Shadow prices are small enough to pull in one call and save as one file per
    dataset, tagged by year. dry_run reports sizes without writing.
    """
    client = build_client()
    # A dry run asks for one day only: a full year fits in one page, so a one-page
    # year request would be the whole download.
    start, end = window(f"{year}-01-01", "day" if dry_run else "year")
    if dry_run:
        fetch_window_dryrun(client, SCAN_DATASETS, start, end)
    else:
        fetch_window(client, SCAN_DATASETS, start, end, str(year))


# Full-year price series at hubs and load zones (not resource nodes), for comparing
# model prices with observed ones. One request per settlement point keeps each
# response small; each point is saved on its own so an expired token loses nothing.
HUBS_ZONES = ["HB_NORTH", "HB_HOUSTON", "HB_WEST", "HB_SOUTH", "HB_PAN", "HB_BUSAVG",
              "HB_HUBAVG", "LZ_AEN", "LZ_CPS", "LZ_HOUSTON", "LZ_LCRA", "LZ_NORTH",
              "LZ_RAYBN", "LZ_SOUTH", "LZ_WEST"]
PRICE_SERIES = [
    ("rt_spp", "/np6-905-cd/spp_node_zone_hub", "delivery"),   # real-time, 15 min
    ("dam_spp", "/np4-190-cd/dam_stlmnt_pnt_prices", "delivery"),  # day-ahead, hourly
]
SYSTEM_LAMBDA = ("system_lambda", "/np6-322-cd/sced_system_lambda", "sced")  # SCED, ~5 min


def fetch_prices_year(year=2025, dry_run=False):
    """Fetch a year of RT and DAM settlement point prices at HUBS_ZONES plus SCED
    system lambda into ERCOT_DATA/prices_{year}/, one parquet per (series, point).

    Existing files are skipped, so rerunning after a token expiry resumes.
    """
    client = build_client()
    out = os.path.join(OUT_DIR, f"prices_{year}")
    # A dry run asks for one day only: a full year fits in one page, so a one-page
    # year request would be the whole download.
    start, end = window(f"{year}-01-01", "day" if dry_run else "year")
    jobs = [(n, e, k, pt) for n, e, k in PRICE_SERIES for pt in HUBS_ZONES]
    jobs.append((*SYSTEM_LAMBDA, None))
    for name, endpoint, kind, point in jobs:
        tag = f"{name}_{point}" if point else name
        path = os.path.join(out, f"{tag}.parquet")
        if os.path.exists(path):
            print(f"Skipping {tag} (already saved)")
            continue
        params = date_filters(kind, start, end)
        if point:
            params["settlementPoint"] = point
        df = client.hit_ercot_api(endpoint=endpoint, verbose=False, **params)
        if dry_run:
            col = "SettlementPoint" if "SettlementPoint" in df.columns else None
            pts = sorted(df[col].unique()) if col else "-"
            print(f"dry run {tag}: {len(df)} rows for one day; points {pts}")
            continue
        if df.empty:
            print(f"WARNING: {tag} returned no rows; not saved")
            continue
        os.makedirs(out, exist_ok=True)
        df.to_parquet(path)
        print(f"  saved {len(df)} rows -> {path}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("what", nargs="?", default="prices", choices=["prices", "shadow"],
                    help="prices: year of hub/zone RT + DAM SPP and system lambda; "
                         "shadow: year of constraint shadow prices")
    ap.add_argument("--year", type=int, default=2025)
    ap.add_argument("--dry-run", action="store_true",
                    help="Fetch one day per request and print row counts; write nothing.")
    a = ap.parse_args()
    if a.what == "prices":
        fetch_prices_year(a.year, a.dry_run)
    else:
        scan_year(a.year, a.dry_run)
