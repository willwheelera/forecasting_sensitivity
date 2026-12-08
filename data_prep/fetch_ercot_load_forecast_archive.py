"""Fetch ERCOT's seven-day load forecast by weather zone (NP3-565-CD) from the data-product ARCHIVE.

The queryable API only reaches back to 2023-12; the archive goes back to 2017-07. Same product and
columns as fetch_ercot_load_forecast.py, but the archive files carry no posting time, so
PostedDatetime is taken from the document listing (US/Central, as listed). DeliveryDate and
HourEnding are kept as the raw strings in the files (e.g. "01/15/2018", "1:00").

Writes data/ERCOT_history/load_forecast_archive/lf_by_weather_zone_<YYYY-MM>.parquet, one file per month
of posting time; finished months are skipped, so a run can be restarted after the token expires.

Run (from data_prep/, after ercot_auth.py):
    uv run python fetch_ercot_load_forecast_archive.py [--start 2017-07] [--end 2023-11]
Try one month first:  --start 2018-01 --end 2018-01
"""

import argparse
import time
import zipfile
from pathlib import Path

import pandas as pd

from fetch_ercot_load_forecast import build_client

EMIL = "NP3-565-CD"
OUT_DIR = Path(__file__).resolve().parents[1] / "data" / "ERCOT_history" / "load_forecast_archive"


def read_doc(buf):
    """One downloaded document (a zip holding one csv) as a DataFrame."""
    with zipfile.ZipFile(buf) as z:
        return pd.read_csv(z.open(z.namelist()[0]))


def with_retry(fn, *a, tries=8):
    """Call fn, sleeping and retrying on HTTP 429 (rate limit), with growing waits."""
    import requests
    for k in range(tries):
        try:
            return fn(*a)
        except (requests.exceptions.ConnectionError, requests.exceptions.ChunkedEncodingError) as e:  # connection reset
            if k == tries - 1:
                raise
            print(f"  connection dropped ({type(e).__name__}); retrying in 30s", flush=True)
            time.sleep(30)
        except requests.exceptions.HTTPError as e:
            if e.response is None or e.response.status_code != 429 or k == tries - 1:
                raise
            print("  headers:", {h: v for h, v in e.response.headers.items() if "limit" in h.lower() or "retry" in h.lower()}, flush=True)
            wait = 30 * (k + 1)
            print(f"  429 rate limit; sleeping {wait}s", flush=True)
            time.sleep(wait)


CHUNK = 1000  # documents per download request (the API's maximum; a month is about 720)


def fetch_month(client, m, cache_dir):
    """All forecasts posted in month `m`: one listing request, then downloads in chunks of CHUNK."""
    start, end = (x.tz_localize("US/Central") for x in (m.start_time, (m + 1).start_time))
    links = with_retry(client._get_historical_data_links, EMIL, start, end)
    if not links:
        return None
    links.sort(key=lambda l: l[1])
    parts = []
    for i in range(0, len(links), CHUNK):
        chunk = links[i : i + CHUNK]
        cpath = cache_dir / f"{m}_{i // CHUNK:03d}.parquet"
        if cpath.exists():
            parts.append(pd.read_parquet(cpath))
            continue
        files = with_retry(client._bulk_download_documents, [u.split("=")[-1] for u, _ in chunk], EMIL)
        dfs = []
        for (buf, _), (_, p) in zip(files, chunk):
            df = read_doc(buf)
            df.insert(0, "PostedDatetime", pd.Timestamp(p))
            dfs.append(df)
        d = pd.concat(dfs, ignore_index=True)
        d.to_parquet(cpath)
        parts.append(d)
        time.sleep(2)  # stay under ERCOT's rate limit
    return pd.concat(parts, ignore_index=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--start", default="2017-07")
    ap.add_argument("--end", default="2026-11")
    args = ap.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for m in pd.period_range(args.start, args.end, freq="M"):
        path = OUT_DIR / f"lf_by_weather_zone_{m}.parquet"
        if path.exists():
            print(f"skip {m} (saved)", flush=True)
            continue
        client = build_client()  # raises if the cached token has expired
        cache_dir = OUT_DIR / "chunks"
        cache_dir.mkdir(exist_ok=True)
        df = fetch_month(client, m, cache_dir)
        if df is None:
            print(f"{m}: no documents", flush=True)
            continue
        df.to_parquet(path)
        print(f"{m}: {len(df)} rows -> {path.name}", flush=True)
