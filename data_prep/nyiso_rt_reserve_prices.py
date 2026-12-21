"""Download NYISO real-time ancillary service prices (MIS rtasp, 5-minute, per zone) for Jun-Sep of the given years and
write the statewide 30-minute operating reserve price series.

Source: http://mis.nyiso.com/public/csv/rtasp/<YYYYMM01>rtasp_csv.zip (public, no login); raw zips cached in
data/nyiso_raw/rtasp/. The zonal 30-minute reserve price is the NYCA price plus non-negative locational adders, so the
statewide (NYCA) price at an interval is the minimum over the 11 zones.
Writes data/nyiso_rtasp_30min.parquet: one row per 5-minute interval, columns time (EST/EDT wall clock), price_nyca ($/MWh).
Usage: uv run python data_prep/nyiso_rt_reserve_prices.py 2024 2025
"""
import io
import sys
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "nyiso_raw" / "rtasp"
URL = "http://mis.nyiso.com/public/csv/rtasp/{ym}01rtasp_csv.zip"


def fetch(ym):
    """Path of the cached monthly zip for `ym` ('YYYYMM'), downloading it if missing."""
    path = RAW / f"{ym}.zip"
    if not path.exists():
        RAW.mkdir(parents=True, exist_ok=True)
        path.write_bytes(urllib.request.urlopen(URL.format(ym=ym), timeout=120).read())
    return path


def read_month(path):
    """(T,) Series of the statewide 30-minute reserve price ($/MWh) per 5-minute stamp: min over zones."""
    with zipfile.ZipFile(path) as z:
        df = pd.concat([pd.read_csv(io.BytesIO(z.read(n))) for n in sorted(z.namelist()) if n.endswith(".csv")])
    df["time"] = pd.to_datetime(df["Time Stamp"], format="%m/%d/%Y %H:%M:%S")
    return df.groupby("time")["30 Min Operating Reserve ($/MWHr)"].min()


if __name__ == "__main__":
    years = [int(y) for y in sys.argv[1:]] or [2024, 2025]
    s = pd.concat([read_month(fetch(f"{y}{m:02d}")) for y in years for m in (6, 7, 8, 9)])
    out = s[~s.index.duplicated()].rename("price_nyca").reset_index()  # DST fall-back stamps are outside Jun-Sep
    out.to_parquet(ROOT / "data" / "nyiso_rtasp_30min.parquet")
    print(len(out), "intervals", out.time.min(), out.time.max())
