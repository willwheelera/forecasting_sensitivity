"""Probe the ERCOT archive for NP3-565-CD: list one day's documents and open the first.
Run:  uv run python data_prep/probe_ercot_archive.py [--day 2018-01-15] [--emil NP3-565-CD]
"""
import argparse
import io
import zipfile

import pandas as pd
from fetch_ercot_load_forecast import build_client

ap = argparse.ArgumentParser()
ap.add_argument("--day", default="2018-01-15")
ap.add_argument("--emil", default="NP3-565-CD")
a = ap.parse_args()

client = build_client()
d = pd.Timestamp(a.day, tz="US/Central")
links = client._get_historical_data_links(a.emil, d, d + pd.Timedelta(days=1))
print(f"{len(links)} documents on {a.day}; first 3: {links[:3]}")
if links:
    doc_id = links[0][0].split("=")[-1]
    (buf, name), = client._bulk_download_documents([doc_id], a.emil)
    print("file:", name)
    try:
        with zipfile.ZipFile(buf) as z:
            for n in z.namelist():
                print("inner:", n)
            df = pd.read_csv(z.open(z.namelist()[0]))
    except zipfile.BadZipFile:
        buf.seek(0); df = pd.read_csv(buf)
    print(df.shape, list(df.columns))
    print(df.head(3).to_string())
