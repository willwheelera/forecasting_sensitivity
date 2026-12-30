"""Share of summer (Jun-Sep; argument `winter`: Dec-Feb) hours ending 17-20 whose hourly mean RTORPA exceeds 1 $/MWh, per year.

Input: data/ERCOT_history/ordc/ordc_<year>.parquet (one row per SCED run, ~5 min, built by ercot_ordc.py).
Hour ending h covers timestamps in [h-1, h) o'clock, so hours ending 17-20 are timestamp hours 16-19.
The adder is averaged over all SCED runs in the clock hour (RTORPA, $/MWh); hours with no runs are absent.
"""
import sys

import pandas as pd

MONTHS = [12, 1, 2] if "winter" in sys.argv[1:] else [6, 7, 8, 9]   # `winter` argument: Dec-Feb of the file years (default Jun-Sep, as before)

for y in (2024, 2025):
    d = pd.read_parquet(f"data/ERCOT_history/ordc/ordc_{y}.parquet", columns=["timestamp", "RTORPA"])
    d = d[d.timestamp.dt.month.isin(MONTHS) & d.timestamp.dt.hour.isin([16, 17, 18, 19])]
    h = d.groupby(d.timestamp.dt.floor("h")).RTORPA.mean()
    print(f"{y}: {len(h)} hours, share hourly-mean RTORPA > 1 $/MWh = {100 * (h > 1).mean():.2f}% ({int((h > 1).sum())} hours)")
