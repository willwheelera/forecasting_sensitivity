"""Convert ERCOT NP6-792-ER (Historical RT ORDC and Reliability Deployment Price Adders and Reserves, annual xlsx) to parquet.

Reads data/ERCOT_history/ordc/RTM_ORDC_REL_DPLY_PRC_ADDR_RSRV_<year>.xlsx (public download, MIS report type 13231) and writes
data/ERCOT_history/ordc/ordc_<year>.parquet: one row per SCED run (about 5 minutes; 12 monthly sheets, header on row 9), columns stripped
(RTORPA online reserve price adder $/MWh, RTOLCAP online reserves MW, RTOFFCAP offline reserves MW, ...).
Usage: uv run python data_prep/ercot_ordc.py 2024 2025
"""
import sys
from pathlib import Path

import pandas as pd

D = Path(__file__).resolve().parents[1] / "data" / "ERCOT_history" / "ordc"

if __name__ == "__main__":
    for y in sys.argv[1:]:
        sheets = pd.read_excel(D / f"RTM_ORDC_REL_DPLY_PRC_ADDR_RSRV_{y}.xlsx", sheet_name=None, skiprows=8, engine="openpyxl")
        df = pd.concat(sheets.values(), ignore_index=True)
        df.columns = [str(c).strip() for c in df.columns]
        df = df.rename(columns={"SCED Timestamp": "timestamp"}).dropna(subset=["timestamp"])
        df.to_parquet(D / f"ordc_{y}.parquet")
        print(y, df.shape, df.columns.tolist())
