"""Parse the NYISO zonal LBMP archives (DA and RT) into one tidy parquet.

Input: results/nyiso_prices/raw/{YYYYMM}01{damlbmp,rtlbmp}_zone_csv.zip (one CSV per day).
Output: results/nyiso_prices/prices.parquet with columns
  market (DA/RT), time (local prevailing time, naive), zone, ptid,
  lbmp, losses, congestion ($/MWh), scarcity (bool, RT files that report it; else NA).
Columns are read by position because the header text changes across years.
"""
import io
import zipfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1] / "results" / "nyiso_prices"
NAMES = ["time", "zone", "ptid", "lbmp", "losses", "congestion", "scarcity"]


def read_zip(path: Path, market: str) -> pd.DataFrame:
    frames = []
    with zipfile.ZipFile(path) as z:
        for name in sorted(z.namelist()):
            raw = z.read(name)
            df = pd.read_csv(io.BytesIO(raw), header=0, names=NAMES[: raw.split(b"\n", 1)[0].count(b",") + 1])
            frames.append(df)
    df = pd.concat(frames, ignore_index=True)
    if "scarcity" not in df:
        df["scarcity"] = pd.NA
    df["scarcity"] = df["scarcity"].map({"Y": True, "N": False}).astype("boolean")
    df["time"] = pd.to_datetime(df["time"], format="%m/%d/%Y %H:%M")
    df["market"] = market
    return df


def main() -> None:
    out = []
    for kind, market in [("damlbmp", "DA"), ("rtlbmp", "RT")]:
        for p in sorted((ROOT / "raw").glob(f"*{kind}_zone_csv.zip")):
            out.append(read_zip(p, market))
    df = pd.concat(out, ignore_index=True)
    df = df[["market", "time", "zone", "ptid", "lbmp", "losses", "congestion", "scarcity"]]
    df["market"] = df["market"].astype("category")
    df["zone"] = df["zone"].astype("category")
    df["ptid"] = df["ptid"].astype("int32")
    for c in ["lbmp", "losses", "congestion"]:
        df[c] = df[c].astype("float32")
    df.to_parquet(ROOT / "prices.parquet", index=False)

    lines = ["# NYISO zonal LBMP, DA and RT", "", f"rows: {len(df):,}", ""]
    g = df.groupby("market", observed=True)
    s = pd.DataFrame({"first": g["time"].min(), "last": g["time"].max(), "rows": g.size(),
                      "zones": g["zone"].nunique(), "days": g["time"].apply(lambda t: t.dt.normalize().nunique()),
                      "scarcity_Y": g["scarcity"].sum()})
    lines += ["```\n" + s.to_string() + "\n```", "", "Zones: " + ", ".join(sorted(df["zone"].unique()))]
    (ROOT / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
