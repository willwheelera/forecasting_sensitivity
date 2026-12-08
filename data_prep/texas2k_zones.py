"""Load-weighted centre (lat, lon) of each ERCOT weather zone from the Texas2k synthetic grid, for the distance analysis.

Reads data/Texas2k_series2025/Texas2k_series25_case1_summerpeak/*.AUX (PowerWorld text, about 5 MB):
  Area        Number, Name (the 8 ERCOT weather zones)
  Substation  Number, Latitude, Longitude
  Bus         Number, SubNumber (substation of the bus)
  Load        BusNum, SMW (MW), AreaNumber
The zone centre is the mean substation coordinate of its loads, weighted by load MW (a flat-earth mean is fine at this
scale). Texas2k is synthetic: its buses are placed on real substation sites, but the load split is a model, not ERCOT's.

Writes data/ercot_zone_coords.csv: zone, lat, lon, load_mw  (zone codes as in the ERCOT error data).

Run:  uv run python data_prep/texas2k_zones.py
"""

import re
import shlex
from pathlib import Path

import pandas as pd

DATA = Path(__file__).resolve().parents[1] / "data"
AUX = next((DATA / "Texas2k_series2025" / "Texas2k_series25_case1_summerpeak").glob("*.AUX"))
ZONE_CODE = {"Far West": "FWEST", "North": "NORTH", "West": "WEST", "South": "SOUTH", "North Central": "NCENT",
             "South Central": "SCENT", "Coast": "COAST", "East": "EAST"}


def section(lines, name):
    """DataFrame of the AUX object section `name (fields)` { rows }: header fields may span lines; rows are shlex-split."""
    k = next(i for i, l in enumerate(lines) if l.startswith(name + " ("))
    head = ""
    while not lines[k].rstrip().endswith(")"):
        head += lines[k].strip()
        k += 1
    head += lines[k].strip()
    fields = [f.strip() for f in re.search(r"\((.*)\)", head).group(1).split(",")]
    rows = []
    k += 2  # skip the "{"
    while lines[k].strip() != "}":
        rows.append(shlex.split(lines[k])[: len(fields)])
        k += 1
    return pd.DataFrame(rows, columns=fields)


if __name__ == "__main__":
    lines = AUX.read_text(errors="replace").splitlines()
    area = section(lines, "Area").set_index("Number").Name.map(ZONE_CODE)
    sub = section(lines, "Substation").set_index("Number")[["Latitude", "Longitude"]].astype(float)
    bus = section(lines, "Bus").set_index("Number").SubNumber
    load = section(lines, "Load")
    load["zone"] = load.AreaNumber.map(area)
    load["mw"] = load.SMW.astype(float)
    load = load[load.Status.str.strip() == "Closed"] if "Status" in load else load
    s = sub.loc[load.BusNum.map(bus).to_numpy()].reset_index(drop=True)
    d = pd.DataFrame({"zone": load.zone.to_numpy(), "mw": load.mw.to_numpy(), "lat": s.Latitude, "lon": s.Longitude})
    out = d.groupby("zone").apply(lambda g: pd.Series({"lat": (g.lat * g.mw).sum() / g.mw.sum(),
                                                       "lon": (g.lon * g.mw).sum() / g.mw.sum(), "load_mw": g.mw.sum()}),
                                  include_groups=False).round(4)
    assert set(out.index) == set(ZONE_CODE.values()), out.index
    out.to_csv(DATA / "ercot_zone_coords.csv")
    print(out.to_string())
