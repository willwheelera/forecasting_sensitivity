"""Bus -> ERCOT weather zone and coordinates for the Texas2k Series25 summer-peak case.

Reads the case's AUX file (as data_prep/texas2k_zones.py): Bus (Number, SubNumber) and Substation (Number, Latitude,
Longitude), so each bus sits at its substation. Zone = the case's bus area column (1..8), named as in
data_prep/texas2k_zones.py (Area section of the AUX). Checks that every case bus is found.

Writes data/Texas2k_series2025/bus_zones.csv: bus (case bus number), zone (ERCOT code), lat, lon.

Run:  uv run python data_prep/texas2k_bus_coords.py
"""

import pandas as pd

from lmpsens import matpower as mp
from texas2k_zones import AUX, DATA, ZONE_CODE, section

if __name__ == "__main__":
    lines = AUX.read_text(errors="replace").splitlines()
    area = section(lines, "Area").set_index("Number").Name.map(ZONE_CODE)
    area.index = area.index.astype(int)
    sub = section(lines, "Substation").set_index("Number")[["Latitude", "Longitude"]].astype(float)
    bus = section(lines, "Bus").set_index("Number").SubNumber
    bus.index = bus.index.astype(int)
    case = mp.read_matpower(mp.TEXAS2K)
    ids = case.bus_ids
    s = sub.loc[bus.loc[ids].to_numpy()]
    out = pd.DataFrame({"bus": ids, "zone": area.loc[case.bus[:, 6].astype(int)].to_numpy(),
                        "lat": s.Latitude.to_numpy(), "lon": s.Longitude.to_numpy()})
    assert out.notna().all().all() and len(out) == len(ids)
    out.to_csv(DATA / "Texas2k_series2025" / "bus_zones.csv", index=False)
    print(out.groupby("zone").agg(n=("bus", "size"), lat=("lat", "mean"), lon=("lon", "mean")).round(2))
