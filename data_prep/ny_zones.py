"""Bus -> NYISO load zone map for the UW PERFORM NY 2019 on-peak case, with load shares checked against NYISO.

Source: data/UW_PERFORM_NY/Auxilliary_Perform_NY/NYISO_MOD2MAP.xlsx, sheet "BUS SUB" (1576 rows, one per bus):
BUSNUM, substation name/coordinates/county, NYISOZONE letter A..K. The letters are NYISO's standard zone letters
(A WEST, B GENESE, C CENTRL, D NORTH, E MHKVL, F CAPITL, G HUDVL, J NYC, K LONGIL; H and I are swapped in this file, see LETTER). The case's own
bus area/zone columns are not NYISO zones (numbers 66..), so they are not used.

Compares each zone's share of case load (Pd, MW) with its share of NYISO integrated load (data/nyiso_errors.parquet,
`actual`, MW) averaged over 2019 summer (Jun-Aug) hours 13-18.

Writes data/UW_PERFORM_NY/bus_zones.csv: bus (case bus number), zone (NYISO code), lat, lon.

Run:  uv run python data_prep/ny_zones.py
"""

from pathlib import Path

import numpy as np
import pandas as pd

from lmpsens import matpower as mp

DATA = Path(__file__).resolve().parents[1] / "data"
MAP = DATA / "UW_PERFORM_NY" / "Auxilliary_Perform_NY" / "NYISO_MOD2MAP.xlsx"
ZONES = ["WEST", "GENESE", "CENTRL", "NORTH", "MHKVL", "CAPITL", "HUDVL", "MILLWD", "DUNWOD", "NYC", "LONGIL"]
LETTER = dict(zip("ABCDEFGHIJK", ZONES))
# In this file H and I are swapped relative to the standard order: DUNWOODIE (buses 593, 1500, 1501) and SPRAIN BROOK
# (594, 1502), lat ~40.94, carry H; MILLWOOD (897), BUCHANAN (900, 1525), ARMAWALK/KATONAH (903, 904), lat ~41.2, carry I.
LETTER["H"], LETTER["I"] = "DUNWOD", "MILLWD"

if __name__ == "__main__":
    m = pd.read_excel(MAP, sheet_name="BUS SUB", engine="openpyxl")
    out = pd.DataFrame({"bus": m.BUSNUM.astype(int), "zone": m.NYISOZONE.map(LETTER),
                        "lat": m.LATITUDE, "lon": m.LONGITUDE})
    case = mp.read_matpower(mp.NY_ONPEAK)
    assert set(out.bus) == set(case.bus_ids) and out.zone.notna().all() and len(out) == len(case.bus_ids)
    out.to_csv(DATA / "UW_PERFORM_NY" / "bus_zones.csv", index=False)

    pd_mw = pd.Series(case.bus[:, 2], index=case.bus_ids)
    case_load = pd_mw.groupby(out.set_index("bus").zone).sum().reindex(ZONES)
    e = pd.read_parquet(DATA / "nyiso_errors.parquet")
    sel = e[(e.t.dt.year == 2019) & e.t.dt.month.isin([6, 7, 8]) & e.t.dt.hour.between(13, 18)]
    ny = sel.groupby("zone").actual.mean().reindex(ZONES)
    t = pd.DataFrame({"case_MW": case_load, "case_share": case_load / case_load.sum(),
                      "nyiso_MW": ny, "nyiso_share": ny / ny.sum(), "n_bus": out.zone.value_counts().reindex(ZONES)})
    print("case shares use Pd only (excludes ~1.64 GW fixed withdrawal at buses 651, 799)")
    print(t.round(3).to_string())
    print(f"total case load {case_load.sum():.0f} MW, NYISO {ny.sum():.0f} MW")
