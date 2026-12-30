"""NY generator summer and winter net capacities from EIA-860 (2019, the year of the UW PERFORM NY case).

Source: EIA Form EIA-860 2019 detailed data, https://www.eia.gov/electricity/data/eia860/, files released 2020-09-15,
downloaded manually by the user because eia.gov blocks scripted downloads (extracted to data/eia8602019/).
Reads 3_1_Generator_Y2019.xlsx, sheet "Operable", keeps State == NY and writes data/eia860/ny_ratings_2019.parquet with columns
plant_code, generator_id, unit_code, prime_mover, summer_mw, winter_mw, nameplate_mw. The table documents that the NY case Pmax equals EIA-860 2019
nameplate (season-neutral; tests/test_ny_case.py), which is why neither season applies seasonal ratings to the case units.

Run:  uv run python data_prep/eia860_ratings.py
"""

from pathlib import Path

import pandas as pd

DATA = Path(__file__).resolve().parents[1] / "data"
SRC = DATA / "eia8602019" / "3_1_Generator_Y2019.xlsx"
OUT = DATA / "eia860" / "ny_ratings_2019.parquet"


def ny_generators(src=SRC):
    """DataFrame (n NY units) plant_code (int), generator_id (str), unit_code (str or None), prime_mover (str), summer_mw, winter_mw, nameplate_mw (float, MW)."""
    d = pd.read_excel(src, sheet_name="Operable", header=1, engine="openpyxl")
    d = d[d.State == "NY"]
    num = lambda c: pd.to_numeric(d[c], errors="coerce")
    return pd.DataFrame(dict(plant_code=d["Plant Code"].astype(int), generator_id=d["Generator ID"].astype(str),
                             unit_code=d["Unit Code"].where(d["Unit Code"].isna(), d["Unit Code"].astype(str)), prime_mover=d["Prime Mover"].astype(str), summer_mw=num("Summer Capacity (MW)"),
                             winter_mw=num("Winter Capacity (MW)"), nameplate_mw=num("Nameplate Capacity (MW)"))).reset_index(drop=True)


if __name__ == "__main__":
    t = ny_generators()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    t.to_parquet(OUT)
    print(f"{len(t)} NY units -> {OUT}; summer {t.summer_mw.sum():.0f} MW, winter {t.winter_mw.sum():.0f} MW")
