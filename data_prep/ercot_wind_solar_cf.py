"""ERCOT Jul-Aug 2025 mean wind and solar capacity factor by hour-starting hour (0-23), from the Fuel Mix Report
(data/ERCOT_history/fuel_mix/IntGenbyFuel2025.xlsx, sheets Jul and Aug, MWh per 15 min, columns labelled by interval end) and the
operational capacity of the July 2025 Capacity Changes report (CapChanges_July_2025.xlsx, 'Cumulative MW Operational', 2025 row).
CF(h) = mean over days of (MWh in the four intervals of hour h) / capacity MW. Writes data/ERCOT_history/wind_solar_cf_julaug2025.parquet
(columns hour, wind_cf, solar_cf, wind_mw, solar_mw). Run: uv run python data_prep/ercot_wind_solar_cf.py"""
from pathlib import Path

import numpy as np
import pandas as pd

D = Path(__file__).resolve().parents[1] / "data" / "ERCOT_history"


def capacity_mw(sheet):
    """Operational capacity, MW, of the 2025 row of the sheet's Year table in the July 2025 capacity report."""
    c = pd.read_excel(D / "fuel_mix" / "CapChanges_July_2025.xlsx", sheet, header=None, usecols=range(3), engine="openpyxl")
    r = c[c[0] == 2025].iloc[0]
    return float(r[2])


def hourly_mean_mw(fuel, sheets=("Jul", "Aug")):
    """(24,) mean MW at hour-starting h (0..23) over Jul-Aug 2025 days, summing the four 15-min MWh values of the hour."""
    d = pd.concat([pd.read_excel(D / "fuel_mix" / "IntGenbyFuel2025.xlsx", m, engine="openpyxl") for m in sheets])
    x = d[d.Fuel == fuel].iloc[:, 4:100].to_numpy(float)  # (days, 96) intervals ending 0:15 ... 0:00
    return x.reshape(len(x), 24, 4).sum(2).mean(0)


def main():
    import sys
    winter = "--season" in sys.argv and sys.argv[sys.argv.index("--season") + 1] == "winter"  # Dec, Jan, Feb 2025 sheets (capacity: the July 2025 report)
    sheets, out = (("Dec", "Jan", "Feb"), "wind_solar_cf_winter2025.parquet") if winter else (("Jul", "Aug"), "wind_solar_cf_julaug2025.parquet")
    cap = dict(wind=capacity_mw("Wind Chart"), solar=capacity_mw("Solar Chart"))
    mw = dict(wind=hourly_mean_mw("Wind", sheets), solar=hourly_mean_mw("Solar", sheets))
    t = pd.DataFrame(dict(hour=np.arange(24), wind_cf=mw["wind"] / cap["wind"], solar_cf=mw["solar"] / cap["solar"], wind_mw=mw["wind"], solar_mw=mw["solar"]))
    t.to_parquet(D / out)
    e = t[t.hour.between(16, 19)]
    print(f"capacity MW {cap}; HE17-20 mean CF wind {e.wind_cf.mean():.4f} solar {e.solar_cf.mean():.4f}\n{t.round(3).to_string(index=False)}")


if __name__ == "__main__":
    main()
