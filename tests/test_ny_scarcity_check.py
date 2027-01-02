import numpy as np
import pandas as pd

from experiments import ny_scarcity_check as c


def test_wilson_known_value():
    lo, hi = c.wilson(0, 1200)  # zero successes: lower bound 0, upper z^2 / (n + z^2)
    z2 = 1.959963984540054 ** 2
    assert abs(lo) < 1e-12 and abs(hi - z2 / (1200 + z2)) < 1e-12
    lo, hi = c.wilson(50, 100)
    assert lo < 0.5 < hi and abs((lo + hi) / 2 - 0.5) < 1e-12


def test_nyiso_hourly_hand_case(tmp_path):
    # one winter day 2025-01-10, 5-min stamps; the stamp 16:00 belongs to hour ending 16 (excluded), 17:00 to hour ending 17
    t = pd.date_range("2025-01-10 15:00", "2025-01-10 20:00", freq="5min")
    price = np.where((t > pd.Timestamp("2025-01-10 16:00")) & (t <= pd.Timestamp("2025-01-10 17:00")), 60.0, 1.0)
    pd.DataFrame({"time": t, "price_nyca": price}).to_parquet(tmp_path / "x.parquet")
    h = c.nyiso_hourly(tmp_path / "x.parquet", "winter")
    assert list(h.index.hour) == [16, 17, 18, 19] and h["mean"].iloc[0] == 60.0 and (h["mean"].iloc[1:] == 1.0).all() and (h.year == 2025).all()
