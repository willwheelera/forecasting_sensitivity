import numpy as np

from nyiso_download_errors import filled_hours


def test_filled_hours_runs():
    t = np.datetime64("2012-10-31T00:00") + np.arange(12) * np.timedelta64(1, "h")
    a = np.array([[1, 5], [2, 5], [2, 5], [2, 5], [2, 5],    # hours 2-4 repeat every zone: a run of 3
                  [3, 6], [3, 6], [3, 6],                     # hours 6-7: a run of only 2
                  [4, 7], [4, 8], [4, 8], [4, 8]], float)     # hours 9-11: zone 0 alone repeats at hour 9
    expect = np.zeros(12, bool)
    expect[2:5] = True
    expect[10:12] = False
    np.testing.assert_array_equal(filled_hours(t, a), expect)
    # A time gap breaks a run.
    t2 = t.copy()
    t2[3:] += np.timedelta64(1, "h")
    np.testing.assert_array_equal(filled_hours(t2, a), np.zeros(12, bool))


def test_sustained_low_breaks_on_zone_and_missing_hour():
    import pandas as pd

    from nyiso_download_errors import sustained_low
    t = pd.date_range("2012-10-29", periods=30, freq="h")
    df = pd.DataFrame({"zone": ["A"] * 30 + ["B"] * 30, "t": np.r_[t, t],
                       "actual": 1.0, "forecast": 10.0})        # actual < 50% of forecast throughout
    df.loc[30 + 20:, "t"] = t[20:] + pd.Timedelta("1h")         # zone B: a missing hour before its row 20
    out = sustained_low(df)
    assert out[:30].all()                                       # zone A: one run of 30 >= 24
    assert not out[30:].any()                                   # zone B: runs of 20 and 10, both < 24


def test_sustained_low_24_hour_boundary():
    import pandas as pd

    from nyiso_download_errors import sustained_low
    t = pd.date_range("2012-10-29", periods=49, freq="h")
    actual = np.ones(49)
    actual[23] = 9.0                                            # rows 0-22: 23 low hours; rows 24-48: 25 low hours
    actual[48] = 9.0                                            # rows 24-47: exactly 24 low hours
    df = pd.DataFrame({"zone": "A", "t": t, "actual": actual, "forecast": 10.0})
    out = sustained_low(df)
    assert not out[:24].any()                                   # a run of 23 is not sustained
    assert out[24:48].all() and not out[48]                     # a run of exactly 24 is
