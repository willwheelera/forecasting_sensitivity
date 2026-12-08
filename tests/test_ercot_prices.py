import pandas as pd

from data_prep.ercot_prices import hour_ending_start, to_utc


def _utc(date, he, interval=None, flag=False):
    s = lambda v: pd.Series([v])
    start = hour_ending_start(s(date), s(he), None if interval is None else s(interval))
    return to_utc(start, s(flag)).iloc[0]


def test_spring_forward():
    # HE1 starts 00:00 CST = 06:00Z; HE4 starts 03:00 CDT = 08:00Z (HE3 is skipped)
    assert _utc("2025-03-09", 1) == pd.Timestamp("2025-03-09 06:00", tz="UTC")
    assert _utc("2025-03-09", 2, 4) == pd.Timestamp("2025-03-09 07:45", tz="UTC")
    assert _utc("2025-03-09", 4) == pd.Timestamp("2025-03-09 08:00", tz="UTC")


def test_fall_back():
    # HE2 starts 01:00 CDT = 06:00Z; repeated HE2 (DSTFlag) starts 01:00 CST = 07:00Z
    assert _utc("2025-11-02", 2) == pd.Timestamp("2025-11-02 06:00", tz="UTC")
    assert _utc("2025-11-02", 2, flag=True) == pd.Timestamp("2025-11-02 07:00", tz="UTC")
    assert _utc("2025-11-02", 3) == pd.Timestamp("2025-11-02 08:00", tz="UTC")


def test_hour_ending_24():
    assert _utc("2025-06-01", 24, 4) == pd.Timestamp("2025-06-02 04:45", tz="UTC")  # 23:45 CDT


def test_da_zone_types():
    from data_prep.ercot_prices import point_types
    rt = pd.DataFrame({"location": ["LZ_N", "LZ_N", "HB_X", "HB_AVG"], "location_type": ["LZEW", "LZ", "HU", "AH"]})
    loc = pd.Series(["LZ_N", "HB_X", "HB_AVG", "FOO"])
    assert point_types(loc, rt).tolist() == ["LZ", "HU", "AH", "UNKNOWN"]
