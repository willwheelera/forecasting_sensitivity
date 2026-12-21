import numpy as np

from experiments import inner_buses as ib


def test_table_orders_by_draw_and_keeps_buses():
    # two groups with different n, draw ids interleaved; lmp (g, n, L) with L = 2 buses
    g1 = (np.array([0, 2]), 10 * np.arange(12.).reshape(2, 3, 2), None, None, None, np.zeros((2, 3)))
    g2 = (np.array([1]), -np.arange(4.).reshape(1, 2, 2), None, None, None, np.ones((1, 2)))
    t, lw = ib.table([g1, g2], (7, 9))
    assert t.draw.tolist() == [0, 0, 0, 1, 1, 2, 2, 2] and t["sample"].tolist() == [0, 1, 2, 0, 1, 0, 1, 2]
    assert t.lmp_7.tolist() == [0, 20, 40, 0, -2, 60, 80, 100] and t.lmp_9.tolist() == [10, 30, 50, -1, -3, 70, 90, 110]
    assert lw.tolist() == [0, 0, 0, 1, 1, 0, 0, 0]


def test_sliced_cuts_draw_arrays_only():
    th = dict(b_zone=np.zeros((5, 3)), log_s=np.arange(5.), scalar=2.0, other=np.zeros(4))
    s = ib.sliced(th, 2)
    assert s["b_zone"].shape == (2, 3) and s["log_s"].tolist() == [0, 1] and s["scalar"] == 2.0 and len(s["other"]) == 4
