import numpy as np

from experiments import shed_split as ss


def test_sample_stats_hand_case():
    # capacity 100 MW, forecast load 80, voll 10: samples (load, shed, lmp)
    load = np.array([90.0, 110.0, 130.0, 200.0])
    shed = np.array([0.0, 15.0, 30.0, 120.0])
    lmp = np.array([3.0, 10.0, 12.0, 50.0])
    F = ss.sample_stats(load, shed, lmp, 100.0, 10.0, 80.0)
    col = lambda n: F[:, ss.NAMES.index(n)]  # noqa: E731
    np.testing.assert_array_equal(col("P(shed>0)"), [0, 1, 1, 1])
    np.testing.assert_array_equal(col("P(D>0)"), [0, 1, 1, 1])
    np.testing.assert_array_equal(col("P(lmp>=VOLL)"), [0, 1, 1, 1])
    np.testing.assert_array_equal(col("P(shed>0, D=0)"), [0, 0, 0, 0])
    np.testing.assert_allclose(col("E[shed system]"), [0, 10, 30, 100])
    np.testing.assert_allclose(col("E[shed local]"), [0, 5, 0, 20])
    np.testing.assert_array_equal(col("P(absurd)"), [0, 0, 1, 1])  # > 120 MW
    np.testing.assert_allclose(col("E[lam]"), [3, 10, 10, 10])
    np.testing.assert_allclose(col("E[lam; absurd]"), [0, 0, 10, 10])
    np.testing.assert_allclose(col("E[shed; not absurd]"), [0, 15, 0, 0])


def test_check_deficit():
    load = np.array([90.0, 110.0, 130.0])
    assert ss.check_deficit(load, np.array([0.0, 10.0, 30.0]), 100.0)[0] == 0
    n, mx = ss.check_deficit(load, np.array([0.0, 10.0, 20.0]), 100.0)
    assert n == 1 and abs(mx - 10.0) < 0.01


def test_check_logw():
    """Matching -inf counts as equal; NaN and differences above tol count as mismatches."""
    import numpy as np
    from experiments.shed_split import check_logw
    saved = np.array([0.0, -np.inf, 1.0, 2.0], dtype=np.float32).astype(float)
    n, mx = check_logw(np.array([0.0, -np.inf, 1.0 + 1e-6, 2.0]), saved)
    assert n == 0 and abs(mx - 1e-6) < 1e-9
    n, mx = check_logw(np.array([0.5, 0.0, np.nan, 2.0]), saved)
    assert n == 3 and mx == np.inf
