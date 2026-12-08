"""experiments/xie2025: AR(1) fit recovers rho; the day-ahead cutoff (errors through the end of D-2) is never crossed."""
import numpy as np
import pandas as pd

from experiments import xie2025 as xie


def hours(n, start="2020-01-01"):
    return pd.date_range(start, periods=n, freq="h").to_numpy()


def test_fit_ar1_recovers_rho():
    rng = np.random.default_rng(1)
    n, rho = 200_000, 0.9
    eps = rng.standard_normal(n)
    x = np.zeros(n)
    for i in range(1, n):
        x[i] = rho * x[i - 1] + eps[i]
    t = hours(n)
    keep = rng.random(n) > 0.1                       # gaps: only consecutive-hour pairs count
    est = xie.fit_ar1(t[keep], x[keep])
    assert abs(est - rho) < 4 * np.sqrt((1 - rho ** 2) / (0.81 * n))


def test_train_window_and_latest_index_respect_cutoff():
    t = hours(24 * 200)
    M = pd.Timestamp("2020-05-01")
    w = xie.train_window(t, M)
    assert t[w].max() < np.datetime64("2020-04-30") and t[w].min() >= np.datetime64("2020-01-30")
    j, lag = xie.latest_index(t, t)
    ok = j >= 0
    day = t.astype("datetime64[D]")
    assert np.all(t[j[ok]] < day[ok] - np.timedelta64(1, "D"))
    h = (t - day) / np.timedelta64(1, "h")
    assert np.array_equal(lag[ok], 25 + h[ok])


def test_predictions_ignore_errors_after_cutoff():
    rng = np.random.default_rng(2)
    t = hours(24 * 150)
    F = 1000 + 200 * np.sin(np.arange(len(t)) * 2 * np.pi / 24) + rng.normal(0, 20, len(t))
    e = 0.05 * (F - 1000) + rng.normal(0, 30, len(t))
    months = [pd.Timestamp("2020-05-01")]
    D = np.datetime64("2020-05-10")
    bc, ep, _ = xie.zone_predict(t, F, e, months)
    e2 = e.copy()
    e2[t >= D - np.timedelta64(1, "D")] += rng.normal(0, 500, (t >= D - np.timedelta64(1, "D")).sum())
    bc2, ep2, _ = xie.zone_predict(t, F, e2, months)
    on = t.astype("datetime64[D]") == D
    np.testing.assert_array_equal(bc[on], bc2[on])
    np.testing.assert_array_equal(ep[on], ep2[on])
    assert np.isnan(bc[t < np.datetime64("2020-05-01")]).all()


def test_bias_learner_recovers_linear_bias():
    """f2 with 20 trees of depth 3, learning rate 0.1 on e = 100 + 0.1 (F - 1000) + noise: base_score is the mean, so
    the fitted bias tracks the true one to within the 0.9^20 shrinkage of the slope part."""
    rng = np.random.default_rng(3)
    F = rng.uniform(800, 1200, 5000)
    e = 100 + 0.1 * (F - 1000) + rng.normal(0, 10, F.size)
    f2 = xie.fit_bias_learner(F, e)
    got = xie.predict_bias(f2, np.array([900.0, 1000.0, 1100.0]))
    assert np.allclose(got, [90, 100, 110], atol=0.9 ** 20 * 10 + 2)
