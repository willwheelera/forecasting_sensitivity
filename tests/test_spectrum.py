"""experiments.spectrum: windowed LS recovers a known daily + annual cycle with gaps and AR(1) noise, and the local
spectral-level se has roughly nominal coverage there (the iid OLS se does not)."""
import numpy as np
import pandas as pd
import scipy.signal

from experiments import spectrum as sp

SEED = 20261125


def _synthetic(Z=6, years=3, phi=0.9, sd=60.0, seed=SEED):
    """Hourly grid (T,), errors X (T, Z) MW = 5 + 30 cos(2 pi (h - 15)/24) + 50 cos(2 pi (yf - 200/365.25))
    + AR(1) noise (marginal sd), with 5% of days and one 10-day block missing."""
    rng = np.random.default_rng(seed)
    t = pd.date_range("2010-01-01", periods=years * 8760, freq="h")
    h, yf = sp.phase_vars(t)
    sig = 5 + 30 * np.cos(2 * np.pi * (h - 15) / 24) + 50 * np.cos(2 * np.pi * (yf - 200 / 365.25))
    e = rng.normal(0, sd * np.sqrt(1 - phi ** 2), (len(t), Z))
    X = sig[:, None] + scipy.signal.lfilter([1.0], [1.0, -phi], e, axis=0)
    day = np.arange(len(t)) // 24
    drop = rng.random(day.max() + 1) < 0.05
    drop[400:410] = True
    X[drop[day]] = np.nan
    return t, X


def _coverage(t, X):
    """Per-term coverage (M,) of +-1.96 se intervals for a and b with the local-level se and with the iid OLS se."""
    r = sp.windowed(t, X)
    a, b = r["a"], r["b"]                                   # (W, Z, M)
    ta, tb = np.zeros(a.shape[-1]), np.zeros(a.shape[-1])
    ta[0], tb[0] = 30 * np.cos(2 * np.pi * 15 / 24), 30 * np.sin(2 * np.pi * 15 / 24)
    z = np.concatenate([(a - ta) / r["se_a"], (b - tb) / r["se_b"]])
    zi = np.concatenate([(a - ta) / r["se_a_iid"], (b - tb) / r["se_b_iid"]])
    return r, np.nanmean(np.abs(z) < 1.96, (0, 1)), np.nanmean(np.abs(zi) < 1.96, (0, 1))


def test_windowed_recovers_daily_cycle_and_se_coverage():
    t, X = _synthetic()
    r, cover, cover_iid = _coverage(t, X)
    assert np.isfinite(r["a"][:, 0, 0]).sum() >= 30
    np.testing.assert_allclose(np.nanmean(r["amp"][:, :, 0]), 30, atol=1.5)
    peak = np.angle(np.nanmean(np.exp(1j * r["phase"][:, :, 0]))) * 24 / (2 * np.pi) % 24
    assert abs(peak - 15) < 0.2
    assert np.all((cover > 0.87) & (cover < 0.99)), cover               # each of day1-4, week1-3
    # the iid OLS se is too small for this red noise at the weekly terms: coverage well below nominal
    assert np.all(cover_iid[4:] < 0.7), cover_iid


def test_windowed_se_coverage_red_noise():
    """AR(1) plus a slow AR(1) (phi = 0.995) component: the spectrum slopes steeply across the weekly bins and
    still around 1/24 h; the symmetric local level keeps each term's coverage near nominal."""
    t, X = _synthetic()
    rng = np.random.default_rng(SEED + 2)
    phi = 0.995
    X = X + scipy.signal.lfilter([1.0], [1.0, -phi], rng.normal(0, 60 * np.sqrt(1 - phi ** 2), X.shape), axis=0)
    _, cover, _ = _coverage(t, X)
    assert np.all((cover > 0.87) & (cover < 0.99)), cover


def test_annual_recovers_cycle():
    t, X = _synthetic()
    r = sp.annual(t, X)
    allr = r["all"]
    amp, se = allr["amp"][:, 0], allr["se_amp"][:, 0]
    assert np.all(np.abs(amp - 50) < 4 * se), (amp, se)
    doy = sp.peak_time(allr["phase"][:, 0], 1, 365.25)
    assert np.all(np.abs(doy - 200) < 15), doy
    np.testing.assert_allclose(allr["amp"][:, 2], 30, atol=2)          # daily k = 1 in the annual fit
    assert {2010, 2011, 2012} <= set(r)


def test_welch_white_noise_level_and_coherence():
    rng = np.random.default_rng(SEED + 1)
    T = 50 * sp.SEG
    common = rng.normal(0, 1, T)
    X = np.c_[common + rng.normal(0, 1, T), common + rng.normal(0, 1, T)]
    X[1000:1010] = np.nan
    f, S, n = sp.welch(X)
    P = np.real(S[1:-1, 0, 0])
    np.testing.assert_allclose(P.mean(), 2 * 2.0, rtol=0.03)          # one-sided PSD of variance-2 white noise
    coh, _ = sp.band_coherence(S, list(range(1, len(f))))
    np.testing.assert_allclose(coh[0, 1], 0.25, atol=0.02)             # corr 0.5 -> coherence 0.25
