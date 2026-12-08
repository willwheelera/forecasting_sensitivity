import numpy as np

from lmpsens import harmonic

SEED = 20261125
H = np.arange(24)
M_TRUE = 0.5 + 0.3 * np.cos(2 * np.pi * H / 24) + 0.2 * np.sin(4 * np.pi * H / 24)          # mean profile
LS_TRUE = 0.25 * np.cos(2 * np.pi * (H - 15) / 24) - 0.1 * np.sin(2 * np.pi * H / 24)        # log-sd profile (K = 1)


def synthetic(n_days=1500, phi=0.8, gap=0.1, seed=SEED):
    """(D, 24) errors m(h) + exp(ls(h)) e_t, e a unit-variance hourly AR(1)(phi), with a fraction `gap` of whole days and
    0.5% of single hours missing (NaN)."""
    rng = np.random.default_rng(seed)
    T = n_days * 24
    z = rng.normal(size=T) * np.sqrt(1 - phi ** 2)
    e = scipy_lfilter(z, phi)
    y = (M_TRUE + np.exp(LS_TRUE) * e.reshape(n_days, 24))
    y[rng.random(n_days) < gap] = np.nan
    y[rng.random(y.shape) < 0.005] = np.nan
    return y


def scipy_lfilter(z, phi):
    import scipy.signal
    return scipy.signal.lfilter([1.0], [1.0, -phi], z)


def test_basis_orthogonal_and_k0_is_mean():
    X = harmonic.basis(5)
    G = X.T @ X
    np.testing.assert_allclose(G - np.diag(np.diag(G)), 0, atol=1e-10)
    st = harmonic.day_stats(synthetic(200)).sum(0)                        # (24, 3)
    m, ls = harmonic.fit_profile(st, 0, 0)
    n, s1, s2 = st.T
    np.testing.assert_allclose(m, s1.sum() / n.sum())
    v = (s2 - 2 * m * s1 + m ** 2 * n) / n
    np.testing.assert_allclose(ls, np.sum(n * 0.5 * np.log(v)) / n.sum())


def test_fit_recovers_known_profile():
    y = synthetic()
    m, ls = harmonic.fit_profile(harmonic.day_stats(y).sum(0), 2, 1)
    assert np.abs(m - M_TRUE).max() < 0.08
    assert np.abs(ls - LS_TRUE).max() < 0.04


def test_window_and_ewma_match_brute_force_and_use_days_up_to_d_minus_2():
    y = synthetic(120)
    s = harmonic.day_stats(y)                                             # (D, 24, 3)
    D = len(s)
    win, ew = harmonic.lagged_window(s, 14), harmonic.lagged_ewma(s, 7.0)
    lam = 0.5 ** (1 / 7)
    for d in [0, 1, 2, 15, 60, D - 1]:
        lo, hi = max(d - 15, 0), max(d - 1, 0)                            # days d-15 .. d-2
        np.testing.assert_allclose(win[d], s[lo:hi].sum(0), atol=1e-9)
        w = lam ** (d - 2 - np.arange(max(d - 1, 0)))
        np.testing.assert_allclose(ew[d], np.tensordot(w, s[:max(d - 1, 0)], 1), atol=1e-9)
    # changing days d-1 and d leaves the day-d fit unchanged; changing day d-2 does not
    d = 70
    for f in (lambda s: harmonic.lagged_window(s, 28), lambda s: harmonic.lagged_ewma(s, 14.0)):
        base = harmonic.fit_profile(f(s), 3, 2)
        y2 = y.copy()
        y2[d - 1:d + 1] = 1e3
        new = harmonic.fit_profile(f(harmonic.day_stats(y2)), 3, 2)
        np.testing.assert_array_equal(base[0][d], new[0][d])
        np.testing.assert_array_equal(base[1][d], new[1][d])
        y3 = y.copy()
        y3[d - 2] = 1e3
        assert np.abs(harmonic.fit_profile(f(harmonic.day_stats(y3)), 3, 2)[0][d] - base[0][d]).max() > 1


def test_empty_window_is_nan():
    s = harmonic.day_stats(synthetic(30))
    m, ls = harmonic.fit_profile(harmonic.lagged_window(s, 7), 1, 1)
    assert np.isnan(m[:2]).all() and np.isnan(ls[:2]).all() and np.isfinite(m[2:]).all()


def test_block_profile_matches_brute_force_and_no_leak():
    y = synthetic(100)
    s = harmonic.day_stats(y)
    st = harmonic.lagged_window(s, 14)
    m, ls = harmonic.block_profile(st)
    d = 60
    blk = y[d - 15:d - 1, 8:12]                                          # days d-15..d-2, hours 8-11
    np.testing.assert_allclose(m[d, 8:12], np.nanmean(blk))
    np.testing.assert_allclose(ls[d, 8:12], 0.5 * np.log(np.nanmean((blk - np.nanmean(blk)) ** 2)))
    y2 = y.copy()
    y2[d - 1:d + 1] = 1e3                                                # days d-1, d must not matter
    for f in (lambda s: harmonic.lagged_window(s, 28), lambda s: harmonic.lagged_ewma(s, 14.0)):
        b0, b1 = harmonic.block_profile(f(s)), harmonic.block_profile(f(harmonic.day_stats(y2)))
        np.testing.assert_array_equal(b0[0][d], b1[0][d])
        np.testing.assert_array_equal(b0[1][d], b1[1][d])


def test_scale_factor_corrects_fitted_sd_bias():
    # iid N(0.3, 1.5^2); short window with many harmonics: the fitted sd is biased low out of sample
    rng = np.random.default_rng(SEED)
    D = 4000
    y = 0.3 + 1.5 * rng.normal(size=(D, 24))
    m, ls = harmonic.fit_profile(harmonic.lagged_window(harmonic.day_stats(y), 7), 6, 6)
    x, mu, sd = y[10:], m[10:], np.exp(ls[10:])
    half = len(x) // 2
    c = np.sqrt(np.mean(((x[:half] - mu[:half]) / sd[:half]) ** 2))   # moment estimate of the sd scale factor
    z2 = ((x[half:] - mu[half:]) / (c * sd[half:])) ** 2
    z2_raw = ((x[half:] - mu[half:]) / sd[half:]) ** 2
    se = z2.std() / np.sqrt(z2.size) * 3                                 # x3: slight dependence between adjacent windows
    assert c > 1.1
    assert z2_raw.mean() > 1.2
    assert abs(z2.mean() - 1) < 3 * se


def test_fast_scaled_loglik_matches_scoring():
    import pandas as pd
    from experiments import forecast_harmonic as fh
    from lmpsens import scoring
    rng = np.random.default_rng(SEED)
    n = 500
    rows = pd.DataFrame(dict(di=0, zi=0, h=0, year=fh.FIRST_TRAIN, x=rng.normal(size=n), F=1.0, mu0=0.1, sd0=1.2,
                             u=np.where(rng.random(n) < 0.5, 0.0, 0.1), season="a", date=0))
    sc = fh.Scorer(rows)
    mu, sd, bad = np.full(n, 0.2), np.full(n, 0.9), rng.random(n) < 0.2
    for c in (1.0, 1.3):
        ref = scoring.t_logpdf(rows.x.to_numpy(), mu, np.where(bad, sd, sd * c), rows.u.to_numpy())
        np.testing.assert_allclose(sc.ll_c(mu, sd, bad, c), ref, atol=1e-10)
        if c in fh.C_GRID:
            np.testing.assert_allclose(sc.yearly_by_c(mu, sd, bad)[fh.C_GRID.index(c)].sum(), ref.sum(), rtol=1e-10)


def test_saturated_basis_reproduces_weighted_hour_means():
    X = harmonic.basis(12)
    assert X.shape == (24, 24) and np.linalg.matrix_rank(X) == 24
    assert harmonic.basis(11).shape == (24, 23)
    np.testing.assert_allclose(X[:, 12], np.cos(np.pi * H), atol=1e-12)                 # Nyquist cosine, no sin column
    st = harmonic.lagged_ewma(harmonic.day_stats(synthetic(200)), 14.0)                # (D, 24, 3), uneven counts
    n, s1, s2 = st[5:, :, 0], st[5:, :, 1], st[5:, :, 2]
    m, ls = harmonic.fit_profile(st[5:], 12, 12)
    np.testing.assert_allclose(m, s1 / n, rtol=1e-7, atol=1e-9)
    np.testing.assert_allclose(ls, 0.5 * np.log(s2 / n - (s1 / n) ** 2), rtol=1e-7, atol=1e-7)
    try:
        harmonic.basis(13)
        raise AssertionError("K = 13 accepted")
    except ValueError:
        pass


def test_stacked_logsd_matches_single_fits():
    st = harmonic.lagged_window(harmonic.day_stats(synthetic(60)), 14)
    ms = np.stack([harmonic.fit_mean(st, k) for k in (0, 3, 12)])
    for Ks in (0, 5, 12):
        stacked = harmonic.fit_logsd(st, ms, Ks)
        for i in range(3):
            np.testing.assert_allclose(stacked[i], harmonic.fit_logsd(st, ms[i], Ks), rtol=1e-12, atol=1e-12)


def test_blend_nan_fallback():
    from experiments.forecast_harmonic import blend
    a = np.array([1.0, np.nan, 3.0, np.nan])
    b = np.array([2.0, 5.0, np.nan, np.nan])
    out = blend(a, b, 0.25)
    assert out[0] == 0.25 * 1.0 + 0.75 * 2.0
    assert out[1] == 5.0 and out[2] == 3.0 and np.isnan(out[3])
