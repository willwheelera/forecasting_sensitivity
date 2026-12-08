"""Hour-of-day (daily-cycle) Fourier profiles of forecast errors, fitted from per-day, per-hour sufficient statistics.

A profile is f(h) = c0 + sum_{k<=K} a_k cos(2 pi k h / 24) + b_k sin(2 pi k h / 24), h = 0..23, K = 0..12;
K = 12 adds only the Nyquist cos(pi h) (sin(pi h) = 0) and is saturated (24 columns = separate hour means). The mean profile is the
weighted least-squares fit of the hour-of-day means, and the log-sd profile is the weighted least-squares fit of
0.5 log of the hour-of-day mean squared deviation from the fitted mean profile (weights = counts n_h, since
Var(log v_h) ~ 2 / n_h). Day-ahead windows: the fit for day D uses days <= D - lag only (lag = 2: errors through the
end of D-2, period.dayahead_lag).
"""
import numpy as np
import scipy.signal

HOURS = 24


def basis(K, hours=HOURS):
    """Design matrix (hours, 2K+1) for K < hours/2: columns 1, cos(2 pi k h/hours), sin(2 pi k h/hours), k = 1..K.
    K = hours/2 (saturated): the Nyquist sin(pi h) is identically zero, so only cos(pi h) is added, giving (hours, hours),
    full rank, i.e. a free value per hour (the WLS fit reproduces the weighted hour means)."""
    if not 0 <= K <= hours // 2:
        raise ValueError(f"K must be in 0..{hours // 2}")
    ks = np.arange(1, K + 1)
    w = 2 * np.pi * np.arange(hours)[:, None] * ks[None, :] / hours   # (hours, K)
    return np.hstack([np.ones((hours, 1)), np.cos(w), np.sin(w[:, ks < hours / 2])])


def day_stats(y):
    """Sufficient statistics (D, ..., 24, 3) = (count, sum y, sum y^2) of the finite entries of y (D, ..., 24);
    NaN cells count as missing (never zero-filled)."""
    ok = np.isfinite(y)
    y0 = np.where(ok, y, 0.0)
    return np.stack([ok.astype(float), y0, y0 ** 2], axis=-1)


def lagged_window(s, W, lag=2):
    """Window sums (D, ...) of s (D, ...) over days D-lag-W+1 .. D-lag for each day D (the W most recent days with
    index <= D - lag); days before index 0 count as empty."""
    D = s.shape[0]
    c = np.concatenate([np.zeros((1,) + s.shape[1:]), np.cumsum(s, axis=0)])   # c[i] = sum of days < i
    hi = np.clip(np.arange(D) - lag + 1, 0, D)
    lo = np.clip(hi - W, 0, D)
    return c[hi] - c[lo]


def lagged_ewma(s, H, lag=2):
    """Exponentially weighted sums (D, ...) of s (D, ...): sum_{d <= D-lag} 0.5^((D-lag-d)/H) s_d, half-life H days."""
    lam = 0.5 ** (1.0 / H)
    e = scipy.signal.lfilter([1.0], [1.0, -lam], s, axis=0)
    out = np.zeros_like(e)
    out[lag:] = e[:len(e) - lag]
    return out


def _wls(X, w, t, ridge=1e-10):
    """Fitted values (..., 24) of the weighted least-squares fit of targets t (..., 24) on X (24, p), weights w (..., 24).
    t may also be a stack (R, ..., 24) of targets sharing the weights; one factorisation then serves all R (out (R, ..., 24)).
    The ridge term keeps A invertible when hours have n_h = 0: at K = 12 (24 columns) such an hour's fitted value is then a
    finite but arbitrary (minimum-norm) value set by the ridge, not by data; cells with no data at all are NaN'd by callers."""
    A = np.einsum("...h,hp,hq->...pq", w, X, X)
    A = A + ridge * (w.sum(-1)[..., None, None] + 1) * np.eye(X.shape[1])
    rhs = np.einsum("...h,hp->...p", w * t, X)
    if t.ndim == w.ndim:
        return np.linalg.solve(A, rhs[..., None])[..., 0] @ X.T
    beta = np.linalg.solve(A, np.moveaxis(rhs, 0, -1))               # (..., p, R)
    return np.moveaxis(np.einsum("...pr,hp->...hr", beta, X), -1, 0)


def fit_mean(st, Km):
    """Mean profile m (..., 24): WLS fit with Km harmonics of the hour means S1/n of st (..., 24, 3), weights n_h.
    Cells whose total count is 0 are NaN."""
    n, s1 = st[..., 0], st[..., 1]
    has = n > 0
    m = _wls(basis(Km), n, np.where(has, s1 / np.where(has, n, 1.0), 0.0))
    m[n.sum(-1) == 0] = np.nan
    return m


def fit_logsd(st, m, Ks):
    """Log-sd profile ls (..., 24): WLS fit with Ks harmonics of 0.5 log v_h, v_h = (S2 - 2 m S1 + m^2 n) / n = mean of
    (y - m_h)^2 for the mean profile m (..., 24); weights n_h. NaN where the total count is 0. m may be a stack
    (R, ..., 24) of mean profiles (e.g. one per Km); the fits then share one factorisation and ls is (R, ..., 24)."""
    n, s1, s2 = st[..., 0], st[..., 1], st[..., 2]
    has = n > 0
    nn = np.where(has, n, 1.0)
    m0 = np.nan_to_num(m)
    v = np.where(has, (s2 - 2 * m0 * s1 + m0 ** 2 * n) / nn, 1.0)
    tiny = 1e-12 * np.maximum(np.where(has, s2 / nn, 0.0).max(-1, keepdims=True), 1e-300)
    ls = _wls(basis(Ks), n, 0.5 * np.log(np.maximum(v, tiny)))
    ls[..., n.sum(-1) == 0, :] = np.nan
    return ls


def fit_profile(st, Km, Ks):
    """Mean profile m (..., 24) and log-sd profile ls (..., 24) from statistics st (..., 24, 3) = (n_h, S1_h, S2_h):
    fit_mean then fit_logsd. Cells whose total count is 0 are NaN."""
    m = fit_mean(st, Km)
    return m, fit_logsd(st, m, Ks)


def block_profile(st, block=4):
    """Hour-block profile from statistics st (..., 24, 3): pool the hours of each `block`-hour block, m_b = S1/n,
    v_b = mean (y - m_b)^2, ls_b = 0.5 log v_b; returns m, ls (..., 24) with every hour taking its block's value.
    Blocks with no data are NaN."""
    assert HOURS % block == 0
    sb = st.reshape(st.shape[:-2] + (HOURS // block, block, 3)).sum(-2)      # (..., 24/block, 3)
    n, s1, s2 = sb[..., 0], sb[..., 1], sb[..., 2]
    has = n > 0
    nn = np.where(has, n, 1.0)
    m = s1 / nn
    v = np.maximum(s2 / nn - m ** 2, 1e-300)
    m, ls = np.where(has, m, np.nan), np.where(has, 0.5 * np.log(v), np.nan)
    return np.repeat(m, block, axis=-1), np.repeat(ls, block, axis=-1)

