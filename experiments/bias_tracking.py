"""How well can a day-ahead operator know the current bias of the NYISO load-forecast error from recent data?

Daily series per zone and for the total (sum of the zones' hourly errors):
  x_t = (mean over the hours of day t of error = actual - forecast, MW) / sd(series, calendar month; trailing: earlier season-years only)
sd = rms over years of the within-month-year sd of the hourly errors, so x is in the units of b = bias/sd
(experiments/params.py). Model: x_t = beta_t + eps_t, beta the slowly varying bias, eps the short-memory
noise of the daily mean (autocovariance zero beyond M_NOISE days).

Estimators of beta for day t use x through day t - LAG (LAG = 2: a day-ahead operator does not yet have day t-1).
Targets: (i) x_t, (ii) the mean of x over days t..t+29 (at least 25 present). Rolling origin: each test year Y
uses quantities fitted on years < Y only (seasonal curve, Kalman variances, shrinkage weight).
  zero              0
  trail n           mean of x over days t-n-1..t-2
  month last year   mean of x over the calendar month of the target's middle day, one year earlier
  curve             harmonic regression (H_CURVE harmonics of day of year) through the daily x of years < Y
  ewma h            exponentially weighted mean of x through t-2, half-life h days
  curve+ewma h      curve + ewma of the departures x - curve
  kalman            x - curve = a + e: a AR(1) (local level, phi_a near 1), e AR(2); variances fitted on years < Y
                    by Whittle likelihood; estimate curve + E[a | x through t-2] (exact Kalman filter)
  shrink            curve + w (mean of the departures over the last n days), w and n fitted on years < Y by
                    regressing the target's departure on that mean (w < 1 shrinks the recent mean to the curve)

Delta^2 = E(beta_hat - beta_target)^2. The observed error beta_hat - y = (beta_hat - beta_target) - eps_target, so
  Delta^2_zw = E[(beta_hat_z - y_z)(beta_hat_w - y_w)] - Cov(eps_z, eps_w)_target + C_zw + C_wz,
  C_zw = Cov(beta_hat_z, eps_target,w) = sum_k w_z(k) gamma_zw(k [+ j])     (k >= LAG, the estimator's lag weights)
The last terms matter because eps is autocorrelated (r_2 = 0.1) and short windows put weight on days t-2, t-3.
Every estimator is linear in x with known lag weights at k <= M_NOISE (Kalman: steady-state gain).
Noise autocovariance gamma_zw(h), h = 0..M_NOISE: the autocovariance of x minus the seasonal curve of all years,
minus the slow (bias) part, a quadratic in h fitted over lags SLOW_FIT and extrapolated to 0..M_NOISE (a line
is biased: the slow autocovariance is convex, and a line underestimates it at h = 0).
Computed on the test years. se: bootstrap over the test years (whole season-years resampled, noise
autocovariance re-estimated in each replicate). Checked on synthetic data with a known beta (synthetic()).

Writes results/<DATASET>_bias_tracking/:
  predictions.parquet  estimator, target, series, date, estimate, observed (test days, common to all estimators)
  delta.parquet        estimator, target, series (zone, 'zones' = pooled over the 11, TOTAL): mse, noise, cov
                       (C_zz + C_zz), delta2, delta, se_delta, rbar (between-zone corr of beta_hat - beta: mean
                       off-diagonal / mean diagonal Delta^2 over zones)
  noise_acov.parquet   series, lag, acov (of x - curve), slow (line), noise
  kalman.parquet       per test year and series: fitted phi_a, q_a, phi_1, phi_2, q_e, slow and noise variances
  kalman_check.parquet per target and series: realised and predicted MSE of x, model Delta^2 and noise variance
  boot.parquet         per estimator, target, replicate: pooled delta2, total delta2, rbar
  synthetic.parquet    the synthetic check: recovered against exact Delta^2
  summary.md

Run:  uv run python experiments/bias_tracking.py [--boot 1000]
"""

import argparse
import time
import functools
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.optimize
import scipy.signal

from experiments.dataset import NAME, PARAMS_DIR, TOTAL, ZONES, load_errors, season_steps
from experiments.tracking_common import fmt, make_report
from experiments.period import TEST_YEARS, YEARS, calendar, fold_index, season_year

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / f"{NAME}_bias_tracking"
SEED = 20261201
SYN_SEED = 20261202
N_SYN = 30
SYN_BOOT = 200
LAG = 2
HORIZON = 30
MIN_FWD = 25
MIN_HOURS = 20
M_NOISE = 14
SLOW_FIT = (15, 90)
SLOW_DEG = 2                  # polynomial degree of the slow autocovariance over SLOW_FIT
KW = 30                       # lag weights stored for k = 0..KW
TRAIL = [7, 30, 90, 365]
HALF_LIVES = [3, 7, 14, 30, 60, 90, 180, 365]
SHRINK_N = [7, 14, 30, 60, 90]
H_CURVE = 2
BLUP_L = 730                  # BLUP uses the departures of the last two years
BLUP_FIT = 730                # covariance model fitted over lags up to this (days)
TARGETS = {"i": "day t", "ii": "days t..t+29"}

lines = []


report = make_report(lines)


# ---------------------------------------------------------------- data

def trailing_sd(w):
    """Trailing monthly sd, DataFrame (C, S) indexed by (season-year y, month m), from errors w (N, S) with a time index.
    sd[y, m] = sqrt(mean over earlier season-years y' < y of sd(y', m)^2), sd(y', m) the within-(season-year, month) sd
    (ddof=0), equal weights. With no earlier year for that month, the cell's own sd(y, m). Never uses data after y."""
    sy = season_year(w.index)
    if sy.min() in TEST_YEARS:
        raise ValueError(f"first season-year {sy.min()} is a test year; the trailing sd would fall back to its own sd")
    sd2 = w.groupby([sy, w.index.month]).std(ddof=0) ** 2                # (C, S), sorted by (year, month)
    ok = sd2.notna()
    n = ok.groupby(level=1).cumsum() - ok                                # earlier years with data, per month and series
    bad = ok & (n == 0) & np.isin(sd2.index.get_level_values(0), TEST_YEARS)[:, None]
    if bad.to_numpy().any():
        raise ValueError(f"test-year cells with no earlier season-year of the same month: {list(sd2.index[bad.any(axis=1)])}")
    past = (sd2.fillna(0).groupby(level=1).cumsum() - sd2.fillna(0)) / n.where(n > 0)
    return np.sqrt(past.fillna(sd2))


def sd_at(sd, t):
    """Scale (N, S) of times t (N,): the trailing sd of trailing_sd at each time's (season-year, month)."""
    t = pd.DatetimeIndex(t)
    return sd.reindex(pd.MultiIndex.from_arrays([season_year(t), t.month])).to_numpy()


def cell_of(sd, t):
    """Row (N,) of sd (C, S) holding each time t's (season-year, month) cell."""
    t = pd.DatetimeIndex(t)
    return sd.index.get_indexer(pd.MultiIndex.from_arrays([season_year(t), t.month]))


def cell_weights(cell, days, C):
    """Weights (C,) summing to 1: share of the test-year calendar days (whether or not x is observed) (fold_index >= 0) falling in each (season-year, month) cell,
    cell (T,) the cell row of each day (cell_of), -1 if none. Averages of per-cell quantities over cells use these, so
    warm-up cells are excluded."""
    keep = (fold_index(days, TEST_YEARS) >= 0) & (cell >= 0)
    n = np.bincount(cell[keep], minlength=C).astype(float)
    return n / n.sum()


def load_daily(df):
    """Daily x (T, S) on the full calendar, S = all zones + total, in units of the series' trailing sd for the calendar
    month (earlier season-years only, see trailing_sd). Also returns sd_m (C, S) indexed by (season-year, month)."""
    w = df.pivot(index="t", columns="zone", values="error")[ZONES]
    w[TOTAL] = w[ZONES].sum(1, skipna=False)
    sd_m = trailing_sd(w)
    day = w.index.normalize()
    daily = w.groupby(day).mean().where(w.groupby(day).count() >= MIN_HOURS)
    days = pd.date_range(daily.index.min(), daily.index.max())
    daily = daily.reindex(days)
    X = daily.to_numpy() / sd_at(sd_m, days)
    return days, X, list(w.columns), sd_m


def synthetic(seed=SYN_SEED, years=YEARS, S=4, tau_b=120.0, sd_b=0.35, r_b=0.4,
              phi=(0.45, -0.10), var_e=0.5, r_e=0.3, mean=0.6, amp=0.3):
    """Daily x = beta + eps with known beta (T, S). beta = mean + amp cos(seasonal) + a, a AR(1) across days with
    time constant tau_b days and sd sd_b, correlated r_b across series; eps AR(2) (phi) of variance var_e,
    innovations correlated r_e across series."""
    rng = np.random.default_rng(seed)
    days = calendar(years)
    T, burn = len(days), 2000
    pa = np.exp(-1 / tau_b)

    def corr_normal(r):
        return np.sqrt(r) * rng.standard_normal((T + burn, 1)) + np.sqrt(1 - r) * rng.standard_normal((T + burn, S))
    a = scipy.signal.lfilter([np.sqrt(1 - pa**2) * sd_b], [1, -pa], corr_normal(r_b), axis=0)[burn:]
    p1, p2 = phi
    g0 = (1 - p2) / ((1 + p2) * ((1 - p2) ** 2 - p1**2))                 # AR(2) variance per unit innovation
    e = scipy.signal.lfilter([np.sqrt(var_e / g0)], [1, -p1, -p2], corr_normal(r_e), axis=0)[burn:]
    t = 2 * np.pi * (days.day_of_year.to_numpy() - 0.5) / 365.25
    beta = mean + amp * np.cos(t)[:, None] + a
    return days, beta + e, beta


# ---------------------------------------------------------------- helpers

def harmonics_doy(days, H=H_CURVE):
    """Design (T, 2H + 1): 1, cos(h t), sin(h t), t = 2 pi (day of year - 0.5) / 365.25."""
    t = 2 * np.pi * (days.day_of_year.to_numpy() - 0.5) / 365.25
    return np.stack([np.ones_like(t)] + [f(h * t) for h in range(1, H + 1) for f in (np.cos, np.sin)], 1)


def fit_curve(D, X, mask):
    """OLS of each column of X (T, S) on D (T, p) over rows mask & finite; returns the fitted curve (T, S)."""
    out = np.empty(X.shape)
    for s in range(X.shape[1]):
        ok = mask & np.isfinite(X[:, s])
        out[:, s] = D @ np.linalg.lstsq(D[ok], X[ok, s], rcond=None)[0]
    return out


def lagged(A, k=LAG):
    out = np.full_like(A, np.nan)
    out[k:] = A[:-k]
    return out


def trailing(X, n):
    """Mean over days t-n-1..t-2 (at least 80% present), (T, S)."""
    return lagged(pd.DataFrame(X).rolling(n, min_periods=int(np.ceil(0.8 * n))).mean().to_numpy())


def forward(X, n=HORIZON, min_n=MIN_FWD):
    """Mean over days t..t+n-1 (at least min_n present), (T, S)."""
    return pd.DataFrame(X[::-1]).rolling(n, min_periods=min_n).mean().to_numpy()[::-1]


def ewma(X, h):
    """Exponentially weighted mean through day t-2, half-life h days; missing days carry no weight. (T, S)."""
    lam = 0.5 ** (1 / h)
    ok = np.isfinite(X)
    s = scipy.signal.lfilter([1], [1, -lam], np.where(ok, X, 0), axis=0)
    w = scipy.signal.lfilter([1], [1, -lam], ok.astype(float), axis=0)
    return lagged(s / w)


def trail_weights(n):
    w = np.zeros(KW + 1)
    w[LAG:min(LAG + n, KW + 1)] = 1 / n
    return w


def ewma_weights(h):
    lam = 0.5 ** (1 / h)
    k = np.arange(KW + 1)
    return np.where(k >= LAG, (1 - lam) * lam ** (k - LAG), 0)


# ---------------------------------------------------------------- Kalman local level around the curve

def unpack(u):
    """Unconstrained (..., 5) -> phi_a in (0, 1), q_a, phi_1, phi_2 (stationary AR(2) via partial autocorrelations), q_e."""
    pa = 1 / (1 + np.exp(-u[..., 0]))
    p2 = np.tanh(u[..., 3])
    return pa, np.exp(u[..., 1]), np.tanh(u[..., 2]) * (1 - p2), p2, np.exp(u[..., 4])


def ar2_acvf(p1, p2, q, K):
    """Autocovariance (..., K + 1) of the AR(2) e_t = p1 e_t-1 + p2 e_t-2 + N(0, q)."""
    g = np.zeros(np.shape(p1) + (K + 1,))
    g[..., 0] = q * (1 - p2) / ((1 + p2) * ((1 - p2) ** 2 - p1**2))
    g[..., 1] = p1 * g[..., 0] / (1 - p2)
    for k in range(2, K + 1):
        g[..., k] = p1 * g[..., k - 1] + p2 * g[..., k - 2]
    return g


def whittle_fit(d):
    """Whittle maximum likelihood of the spectrum q_a/|1 - phi_a z|^2 + q_e/|1 - phi_1 z - phi_2 z^2|^2 (z = e^-iw)
    for one departure series d (T,), missing days set to 0. Returns natural parameters (5,)."""
    d = np.where(np.isfinite(d), d - np.nanmean(d), 0)
    T = len(d)
    j = np.arange(1, (T - 1) // 2 + 1)
    w = 2 * np.pi * j / T
    I = np.abs(np.fft.fft(d)[j]) ** 2 / (2 * np.pi * T)
    z = np.exp(-1j * w)

    def nll(u):
        pa, qa, p1, p2, qe = unpack(u)
        f = (qa / np.abs(1 - pa * z) ** 2 + qe / np.abs(1 - p1 * z - p2 * z**2) ** 2) / (2 * np.pi)
        return np.sum(np.log(f) + I / f)
    u0 = np.array([np.log(0.99 / 0.01), np.log(0.002), np.arctanh(0.45), np.arctanh(-0.1), np.log(0.4)])
    res = scipy.optimize.minimize(nll, u0, method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-6, fatol=1e-8))
    return np.array(unpack(res.x))


def state_space(th):
    """th (B, 5) natural parameters -> F (B, 3, 3), Q (B, 3, 3), stationary P0 (B, 3, 3). State (a_t, e_t, e_t-1)."""
    pa, qa, p1, p2, qe = th.T
    B = len(th)
    F = np.zeros((B, 3, 3))
    F[:, 0, 0], F[:, 1, 1], F[:, 1, 2], F[:, 2, 1] = pa, p1, p2, 1
    Q = np.zeros((B, 3, 3))
    Q[:, 0, 0], Q[:, 1, 1] = qa, qe
    g = ar2_acvf(p1, p2, qe, 1)
    P0 = np.zeros((B, 3, 3))
    P0[:, 0, 0] = qa / (1 - pa**2)
    P0[:, 1, 1] = P0[:, 2, 2] = g[:, 0]
    P0[:, 1, 2] = P0[:, 2, 1] = g[:, 1]
    return F, Q, P0


def kalman(D, F, Q, P0):
    """Exact Kalman filter, batched: D (T, B) observations of H s = a + e (nan = missing).
    Returns filtered means (T, B, 3), covariances (T, B, 3, 3), and the last gain (B, 3)."""
    T, B = D.shape
    s, P = np.zeros((B, 3)), P0.copy()
    sf, Pf = np.empty((T, B, 3)), np.empty((T, B, 3, 3))
    Ft = F.transpose(0, 2, 1)
    K = np.zeros((B, 3))
    for t in range(T):
        if t > 0:
            s = np.einsum("bij,bj->bi", F, s)
            P = F @ P @ Ft + Q
        Ph = P[:, :, 0] + P[:, :, 1]
        S = Ph[:, 0] + Ph[:, 1]
        ok = np.isfinite(D[t])
        Kt = Ph / S[:, None]
        v = np.where(ok, D[t] - s[:, 0] - s[:, 1], 0)
        s = s + Kt * v[:, None]
        P = np.where(ok[:, None, None], P - Kt[:, :, None] * Ph[:, None, :], P)
        K = np.where(ok[:, None], Kt, K)
        sf[t], Pf[t] = s, P
    return sf, Pf, K


def kalman_rows(F, Q):
    """Rows mapping the filtered state at t-2 to the targets: for (i) day t, for (ii) the mean of days t..t+29.
    Returns dict target -> (row_a (B, 3), row_x (B, 3), innovation variance of a-part (B,), of x-part (B,))."""
    B = len(F)
    Fp = [np.broadcast_to(np.eye(3), (B, 3, 3))]
    for _ in range(HORIZON + LAG):
        Fp.append(F @ Fp[-1])
    ea, hx = np.array([1.0, 0, 0]), np.array([1.0, 1, 0])
    out = {}
    for tg, js in (("i", [0]), ("ii", range(HORIZON))):
        n = len(js)
        rows = {}
        for nm, v in (("a", ea), ("x", hx)):
            row = sum(v @ Fp[j + LAG] for j in js) / n                        # (B, 3)
            iv = np.zeros(B)
            for i in range(1, max(js) + LAG + 1):                             # innovation entering at t-2+i
                Bi = sum(v @ Fp[j + LAG - i] for j in js if j + LAG >= i) / n
                iv += np.einsum("bi,bij,bj->b", Bi, Q, Bi)
            rows[nm] = (row, iv)
        out[tg] = (rows["a"][0], rows["x"][0], rows["a"][1], rows["x"][1])
    return out


# ---------------------------------------------------------------- BLUP (Wiener filter) from a covariance model

def acov_long(d, K):
    """Autocovariance (S, K + 1) of each column of d (T, S) (nan = missing; centred), by FFT with pair counts."""
    ok = np.isfinite(d)
    d0 = np.where(ok, d - np.nanmean(d, 0), 0)
    n = 1 << int(np.ceil(np.log2(2 * len(d))))
    f, g = np.fft.rfft(d0, n, axis=0), np.fft.rfft(ok.astype(float), n, axis=0)
    num = np.fft.irfft(np.abs(f) ** 2, n, axis=0)[:K + 1]
    cnt = np.fft.irfft(np.abs(g) ** 2, n, axis=0)[:K + 1]
    return (num / np.maximum(np.rint(cnt), 1)).T


def blup_weights(dep, L=None):
    """Best linear predictor of the bias from the departures at lags 2..L+1. Covariance model of the departures,
    fitted to the training autocovariance (S series): slow(h) = v_s (m e^(-h/tau_1) + (1 - m) e^(-h/tau_2)), shape
    (m, tau_1, tau_2) shared by the series, fitted over lags SLOW_FIT[0]..BLUP_FIT in bins of 15 days; noise(h) =
    empirical - slow for h <= M_NOISE. Weights w = Sigma^-1 c, Sigma Toeplitz in slow + noise, c the covariance of
    each past departure with the target's bias: slow(k) (i) or its mean over the 30 target days (ii).
    Returns w (2, S, L) on lags 2..L+1 and parameters (S, 5)."""
    import scipy.linalg
    L = L or BLUP_L
    S = dep.shape[1]
    K = L + LAG + HORIZON
    g = acov_long(dep, max(K, BLUP_FIT))
    edges = np.arange(SLOW_FIT[0], BLUP_FIT + 1, 15)
    hb = (edges[:-1] + edges[1:] - 1) / 2
    gb = np.stack([g[:, a:b].mean(1) for a, b in zip(edges[:-1], edges[1:])], 1)          # (S, bins)
    v0 = np.maximum(gb[:, :3].mean(1), 1e-4)

    def model(u, h):
        m = 1 / (1 + np.exp(-u[S]))
        return np.exp(u[:S])[:, None] * (m * np.exp(-h / np.exp(u[S + 1])) + (1 - m) * np.exp(-h / np.exp(u[S + 2])))
    u0 = np.r_[np.log(v0 * 1.2), 0.0, np.log(60.0), np.log(1500.0)]
    fit = scipy.optimize.least_squares(lambda u: ((gb - model(u, hb)) / v0[:, None]).ravel(), u0,
                                       bounds=(np.r_[np.full(S, -12), -8, np.log(3), np.log(100)],
                                               np.r_[np.full(S, 3), 8, np.log(400), np.log(1e5)]))
    h = np.arange(K + 1)
    slow = model(fit.x, h)
    # noise = empirical - slow at h <= M_NOISE, projected onto a valid autocovariance (spectrum of the symmetric
    # extension clipped at 0), so Sigma = slow + noise is a sum of two valid covariances and Sigma - C_slow >= 0
    noise = np.where(h <= M_NOISE, g[:, :K + 1] - slow, 0)
    ext = np.concatenate([noise, noise[:, -2:0:-1]], 1)
    spec = np.maximum(np.fft.rfft(ext, axis=1).real, 0)
    noise = np.fft.irfft(spec, ext.shape[1], axis=1)[:, :K + 1]
    tot = slow + noise
    w = np.empty((2, S, L))
    k = np.arange(LAG, LAG + L)
    for s in range(S):
        col = tot[s, :L].copy()
        col[0] *= 1 + 1e-6
        c1 = slow[s, k]
        c30 = np.mean([slow[s, k + j] for j in range(HORIZON)], 0)
        w[:, s] = scipy.linalg.solve_toeplitz(col, np.stack([c1, c30], 1)).T
    m = 1 / (1 + np.exp(-fit.x[S]))
    prm = np.stack([np.exp(fit.x[:S]), np.full(S, m), np.full(S, np.exp(fit.x[S + 1])), np.full(S, np.exp(fit.x[S + 2])),
                    tot[:, 0]], 1)
    return w, prm


# ---------------------------------------------------------------- estimators

def estimators(days, X, test_years=TEST_YEARS):
    """All estimators. Returns est: name -> target -> (estimate (T, S), lag weights (Yn, S, KW + 1)), the targets
    (dict target -> (T, S)), and Kalman diagnostics."""
    T, S = X.shape
    Yn = len(test_years)
    year = season_year(days)
    fold = fold_index(days, test_years)
    targ = {"i": X, "ii": forward(X)}
    Dh = harmonics_doy(days)
    curves = [fit_curve(Dh, X, year < y) for y in test_years]               # (T, S) per fold
    shift = pd.Timedelta(days=(HORIZON - 1) // 2)
    mid = {"i": days, "ii": days + shift}

    def per_fold(f):
        """Assemble (T, S) whose rows in test year i come from f(i)."""
        out = np.full((T, S), np.nan)
        for i in range(Yn):
            out[fold == i] = f(i)[fold == i]
        return out

    def const_w(w):
        return np.broadcast_to(w, (Yn, S, KW + 1)).copy()

    zero_w = const_w(np.zeros(KW + 1))
    est = {"zero": {tg: (np.zeros((T, S)), zero_w) for tg in targ}}
    for n in TRAIL:
        P = trailing(X, n)
        est[f"trail {n}"] = {tg: (P, const_w(trail_weights(n))) for tg in targ}
    g = pd.DataFrame(X).groupby([year, days.month.to_numpy()])
    mm = g.mean().where(g.count() >= 20)
    est["month last year"] = {tg: (mm.reindex(pd.MultiIndex.from_arrays([season_year(mid[tg]) - 1, mid[tg].month])).to_numpy(),
                                   zero_w) for tg in targ}
    cf = {"i": curves, "ii": [forward(c, min_n=1) for c in curves]}
    est["curve"] = {tg: (per_fold(lambda i: cf[tg][i]), zero_w) for tg in targ}
    for h in HALF_LIVES:
        P = ewma(X, h)
        est[f"ewma {h}"] = {tg: (P, const_w(ewma_weights(h))) for tg in targ}
    for h in HALF_LIVES:
        dev = [ewma(X - c, h) for c in curves]
        est[f"curve+ewma {h}"] = {tg: (per_fold(lambda i: cf[tg][i] + dev[i]), const_w(ewma_weights(h)))
                                  for tg in targ}

    # shrinkage: curve + w * trailing mean of departures; w, n by least squares on the training years
    sh = {tg: {} for tg in targ}
    shrink_rows = []
    for i, y in enumerate(test_years):
        dep = X - curves[i]
        tr = year < y
        tdep = {"i": dep, "ii": forward(dep)}
        for tg in targ:
            best = None
            for n in SHRINK_N:
                m = trailing(dep, n)
                ok = tr[:, None] & np.isfinite(m) & np.isfinite(tdep[tg])
                w = np.array([np.sum(m[ok[:, s], s] * tdep[tg][ok[:, s], s]) / np.sum(m[ok[:, s], s] ** 2)
                              for s in range(S)])
                mse = np.array([np.mean((tdep[tg][ok[:, s], s] - w[s] * m[ok[:, s], s]) ** 2) for s in range(S)])
                if best is None:
                    best = (np.full(S, n), w, mse, np.tile(m, 1))
                else:
                    better = mse < best[2]
                    best = (np.where(better, n, best[0]), np.where(better, w, best[1]), np.where(better, mse, best[2]),
                            np.where(better[None, :], m, best[3]))
            nn, w, _, m = best
            sh[tg][i] = (cf[tg][i] + w * m, np.stack([w[s] * trail_weights(int(nn[s])) for s in range(S)]))
            shrink_rows += [(y, tg, s, int(nn[s]), w[s]) for s in range(S)]
    est["shrink"] = {tg: (per_fold(lambda i: sh[tg][i][0]), np.stack([sh[tg][i][1] for i in range(Yn)]))
                     for tg in targ}

    # (a) curve + b m30, (b) curve + b1 m30 + b2 m(31-90) + b3 (last year's annual-mean departure): OLS on training years
    reg = {k: {tg: {} for tg in targ} for k in ("reg30", "reg3")}
    reg_rows = []
    for i, y in enumerate(test_years):
        dep = X - curves[i]
        tr = year < y
        tdep = {"i": dep, "ii": forward(dep)}
        m30 = trailing(dep, 30)
        m90 = lagged(pd.DataFrame(dep).rolling(60, min_periods=48).mean().to_numpy(), LAG + 30)
        ann = pd.DataFrame(dep).groupby(year).mean().where(pd.DataFrame(dep).groupby(year).count() >= 300)
        prev = ann.reindex(year - 1).to_numpy()
        for k, R in (("reg30", [m30]), ("reg3", [m30, m90, prev])):
            for tg in targ:
                P = np.full((T, S), np.nan)
                Wr = np.zeros((S, KW + 1))
                for s in range(S):
                    A = np.stack([r_[:, s] for r_ in R], 1)
                    ok = tr & np.isfinite(A).all(1) & np.isfinite(tdep[tg][:, s])
                    c = np.linalg.lstsq(A[ok], tdep[tg][ok, s], rcond=None)[0]
                    P[:, s] = cf[tg][i][:, s] + A @ c
                    Wr[s] = c[0] * trail_weights(30)
                    reg_rows.append((k, y, tg, s, *np.pad(c, (0, 3 - len(c)))))
                reg[k][tg][i] = (P, Wr)
    for k in reg:
        est[k] = {tg: (per_fold(lambda i: reg[k][tg][i][0]), np.stack([reg[k][tg][i][1] for i in range(Yn)]))
                  for tg in targ}

    # (c) BLUP of the bias from the past BLUP_L days of departures, covariance model fitted on training years
    bl = {tg: {} for tg in targ}
    blup_rows = []
    for i, y in enumerate(test_years):
        dep = X - curves[i]
        w, prm = blup_weights(dep[year < y])
        blup_rows += [(y, s, *prm[s]) for s in range(S)]
        d0 = np.where(np.isfinite(dep), dep, 0)
        for j, tg in enumerate(targ):
            P = np.stack([scipy.signal.lfilter(np.r_[np.zeros(LAG), w[j, s]], [1], d0[:, s]) for s in range(S)], 1)
            bl[tg][i] = (cf[tg][i] + P, w[j][:, :KW + 1 - LAG])
    est["blup"] = {tg: (per_fold(lambda i: bl[tg][i][0]),
                        np.stack([np.pad(bl[tg][i][1], ((0, 0), (LAG, 0))) for i in range(Yn)])) for tg in targ}
    shrink_rows = (shrink_rows, reg_rows, blup_rows)

    # Kalman: fit per (fold, series) on training departures, filter the whole history with that fold's parameters
    th = np.array([[whittle_fit((X - curves[i])[year < y, s]) for s in range(S)] for i, y in enumerate(test_years)])
    thb = th.reshape(Yn * S, 5)
    F, Q, P0 = state_space(thb)
    D = np.concatenate([X - curves[i] for i in range(Yn)], 1)              # (T, Yn*S), fold-major
    sf, Pf, K = kalman(D, F, Q, P0)
    rows = kalman_rows(F, Q)
    L = (np.eye(3) - K[:, :, None] * np.array([1.0, 1, 0])[None, None, :]) @ F
    sfl, Pfl = lagged(sf), lagged(Pf)
    kd = {}
    for tg in targ:
        ra, rx, iva, ivx = rows[tg]
        a_hat = np.einsum("bi,tbi->tb", ra, sfl)
        x_hat = np.einsum("bi,tbi->tb", rx, sfl)
        va = np.einsum("bi,tbij,bj->tb", ra, Pfl, ra) + iva
        vx = np.einsum("bi,tbij,bj->tb", rx, Pfl, rx) + ivx
        # lag weights on x: row_a L^(k-2) K
        Wk = np.zeros((Yn * S, KW + 1))
        v = np.einsum("bi,bij->bj", ra, np.broadcast_to(np.eye(3), L.shape))
        for k in range(LAG, KW + 1):
            Wk[:, k] = np.einsum("bi,bi->b", v, K)
            v = np.einsum("bi,bij->bj", v, L)
        r = lambda A: A.reshape(T, Yn, S)
        base = {"a": r(a_hat), "x": r(x_hat), "va": r(va), "vx": r(vx)}
        P = per_fold(lambda i: cf[tg][i] + base["a"][:, i])
        est["kalman"] = est.get("kalman", {})
        est["kalman"][tg] = (P, Wk.reshape(Yn, S, KW + 1))
        kd[tg] = {nm: per_fold(lambda i: (cf[tg][i] if nm in "ax" else 0) + base[nm][:, i]) for nm in base}
    pa, qa, p1, p2, qe = th.transpose(2, 0, 1)
    ge = ar2_acvf(p1, p2, qe, HORIZON)
    lagw = HORIZON - np.arange(HORIZON)
    kpar = dict(phi_a=pa, q_a=qa, phi_1=p1, phi_2=p2, q_e=qe, slow_var=qa / (1 - pa**2), noise_var=ge[..., 0],
                noise_var30=(ge[..., 0] * HORIZON + 2 * np.sum(lagw[1:] * ge[..., 1:HORIZON], -1)) / HORIZON**2)
    sr, rr, br = shrink_rows
    extra = dict(shrink=pd.DataFrame(sr, columns=["year", "target", "series", "n", "w"]),
                 reg=pd.DataFrame(rr, columns=["model", "year", "target", "series", "b1", "b2", "b3"]),
                 blup=pd.DataFrame(br, columns=["year", "series", "slow_var", "mix", "tau_short", "tau_long", "noise_var"]))
    return est, targ, kd, kpar, extra, fold, curves


# ---------------------------------------------------------------- Delta and the noise correction

def acov_sums(days, X, test_years=TEST_YEARS, K=SLOW_FIT[1]):
    """Per test year: sums of d_z(t) d_w(t+h), t in the year, and pair counts, h = 0..K, d = x - curve of all years.
    Returns G (Yn, S, S, K + 1), C (same)."""
    d = X - fit_curve(harmonics_doy(days), X, np.ones(len(days), bool))
    ok = np.isfinite(d)
    d0 = np.where(ok, d, 0)
    year = season_year(days)
    T, S = d.shape
    G = np.zeros((len(test_years), S, S, K + 1))
    C = np.zeros_like(G)
    for i, y in enumerate(test_years):
        idx = np.flatnonzero(year == y)
        for h in range(K + 1):
            t = idx[idx + h < T]
            G[i, :, :, h] = d0[t].T @ d0[t + h]
            C[i, :, :, h] = ok[t].T.astype(float) @ ok[t + h]
    return G, C


def noise_acov(Gs, Cs, M=M_NOISE):
    """From summed lag products (R, S, S, K + 1) and counts: autocovariance Gamma, the slow part (a quadratic in h fitted
    over SLOW_FIT to the symmetrised cross-covariance) and the noise gamma = Gamma - slow for h <= M, 0 beyond.
    Returns Gamma, line, gamma, all (R, S, S, K + 1)."""
    Gam = Gs / Cs
    h = np.arange(Gam.shape[-1])
    sl = slice(*SLOW_FIT)
    sym = (Gam + Gam.swapaxes(1, 2)) / 2
    V = np.vander(h.astype(float), SLOW_DEG + 1, increasing=True)               # (K + 1, deg + 1)
    coef = np.einsum("pk,...k->...p", np.linalg.pinv(V[sl]), sym[..., sl])
    line = np.einsum("hp,...p->...h", V, coef)
    gam = np.where(h <= M, Gam - line, 0)
    return Gam, line, gam


def noise_terms(gam):
    """gamma (R, S, S, K + 1), gamma_zw(h) = Cov(eps_z(s), eps_w(s + h)). Returns per target: noise covariance of
    the target (R, S, S), and Gk (R, S, S, KW + 1) with Cov(x_z(t - k), eps_target,w) = Gk[..., k]."""
    K = gam.shape[-1] - 1
    pad = np.concatenate([gam, np.zeros(gam.shape[:-1] + (KW + HORIZON,))], -1)
    lags = np.arange(1, HORIZON)
    n30 = (HORIZON * gam[..., 0] + np.sum((HORIZON - lags) * (gam[..., 1:HORIZON] + gam.swapaxes(1, 2)[..., 1:HORIZON]),
                                          -1)) / HORIZON**2
    k = np.arange(KW + 1)
    g30 = np.mean(np.stack([pad[..., k + j] for j in range(HORIZON)]), 0)
    return {"i": (gam[..., 0], pad[..., :KW + 1]), "ii": (n30, g30)}


def error_sums(E, fold, Yn):
    """Per test year: sum of E_z E_w over days where both are finite, and counts. (Yn, S, S) each."""
    ok = np.isfinite(E)
    E0 = np.where(ok, E, 0)
    CP = np.stack([E0[fold == i].T @ E0[fold == i] for i in range(Yn)])
    NP = np.stack([ok[fold == i].T.astype(float) @ ok[fold == i] for i in range(Yn)])
    return CP, NP


def delta2(sel, CP, NP, W, nt):
    """Delta^2_zw (R, S, S) for year multiplicities sel (R, Yn). CP, NP (Yn, S, S); W (Yn, S, KW + 1);
    nt = (noise covariance (R, S, S), Gk (R, S, S, KW + 1)). Also returns the MSE part and the correction."""
    num = np.einsum("ry,yzw->rzw", sel, NP)
    mse = np.einsum("ry,yzw->rzw", sel, CP) / num
    Cyz = np.einsum("ry,yzw,yzk,rzwk->rzw", sel, NP, W, nt[1], optimize=True) / num
    cov = Cyz + Cyz.swapaxes(1, 2)
    return mse - nt[0] + cov, mse, nt[0], cov


def summarise_d2(d2, zones):
    """(R, S, S) -> pooled-over-zones Delta^2, total Delta^2 (last series), and rbar = mean over zone pairs of
    Delta_zw / mean over zones of Delta_zz: the between-zone correlation of the estimation errors in an
    equicorrelated model (a ratio of means; per-pair ratios are unstable where a zone's Delta^2 is near 0). Each (R,)."""
    dz = np.diagonal(d2[:, :zones, :zones], axis1=1, axis2=2)
    i, j = np.triu_indices(zones, 1)
    nyca = d2[:, -1, -1] if d2.shape[1] > zones else np.full(len(d2), np.nan)
    return dz.mean(1), nyca, d2[:, i, j].mean(1) / dz.mean(1)


def analyse(days, X, names, zones, n_boot, rng, beta=None, test_years=TEST_YEARS):
    """Full pipeline. beta (T, S), if given, is the true bias (synthetic check): exact Delta^2 is computed too."""
    Yn = len(test_years)
    t0 = time.perf_counter()
    est, targ, kd, kpar, extra, fold, curves = estimators(days, X, test_years)
    for v in extra.values():
        v["series"] = np.array(names)[v.series.to_numpy()]
    t_est = time.perf_counter() - t0
    G, C = acov_sums(days, X, test_years)
    sel = np.vstack([np.ones(Yn), rng.multinomial(Yn, np.full(Yn, 1 / Yn), size=n_boot)]).astype(float)
    Gam, line, gam = noise_acov(np.einsum("ry,yzwh->rzwh", sel, G), np.einsum("ry,yzwh->rzwh", sel, C))
    nts = noise_terms(gam)
    btrue = {"i": beta, "ii": forward(beta)} if beta is not None else None
    rows, boot, preds, errs = [], [], [], {}
    for tg in targ:
        # common evaluation days: every estimator and the target finite, in a test year
        ok = (fold >= 0)[:, None] & np.isfinite(targ[tg])
        for nm in est:
            ok &= np.isfinite(est[nm][tg][0])
        for nm in est:
            P, W = est[nm][tg]
            E = np.where(ok, P - targ[tg], np.nan)
            CP, NP = error_sums(E, fold, Yn)
            d2, mse, noise, cov = delta2(sel, CP, NP, W, nts[tg])
            pz, pn, rb = summarise_d2(d2, zones)
            res = dict(estimator=nm, target=tg)
            if beta is not None:
                CPt, _ = error_sums(np.where(ok, P - btrue[tg], np.nan), fold, Yn)
                ex = np.einsum("ry,yzw->rzw", sel, CPt) / np.einsum("ry,yzw->rzw", sel, NP)
                ez, en, erb = summarise_d2(ex, zones)
                res.update(exact_zones=ez[0], exact_total=en[0], diff_zones=pz[0] - ez[0], diff_zones_se=np.std(pz[1:] - ez[1:], ddof=1),
                           diff_total=pn[0] - en[0], diff_total_se=np.std(pn[1:] - en[1:], ddof=1),
                           exact_rbar=erb[0], rbar_diff_se=np.std(rb[1:] - erb[1:], ddof=1))
            errs[(nm, tg)] = (W, CP, NP)
            for s, nmz in enumerate(names):
                v = d2[:, s, s]
                rows.append(dict(estimator=nm, target=tg, series=nmz, mse=mse[0, s, s], noise=noise[0, s, s],
                                 cov=cov[0, s, s], delta2=v[0], delta=np.sqrt(max(v[0], 0)),
                                 se_delta=np.std(np.sqrt(np.maximum(v[1:], 0)), ddof=1), rbar=np.nan))
            pm = lambda A: np.diagonal(A[0, :zones, :zones]).mean()
            rows.append(dict(estimator=nm, target=tg, series="zones", mse=pm(mse), noise=pm(noise), cov=pm(cov),
                             delta2=pz[0], delta=np.sqrt(max(pz[0], 0)),
                             se_delta=np.std(np.sqrt(np.maximum(pz[1:], 0)), ddof=1), rbar=rb[0],
                             rbar_se=np.std(rb[1:], ddof=1), **{k: v for k, v in res.items() if k not in ("estimator", "target")}))
            boot.append(pd.DataFrame(dict(estimator=nm, target=tg, rep=np.arange(n_boot + 1), zones=pz, total=pn, rbar=rb)))
            if beta is None:
                t_, s_ = np.nonzero(ok)
                preds.append(pd.DataFrame(dict(estimator=nm, target=tg, series=np.array(names)[s_], date=days[t_],
                                               estimate=P[t_, s_], observed=targ[tg][t_, s_])))
        # Kalman calibration on the same days
        for s, nmz in enumerate(names):
            m = ok[:, s]
            kd_tg = kd[tg]
            rows_k = dict(target=tg, series=nmz, days=int(m.sum()),
                          mse_x=np.mean((targ[tg][m, s] - kd_tg["x"][m, s]) ** 2), pred_mse_x=np.mean(kd_tg["vx"][m, s]),
                          model_delta2=np.mean(kd_tg["va"][m, s]))
            errs.setdefault("kcheck", []).append(rows_k)
    delta = pd.DataFrame(rows)
    kcheck = pd.DataFrame(errs.pop("kcheck"))
    h = np.arange(Gam.shape[-1])
    nacov = pd.concat([pd.DataFrame(dict(series=nmz, lag=h, acov=Gam[0, s, s], slow=line[0, s, s], noise=gam[0, s, s]))
                       for s, nmz in enumerate(names)])
    return dict(delta=delta, boot=pd.concat(boot), preds=pd.concat(preds) if preds else None, kcheck=kcheck,
                kpar=kpar, extra=extra, nacov=nacov, gam=gam, nts=nts, t_est=t_est, errs=errs, sel=sel,
                Gam0=Gam[..., 0])


def case118_delta():
    """Delta_b of the case118 study: one-year change sd of b (units of the month's sd), season cells, pooled over
    zones, net of sampling noise (results/<DATASET>_params/step_sizes.parquet, grouping season, block all)."""
    f = PARAMS_DIR / "step_sizes.parquet"
    if not f.exists():
        raise FileNotFoundError(f"{f} missing: run experiments/params.py for DATASET={NAME} first")
    st = season_steps(f)
    if "b" not in st.index:
        raise ValueError(f"{f}: no season/all/b/pooled row; rerun experiments/params.py for DATASET={NAME}")
    return float(st.sigma["b"])


def params_tau_int(parameter="b"):
    """(tau_int, se) of a parameter ('b' or 'log_s'), whole day, from results/<DATASET>_params/tau_int.parquet (params.py)."""
    f = PARAMS_DIR / "tau_int.parquet"
    if not f.exists():
        raise FileNotFoundError(f"{f} missing: run experiments/params.py for DATASET={NAME} first")
    r = pd.read_parquet(f).query(f"parameter == '{parameter}' and block == 'all'")
    if r.empty:
        raise ValueError(f"{f}: no {parameter}/all row; rerun experiments/params.py for DATASET={NAME}")
    return float(r.tau_int.iloc[0]), float(r.se.iloc[0])


# ---------------------------------------------------------------- between-zone correlation against distance

PAIR_EST = ["curve+ewma 30", "kalman"]


@functools.cache
def hourly_fits():
    """Hourly forecast-error fits of results/<DATASET>_distance: dict c0, d0 (km) of the exponential model, and
    d0_size (km), kappa (MW) of the exponential size model with c(0) = 1 (shapes.parquet, exponential/size1)."""
    fits, shapes = (ROOT / f"{NAME}_distance" / f for f in ("fits.parquet", "shapes.parquet"))
    for f in (fits, shapes):
        if not f.exists():
            raise FileNotFoundError(f"{f} missing: run experiments/distance.py for DATASET={NAME} first")
    m1 = pd.read_parquet(fits).query("kind == 'hourly' and model == 'M1'").set_index("param").value
    sz = pd.read_parquet(shapes).query("shape == 'exponential' and variant == 'size1'")
    if sz.empty or not {"c0", "L"} <= set(m1.index):
        raise ValueError(f"{fits} / {shapes}: hourly M1 or exponential/size1 row missing; rerun experiments/distance.py "
                         f"for DATASET={NAME}")
    sz = sz.iloc[0]
    return dict(c0=float(m1["c0"]), d0=float(m1["L"]), d0_size=float(sz.L), kappa=float(sz.kappa))


def has_size_fit():
    """True if results/<DATASET>_distance/shapes.parquet exists (distance.py fits the size model for NYISO only)."""
    return (ROOT / f"{NAME}_distance" / "shapes.parquet").exists()


def kappa_hourly():
    """MW, size-model kappa of the hourly forecast errors (results/<DATASET>_distance)."""
    return hourly_fits()["kappa"]


def pair_corr_reps(d2):
    """Per-replicate correlation (R, P) of zone pairs from Delta^2 matrices (R, S, S); nan where a diagonal <= 0."""
    i, j = np.array([(a, b) for a in range(len(ZONES)) for b in range(a + 1, len(ZONES))]).T
    dz = np.diagonal(d2, axis1=1, axis2=2)
    with np.errstate(invalid="ignore"):
        return np.where((dz[:, i] > 0) & (dz[:, j] > 0), d2[:, i, j] / np.sqrt(np.abs(dz[:, i] * dz[:, j])), np.nan)


def robust_se(reps):
    """se from bootstrap replicates (R, P): half the 16-84% range (the ratio is heavy-tailed where a Delta is small)."""
    q = np.nanpercentile(reps, [16, 84], axis=0)
    return (q[1] - q[0]) / 2


DIST_MODELS = {
    "c0 exp(-d/d0)": (lambda t, d, li, lj: t[0] * np.exp(-d / np.exp(t[1])), [0.5, np.log(300)],
                      ([-1, np.log(5)], [1, np.log(1e5)])),
    "size, kappa free": (lambda t, d, li, lj: np.exp(-d / np.exp(t[0])) / np.sqrt((1 + np.exp(t[1]) / li) * (1 + np.exp(t[1]) / lj)),
                         [np.log(300), np.log(500)], ([np.log(5), np.log(1e-2)], [np.log(1e5), np.log(1e6)])),
    "size, kappa fixed": (lambda t, d, li, lj: np.exp(-d / np.exp(t[0])) / np.sqrt((1 + kappa_hourly() / li) * (1 + kappa_hourly() / lj)),
                        [np.log(300)], ([np.log(5)], [np.log(1e5)])),
}


def wfit(model, d, li, lj, y, w):
    """Weighted least squares (weights w = 1/se^2) of a distance model; several starts. Returns theta."""
    f, t0, bounds = DIST_MODELS[model]
    best = None
    for scale in (0.3, 1.0, 3.0):
        x0 = np.array(t0, float)
        x0[0 if model != "c0 exp(-d/d0)" else 1] += np.log(scale)
        r = scipy.optimize.least_squares(lambda t: np.sqrt(w) * (f(t, d, li, lj) - y), x0, bounds=bounds)
        if best is None or r.cost < best.cost:
            best = r
    return best.x


def natural(model, t):
    """theta -> (c0, d0 km, kappa MW)."""
    if model == "c0 exp(-d/d0)":
        return t[0], np.exp(t[1]), np.nan
    if model == "size, kappa free":
        return 1.0, np.exp(t[0]), np.exp(t[1])
    return 1.0, np.exp(t[0]), kappa_hourly()


def fit_with_jackknife(model, d, li, lj, y, w, zi, zj, zones):
    """Fit, leave-one-zone-out jackknife se of (c0, d0, kappa), weighted R^2 in sample and out of sample (each held-out
    zone's pairs predicted by the fit without that zone; pairs held out twice are averaged)."""
    f = DIST_MODELS[model][0]
    t = wfit(model, d, li, lj, y, w)
    yb = np.sum(w * y) / np.sum(w)
    sst = np.sum(w * (y - yb) ** 2)
    r2 = 1 - np.sum(w * (y - f(t, d, li, lj)) ** 2) / sst
    jk, pred, cnt = [], np.zeros_like(y), np.zeros_like(y)
    for z in zones:
        out = (zi == z) | (zj == z)
        tz = wfit(model, d[~out], li[~out], lj[~out], y[~out], w[~out])
        jk.append(natural(model, tz))
        pred[out] += f(tz, d[out], li[out], lj[out])
        cnt[out] += 1
    jk = np.array(jk)
    se = np.sqrt((len(jk) - 1) / len(jk) * np.sum((jk - jk.mean(0)) ** 2, 0))
    r2_lozo = 1 - np.sum(w * (y - pred / cnt) ** 2) / sst
    return natural(model, t), se, r2, r2_lozo, t


def distance_section(r, names, sd_m, days, X, n_boot):
    """Per-pair correlation of the bias estimation errors (target i) for PAIR_EST, fits against distance and zone
    load, comparison with the forecast-error correlations, and the total Delta implied by the zones."""
    import scipy.stats
    if not has_size_fit():
        report("\n## Between-zone correlation of the bias estimation errors against distance\n")
        report("Skipped: size-attenuation model fitted for NYISO only (no results/<DATASET>_distance/shapes.parquet).\n")
        return
    Z = len(ZONES)
    pairs = pd.read_parquet(ROOT / f"{NAME}_distance" / "pairs.parquet")
    hourly = pairs[pairs.kind == "hourly"].set_index("pair")
    load = pd.read_parquet(ROOT / f"{NAME}_distance" / "zone_load.parquet").set_index("zone").load_mw
    ij = [(a, b) for a in range(Z) for b in range(a + 1, Z)]
    keys = [f"{ZONES[a]}|{ZONES[b]}" for a, b in ij]
    zi, zj = np.array(ij).T
    km = hourly.loc[keys, "km"].to_numpy()
    li, lj = load.loc[np.array(ZONES)[zi]].to_numpy(), load.loc[np.array(ZONES)[zj]].to_numpy()
    # daily-mean forecast-error correlations: x - curve (total), and its short-memory noise part
    G0 = r["Gam0"][:, :Z, :Z]
    g0 = r["gam"][:, :Z, :Z, 0]
    daily = pair_corr_reps(G0)
    daily_noise = pair_corr_reps(g0)
    rows = {}
    d2s = {}
    for nm in PAIR_EST:
        W, CP, NP = r["errs"][(nm, "i")]
        d2 = delta2(r["sel"], CP, NP, W, r["nts"]["i"])[0]
        d2s[nm] = d2
        rows[nm] = pair_corr_reps(d2[:, :Z, :Z])
    tab = pd.DataFrame(dict(pair=keys, zone_i=np.array(ZONES)[zi], zone_j=np.array(ZONES)[zj], km=km, load_i=li, load_j=lj,
                            hourly=hourly.loc[keys, "corr"].to_numpy(), hourly_se=hourly.loc[keys, "se"].to_numpy(),
                            daily=daily[0], daily_se=robust_se(daily[1:]),
                            daily_noise=daily_noise[0], daily_noise_se=robust_se(daily_noise[1:])))
    for nm in PAIR_EST:
        tab[nm] = rows[nm][0]
        tab[f"{nm} se"] = robust_se(rows[nm][1:])
    tab.to_parquet(OUT / "pair_corr.parquet")

    hf = hourly_fits()
    report("\n## Between-zone correlation of the bias estimation errors against distance (target i)\n")
    report("Per zone pair: corr = Delta_zw / sqrt(Delta_zz Delta_ww), Delta_zw = cross MSE - noise cross-covariance + "
           "estimator-noise cross terms (as for the pooled rbar). se: half the 16-84% range of the year-block bootstrap "
           "(the ratio is heavy-tailed where a zone's Delta is small); pairs with se > 0.5 or no estimate are dropped "
           "from the fits. Distances and zone mean loads from results/<DATASET>_distance (load-centre cities, "
           "great-circle km). Fits weighted by 1/se^2; se of parameters: leave-one-zone-out jackknife; R^2 weighted, in "
           "sample and leave-one-zone-out (each zone's pairs predicted without it). Size model: corr = exp(-d/d0) a_i "
           "a_j, a_i^2 = 1/(1 + kappa/L_i). Hourly forecast errors (distance): "
           f"c0 {hf['c0']:.2f}, d0 {hf['d0']:.0f} km; size model d0 {hf['d0_size']:.0f} km, kappa {hf['kappa']:.0f} MW.\n")
    report("| estimator | MHKVL | model | pairs | c0 | d0 (km) | kappa (MW) | R^2 | R^2 LOZO |")
    report("|---|---|---|---|---|---|---|---|---|")
    fits = []
    for nm in PAIR_EST:
        for mh in ("in", "out"):
            ok = np.isfinite(tab[nm]) & (tab[f"{nm} se"] < 0.5) & (tab[f"{nm} se"] > 0)
            if mh == "out":
                ok &= (tab.zone_i != "MHKVL") & (tab.zone_j != "MHKVL")
            o = ok.to_numpy()
            zones_used = [k for k in range(Z) if mh == "in" or ZONES[k] != "MHKVL"]
            y, w = tab[nm].to_numpy()[o], 1 / tab[f"{nm} se"].to_numpy()[o] ** 2
            for md in DIST_MODELS:
                p, se, r2, r2l, _ = fit_with_jackknife(md, km[o], li[o], lj[o], y, w, zi[o], zj[o], zones_used)
                fits.append(dict(estimator=nm, mhkvl=mh, model=md, pairs=int(o.sum()), c0=p[0], c0_se=se[0], d0=p[1],
                                 d0_se=se[1], kappa=p[2], kappa_se=se[2], r2=r2, r2_lozo=r2l))
                c0 = f"{p[0]:.2f} ± {se[0]:.2f}" if md == "c0 exp(-d/d0)" else "1"
                kp = f"{p[2]:.0f} ± {se[2]:.0f}" if md == "size, kappa free" else (f"{kappa_hourly():.0f} (fixed)" if md == "size, kappa fixed" else "-")
                report(f"| {nm} | {mh} | {md} | {int(o.sum())} | {c0} | {p[1]:.0f} ± {se[1]:.0f} | {kp} | {r2:.2f} | {r2l:.2f} |")
    fits = pd.DataFrame(fits)
    fits.to_parquet(OUT / "pair_fits.parquet")

    # ratio to the forecast-error correlations: y = c x through the origin, weighted, jackknife over zones
    report("\n**Ratio to the forecast-error correlation.** y = c x through the origin, weights 1/se_y^2 (x's se "
           "ignored), jackknife se over zones; chi2/df of the residuals (1 if the ratio is constant up to noise); "
           "correlation of y with x over pairs. x: hourly errors (whole record, distance); daily-mean errors "
           "(x - seasonal curve, test years, includes the slow common drift); the short-memory noise part of the "
           "daily mean (lags <= 14 days removed of the slow part, as in the Delta correction).\n")
    report("| estimator | x | c ± se | chi2/df | corr(y, x) | median per-pair ratio | mean x |")
    report("|---|---|---|---|---|---|---|")
    ratio_rows = []
    for nm in PAIR_EST:
        ok = (np.isfinite(tab[nm]) & (tab[f"{nm} se"] < 0.5) & (tab[f"{nm} se"] > 0)).to_numpy()
        for xn in ("hourly", "daily", "daily_noise"):
            x, y, w = tab[xn].to_numpy()[ok], tab[nm].to_numpy()[ok], 1 / tab[f"{nm} se"].to_numpy()[ok] ** 2
            c = np.sum(w * x * y) / np.sum(w * x**2)
            jk = []
            for z in range(Z):
                k = ~((zi[ok] == z) | (zj[ok] == z))
                jk.append(np.sum(w[k] * x[k] * y[k]) / np.sum(w[k] * x[k] ** 2))
            jk = np.array(jk)
            cse = np.sqrt((Z - 1) / Z * np.sum((jk - jk.mean()) ** 2))
            chi = np.sum(w * (y - c * x) ** 2) / (len(y) - 1)
            ratio_rows.append(dict(estimator=nm, x=xn, c=c, c_se=cse, chi2_df=chi, corr=np.corrcoef(x, y)[0, 1],
                                   median_ratio=np.median(y / x), mean_x=x.mean()))
            report(f"| {nm} | {xn} | {c:.2f} ± {cse:.2f} | {chi:.2f} | {np.corrcoef(x, y)[0, 1]:.2f} | "
                   f"{np.median(y / x):.2f} | {x.mean():.3f} |")
    pd.DataFrame(ratio_rows).to_parquet(OUT / "pair_ratio.parquet")
    report(f"\nThe mean of the per-pair correlations is above the pooled rbar of the main table, because rbar divides "
           f"by the mean Delta_zz, which MHKVL inflates. Mean over pairs (all 55): hourly {tab.hourly.mean():.3f}, daily-mean {tab.daily.mean():.3f}, "
           f"daily-mean noise part {tab.daily_noise.mean():.3f}; " +
           ", ".join(f"{nm} {np.nanmean(tab[nm]):.3f}" for nm in PAIR_EST) + ".\n")

    # consistency: total Delta from the zones. x_N = sum_z e_z / sd_N, x_z = e_z / sd_z, so for estimators linear in x
    # (both are, up to the per-month scale) Delta_N^2 = sum_zw (sd_z sd_w / sd_N^2) Delta_zw, averaged over months.
    s = sd_m.to_numpy()                                                        # (C, S), C = (season-year, month) cells
    cw = cell_weights(cell_of(sd_m, days), days, len(sd_m))                    # (C,) test-year day shares
    wts = (s[:, :Z, None] * s[:, None, :Z]) / s[:, -1, None, None] ** 2        # (C, Z, Z)
    report("**Consistency: total Delta from all zones.** Delta_N^2 = mean over the test-year days' (season-year, month) cells of sum_zw "
           "(sd_z sd_w / sd_N^2) Delta_z Delta_w corr_zw, sd the trailing monthly sd (the units of x), Delta_z measured. "
           "corr_zw: measured per pair (the cross Delta^2 directly), the fitted models (MHKVL in), 0 and 1.\n")
    report("| estimator | measured total | measured corr | gap (measured corr - total) ± se | " + " | ".join(DIST_MODELS) + " | corr 0 | corr 1 |")
    report("|---|---|---|---|" + "---|" * (len(DIST_MODELS) + 2))
    for nm in PAIR_EST:
        d2r = d2s[nm]
        rec_r = np.sqrt(np.maximum(np.einsum("zw,rzw->r", np.tensordot(cw, wts, 1), d2r[:, :Z, :Z]), 0))
        gap_r = rec_r - np.sqrt(np.maximum(d2r[:, -1, -1], 0))
        gap = f"{gap_r[0]:+.3f} ± {np.std(gap_r[1:], ddof=1):.3f}"
        d2 = d2s[nm][0]
        dz = np.sqrt(np.maximum(np.diagonal(d2)[:Z], 0))
        meas = np.sqrt(cw @ np.sum(wts * d2[:Z, :Z], (1, 2)))
        cells = []
        for md in DIST_MODELS:
            fr = fits[(fits.estimator == nm) & (fits.mhkvl == "in") & (fits.model == md)].iloc[0]
            t = {"c0 exp(-d/d0)": [fr.c0, np.log(fr.d0)], "size, kappa free": [np.log(fr.d0), np.log(fr.kappa)],
                 "size, kappa fixed": [np.log(fr.d0)]}[md]
            C = np.eye(Z)
            C[zi, zj] = C[zj, zi] = DIST_MODELS[md][0](np.array(t), km, li, lj)
            cells.append(np.sqrt(cw @ np.sum(wts * np.outer(dz, dz) * C, (1, 2))))
        c0_ = np.sqrt(cw @ np.sum(wts * np.diag(dz**2), (1, 2)))
        c1_ = np.sqrt(cw @ np.sum(wts * np.outer(dz, dz), (1, 2)))
        mN = d2[-1, -1]
        report(f"| {nm} | {np.sqrt(mN):.3f} | {meas:.3f} | {gap} | " + " | ".join(f"{v:.3f}" for v in cells) +
               f" | {c0_:.3f} | {c1_:.3f} |")
    G0 = r["Gam0"][0]
    gN = r["gam"][0]
    report(f"\nThe fitted correlations reproduce the measured-correlation value, so the gap to the total's own Delta "
           f"is in the aggregation formula, not in the distance model. With month-varying scales, the mean weights are "
           f"only approximate: total variance of x - curve aggregates (total {G0[-1, -1]:.4f}, from the zones "
           f"{np.sum(np.tensordot(cw, wts, 1) * G0[:Z, :Z]):.4f}), but the noise variance from the slow/noise split does not (total "
           f"{gN[-1, -1, 0]:.4f}, from the zones {np.sum(np.tensordot(cw, wts, 1) * gN[:Z, :Z, 0]):.4f}), because the 15-90 day "
           "cross-covariances that set the slow part mix months with different weights.\n")

    # the same check with one constant scale per series (rms over months), where x_N = sum_z (sd_z / sd_N) x_z exactly
    s = sd_m.to_numpy()
    const = np.sqrt(cw @ s**2)
    Xc = X * sd_at(sd_m, days) / const
    rc = analyse(days, Xc, names, Z, n_boot, np.random.default_rng(SEED))
    wc = const[:Z, None] * const[None, :Z] / const[-1] ** 2
    report("**The same check at a constant scale per series** (x divided by the rms over months of the monthly sd "
           "instead of the month's sd; then x_N = sum_z (sd_z/sd_N) x_z exactly and Delta_N^2 = sum_zw w_zw Delta_zw "
           f"holds for estimators linear in x with the same weights in every series). Same seeds, {n_boot} replicates. "
           "Fitted correlations as above (MHKVL in).\n")
    report("| estimator | total own Delta | measured corr | " + " | ".join(DIST_MODELS) + " | corr 0 | corr 1 | zones Delta (this scale) |")
    report("|---|---|---|" + "---|" * (len(DIST_MODELS) + 3))
    for nm in PAIR_EST:
        W, CP, NP = rc["errs"][(nm, "i")]
        d2r = delta2(rc["sel"], CP, NP, W, rc["nts"]["i"])[0]
        own = np.sqrt(np.maximum(d2r[:, -1, -1], 0))
        meas = np.sqrt(np.maximum(np.einsum("zw,rzw->r", wc, d2r[:, :Z, :Z]), 0))
        dz = np.sqrt(np.maximum(np.diagonal(d2r[0])[:Z], 0))
        cells = []
        for md in DIST_MODELS:
            fr = fits[(fits.estimator == nm) & (fits.mhkvl == "in") & (fits.model == md)].iloc[0]
            t = {"c0 exp(-d/d0)": [fr.c0, np.log(fr.d0)], "size, kappa free": [np.log(fr.d0), np.log(fr.kappa)],
                 "size, kappa fixed": [np.log(fr.d0)]}[md]
            C = np.eye(Z)
            C[zi, zj] = C[zj, zi] = DIST_MODELS[md][0](np.array(t), km, li, lj)
            cells.append(np.sqrt(np.sum(wc * np.outer(dz, dz) * C)))
        report(f"| {nm} | {fmt(own[0], np.std(own[1:], ddof=1))} | {fmt(meas[0], np.std(meas[1:], ddof=1))} | "
               + " | ".join(f"{v:.3f}" for v in cells) + f" | {np.sqrt(np.sum(wc * np.diag(dz**2))):.3f} | "
               f"{np.sqrt(np.sum(wc * np.outer(dz, dz))):.3f} | {np.sqrt(np.mean(dz**2)):.3f} |")
    report("")


# ---------------------------------------------------------------- report

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=1000)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()

    # synthetic check first: N_SYN independent realisations with known beta
    syn = []
    for k in range(N_SYN):
        sdays, sX, sbeta = synthetic(seed=SYN_SEED + k)
        q = analyse(sdays, sX, [f"S{s}" for s in range(sX.shape[1] - 1)] + ["TOT"], sX.shape[1] - 1, SYN_BOOT,
                    np.random.default_rng(SYN_SEED + k), beta=sbeta)["delta"]
        syn.append(q[q.series == "zones"].assign(seed=SYN_SEED + k))
    syn = pd.concat(syn)
    syn.to_parquet(OUT / "synthetic.parquet")

    df = load_errors()
    days, X, names, sd_m = load_daily(df)
    Z = len(ZONES)
    r = analyse(days, X, names, Z, args.boot, np.random.default_rng(SEED))
    d = r["delta"]
    d.to_parquet(OUT / "delta.parquet")
    r["boot"].to_parquet(OUT / "boot.parquet")
    r["preds"].to_parquet(OUT / "predictions.parquet")
    r["nacov"].to_parquet(OUT / "noise_acov.parquet")
    r["kcheck"].to_parquet(OUT / "kalman_check.parquet")
    kp = r["kpar"]
    kpar = pd.concat([pd.DataFrame(dict(year=y, series=names, **{k: v[i] for k, v in kp.items()}))
                      for i, y in enumerate(TEST_YEARS)])
    kpar.to_parquet(OUT / "kalman.parquet")
    for k, v in r["extra"].items():
        v.to_parquet(OUT / f"{k}.parquet")

    # ---------------- summary
    report("# Tracking the current bias of the NYISO day-ahead load-forecast error\n")
    report(f"Daily x = mean over the day's hours of the error (actual - forecast, MW) / sd of the series in that calendar "
           f"month (rms over years of the within-month-year sd of hourly errors), so x is in the units of b = bias/sd "
           f"(params). all zones and the total (sum of the zones' hourly errors, in its own sd). "
           f"{days[0].date()} to {days[-1].date()}; days with < {MIN_HOURS} hours are missing "
           f"({int(np.isnan(X[:, 0]).sum())} zone days, the spring DST days). Test years {TEST_YEARS[0]}-{TEST_YEARS[-1]}, "
           f"rolling origin: the estimate for day t uses x through day t-{LAG}; anything fitted (seasonal curve, Kalman "
           f"variances, shrinkage) uses years before the test year only. Targets: (i) x on day t; (ii) the mean of x over "
           f"days t..t+29 (>= {MIN_FWD} present). All estimators are scored on the same days.\n")
    report(f"Delta^2 = E(beta_hat - beta_target)^2 = MSE - noise + cov. noise: variance of the target's own noise "
           f"(eps of day t, or its 30-day mean). cov: 2 Cov(beta_hat, eps_target), nonzero because eps is autocorrelated "
           f"and an estimator's weights on days t-2.. overlap its memory. Noise autocovariance gamma(h): autocovariance "
           f"of x minus the all-years seasonal curve, minus the slow part (a quadratic in h fitted over lags "
           f"{SLOW_FIT[0]}-{SLOW_FIT[1]} days, extrapolated), for h <= {M_NOISE}, zero beyond; from the test years. "
           f"se: bootstrap over the {len(TEST_YEARS)} test years ({args.boot} replicates, seed {SEED}; the noise "
           f"autocovariance is re-estimated in each). 'zones': Delta^2 averaged over all zones, then sqrt. "
           f"Delta is at the calendar month's sd (fixed scale, not re-estimated). Reference: the case118 study's "
           f"Delta_b = {case118_delta():.2f} (one-year change sd of b, season cells, pooled over zones).\n")

    # noise
    gam0 = r["gam"][0]
    gz = np.array([gam0[s, s] for s in range(Z)]).mean(0)
    rk = gz / gz[0]
    tau = 1 + 2 * rk[1:M_NOISE + 1].sum()
    nn = r["nacov"]
    report("## Noise of the daily mean\n")
    _t = params_tau_int()
    report(f"Zones pooled: noise variance gamma(0) = {gz[0]:.3f} (sd units^2), slow (bias) variance at lag 0 "
           f"(the extrapolated line) = {nn[(nn.series.isin(ZONES)) & (nn.lag == 0)].slow.mean():.3f}, autocovariance of "
           f"x - curve at lag 0 = {nn[(nn.series.isin(ZONES)) & (nn.lag == 0)].acov.mean():.3f}. "
           f"tau_int = 1 + 2 sum_(k<={M_NOISE}) r_k = {tau:.2f} (params: {_t[0]:.2f} ± {_t[1]:.2f} for b, whole day). "
           f"total: gamma(0) = {gam0[-1, -1, 0]:.3f}, tau_int = {1 + 2 * (gam0[-1, -1, 1:M_NOISE + 1] / gam0[-1, -1, 0]).sum():.2f}.\n")
    tau_ref = pd.read_parquet(PARAMS_DIR / "acf.parquet")
    tau_ref = tau_ref[(tau_ref.parameter == "b") & (tau_ref.block == "all")].set_index("lag").acf
    report("| lag k | 1 | 2 | 3 | 5 | 7 | 10 | 14 |")
    report("|---|---|---|---|---|---|---|---|")
    ks = [1, 2, 3, 5, 7, 10, 14]
    report("| r_k here, zones | " + " | ".join(f"{rk[k]:.3f}" for k in ks) + " |")
    report("| r_k params (b) | " + " | ".join(f"{tau_ref.get(k, np.nan):.3f}" for k in ks) + " |")
    rN = gam0[-1, -1] / gam0[-1, -1, 0]
    report("| r_k here, total | " + " | ".join(f"{rN[k]:.3f}" for k in ks) + " |")
    n1, n30 = r["nts"]["i"][0][0], r["nts"]["ii"][0][0]
    report(f"\nTarget noise variance (zones mean; total): (i) {np.diagonal(n1)[:Z].mean():.3f}; {n1[-1, -1]:.3f}. "
           f"(ii) {np.diagonal(n30)[:Z].mean():.3f}; {n30[-1, -1]:.3f}.\n")

    # main table
    report("## Delta by estimator\n")
    report("Delta ± se (sd units). MSE and noise for the zones pooled. Best per column in bold.\n")
    piv = d[d.series.isin(["zones", TOTAL])]
    best = {(tg, s): piv[(piv.target == tg) & (piv.series == s)].sort_values("delta2").estimator.iloc[0]
            for tg in TARGETS for s in ("zones", TOTAL)}
    report("| estimator | (i) zones | (i) total | (ii) zones | (ii) total | (i) MSE zones | (i) cov zones | (ii) MSE zones | (ii) cov zones |")
    report("|---|---|---|---|---|---|---|---|---|")
    for nm in d.estimator.unique():
        cells = []
        for tg in TARGETS:
            for s in ("zones", TOTAL):
                q = piv[(piv.estimator == nm) & (piv.target == tg) & (piv.series == s)].iloc[0]
                c = fmt(q.delta, q.se_delta)
                cells.append(f"**{c}**" if best[(tg, s)] == nm else c)
        mz = {tg: piv[(piv.estimator == nm) & (piv.target == tg) & (piv.series == "zones")].iloc[0] for tg in TARGETS}
        report(f"| {nm} | " + " | ".join(cells) + f" | {mz['i'].mse:.3f} | {mz['i']['cov']:.4f} | {mz['ii'].mse:.3f} | "
               f"{mz['ii']['cov']:.4f} |")

    # differences against the best, paired over replicates
    b = r["boot"]
    report("\n**Paired differences in Delta^2 against the best estimator of each column** (bootstrap se; same "
           "replicates), for the leading estimators:\n")
    report("| estimator | (i) zones | (i) total | (ii) zones | (ii) total |")
    report("|---|---|---|---|---|")
    lead = (piv[piv.series == "zones"].groupby("estimator").delta2.mean().sort_values().index[:8])
    for nm in lead:
        cells = []
        for tg in TARGETS:
            for s in ("zones", TOTAL):
                a = b[(b.estimator == nm) & (b.target == tg)][s].to_numpy()
                c = b[(b.estimator == best[(tg, s)]) & (b.target == tg)][s].to_numpy()
                cells.append(f"{a[0] - c[0]:+.4f} ± {np.std(a[1:] - c[1:], ddof=1):.4f}")
        report(f"| {nm} | " + " | ".join(cells) + " |")

    # recommended: lowest Delta^2 summed over the four columns
    tot = piv.groupby("estimator").delta2.sum().sort_values()
    rec = tot.index[0]
    report(f"\n**Recommended: {rec}** (lowest Delta^2 summed over the four columns; then "
           + ", ".join(tot.index[1:4]) + ").\n")
    report("**Delta per zone** (± se), leading estimators. Zones pooled without MHKVL in the last row.\n")
    top = list(dict.fromkeys([rec, "kalman", "blup", "reg3"]))
    report("| zone | " + " | ".join(f"{nm} ({tg})" for nm in top for tg in TARGETS) + " |")
    report("|---|" + "---|" * (2 * len(top)))
    for z in names:
        report(f"| {z} | " + " | ".join(fmt(*d[(d.estimator == nm) & (d.target == tg) & (d.series == z)][["delta", "se_delta"]].iloc[0])
                                        for nm in top for tg in TARGETS) + " |")
    exm = [z for z in ZONES if z != "MHKVL"]
    report("| zones ex MHKVL | " + " | ".join(
        f"{np.sqrt(max(d[(d.estimator == nm) & (d.target == tg) & d.series.isin(exm)].delta2.mean(), 0)):.3f}"
        for nm in top for tg in TARGETS) + " |")

    report("\n## Between-zone correlation of the estimation errors\n")
    report("rbar = mean over the 55 zone pairs of Delta_zw / mean over all zones of Delta_zz, Delta_zw the "
           "covariance of beta_hat - beta between zones, from the cross-products of the errors with the same noise "
           "correction (noise cross-covariances from the same slow/noise split). It is the r of an equicorrelated "
           "model with Delta^2 the zones' mean.\n")
    report("| estimator | (i) rbar | (ii) rbar |")
    report("|---|---|---|")
    for nm in list(dict.fromkeys([rec, *lead])):
        q = piv[(piv.estimator == nm) & (piv.series == "zones")].set_index("target")
        report(f"| {nm} | {fmt(q.loc['i'].rbar, q.loc['i'].rbar_se)} | {fmt(q.loc['ii'].rbar, q.loc['ii'].rbar_se)} |")

    # Kalman
    kc = r["kcheck"]
    report("\n## Kalman model: its own split and calibration\n")
    report("Per test year and series the model x - curve = a + e (a AR(1), e AR(2)) is fitted by Whittle likelihood "
           "on the training years. Medians over test years, then mean over zones (total separate). Calibration: realised "
           "MSE of the model's prediction of x (target i) or of the 30-day mean (ii), including the predictable part of "
           "e, against the model's predictive variance, on the evaluation days. Model Delta^2: the model's posterior "
           "variance of a (its own signal/noise split), against the nonparametric Delta^2 for the same estimator.\n")
    med = kpar.groupby("series")[list(kp)].median()
    report("| series | phi_a | slow sd | a innovation sd | noise var (model) | noise var (nonparam.) | noise var 30-day (model) | noise var 30-day (nonparam.) |")
    report("|---|---|---|---|---|---|---|---|")
    for lab, sel_s in (("zones", ZONES), (TOTAL, [TOTAL])):
        m = med.loc[sel_s].mean()
        idx = [names.index(s) for s in sel_s]
        report(f"| {lab} | {m.phi_a:.4f} | {np.sqrt(m.slow_var):.3f} | {np.sqrt(m.q_a):.4f} | {m.noise_var:.3f} | "
               f"{np.mean([n1[i, i] for i in idx]):.3f} | {m.noise_var30:.4f} | {np.mean([n30[i, i] for i in idx]):.4f} |")
    report("\n| target | series | realised MSE of x | predicted MSE of x | ratio | model Delta^2 | nonparametric Delta^2 (kalman) |")
    report("|---|---|---|---|---|---|---|")
    for tg in TARGETS:
        for lab, sel_s in (("zones", ZONES), (TOTAL, [TOTAL])):
            q = kc[(kc.target == tg) & kc.series.isin(sel_s)]
            npd = piv[(piv.estimator == "kalman") & (piv.target == tg) & (piv.series == lab)].delta2.iloc[0]
            report(f"| {tg} | {lab} | {q.mse_x.mean():.4f} | {q.pred_mse_x.mean():.4f} | {q.mse_x.mean() / q.pred_mse_x.mean():.3f} | "
                   f"{q.model_delta2.mean():.4f} | {npd:.4f} |")

    # shrinkage
    sh = r["extra"]["shrink"]
    report("\n**Shrinkage weights** (median over test years; zones mean, total): ")
    for tg in TARGETS:
        q = sh[sh.target == tg]
        report(f"- target {tg}: w = {q[q.series.isin(ZONES)].groupby('series').w.median().mean():.2f}, "
               f"{q[q.series == TOTAL].w.median():.2f}; window n (most common) = {q.n.mode().iloc[0]} days.")

    # robustness to M
    report(f"\n## Robustness of Delta to the noise window M (lags 0..M are noise)\n")
    report("| M (days) | " + " | ".join(f"{nm} ({tg}) zones / total" for nm in ("kalman", "trail 30") for tg in TARGETS) + " |")
    report("|---|---|---|---|---|")
    G, C = acov_sums(days, X)
    sel0 = np.ones((1, len(TEST_YEARS)))
    for M in (7, 10, 14, 21):
        _, _, gM = noise_acov(np.einsum("ry,yzwh->rzwh", sel0, G), np.einsum("ry,yzwh->rzwh", sel0, C), M=M)
        nt = noise_terms(gM)
        cells = []
        for nm in ("kalman", "trail 30"):
            for tg in TARGETS:
                W, CP, NP = r["errs"][(nm, tg)]
                v = delta2(sel0, CP, NP, W, nt[tg])[0][0]
                cells.append(f"{np.sqrt(max(np.diagonal(v)[:Z].mean(), 0)):.3f} / {np.sqrt(max(v[-1, -1], 0)):.3f}")
        report(f"| {M} | " + " | ".join(cells) + " |")

    distance_section(r, names, sd_m, days, X, args.boot)

    # synthetic check
    report("\n## Synthetic check (known bias)\n")
    report(f"bias_tracking.synthetic, {N_SYN} realisations (seeds {SYN_SEED}..{SYN_SEED + N_SYN - 1}): 4 series "
           f"(the last stands in for the total), season-years {YEARS[0]}-{YEARS[-1]} daily, "
           "beta = 0.6 + 0.3 cos(season) + AR(1) (time constant 120 "
           "days, sd 0.35, correlated 0.4 across series), eps AR(2) (0.45, -0.10), variance 0.5, correlated 0.3. Same "
           "pipeline and test years. Exact: mean (beta_hat - beta_target)^2 with the true beta, same days. Pooled over "
           "the first 3 series. Columns: mean over realisations; recovered - exact ± its se over realisations; sd over "
           f"realisations of the recovered Delta against the mean bootstrap se ({SYN_BOOT} replicates each); rbar.\n")
    report("| estimator | target | exact Delta | recovered Delta | recovered - exact Delta^2 | z | sd of Delta | mean boot se | exact rbar | recovered rbar |")
    report("|---|---|---|---|---|---|---|---|---|---|")
    g = syn.groupby(["target", "estimator"], sort=False)
    sm = g.agg(ex=("exact_zones", "mean"), d2=("delta2", "mean"), dd=("diff_zones", "mean"), dds=("diff_zones", "std"),
               dsd=("delta", "std"), bse=("se_delta", "mean"), er=("exact_rbar", "mean"), rr=("rbar", "mean"))
    sm["z"] = sm.dd / (sm.dds / np.sqrt(N_SYN))
    show = ["zero", "trail 30", "month last year", "curve", "ewma 14", "curve+ewma 30", "shrink", "reg30", "reg3",
            "blup", "kalman"]
    for (tg, nm), q in sm.iterrows():
        if nm in show:
            report(f"| {nm} | {tg} | {np.sqrt(q.ex):.3f} | {np.sqrt(max(q.d2, 0)):.3f} | {q.dd:+.4f} ± "
                   f"{q.dds / np.sqrt(N_SYN):.4f} | {q.z:+.1f} | {q.dsd:.3f} | {q.bse:.3f} | {q.er:.3f} | {q.rr:.3f} |")
    report(f"\nAll {len(sm)} rows: max |z| = {sm.z.abs().max():.1f}; recovered - exact Delta^2 ranges "
           f"{sm.dd.min():+.4f} to {sm.dd.max():+.4f} (mean {sm.dd.mean():+.4f}). The remaining small negative offset "
           "is the quadratic extrapolation of the slow autocovariance to lag 0 (a line gave about -0.004). The bootstrap "
           f"over {len(TEST_YEARS)} years understates the se: mean boot se / sd over realisations = "
           f"{(sm.bse / sm.dsd).median():.2f} (median over rows), so the se in the tables above are likely ~"
           f"{100 * (1 - (sm.bse / sm.dsd).median()):.0f}% low.\n")

    report(f"Run time: {time.perf_counter() - t0:.0f} s (estimators on the NYISO data {r['t_est']:.0f} s). No OPF solves.")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
