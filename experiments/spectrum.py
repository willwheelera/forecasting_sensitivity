"""Fourier analysis of raw ISO day-ahead load-forecast errors e = actual - forecast (MW, raw ISO forecast, hourly).

Time: the naive local-clock hourly grid of load_errors(); missing hours (DST-change days, missing days, excluded events)
stay NaN and are never zero-filled in a fit: every least-squares fit uses only the available hours.
Phase reference: hours h since Monday 2000-01-03 00:00, so daily phases are clock hours and weekly phases hours since
Monday 00:00; annual terms use the fractional calendar year yf (Jan 1 00:00 = 0, year length 365 or 366 days).

1. Discovery spectrum (Welch): one-sided PSD (MW^2 per cycle/h) averaged over Hann-tapered SEG = 1344 h (8-week)
   segments with 50% overlap, inside runs of hours where every zone is present; segment means removed. Cross spectra
   S_ij(f) give the magnitude-squared coherence |S_ij|^2 / (S_ii S_jj). Peaks: local maxima of S_ii with power relative
   to the local background = S(f) / median S over bins f +- BG_BINS excluding +-BG_GAP.
2. Daily cycle in time: non-overlapping WIN = 672 h (28-day) windows; per window and zone, LS fit of
   x_t = m + sum_k [a_k cos(2 pi k h/P) + b_k sin(2 pi k h/P)], P = 24 h (k = 1..4) and 168 h (k = 1..3), on the
   available hours; windows with coverage < MIN_COVER are dropped. Complex coefficient c = a - i b, amplitude |c| MW,
   peak at h = P/(2 pi k) atan2(b, a) mod P/k.
   se: the residual is strongly autocorrelated (lag-1 corr ~0.9), so the iid OLS se (sigma^2 (A'A)^-1) is far too small at
   low frequencies. Treat the noise as locally white at each fitted frequency f with the level S2(f) of its two-sided
   spectrum (var = int_-1/2^1/2 S2 df): Var(a_k), Var(b_k) = S2(f_k) [(A'A)^-1]_kk, which is exact for white noise and the
   standard large-N result (2 S2(f)/N) for smooth spectra. S2(f) = mean residual periodogram |sum_t r_t e^(-2 pi i j t/N)|^2 / n
   over Fourier bins j within +-NB of f (fitted bins and bin 0 excluded; r = 0 at missing hours, n = available hours).
   Check on the data: for consecutive windows, q = |c_w - c_(w+1)|^2 / (v_w + v_(w+1)) (v = Var a + Var b) is chi2_2/2 with
   median ln 2 if the cycle is stable and the se right; ratio median(q)/ln 2 is reported per harmonic.
3. Annual cycle: per calendar year (coverage >= MIN_COVER) and the whole record, LS fit of mean + annual harmonics
   (k = 1, 2 in yf, period ~8766 h) + the daily and weekly terms. se = S2(f_k) [(A'A)^-1]_kk with S2 from the whole-record
   residual periodogram over bins within +-NB_ANNUAL of each annual frequency (excluding +-1.5 bins of any fitted
   frequency); the per-year se uses the same level, because a 1-year fit cannot resolve the spectrum near 1/yr.
4. Cross-zone: (a) complex correlation over windows of daily coefficients, sum (c_i - m_i) conj(c_j - m_j) / sqrt(...),
   with m = each zone's mean coefficient over windows (anomaly) or m = 0 (cycle kept); plus Pearson correlation of the
   amplitudes |c|. (b) interval coherence |sum_b S_ij|^2 / (sum_b S_ii sum_b S_jj) over Welch bins b in the daily (1/24 h +- 1
   bin), weekly (1/168 h +- 1 bin), low (0 < f < 1/168 h) intervals and all bins; against great-circle pair distance and the
   hourly error correlation.
No randomness. OPF solves: 0.

Writes results/<DATASET>_spectrum/: summary.md, welch.parquet (zone pair, freq, re/im of the cross spectrum; i = j
auto spectra), peaks.parquet, windows.parquet (zone x window x term), annual.parquet (zone x year x term),
pairs.parquet (pair x interval coherence, distance, correlations), window_corr.parquet (pair x daily harmonic x centring).

Run:  OMP_NUM_THREADS=4 uv run python experiments/spectrum.py [--zones A B] [--start 2023-03-01 --end 2025-02-28] [--out DIR]
"""
import argparse
import pathlib
import time

import numpy as np
import pandas as pd

from experiments.distance import great_circle_km
from experiments.dataset import NAME, ROOT, TOTAL, ZONES, load_errors, zone_coords
from experiments.period import SEASONS, season_of

REF = pd.Timestamp("2000-01-03")      # a Monday 00:00
SEG, WIN = 1344, 672                  # Welch segment (8 weeks), daily-cycle window (28 days)
MIN_COVER = 0.8
NB, NB_ANNUAL = 6, 10                 # neighbouring Fourier bins each side for the local noise level
BG_BINS, BG_GAP = 20, 3               # peak background: median over +-20 bins, skipping +-3
DAY_TERMS = [("day", k) for k in (1, 2, 3, 4)] + [("week", k) for k in (1, 2, 3)]
YEAR_TERMS = [("year", 1), ("year", 2)]
PERIOD = {"day": 24.0, "week": 168.0, "year": 8766.0}
lines = []


def report(s=""):
    print(s)
    lines.append(s)


def status(path, msg):
    print(msg, flush=True)
    if path:
        with open(path, "a") as f:
            f.write(f"{time.strftime('%H:%M:%S')} {msg}\n")


# --- design and least squares ------------------------------------------------------------------------------------------

def phase_vars(t):
    """Hours since REF h (N,) and fractional calendar year yf (N,) of times t (N,)."""
    t = pd.DatetimeIndex(t)
    h = ((t - REF) / pd.Timedelta(hours=1)).to_numpy()
    y0 = pd.to_datetime(t.year.astype(str) + "-01-01")
    ylen = np.where(t.is_leap_year, 366.0, 365.0) * 24
    return h, t.year.to_numpy() + ((t - y0) / pd.Timedelta(hours=1)).to_numpy() / ylen


def design(h, yf, terms):
    """(..., N, 1 + 2M) columns [1, cos th_1, sin th_1, ...]: th = 2 pi k h / P for day/week terms, 2 pi k yf for year terms.
    h, yf (..., N)."""
    th = np.stack([2 * np.pi * k * (yf if b == "year" else h / PERIOD[b]) for b, k in terms], -1)    # (..., N, M)
    cs = np.stack([np.cos(th), np.sin(th)], -1).reshape(th.shape[:-1] + (2 * len(terms),))
    return np.concatenate([np.ones(th.shape[:-1] + (1,)), cs], -1)


def fit(x, A):
    """Least squares per zone on the finite entries of x (..., N, Z) with design A (..., N, p).
    Returns beta (..., Z, p), diag((A'A)^-1) (..., Z, p) over each zone's available rows, residual (..., N, Z) with 0 at
    missing hours, and available counts n (..., Z)."""
    ok = np.isfinite(x)
    x0 = np.where(ok, x, 0.0)
    w = ok.astype(float)
    G = np.einsum("...nz,...np,...nq->...zpq", w, A, A)
    rhs = np.einsum("...nz,...np->...zp", x0, A)
    beta = np.linalg.solve(G, rhs[..., None])[..., 0]
    gi = np.diagonal(np.linalg.inv(G), axis1=-2, axis2=-1)
    r = (x0 - np.einsum("...np,...zp->...nz", A, beta)) * w
    return beta, gi, r, w.sum(-2)


def local_level(r, n, freqs, nb, exclude, tol=0.5):
    """Two-sided residual noise level S2 (..., M, Z) at frequencies freqs (M,) cycles/h: mean of the periodogram
    I_j = |sum_t r_t e^(-2 pi i j t/N)|^2 / n over the two-sided bins j (-N/2 < j <= N/2, j != 0) within nb of f N, using
    I_-j = I_j; bins within tol of any +-frequency in exclude (cycles/h) are skipped. The interval is symmetric about f N even
    near 0, so a sloping (red) spectrum is not biased by a one-sided interval. r (..., N, Z) with zeros at missing hours,
    n (..., Z) available hours."""
    N = r.shape[-2]
    I = np.abs(np.fft.rfft(r, axis=-2)) ** 2 / n[..., None, :]                   # (..., N//2+1, Z)
    j = np.arange(I.shape[-2])
    keep = (j >= 1) & np.all(np.abs(j[:, None] - np.asarray(exclude)[None] * N) > tol, 1)
    fN = np.asarray(freqs)[:, None] * N
    sel = keep[None] * ((np.abs(j[None] - fN) <= nb).astype(float) + (np.abs(j[None] + fN) <= nb))  # (M, F) weights
    return np.einsum("mf,...fz->...mz", sel, I) / sel.sum(1)[:, None]


def term_freqs(terms):
    """Frequencies (M,) cycles/h of terms (year terms at k/8766 h)."""
    return np.array([k / PERIOD[b] for b, k in terms])


def coef_table(beta, gi, S2, terms):
    """Per term: a, b (..., Z, M), complex c = a - i b, amplitude |c|, se of a and b (S2 [(A'A)^-1]), delta-method se of |c|
    and of the phase (rad). beta, gi (..., Z, 1 + 2M); S2 (..., M, Z)."""
    a, b = beta[..., 1::2], beta[..., 2::2]
    va, vb = S2.swapaxes(-1, -2) * gi[..., 1::2], S2.swapaxes(-1, -2) * gi[..., 2::2]
    amp = np.where(np.hypot(a, b) > 0, np.hypot(a, b), np.nan)     # 0 only in blanked dummy fits
    return dict(a=a, b=b, amp=amp, se_a=np.sqrt(va), se_b=np.sqrt(vb),
                se_amp=np.sqrt((a ** 2 * va + b ** 2 * vb)) / amp,
                se_phase=np.sqrt(b ** 2 * va + a ** 2 * vb) / amp ** 2, phase=np.arctan2(b, a))


def peak_time(phase, k, P):
    """Time of the first peak (units of P) in [0, P/k) of a cos + b sin at angle 2 pi k t/P with phase = atan2(b, a)."""
    return np.mod(phase, 2 * np.pi) * P / (2 * np.pi * k)


# --- 1. Welch spectra --------------------------------------------------------------------------------------------------

def segment_starts(valid, seg=SEG):
    """Start indices of length-seg segments with 50% overlap inside runs of True in valid (T,)."""
    v = np.concatenate([[False], valid, [False]]).astype(int)
    d = np.diff(v)
    a, b = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
    return np.concatenate([np.arange(s, e - seg + 1, seg // 2) for s, e in zip(a, b)] + [np.zeros(0, int)]).astype(int)


def welch(X, seg=SEG):
    """One-sided cross-spectral density (F, Z, Z) complex, MW^2 per cycle/h, of X (T, Z) from Hann-tapered segments of
    gap-free hours (all zones finite), segment means removed; frequencies (F,) cycles/h and the number of segments.
    S_ij = 2 mean_s X_i conj(X_j) / sum w^2 (bins 0 and N/2 not doubled)."""
    st = segment_starts(np.all(np.isfinite(X), 1), seg)
    w = np.hanning(seg)
    Y = X[st[:, None] + np.arange(seg)]                                        # (S, seg, Z)
    F = np.fft.rfft((Y - Y.mean(1, keepdims=True)) * w[None, :, None], axis=1)  # (S, F, Z)
    S = np.einsum("sfi,sfj->fij", F, F.conj()) / (len(st) * (w ** 2).sum())
    S[1:-1] *= 2
    return np.fft.rfftfreq(seg), S, len(st)


def peaks(P, seg=SEG, top=8, min_ratio=2.0):
    """Top local maxima of a PSD P (F,) by power relative to the local background (median over +-BG_BINS bins skipping
    +-BG_GAP). Returns DataFrame bin, period_h, ratio, label (daily k / weekly k / '')."""
    F = len(P)
    pad = np.concatenate([np.full(BG_BINS, np.nan), P, np.full(BG_BINS, np.nan)])
    win = np.lib.stride_tricks.sliding_window_view(pad, 2 * BG_BINS + 1).copy()   # (F, 2 BG + 1)
    win[:, BG_BINS - BG_GAP:BG_BINS + BG_GAP + 1] = np.nan
    ratio = P / np.nanmedian(win, 1)
    j = np.arange(1, F - 1)
    m = j[(P[j] > P[j - 1]) & (P[j] >= P[j + 1]) & (ratio[j] >= min_ratio)]
    m = m[np.argsort(-ratio[m])][:top]
    lab = np.where(m % (seg // 24) == 0, np.char.add("daily ", (m // (seg // 24)).astype(str)),
                   np.where(m % (seg // 168) == 0, np.char.add("weekly ", (m // (seg // 168)).astype(str)), ""))
    return pd.DataFrame(dict(bin=m, period_h=seg / m, ratio=ratio[m], psd=P[m], label=lab))


def band_coherence(S, bins):
    """Interval coherence |sum_b S_ij|^2 / (sum_b S_ii sum_b S_jj) (Z, Z) and coherency phase (rad) over bins (list)."""
    B = S[bins].sum(0)
    d = np.real(np.diagonal(B))
    return np.abs(B) ** 2 / (d[:, None] * d[None]), np.angle(B)


# --- 2. windowed daily cycle ----------------------------------------------------------------------------------------------

def windowed(times, X, terms=DAY_TERMS, win=WIN, nb=NB, min_cover=MIN_COVER):
    """Daily/weekly coefficients per non-overlapping window of win hours of the hourly grid times (T,), X (T, Z).
    Returns dict: start (W,), cover (W, Z), coef_table entries (W, Z, M) (NaN where cover < min_cover), iid OLS se
    se_a_iid, se_b_iid (W, Z, M) = sqrt(s^2 [(A'A)^-1]_kk) with s^2 = residual sum of squares / (n - p), and resid
    (W win, Z) = x minus the window's fitted harmonics (mean kept)."""
    W = len(times) // win
    h, yf = phase_vars(times[:W * win])
    x = X[:W * win].reshape(W, win, -1)
    A = design(h.reshape(W, win), yf.reshape(W, win), terms)
    cover = np.isfinite(x).mean(1)                                             # (W, Z)
    good = cover >= min_cover
    x_fit = np.where(good[:, None], x, 0.0)          # unusable (window, zone): dummy zeros so G inverts, blanked below
    f = term_freqs(terms)
    beta, gi, r, n = fit(x_fit, A)
    S2 = local_level(r, n, np.concatenate([[0.0], f]), nb, np.concatenate([[0.0], f]))
    out = coef_table(beta, gi, S2[..., 1:, :], terms)
    s2 = (r ** 2).sum(-2) / (n - A.shape[-1])                                  # (W, Z) iid residual variance
    out["se_a_iid"] = np.sqrt(s2[..., None] * gi[..., 1::2])
    out["se_b_iid"] = np.sqrt(s2[..., None] * gi[..., 2::2])
    out = {k: np.where(good[..., None], v, np.nan) for k, v in out.items()}
    out["mean"] = np.where(good, beta[..., 0], np.nan)
    out["se_mean"] = np.where(good, np.sqrt(S2[..., 0, :] * gi[..., 0]), np.nan)
    # x minus each window's fitted harmonics (window mean kept); NaN at missing hours and unusable windows
    harm = np.einsum("wnp,wzp->wnz", A[..., 1:], beta[..., 1:])
    out["resid"] = np.where(good[:, None] & np.isfinite(x), x - harm, np.nan).reshape(W * win, -1)
    out.update(start=times[:W * win:win], cover=cover)
    return out


# --- 3. annual cycle -----------------------------------------------------------------------------------------------------

def annual(times, X, terms=YEAR_TERMS + DAY_TERMS, nb=NB_ANNUAL, min_cover=MIN_COVER):
    """Annual (and daily/weekly) coefficients for the whole record and each calendar year with coverage >= min_cover.
    Returns dict label -> coef_table dict (Z, M), with S2 from the whole-record residual near each frequency."""
    h, yf = phase_vars(times)
    A = design(h, yf, terms)
    f = term_freqs(terms)
    beta, gi, r, n = fit(X, A)
    S2 = local_level(r, n, f, nb, f, tol=1.5)                                   # (M, Z)
    out = {"all": coef_table(beta, gi, S2, terms)}
    years = pd.DatetimeIndex(times).year.to_numpy()
    for y in np.unique(years):
        m = years == y
        hours = (366 if pd.Timestamp(f"{y}-01-01").is_leap_year else 365) * 24
        cov = np.isfinite(X[m]).sum(0) / hours
        if cov.min() < min_cover:
            continue
        b, g, _, _ = fit(X[m], A[m])
        out[int(y)] = coef_table(b, g, S2, terms)
    return out


# --- 4. cross-zone ------------------------------------------------------------------------------------------------------

def complex_corr(c, centre=True):
    """Complex correlation (Z, Z) over windows of complex coefficients c (W, Z), windows where all zones are finite:
    sum (c_i - m_i) conj(c_j - m_j) / sqrt(sum |c_i - m_i|^2 sum |c_j - m_j|^2), m = mean over windows or 0."""
    c = c[np.all(np.isfinite(c), 1)]
    d = c - c.mean(0) if centre else c
    C = d.T @ d.conj()
    s = np.sqrt(np.real(np.diagonal(C)))
    return C / (s[:, None] * s[None])


def hourly_corr(X):
    """Pearson correlation (Z, Z) of hourly errors over hours where all zones are finite."""
    return np.corrcoef(X[np.all(np.isfinite(X), 1)].T)


# --- driver ------------------------------------------------------------------------------------------------------------

def load_grid(zones, start=None, end=None):
    """Hourly grid times (T,) and errors X (T, Z) MW with NaN at missing hours, columns zones."""
    e = load_errors()
    if start:
        e = e[e.t >= pd.Timestamp(start)]
    if end:
        e = e[e.t < pd.Timestamp(end) + pd.Timedelta(days=1)]
    w = e.pivot(index="t", columns="zone", values="error")
    grid = pd.date_range(w.index.min(), w.index.max(), freq="h")
    return grid, w.reindex(index=grid, columns=zones).to_numpy()


def term_names(terms):
    return [f"{b}{k}" for b, k in terms]


def tidy_windows(res, zones, terms):
    """Long table zone x window x term of the windowed fits."""
    W, Z, M = res["amp"].shape
    idx = pd.MultiIndex.from_product([range(W), range(Z), range(M)], names=["w", "z", "m"]).to_frame(index=False)
    w, z, m = idx.w.to_numpy(), idx.z.to_numpy(), idx.m.to_numpy()
    base = np.array([b for b, _ in terms])[m]
    kk = np.array([k for _, k in terms])[m]
    P = np.array([PERIOD[b] for b in base])
    start = pd.DatetimeIndex(res["start"])
    mid = start + pd.Timedelta(hours=WIN / 2)
    df = pd.DataFrame(dict(window=w, start=start[w], mid=mid[w], year=mid.year.to_numpy()[w], season=season_of(mid)[w],
                           zone=np.array(zones)[z], cover=res["cover"][w, z], term=np.array(term_names(terms))[m],
                           base=base, k=kk, period_h=P / kk, mean=res["mean"][w, z], se_mean=res["se_mean"][w, z]))
    for key in ["a", "b", "amp", "se_a", "se_b", "se_amp", "phase", "se_phase"]:
        df[key] = res[key][w, z, m]
    df["peak_h"] = peak_time(df.phase.to_numpy(), kk, P)
    df["se_peak_h"] = df.se_phase * P / (2 * np.pi * kk)
    return df[np.isfinite(df.amp)].reset_index(drop=True)


def tidy_annual(res, zones, terms):
    rows = []
    for lab, r in res.items():
        for zi, z in enumerate(zones):
            for mi, (b, k) in enumerate(terms):
                P = 365.25 if b == "year" else PERIOD[b]          # annual peak in 0-based days of the year (Jan 1 = 0)
                rows.append(dict(year=str(lab), zone=z, term=f"{b}{k}", base=b, k=k, a=r["a"][zi, mi], b=r["b"][zi, mi],
                                 amp=r["amp"][zi, mi], se_amp=r["se_amp"][zi, mi], se_a=r["se_a"][zi, mi],
                                 se_b=r["se_b"][zi, mi], peak=peak_time(r["phase"][zi, mi], k, P),
                                 se_peak=r["se_phase"][zi, mi] * P / (2 * np.pi * k),
                                 peak_unit="day of year" if b == "year" else "hour"))
    return pd.DataFrame(rows)


def stable_check(wdf):
    """Per term: median over consecutive window pairs (same zone) of q = |c_w - c_w+1|^2 / (v_w + v_w+1), divided by ln 2
    (1 if the cycle is stable and the se right)."""
    d = wdf.sort_values(["zone", "term", "window"])
    g = d.groupby(["zone", "term"])
    nxt = (g.window.shift(-1) == d.window + 1)
    q = ((g.a.shift(-1) - d.a) ** 2 + (g.b.shift(-1) - d.b) ** 2) / (
        d.se_a ** 2 + d.se_b ** 2 + g.se_a.shift(-1) ** 2 + g.se_b.shift(-1) ** 2)
    return (q[nxt].groupby(d.term[nxt]).median() / np.log(2)).rename("q_ratio")


def rms_amp(g, by, min_n):
    """Bias-corrected rms amplitude sqrt(max(mean a2, 0)) per group of g[by] with >= min_n windows; a2 = |c|^2 - se^2."""
    gg = g.groupby(by).a2
    return np.sqrt(np.maximum(gg.mean(), 0))[gg.size() >= min_n]


def trend_text(y):
    """OLS slope (se from residual scatter) of the series y (index = year) as text; '-' if fewer than 3 points."""
    if len(y) < 3:
        return "-"
    x = y.index.to_numpy(float) - y.index.to_numpy(float).mean()
    b = np.sum(x * (y.to_numpy() - y.mean())) / np.sum(x ** 2)
    s2 = np.sum((y.to_numpy() - y.mean() - b * x) ** 2) / (len(y) - 2)
    return f"{b:+.2f} ({np.sqrt(s2 / np.sum(x ** 2)):.2f})"


def fmt(x, nd=1):
    return f"{x:.{nd}f}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zones", nargs="*")
    ap.add_argument("--start")
    ap.add_argument("--end")
    ap.add_argument("--out")
    ap.add_argument("--status")
    args = ap.parse_args()
    zones = args.zones or list(ZONES)
    allz = zones + [TOTAL]
    out = ROOT / "results" / f"{NAME}_spectrum" if not args.out else pathlib.Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    status(args.status, f"{NAME}: loading")
    times, X = load_grid(allz, args.start, args.end)
    Z = len(zones)
    status(args.status, f"{NAME}: grid {len(times)} h x {len(allz)} series, missing {np.isnan(X).mean():.3%}")

    # 1. Welch
    freqs, S, n_seg = welch(X)
    P = np.real(np.diagonal(S, axis1=1, axis2=2))                                   # (F, Z+1)
    i, j = np.triu_indices(len(allz))
    pd.DataFrame(dict(zone_i=np.repeat(np.array(allz)[i][None], len(freqs), 0).ravel(),
                      zone_j=np.repeat(np.array(allz)[j][None], len(freqs), 0).ravel(),
                      freq=np.repeat(freqs, len(i)), re=np.real(S[:, i, j]).ravel(), im=np.imag(S[:, i, j]).ravel())
                 ).assign(n_seg=n_seg).to_parquet(out / "welch.parquet")
    pk = pd.concat([peaks(P[:, zi]).assign(zone=z) for zi, z in enumerate(allz)], ignore_index=True)
    pk.to_parquet(out / "peaks.parquet")
    status(args.status, f"{NAME}: welch done ({n_seg} segments) {time.time() - t0:.0f} s")

    # 2. windows
    wres = windowed(times, X)
    wdf = tidy_windows(wres, allz, DAY_TERMS)
    wdf.to_parquet(out / "windows.parquet")
    chk = stable_check(wdf)
    status(args.status, f"{NAME}: windows done ({wdf.window.nunique()} windows) {time.time() - t0:.0f} s")

    # 3. annual
    ares = annual(times, X)
    adf = tidy_annual(ares, allz, YEAR_TERMS + DAY_TERMS)
    adf.to_parquet(out / "annual.parquet")
    status(args.status, f"{NAME}: annual done {time.time() - t0:.0f} s")

    # 4. cross-zone
    seg_bins = {"daily": [SEG // 24 - 1, SEG // 24, SEG // 24 + 1], "weekly": [SEG // 168 - 1, SEG // 168, SEG // 168 + 1],
                "low": list(range(1, SEG // 168)), "all": list(range(1, len(freqs)))}
    pi, pj = np.triu_indices(Z, 1)
    co = zone_coords().reindex(zones)
    km = great_circle_km(co.lat.to_numpy(), co.lon.to_numpy())
    R = hourly_corr(X[:, :Z])
    prows = []
    _, S_res, n_seg_res = welch(wres["resid"][:, :Z])                         # harmonics removed per window
    for cyc, SS in (("kept", S[:, :Z, :Z]), ("removed", S_res)):
        for band, bins in seg_bins.items():
            coh, ph = band_coherence(SS, bins)
            prows.append(pd.DataFrame(dict(zone_i=np.array(zones)[pi], zone_j=np.array(zones)[pj], band=band, cycle=cyc,
                                           coherence=coh[pi, pj], phase=ph[pi, pj], km=km[pi, pj], corr=R[pi, pj])))
    pdf = pd.concat(prows, ignore_index=True)
    try:
        prm = pd.read_parquet(ROOT / "results" / f"{NAME}_params" / "params.parquet")
        prm = prm[(prm.parameter == "rho") & (prm.grouping == "season") & (prm.block == "all")]
        rho = prm.groupby("zone").value.median()
        pdf["rho_params"] = (pdf.zone_i + "|" + pdf.zone_j).map(rho).fillna((pdf.zone_j + "|" + pdf.zone_i).map(rho))
    except FileNotFoundError:
        pdf["rho_params"] = np.nan
    pdf.to_parquet(out / "pairs.parquet")
    crows = []
    for mi, (b, k) in enumerate(DAY_TERMS):
        if b != "day":
            continue
        c = wres["a"][:, :Z, mi] - 1j * wres["b"][:, :Z, mi]
        amp = wres["amp"][:, :Z, mi]
        okw = np.all(np.isfinite(amp), 1)
        Ra = np.corrcoef(amp[okw].T)
        for centre in (True, False):
            C = complex_corr(c, centre)
            crows.append(pd.DataFrame(dict(zone_i=np.array(zones)[pi], zone_j=np.array(zones)[pj], term=f"day{k}",
                                           centred=centre, mag=np.abs(C[pi, pj]), phase=np.angle(C[pi, pj]),
                                           re=np.real(C[pi, pj]), amp_corr=Ra[pi, pj], km=km[pi, pj],
                                           n_windows=int(okw.sum()))))
    cdf = pd.concat(crows, ignore_index=True)
    cdf.to_parquet(out / "window_corr.parquet")
    status(args.status, f"{NAME}: cross-zone done {time.time() - t0:.0f} s")

    # --- summary
    report(f"# Fourier analysis of raw {NAME.upper()} day-ahead load-forecast errors\n")
    report(f"Raw ISO forecast errors e = actual - forecast (MW), hourly, {times[0]:%Y-%m-%d} to {times[-1]:%Y-%m-%d}; "
           f"series {allz}; missing hours {np.isnan(X).mean():.2%} (never zero-filled in a fit). Method in the "
           f"docstring of experiments/spectrum.py. No randomness. OPF solves: 0. Run time {time.time() - t0:.0f} s.\n")

    report(f"## 1. Discovery spectrum (Welch, {SEG} h Hann segments, 50% overlap, {n_seg} gap-free segments)\n")
    report(f"Top peaks per series: period h (power / local background median over +-{BG_BINS} bins), harmonic label "
           f"(dN = N-th daily harmonic, wN = N-th weekly). Resolution 1/{SEG} cycles/h, so the annual cycle is below it.\n")
    report("| series | peaks |\n|---|---|")
    for z in allz:
        p = pk[pk.zone == z]
        report(f"| {z} | " + ", ".join(f"{r.period_h:.1f} ({r.ratio:.0f}x{', ' + r.label.replace('daily ', 'd').replace('weekly ', 'w') if r.label else ''})"
                                     for r in p.itertuples()) + " |")
    odd = pk[(pk.label == "") & (pk.ratio >= 3)]
    report(f"\nPeaks with ratio >= 3 that are not daily/weekly harmonics: "
           + (", ".join(f"{r.zone} {r.period_h:.1f} h ({r.ratio:.1f}x)" for r in odd.itertuples()) or "none") + ".\n")

    report(f"## 2. Daily and weekly cycle in {WIN} h windows\n")
    report(f"Windows with coverage >= {MIN_COVER:.0%}: {wdf.window.nunique()} of {len(wres['start'])}. Amplitude |c| MW; "
           f"peak = clock hour (daily) or hours after Monday 00:00 (weekly) of the first maximum. se from the residual "
           f"spectrum within +-{NB} bins (1/{WIN} cycles/h) of each frequency.\n")
    report("A deterministic daily cycle in the error is the same thing as an hour-of-day bias: the mean of the windowed "
           "daily harmonics is the hour-of-day mean error minus the overall mean, truncated to k <= 4. It is also what "
           "makes the error autocorrelation rise again at lags 24, 48 and 168 h (results/<case>_forecast_lag).\n")
    if NAME == "ercot":
        report("ERCOT: the daily error cycle peaks at night (clock hours ~01-05) because the raw ERCOT forecast "
               "over-predicts the afternoon load peak, so e = actual - forecast is lowest in the afternoon; the cycle "
               "is real, not a phase-convention artefact.\n")
    hod = pd.DataFrame(X, index=times, columns=allz).groupby(times.hour).mean()
    Fh = np.abs(np.fft.rfft(hod.to_numpy() - hod.to_numpy().mean(0), axis=0)) ** 2
    frac = Fh[1:5].sum(0) / Fh[1:].sum(0)
    report("Share of the whole-record hour-of-day mean profile's variance captured by daily harmonics k = 1..4: "
           + ", ".join(f"{z} {f:.2f}" for z, f in zip(allz, frac)) + ".\n")
    d1 = wdf[wdf.term == "day1"].assign(
        a2=lambda d: d.amp ** 2 - d.se_a ** 2 - d.se_b ** 2,             # unbiased for |c_true|^2 per window
        sy=lambda d: d.year + (pd.DatetimeIndex(d.mid).month == 12))     # season-year: December joins next winter
    full = [y for y in range(times[0].year, times[-1].year + 1)
            if times[0] <= pd.Timestamp(f"{y}-01-01") and times[-1] >= pd.Timestamp(f"{y}-12-31 23:00")]
    report("| series | median amp day1 | median se | amp IQR | complete-year rms amp min-max (years) | trend MW/yr (se) | "
           + " | ".join(SEASONS) + " | median peak h | day2 amp | week1 amp |\n|---|" + "---|" * (9 + len(SEASONS)))
    trows = []
    for z in allz:
        g = d1[d1.zone == z]
        ym = rms_amp(g[g.year.isin(full)], "year", 10)
        trend = trend_text(ym)
        for sea in SEASONS:
            trows.append((z, sea, trend_text(rms_amp(g[g.season == sea], "sy", 3))))
        sea = g.groupby("season").amp.median()
        pkh = np.angle(np.mean(np.exp(1j * 2 * np.pi * g.peak_h / 24))) * 24 / (2 * np.pi) % 24
        q1, q3 = g.amp.quantile([0.25, 0.75])
        rng_y = f"{fmt(ym.min())}-{fmt(ym.max())} ({ym.idxmin()}, {ym.idxmax()})" if len(ym) else "-"
        report(f"| {z} | {fmt(g.amp.median())} | {fmt(g.se_amp.median())} | {fmt(q1)}-{fmt(q3)} | {rng_y} | {trend} | "
               + " | ".join(fmt(sea.get(s, np.nan)) for s in SEASONS)
               + f" | {pkh:.1f} | {fmt(wdf[(wdf.zone == z) & (wdf.term == 'day2')].amp.median())} | "
               f"{fmt(wdf[(wdf.zone == z) & (wdf.term == 'week1')].amp.median())} |")
    report(f"\nrms amp: bias-corrected root-mean-square amplitude of a year, sqrt(max(mean_w (|c_w|^2 - se_a^2 - se_b^2), "
           f"0)) over its windows w (midpoint in the year), which removes the noise bias E|c|^2 = |c_true|^2 + Var a + Var b "
           f"of the raw |c|. Complete calendar years only ({full[0] if full else '-'}-{full[-1] if full else '-'}, "
           "with >= 10 windows). trend = OLS slope of the yearly rms amp on year, se from the residual scatter. Season "
           "columns = median raw |c|. Peak h = circular mean of the windows' daily-peak clock hour.\n")
    report("Trend of the day1 rms amp per season (MW/yr (se), season-years with >= 3 windows; December counts with the "
           "following winter):\n")
    tdf = pd.DataFrame(trows, columns=["zone", "season", "trend"]).pivot(index="zone", columns="season", values="trend")
    report("| series | " + " | ".join(SEASONS) + " |\n|---|" + "---|" * len(SEASONS))
    for z in allz:
        report(f"| {z} | " + " | ".join(tdf.loc[z, sea] for sea in SEASONS) + " |")
    report("")
    report("se check: q = |c_w - c_w+1|^2 / (v_w + v_w+1) for consecutive windows; median(q)/ln 2 = 1 if the cycle is "
           "stable and the se right, > 1 if the cycle changes between windows (or se too small). Pooled over series:\n")
    report("| term | " + " | ".join(chk.index) + " |\n|---|" + "---|" * len(chk))
    report("| median q / ln 2 | " + " | ".join(f"{v:.2f}" for v in chk) + " |\n")
    report(f"iid OLS se would use the residual variance instead of the local level; median ratio local-level se / iid se "
           f"for day1 over windows and series: {np.nanmedian(wres['se_a'][..., 0] / wres['se_a_iid'][..., 0]):.2f}.\n")

    report("## 3. Annual cycle (calendar years and whole record)\n")
    report("A one-year window gives one annual coefficient per year, so the time resolution of the annual term is one "
           f"year at best. se from the whole-record residual spectrum within +-{NB_ANNUAL} bins of each annual "
           "frequency. Peak = day of year (0-based: Jan 1 00:00 = 0) of the first maximum.\n")
    report("| series | amp year1 whole record (se) | peak day (se) | amp year2 (se) | per-year amp1 median, min-max | "
           "year-to-year sd of a, b vs median se |\n|---|---|---|---|---|---|")
    for z in allz:
        g = adf[(adf.zone == z)]
        w1 = g[(g.year == "all") & (g.term == "year1")].iloc[0]
        w2 = g[(g.year == "all") & (g.term == "year2")].iloc[0]
        y1 = g[(g.year != "all") & (g.term == "year1")]
        sd = np.sqrt((y1.a.var() + y1.b.var()) / 2) if len(y1) > 1 else np.nan
        report(f"| {z} | {fmt(w1.amp)} ({fmt(w1.se_amp)}) | {w1.peak:.0f} ({w1.se_peak:.0f}) | {fmt(w2.amp)} "
               f"({fmt(w2.se_amp)}) | {fmt(y1.amp.median())}, {fmt(y1.amp.min())}-{fmt(y1.amp.max())} (n={len(y1)}) | "
               f"{fmt(sd)} vs {fmt(np.median(np.r_[y1.se_a, y1.se_b]))} |")
    report("")

    report("## 4. Cross-zone\n")
    report("(a) Complex correlation over windows of the daily coefficients c (one value per pair; magnitude 1 = the "
           "coefficients move together up to a fixed complex factor; phase = the typical lead of j's anomaly behind i's). "
           "It is used because it treats amplitude and phase together and does not depend on the phase origin; "
           "'centred' removes each zone's long-run mean coefficient, 'kept' does not (then it mostly measures the "
           "similarity of the mean cycles). amp corr = Pearson correlation of |c| over windows (centred by definition).\n")
    report("| term | centred: median mag (range) | kept: median mag | median amp corr | median abs phase (h) centred |\n"
           "|---|---|---|---|---|")
    for k in sorted(cdf.term.unique()):
        a, b = cdf[(cdf.term == k) & cdf.centred], cdf[(cdf.term == k) & ~cdf.centred]
        kk = int(k[-1])
        report(f"| {k} | {a.mag.median():.2f} ({a.mag.min():.2f}-{a.mag.max():.2f}) | {b.mag.median():.2f} | "
               f"{a.amp_corr.median():.2f} | {np.median(np.abs(a.phase)) * 24 / (2 * np.pi * kk):.2f} |")
    report(f"\n(b) Interval coherence from the Welch cross spectra (bias of a per-bin coherence ~1/n_seg). 'kept': the "
           f"errors as they are ({n_seg} segments), so the deterministic daily/weekly cycle shared by zones counts as "
           f"coherence; 'removed': each {WIN} h window's fitted daily and weekly harmonics subtracted first (window mean "
           f"kept; {n_seg_res} segments), leaving the stochastic co-movement. corr = hourly Pearson correlation of the "
           "errors; rho_params = median of the params.parquet rho (season cells, whole day). corr^2 is the all-interval "
           "coherence of the unsegmented series, roughly.\n")
    report("| interval | cycle | median coherence (range) | Spearman with km | median over near / mid / far pairs (km terciles) |\n"
           "|---|---|---|---|---|")
    for band in seg_bins:
        for cyc in ("kept", "removed"):
            g = pdf[(pdf.band == band) & (pdf.cycle == cyc)]
            terc = pd.qcut(g.km, 3, labels=False, duplicates="drop") if len(g) >= 3 else pd.Series(0, index=g.index)
            med = g.groupby(terc.to_numpy()).coherence.median()
            rs = g.coherence.rank().corr(g.km.rank()) if len(g) >= 3 else np.nan
            report(f"| {band} | {cyc} | {g.coherence.median():.2f} ({g.coherence.min():.2f}-{g.coherence.max():.2f}) | "
                   f"{rs:+.2f} | " + " / ".join(f"{v:.2f}" for v in med) + " |")
    g = pdf[(pdf.band == "all") & (pdf.cycle == "kept")]
    sp = {b: pdf[(pdf.band == b) & (pdf.cycle == "kept")].coherence.reset_index(drop=True).rank()
          .corr(g["corr"].reset_index(drop=True).rank()) for b in ("daily", "low")}
    report(f"\nHourly error correlation: median {g['corr'].median():.2f} (corr^2 {np.median(g['corr'] ** 2):.2f}); "
           f"rho_params median {g.rho_params.median():.2f}; Spearman of pair coherence (cycle kept) with pair corr: daily "
           f"interval {sp['daily']:+.2f}, low interval {sp['low']:+.2f}.\n")
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    status(args.status, f"{NAME}: done {time.time() - t0:.0f} s -> {out}")


if __name__ == "__main__":
    main()
