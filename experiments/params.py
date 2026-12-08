"""Year-to-year uncertainty of the error-model parameters, from NYISO day-ahead zonal load-forecast errors.

The sensitivity analysis needs, for each error-model parameter theta, its standard deviation: how far
the parameter can be from the value assumed. Here theta is estimated in each cell (zone, period of a
given year, hour block) and its variation across years for the same period and block is measured.

Parameters of a cell (hourly errors e, MW, of one zone; the model's parameters in brackets):
  b       bias / sd                                   [bias mu_i, in units of sigma_i]
  log_s   log(sd / mean actual load)                  [log s: a change of 0.1 is a 10% wider error]
  skew    skewness                                    [the skewed family, still to add]
  exkurt  excess kurtosis kappa
  inv_nu_k  1/nu of the Student-t with that kurtosis, kappa = 6/(nu - 4), i.e. 1/nu = kappa/(4 kappa + 6),
          0 for kappa <= 0 (method of moments, for comparison)
  inv_nu  1/nu by maximum likelihood: the errors of the cell are standardised by their mean and sd, and
          1/nu maximises the log-likelihood of the unit-variance Student-t (Gaussian at 1/nu = 0) on the
          grid U_GRID, refined by a parabola through the top three points  [tail index nu, spaced as 1/nu]
  rho     correlation of the errors of two zones, per pair      [rho]

Cells: periods are seasons (meteorological: winter = Dec-Feb, spring = Mar-May, summer = Jun-Aug,
autumn = Sep-Nov) or calendar months, in season-years (12 months from the dataset's year_start, labelled by the starting year; experiments.period);
hour blocks are 4 h of local hour-beginning time (0-3, ..., 20-23) or the whole day ('all').
Season-years with fewer than MIN_DAYS days, and month-years with fewer than 25, are dropped.

Sampling se of a cell: Poisson bootstrap over single days (B replicates, seeded), times the variance factor
from the day-to-day autocorrelation (acf_se). Errors persist for days (weather regimes), so the 1-day bootstrap
alone understates the se. Each estimate is, to first order, the mean over its days of a daily influence value
(influence(): daily mean of z for b, of (z^2 - 1)/2 for log_s, z^3 and z^4 terms for skew and exkurt, z_i z_j for
rho, the day's log-likelihood slope in 1/nu for inv_nu). Its autocorrelation r_k is pooled over years and zones
from series centred within season-year cells with the seasonal shape common to all years removed; the -f/n bias
from centring is corrected to first order (tau_int). tau_int = 1 + 2 sum_{k<=M} r_k, M by Sokal's rule
(M >= SOKAL_C tau_int, capped at KMAX). A cell of n days has
  se = se_1day sqrt(f(n) / (1 - f(n)/n)),   f(n) = 1 + 2 sum_{k<=min(M, n-1)} (1 - k/n) r_k,
which works for month cells (~30 days) where a block bootstrap has too few blocks. The 7-day block bootstrap
(BLOCK_DAYS) and the reblocking table remain as a comparison: the block bootstrap agrees up to about a week and
beyond that also picks up drift within the season. Checked on synthetic() with an AR(1) across days, whose
tau_int and cell sd are exact (synthetic_daily_acov).
  raw  = sd_y(theta_y)                                           spread of the estimates, noise included
Between-year variation of a parameter for one (zone, period, block), over its years y = 1..Y:
  tau  = sqrt(max(0, var_y(theta_y) - mean_y se_y^2))            sd of the parameter across years
  dsd  = sqrt(max(0, mean_y (theta_y - theta_{y-1})^2 - mean_y (se_y^2 + se_{y-1}^2)))
                                                                 sd of the change from one year to the next
Both subtract the sampling noise (method of moments), so they estimate the variation of the true
parameter, assumed Gaussian across years. dsd is the error of taking last year's value; if the
parameter were independent across years dsd = sqrt(2) tau, and dsd < sqrt(2) tau means it drifts slowly.

Seasonal curve (seasonal_curves, choose_harmonics, curve_outputs): per (zone, parameter, block) a harmonic
regression in the month, c + sum_{h<=H} a_h cos(h t) + b_h sin(h t), through the month-year values of all years (12 per season-year),
weighted by 1/(se^2 + sigma_yr^2). H per (parameter, block) by leave-one-year-out prediction error (one-se rule),
with a chi2 check of the monthly mean departures. Departure = month-year value - curve; sigma_yr^2 = its variance
net of sampling noise; the curve's se is a jackknife over years. The persistence of a year's departure is the
correlation of departures k months apart in the same year.

Reads the dataset chosen by DATASET (experiments/dataset.py; run the downloader in data_prep/ first). Writes
results/<DATASET>_params/:
  params.parquet     one row per (grouping, period, year, block, zone, parameter): value, se (autocorrelation-based),
                     se_iid (1-day bootstrap), se_block7 (7-day block bootstrap), days (zone is 'A|B' for rho)
  variation.parquet  one row per (grouping, period, block, zone, parameter): mean, tau, dsd, se (rms), years
  acf.parquet        per (parameter, block, lag): acf_raw (centred in season-year cells), acf (bias-corrected)
  tau_int.parquet    per (parameter, block): tau_int, se (resampling years), M, tau_raw, tau_pos, nbar
  tail_pooled.parquet  1/nu by maximum likelihood pooled over the years of each season or month, per (period, block,
                     zone or 'all'): value, se, se_iid. One season-year holds too few heavy days to pin nu (see the
                     synthetic check); pooling the years does, provided nu is steady from year to year.
  reblocking.parquet rms block-bootstrap se against block length (comparison)
  harmonics.parquet  per (parameter, block, H): leave-one-year-out error, its difference from the best H and se,
                     Q, df, p, chosen
  curve_coef.parquet per (parameter, block, zone, term) at the chosen H: coefficient, jackknife se
  departures.parquet per (parameter, block, zone, month, year): value, se, curve, curve_se, departure
  departure_lagcov.parquet  per (parameter, block, zone, lag k in months): mean d_m d_{m+k} in the same year, pairs
  curve_yearvar.parquet     per (parameter, block, zone): H, s2 (= sigma_yr^2, unclipped), se2 (mean se^2), n
  qq.parquet, summary.md

Run:  uv run python experiments/params.py [--boot 200]
"""

import argparse
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.special

from experiments.dataset import NAME, PARAMS_DIR, ZONES, load_errors
from experiments.period import BLOCKS, SEASON, YEAR_START, YEARS, season_cell, season_year
from lmpsens import scoring

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = PARAMS_DIR
SEED = 20261111
MIN_DAYS = {"season": 80, "month": 25}
BLOCK_DAYS = 7
REBLOCK = [1, 2, 3, 5, 7, 10, 14, 21, 30, 45, 60]
PARAMS = ["b", "log_s", "skew", "exkurt", "inv_nu_k", "inv_nu", "rho"]
U_GRID = np.linspace(0, 0.45, 46)  # 1/nu; nu >= 2.2
PAIRS = [(i, j) for i in range(len(ZONES)) for j in range(i + 1, len(ZONES))]
KMAX = 30          # longest day lag of the autocorrelation, and cap on the tau_int window: the first-order
                   # centring correction needs lags well below the ~91-day season cell
SOKAL_C = 5        # tau_int window: smallest M with M >= SOKAL_C tau_int(M)
CLIM_HARMONICS = 3 # acf_sums removes this many day-of-year harmonics, fitted over all years, before the ACF
LEAVE_OUT = 15     # days: influence() centres a day's z^2, z^3, z^4, z_i z_j on the cell's days farther away
TAU_OF = {"inv_nu_k": "exkurt"}   # parameters whose se uses another parameter's tau_int
HARMONICS = range(5)               # candidate numbers of annual harmonics for the seasonal curve
lines = []


def report(s=""):
    print(s)
    lines.append(s)


def daily_sums(df):
    """Per day and 4-h block, sums over hours: count (D, H), e^k for k = 1..4 (4, D, H, Z), actual (D, H, Z),
    and cross products e_i e_j (D, H, P) for the zone pairs."""
    w = df.pivot(index="t", columns="zone", values="error")[ZONES].dropna()
    a = df.pivot(index="t", columns="zone", values="actual")[ZONES].loc[w.index]
    days, d = np.unique(w.index.normalize(), return_inverse=True)
    h = w.index.hour.to_numpy() // 4
    e, act = w.to_numpy(), a.to_numpy()
    D, H, Z = len(days), len(BLOCKS), len(ZONES)
    n = np.zeros((D, H))
    np.add.at(n, (d, h), 1)
    pw = np.zeros((4, D, H, Z))
    for k in range(4):
        np.add.at(pw[k], (d, h), e ** (k + 1))
    A = np.zeros((D, H, Z))
    np.add.at(A, (d, h), act)
    i, j = np.array(PAIRS).T
    C = np.zeros((D, H, len(PAIRS)))
    np.add.at(C, (d, h), e[:, i] * e[:, j])
    return pd.DatetimeIndex(days), n, pw, A, C


def cell_stats(n, pw, A, C):
    """Parameters from summed totals; leading axes broadcast. n (..., ), pw (4, ..., Z), A (..., Z), C (..., P).
    Returns dict of arrays (..., Z) or (..., P) for rho."""
    N = n[..., None]
    m1, m2, m3, m4 = (pw[k] / N for k in range(4))
    c2 = m2 - m1**2
    c3 = m3 - 3 * m1 * m2 + 2 * m1**3
    c4 = m4 - 4 * m1 * m3 + 6 * m1**2 * m2 - 3 * m1**4
    sd = np.sqrt(c2)
    kap = c4 / c2**2 - 3
    kp = np.maximum(kap, 0)
    i, j = np.array(PAIRS).T
    rho = (C / N - m1[..., i] * m1[..., j]) / (sd[..., i] * sd[..., j])
    return {"b": m1 / sd, "log_s": np.log(sd / (A / N)), "skew": c3 / c2**1.5, "exkurt": kap,
            "inv_nu_k": kp / (4 * kp + 6), "rho": rho}


def t_logpdf(x, u):
    """Log density of the unit-variance Student-t with 1/nu = u (Gaussian at u = 0). x (n,), u (G,) -> (n, G)."""
    return scoring.t_logpdf(x[:, None], 0.0, 1.0, u[None, :])


def argmax_u(L):
    """1/nu maximising a log-likelihood L (..., G) tabulated on U_GRID, refined by the parabola through the top
    three grid points and clipped to the grid's range; nan where L is flat (no data)."""
    k = np.clip(L.argmax(-1), 1, len(U_GRID) - 2)[..., None]
    l0, l1, l2 = (np.take_along_axis(L, k + o, -1)[..., 0] for o in (-1, 0, 1))
    den = l0 - 2 * l1 + l2
    off = np.where(den < 0, 0.5 * (l0 - l2) / np.where(den < 0, den, -1), 0)
    u = np.clip(U_GRID[k[..., 0]] + np.clip(off, -1, 1) * (U_GRID[1] - U_GRID[0]), 0, U_GRID[-1])
    return np.where(np.ptp(L, -1) > 0, u, np.nan)


def tail_loglik(df, days):
    """Per grouping, daily sums of the Student-t log-likelihood on U_GRID: Lb (D, H, Z, G) with the errors
    standardised per (period-year, 4-h block, zone), and Ld (D, Z, G) standardised per (period-year, zone).
    Summing over the days of a cell, with bootstrap weights, gives that cell's profile log-likelihood."""
    w = df.pivot(index="t", columns="zone", values="error")[ZONES].dropna()
    dn = w.index.normalize()
    d = np.searchsorted(days, dn)
    h = w.index.hour.to_numpy() // 4
    month = w.index.month.to_numpy()
    cells = {"season": (np.array([SEASON[m] for m in month]), season_year(w.index)),
             "month": (month, season_year(w.index))}
    e = w.to_numpy()
    D, H, Z, G = len(days), len(BLOCKS), len(ZONES), len(U_GRID)
    out = {}
    for gname, (key, year) in cells.items():
        cid = pd.factorize(pd.MultiIndex.from_arrays([key, year]))[0]
        Lb, Ld = np.zeros((D, H, Z, G)), np.zeros((D, Z, G))
        for zi in range(Z):
            s = pd.Series(e[:, zi])
            for grp, L in [((cid, h), Lb), ((cid,), Ld)]:
                g = s.groupby(list(grp))
                x = ((s - g.transform("mean")) / g.transform("std", ddof=0)).to_numpy()
                ll = t_logpdf(x, U_GRID)
                if L.ndim == 4:
                    np.add.at(L[:, :, zi], (d, h), ll)
                else:
                    np.add.at(L[:, zi], d, ll)
        out[gname] = (Lb, Ld)
    return out


def estimate(days, n, pw, A, C, n_boot, rng, block_days=BLOCK_DAYS, L=None):
    """Parameters and Poisson-bootstrap se for every (grouping, period, year, block) cell. With L from
    tail_loglik, also the maximum-likelihood inv_nu."""
    month = days.month.to_numpy()
    season = np.array([SEASON[m] for m in month])
    syear = season_year(days)
    # One Poisson weight per run of block_days consecutive days: errors persist across midnight, so
    # resampling single days understates the sampling variance.
    blk = (days - days[0]).days.to_numpy() // block_days
    W = rng.poisson(1.0, size=(n_boot, blk.max() + 1)).astype(float)[:, blk]
    rows = []
    groupings = [("season", season, syear), ("month", month, syear)]
    for gname, key, year in groupings:
        for k in np.unique(key):
            for y in np.unique(year[key == k]):
                sel = np.flatnonzero((key == k) & (year == y))
                if len(sel) < MIN_DAYS[gname]:
                    continue
                # totals over the days of the cell, per block and for the whole day: point estimate, then replicates
                for wts, tag in [(np.ones((1, len(sel))), "est"), (W[:, sel], "boot")]:
                    nt = wts @ n[sel]                                   # (R, H)
                    pt = np.einsum("rd,kdhz->krhz", wts, pw[:, sel])    # (4, R, H, Z)
                    At = np.einsum("rd,dhz->rhz", wts, A[sel])
                    Ct = np.einsum("rd,dhp->rhp", wts, C[sel])
                    blk = cell_stats(nt, pt, At, Ct)
                    day = cell_stats(nt.sum(-1), pt.sum(-2), At.sum(-2), Ct.sum(-2))
                    if L is not None:
                        Lb, Ld = L[gname]
                        R = len(wts)
                        blk["inv_nu"] = argmax_u((wts @ Lb[sel].reshape(len(sel), -1)).reshape((R,) + Lb.shape[1:]))
                        day["inv_nu"] = argmax_u((wts @ Ld[sel].reshape(len(sel), -1)).reshape((R,) + Ld.shape[1:]))
                    if tag == "est":
                        est_b, est_d = blk, day
                    else:
                        boot_b, boot_d = blk, day
                names = {p: (ZONES if p != "rho" else [f"{ZONES[i]}|{ZONES[j]}" for i, j in PAIRS]) for p in PARAMS}
                for p in (PARAMS if L is not None else [q for q in PARAMS if q != "inv_nu"]):
                    se_b = np.nanstd(boot_b[p], axis=0, ddof=1)        # (H, Z)
                    se_d = np.nanstd(boot_d[p], axis=0, ddof=1)        # (Z,)
                    for bi, bname in enumerate(BLOCKS):
                        for zi, z in enumerate(names[p]):
                            rows.append((gname, str(k), int(y), bname, z, p, est_b[p][0, bi, zi], se_b[bi, zi], len(sel)))
                    for zi, z in enumerate(names[p]):
                        rows.append((gname, str(k), int(y), "all", z, p, est_d[p][0, zi], se_d[zi], len(sel)))
    return pd.DataFrame(rows, columns=["grouping", "period", "year", "block", "zone", "parameter", "value", "se", "days"])


def variation(par):
    """Between-year tau and year-to-year change dsd per (grouping, period, block, zone, parameter)."""
    def f(g):
        g = g.sort_values("year")
        v, s = g.value.to_numpy(), g.se.to_numpy()
        ok = np.isfinite(v)
        v, s, y = v[ok], s[ok], g.year.to_numpy()[ok]
        tau2 = np.var(v, ddof=1) - np.mean(s**2)
        consec = np.diff(y) == 1
        dv, ds2 = np.diff(v)[consec], (s[1:] ** 2 + s[:-1] ** 2)[consec]
        d2 = np.mean(dv**2) - np.mean(ds2) if len(dv) else np.nan
        return pd.Series({"mean": v.mean(), "raw": np.std(v, ddof=1), "tau2": tau2, "d2": d2, "tau": np.sqrt(max(tau2, 0)),
                          "dsd": np.sqrt(max(d2, 0)), "se": np.sqrt(np.mean(s**2)), "years": len(v)})
    keys = ["grouping", "period", "block", "zone", "parameter"]
    return par.groupby(keys).apply(f, include_groups=False).reset_index()


def synthetic(seed=1, years=12, phi=0.9, tau_b=0.3, tau_s=0.15, nu=None, phi_day=0.0, w_day=0.0, b0=0.5):
    """Check data, (time, zone) rows like errors.parquet: Gaussian AR(1) hourly errors (phi), 11 zones, and per
    season-year (from YEAR_START 2014) and zone b ~ N(b0, tau_b), log s ~ N(log 0.05, tau_s); skew, kurtosis and
    rho are constant 0. Error e = 1000 s (x + b) MW; actual = 1000 (1 + s x) MW, so the forecast actual - e carries
    the bias.
    With w_day > 0 the unit-variance error is sqrt(1 - w_day) (hourly AR(1)) + sqrt(w_day) d, where d is constant
    within a day and AR(1) across days with coefficient phi_day: day-to-day persistence with a known ACF
    (synthetic_daily_acf).
    With nu, each zone-day's errors are divided by sqrt(W / (nu - 2)), W ~ chi2(nu) drawn once per day, so every
    hour is unit-variance Student-t(nu) and the heavy days come whole, as weather spells would make them."""
    rng = np.random.default_rng(seed)
    t0 = pd.Timestamp(2014, YEAR_START, 1)  # whole season-years, so season_year() gives exactly `years` labels
    t = pd.date_range(t0, t0 + pd.DateOffset(years=years) - pd.Timedelta(hours=1), freq="h")
    year = season_year(t)
    day = (t.normalize() - t[0]).days.to_numpy()
    Z = len(ZONES)
    load = 1000.0
    b = b0 + tau_b * rng.standard_normal((years, Z))
    s = np.exp(np.log(0.05) + tau_s * rng.standard_normal((years, Z)))
    x = np.empty((len(t), Z))
    x[0] = rng.standard_normal(Z)
    eps = rng.standard_normal((len(t), Z)) * np.sqrt(1 - phi**2)
    for k in range(1, len(t)):
        x[k] = phi * x[k - 1] + eps[k]
    chi = rng.chisquare(nu, size=(day.max() + 1, Z)) if nu is not None else None
    if w_day > 0:
        # drawn after the other draws, so the default (w_day = 0) data are unchanged
        dd = np.empty((day.max() + 1, Z))
        dd[0] = rng.standard_normal(Z)
        de = rng.standard_normal(dd.shape) * np.sqrt(1 - phi_day**2)
        for k in range(1, len(dd)):
            dd[k] = phi_day * dd[k - 1] + de[k]
        x = np.sqrt(1 - w_day) * x + np.sqrt(w_day) * dd[day]
    if nu is not None:
        x = x / np.sqrt(chi / (nu - 2))[day]
    yi = year - year.min()
    e = load * s[yi] * (x + b[yi])
    # actual has mean load, so log_s = log(sd / mean actual) is log s; the forecast is actual - e (the bias sits in it)
    df = pd.DataFrame({"t": np.repeat(t, Z), "zone": np.tile(ZONES, len(t)),
                       "actual": (load * (1 + s[yi] * x)).ravel(), "error": e.ravel()})
    return df, tau_b, tau_s


def synthetic_daily_acov(phi, phi_day, w_day, kmax=KMAX, hours=24):
    """Exact autocovariance at day lags 0..kmax of the daily means of the Hermite polynomials He_m(x), m = 1..4,
    for synthetic()'s Gaussian unit-variance x: cov(He_m(x_i), He_m(x_j)) = m! c_ij^m with
    c_ij = (1 - w) phi^|i - j| + w phi_day^|day_i - day_j|. Returns (4, kmax + 1). At b = 0 and zero skew the
    influence values of b, log_s, skew and exkurt are He_1..He_4 up to constants; rho between independent zones
    has z_i z_j, with autocovariance c^2 (the m = 2 row / 2)."""
    k = np.arange(kmax + 1)[:, None, None]
    h = np.arange(hours)
    c = (1 - w_day) * phi ** np.abs(hours * k + h[None, :, None] - h[None, None, :]) + w_day * phi_day**k
    return np.array([scipy.special.factorial(m) * (c**m).mean((1, 2)) for m in range(1, 5)])


def var_mean_factor(r, n):
    """f(n) = 1 + 2 sum_{k < n} (1 - k/n) r_k: var(mean of n consecutive days) = gamma_0 f(n) / n.
    r (K,) autocorrelation at lags 1..K (truncated at K); n (...) -> (...)."""
    n = np.asarray(n, float)[..., None]
    k = np.arange(1, len(r) + 1)
    return 1 + 2 * np.sum(np.where(k < n, (1 - k / n) * r, 0), -1)


def cell_keys(days, grouping):
    """Cell label (D,) of each day: period-season-year for grouping 'season' or 'month'."""
    per = np.array([SEASON[m] for m in days.month]) if grouping == "season" else days.month.astype(str).to_numpy()
    return np.char.add(np.char.add(per.astype(str), "-"), season_year(days).astype(str))


def influence(days, n, pw, A, C, L=None, grouping="season"):
    """Daily influence values: in each (period-year, block) cell the estimate's first-order error is
    theta_hat - theta ~ sum_d n_d x_d / N, with x_d the day's mean over its hours of
      b        z - b (z^2 - 1)/2                 z = (e - mean)/sd of the cell
      log_s    (z^2 - 1)/2 - (a / abar - 1)      a: actual load
      skew     z^3 - g - 3 z - 3 g (z^2 - 1)/2   g = skew
      exkurt   z^4 - k - 4 g z - 2 k (z^2 - 1)   k = kurtosis = exkurt + 3 (inv_nu_k is a function of it)
      rho      z_i z_j - r - r (z_i^2 - 1 + z_j^2 - 1)/2
      inv_nu   d/du of the day's Student-t log-likelihood at the cell's MLE (nearest grid point); the MLE's error
               is this over minus the cell's curvature, a constant per cell, so the autocorrelation is the same
      inv_nu_sum  the same summed over zones, at the MLE pooled over zones (for 1/nu pooled over zones)
    Blocks are BLOCKS then the whole day. Returns dict p -> (D, H + 1, K), K = Z (P for rho, 1 for inv_nu_sum),
    nan for days with no hours in a block, and the cell key (D,).
    The moment-based values are returned times sd^m of the cell (m = 1 for b, 2 for log_s, 3 for skew, 4 for
    exkurt, sd_i sd_j for rho), i.e. in the units of the raw moments: z itself divides by the cell's estimated sd,
    and that per-cell rescaling biases the pooled ACF of z^2 low (about -2 r_k / cell length; 14% of tau_int for
    log_s in the synthetic check). The scale cancels in each cell's autocorrelation."""
    key = cell_keys(days, grouping)
    dayno = (days - days[0]).days.to_numpy()
    nn = np.concatenate([n, n.sum(1, keepdims=True)], 1)                      # (D, H+1)
    S = np.concatenate([pw, pw.sum(2, keepdims=True)], 2)                     # (4, D, H+1, Z)
    Aa = np.concatenate([A, A.sum(1, keepdims=True)], 1)
    Cc = np.concatenate([C, C.sum(1, keepdims=True)], 1)
    i, j = np.array(PAIRS).T
    D, B, Z = nn.shape + (len(ZONES),)
    out = {p: np.full((D, B, Z), np.nan) for p in ["b", "log_s", "skew", "exkurt"]}
    out["rho"] = np.full((D, B, len(PAIRS)), np.nan)
    if L is not None:
        Lb, Ld = L[grouping]
        LL = np.concatenate([Lb, Ld[:, None]], 1)                             # (D, H+1, Z, G)
        dL = np.gradient(LL, U_GRID[1] - U_GRID[0], axis=-1)
        out["inv_nu"] = np.full((D, B, Z), np.nan)
        out["inv_nu_sum"] = np.full((D, B, 1), np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        for c in np.unique(key):
            s = key == c
            N = nn[s].sum(0)[:, None]                                         # (B, 1)
            mu = S[0][s].sum(0) / N
            sd = np.sqrt(S[1][s].sum(0) / N - mu**2)
            nd = nn[s][..., None]                                             # (d, B, 1)
            # Daily sums of (e - m)^k from the power sums, k = 1..4: m = mu, the cell mean, for the estimates
            # (g, kk, r) and for z in b. For the daily values of the other parameters m = mlo, the average of mu and
            # the mean of the cell's days more than LEAVE_OUT days away. For Gaussian errors the autocovariance of
            # (x - m)^2 is 2 cov(x_t - m_t, x_u - m_u)^2, and that inner covariance is biased by -V when m is the
            # cell mean (m includes the days t and u) and by about +V when m leaves them out (V = var of the mean);
            # the average cancels to first order. With m = mu alone tau_int of log_s came out 10% low in the
            # synthetic check, with the leave-out mean alone 7% high; the -f/n correction in tau_int is separate.
            far = (np.abs(dayno[s][:, None] - dayno[s][None, :]) > min(LEAVE_OUT, s.sum() // 4)).astype(float)
            mlo = (mu + np.einsum("de,ebz->dbz", far, S[0][s]) / (far @ nn[s])[..., None]) / 2   # (d, B, Z)
            P = [nd] + [S[k][s] for k in range(4)]

            def central(m):
                return [sum(scipy.special.comb(k, q) * P[q] * (-m) ** (k - q) for q in range(k + 1)) for k in range(1, 5)]

            def cross(m):
                return Cc[s] - m[..., j] * S[0][s][..., i] - m[..., i] * S[0][s][..., j] + nd * m[..., i] * m[..., j]

            cm = central(mu)
            g = cm[2].sum(0) / N / sd**3
            kk = cm[3].sum(0) / N / sd**4
            r = cross(mu).sum(0) / N / (sd[:, i] * sd[:, j])
            bb = mu / sd
            z1, z2, z3, z4 = (c / nd / sd ** (k + 1) for k, c in enumerate(central(mlo)))
            zij = cross(mlo) / nd / (sd[:, i] * sd[:, j])
            out["b"][s] = (cm[0] / nd / sd - bb / 2 * (z2 - 1)) * sd
            out["log_s"][s] = ((z2 - 1) / 2 - (Aa[s] / nd) / (Aa[s].sum(0) / N) + 1) * sd**2
            out["skew"][s] = (z3 - g - 3 * z1 - 1.5 * g * (z2 - 1)) * sd**3
            out["exkurt"][s] = (z4 - kk - 4 * g * z1 - 2 * kk * (z2 - 1)) * sd**4
            out["rho"][s] = (zij - r - r / 2 * (z2[..., i] - 1 + z2[..., j] - 1)) * sd[:, i] * sd[:, j]
            if L is not None:
                tot = LL[s].sum(0)                                            # (B, Z, G)
                du = U_GRID[1] - U_GRID[0]
                gi = np.rint(np.nan_to_num(argmax_u(tot)) / du).astype(int)
                out["inv_nu"][s] = np.take_along_axis(dL[s], gi[None, ..., None], -1)[..., 0]
                ga = np.rint(np.nan_to_num(argmax_u(tot.sum(1))) / du).astype(int)
                out["inv_nu_sum"][s] = np.take_along_axis(dL[s].sum(2), ga[None, :, None], -1)
                for p in ("inv_nu", "inv_nu_sum"):
                    out[p][s] = np.where(nd > 0, out[p][s], np.nan)
    return out, key


def acf_sums(x, key, days, kmax=KMAX):
    """Autocorrelation sums at day lags 1..kmax for series x (D, K), using only pairs of days in the same cell
    (key (D,)). Each (cell, column) series is centred within its cell, the seasonal shape common to all years is
    removed, and each column scaled to unit variance over all cells; scaling per cell instead would add a ratio bias of about -2 r_k / (cell length).
    Returns num (Y, kmax + 1), cnt (Y, kmax + 1) at lags 0..kmax: sums of products and pair counts by
    season-year of the first day, so the pooled ACF is num.sum(0) / cnt.sum(0), normalised by lag 0, and years can be
    resampled."""
    x = x.copy()
    for c in np.unique(key):
        s = key == c
        x[s] = x[s] - np.nanmean(x[s], 0)
    # Remove the shape within the season shared by all years (CLIM_HARMONICS harmonics of the day of year, fitted
    # to all days): that drift is the seasonal cycle, not sampling noise, and otherwise gives the ACF a long
    # positive tail (on the NYISO data tau_int of inv_nu falls from 6.0, window at the cap, to 3.1).
    t = 2 * np.pi * (days.day_of_year.to_numpy() - 0.5) / 365.25
    X = np.stack([np.ones_like(t)] + [f(h * t) for h in range(1, CLIM_HARMONICS + 1) for f in (np.cos, np.sin)], 1)
    for k in range(x.shape[1]):
        ok = np.isfinite(x[:, k])
        x[ok, k] -= X[ok] @ np.linalg.lstsq(X[ok], x[ok, k], rcond=None)[0]
    x = x / np.sqrt(np.nanmean(x**2, 0))
    dayno = (days - days[0]).days.to_numpy()
    pos = np.full(dayno.max() + kmax + 1, -1)
    pos[dayno] = np.arange(len(days))
    yr = season_year(days)
    yr = yr - yr.min()
    Y = yr.max() + 1
    num, cnt = np.zeros((Y, kmax + 1)), np.zeros((Y, kmax + 1))
    for k in range(kmax + 1):
        jj = pos[dayno + k]
        ok = (jj >= 0) & (key == key[np.maximum(jj, 0)])
        prod = x[ok] * x[jj[ok]]                                              # (pairs, K)
        num[:, k] = np.bincount(yr[ok], np.nansum(prod, 1), Y)
        cnt[:, k] = np.bincount(yr[ok], np.isfinite(prod).sum(1), Y)
    return num, cnt


def acf_from_sums(num, cnt):
    """Pooled ACF at lags 1..kmax from acf_sums totals (Y, kmax + 1)."""
    g = num.sum(0) / cnt.sum(0)
    return g[1:] / g[0]


def tau_int(r_raw, nbar, c=SOKAL_C):
    """Integrated autocorrelation time tau = 1 + 2 sum_{k <= M} r_k with Sokal's window: M is the smallest lag with
    M >= c tau(M). r_raw (kmax,) is the ACF of series centred within cells of nbar days, which biases each r_k by
    about -f/nbar (the variance of the cell mean, f = var_mean_factor(r, nbar)); corrected to first order,
    r = r_raw (1 - f/nbar) + f/nbar, iterated with the window to a fixed point.
    Returns tau, M, r (kmax,) corrected, tau_raw (uncorrected, same rule), tau_pos (sum up to the first r_k <= 0)."""
    def window(r):
        t = 1 + 2 * np.cumsum(r)
        ok = np.flatnonzero(np.arange(1, len(r) + 1) >= c * t)
        M = ok[0] + 1 if len(ok) else len(r)
        return t[M - 1], M
    tau_raw, M = window(r_raw)
    f = tau_raw
    for _ in range(100):
        r = r_raw * (1 - f / nbar) + f / nbar
        tau, M = window(r)
        f_new = var_mean_factor(r[:M], nbar)
        if abs(f_new - f) < 1e-9:
            break
        f = f_new
    neg = np.flatnonzero(r <= 0)
    m0 = neg[0] if len(neg) else len(r)
    return tau, M, r, tau_raw, 1 + 2 * r[:m0].sum()


def autocorrelation(infl, key, days, n_boot, rng):
    """Pooled ACF and tau_int per (parameter, block) from influence() output, with the se of tau_int from
    resampling season-years (n_boot replicates). Returns acf (parameter, block, lag, acf_raw, acf) and
    tau (parameter, block, tau_int, se, M, tau_raw, tau_pos, nbar) DataFrames; acf is the corrected r_k."""
    nbar = np.mean(pd.Series(key).value_counts().to_numpy())
    acf_rows, tau_rows = [], []
    for p, x in infl.items():
        for bi, bname in enumerate(BLOCKS + ["all"]):
            num, cnt = acf_sums(x[:, bi], key, days)
            r_raw = acf_from_sums(num, cnt)
            tau, M, r, tau_raw, tau_pos = tau_int(r_raw, nbar)
            Y = len(num)
            tb = [tau_int(acf_from_sums(num[ix], cnt[ix]), nbar)[0] for ix in rng.integers(0, Y, (n_boot, Y))]
            acf_rows += [(p, bname, k + 1, r_raw[k], r[k]) for k in range(len(r))]
            tau_rows.append((p, bname, tau, np.std(tb, ddof=1), M, tau_raw, tau_pos, nbar))
    return (pd.DataFrame(acf_rows, columns=["parameter", "block", "lag", "acf_raw", "acf"]),
            pd.DataFrame(tau_rows, columns=["parameter", "block", "tau_int", "se", "M", "tau_raw", "tau_pos", "nbar"]))


def acf_factor(acf, tau, parameter, block, n, centred=True):
    """Variance of a cell estimate over n consecutive days relative to the 1-day bootstrap's, using the corrected
    ACF of the parameter (TAU_OF maps inv_nu_k to exkurt) up to its window M: f(n) / (1 - f(n)/n) if the 1-day
    bootstrap resamples days centred on the cell's own mean (its variance is then gamma_0 (1 - f/n) / n), f(n)
    otherwise. n (...) -> (...)."""
    q = TAU_OF.get(parameter, parameter)
    M = int(tau[(tau.parameter == q) & (tau.block == block)].M.iloc[0])
    r = acf[(acf.parameter == q) & (acf.block == block)].sort_values("lag").acf.to_numpy()[:M]
    f = var_mean_factor(r, n)
    return f / (1 - f / np.asarray(n, float)) if centred else f


def acf_se(days, n, pw, A, C, L, n_boot, rng):
    """Parameters with se = 1-day Poisson-bootstrap se x sqrt(acf_factor), for every cell of estimate().
    tau_int comes from influence values centred in season-year cells, for month cells too: month cells (~30 days)
    are too short for the first-order centring correction. Returns par (with se_iid, the 1-day bootstrap se),
    acf, tau."""
    par = estimate(days, n, pw, A, C, n_boot, rng, 1, L)
    infl, key = influence(days, n, pw, A, C, L, "season")
    acf, tau = autocorrelation(infl, key, days, n_boot, rng)
    par["se_iid"] = par.se
    fac = np.full(len(par), np.nan)
    for (p, b), g in par.groupby(["parameter", "block"]):
        fac[g.index] = acf_factor(acf, tau, p, b, g.days.to_numpy())
    par["se"] = par.se_iid * np.sqrt(fac)
    return par, acf, tau


def harmonics(month, H):
    """Design matrix (n, 2H + 1) of the annual harmonic regression: 1, cos(h t), sin(h t) for h = 1..H, with
    t = 2 pi (month - 0.5) / 12 the middle of the month."""
    t = 2 * np.pi * (np.asarray(month, float) - 0.5) / 12
    cols = [np.ones_like(t)] + [f(h * t) for h in range(1, H + 1) for f in (np.cos, np.sin)]
    return np.stack(cols, 1)


def fit_curve(v, se, month, H, n_iter=20):
    """Seasonal curve through month-year values v (n,) with sampling se (n,): weighted least squares on
    harmonics(month, H), weights 1/(se^2 + s2), where s2 = sum d^2 / (n - p) - mean se^2 is the between-year
    variance of the departures d (method of moments, unclipped; weights use max(s2, 0)), iterated.
    se is floored at 10% of its median for the weights (the bootstrap se is 0 when 1/nu sits at 0 in every replicate).
    Returns coef (p,), s2, departures d (n,), weights (n,)."""
    X = harmonics(month, H)
    sw = np.maximum(se, 0.1 * np.median(se))
    s2 = 0.0
    for _ in range(n_iter):
        w = 1 / (sw**2 + max(s2, 0))
        coef = np.linalg.lstsq(X * np.sqrt(w)[:, None], v * np.sqrt(w), rcond=None)[0]
        d = v - X @ coef
        s2_new = np.sum(d**2) / (len(v) - X.shape[1]) - np.mean(se**2)
        if abs(s2_new - s2) < 1e-12:
            break
        s2 = s2_new
    return coef, s2, d, w


def seasonal_curves(par):
    """Harmonic seasonal curve per (parameter, block, zone) through the month-year estimates, for each H in
    HARMONICS: fit (fit_curve), leave-one-year-out prediction error, and Q = sum_m dbar_m^2 / var(dbar_m), with
    dbar_m the mean departure of month m over the years and var(dbar_m) = (s2 + mean se_m^2) / years (about
    chi2 with 12 - p df if the curve fits and departures are independent across months).
    Returns fits (one row per series and H: parameter, block, zone, H, s2, se2, cv, Q, years) and a dict
    (parameter, block, zone) -> (v, se, month, year) of the inputs."""
    m = par[(par.grouping == "month") & np.isfinite(par.value) & np.isfinite(par.se)]
    rows, data = [], {}
    for (p, b, z), g in m.groupby(["parameter", "block", "zone"]):
        v, se = g.value.to_numpy(), g.se.to_numpy()
        month, year = g.period.astype(int).to_numpy(), g.year.to_numpy()
        data[(p, b, z)] = (v, se, month, year)
        for H in HARMONICS:
            coef, s2, d, w = fit_curve(v, se, month, H)
            # leave-one-year-out: fit on the other years with the same weights, predict the left-out year
            X = harmonics(month, H)
            cv = []
            for y in np.unique(year):
                tr = year != y
                c = np.linalg.lstsq(X[tr] * np.sqrt(w[tr])[:, None], v[tr] * np.sqrt(w[tr]), rcond=None)[0]
                cv.append(np.mean((v[~tr] - X[~tr] @ c) ** 2))
            dm = pd.Series(d).groupby(month).mean()
            vm = (max(s2, 0) + pd.Series(se**2).groupby(month).mean()) / pd.Series(d).groupby(month).size()
            rows.append((p, b, z, H, s2, np.mean(se**2), np.mean(cv), np.sum(dm**2 / vm), len(np.unique(year))))
    fits = pd.DataFrame(rows, columns=["parameter", "block", "zone", "H", "s2", "se2", "cv", "Q", "years"])
    return fits, data


def choose_harmonics(fits):
    """Number of harmonics per (parameter, block), pooled over zones: the smallest H whose leave-one-year-out
    error is within one se of the best H's (one-se rule; se of the mean over zones of the paired difference).
    Also the pooled Q, its df = zones x (12 - p) and chi2 p-value. Rows (parameter, block, H, cv, dcv, dcv_se,
    Q, df, p, chosen)."""
    import scipy.stats
    rows = []
    for (p, b), g in fits.groupby(["parameter", "block"]):
        cv = g.pivot(index="zone", columns="H", values="cv")
        best = cv.mean().idxmin()
        diff = cv.sub(cv[best], axis=0)
        dse = diff.std(ddof=1) / np.sqrt(len(cv))
        ok = [H for H in cv.columns if diff[H].mean() <= dse[H]]
        chosen = min(ok)
        Q = g.groupby("H").Q.sum()
        for H in cv.columns:
            df_ = len(cv) * (12 - (2 * H + 1))
            rows.append((p, b, H, cv[H].mean(), diff[H].mean(), dse[H], Q[H], df_,
                         scipy.stats.chi2.sf(Q[H], df_) if df_ > 0 else np.nan, H == chosen))
    return pd.DataFrame(rows, columns=["parameter", "block", "H", "cv", "dcv", "dcv_se", "Q", "df", "p", "chosen"])


def curve_outputs(data, choice, max_lag=6):
    """For the chosen H of each (parameter, block): coefficients with jackknife-over-years se, departures, the
    curve and its jackknife se at each month, and products of departures k = 1..max_lag months apart in the same
    season-year. Returns coef (parameter, block, zone, H, term, value, se), dep (parameter, block, zone, month, year,
    value, se, curve, curve_se, departure), lagcov (parameter, block, zone, lag, cov, pairs: mean of d_m d_{m+k}),
    yearvar (parameter, block, zone, H, s2, se2, n)."""
    Hc = choice[choice.chosen].set_index(["parameter", "block"]).H
    cr, dr, lr, yr = [], [], [], []
    m12 = np.arange(1, 13)
    for (p, b, z), (v, se, month, year) in data.items():
        H = int(Hc[(p, b)])
        coef, s2, d, w = fit_curve(v, se, month, H)
        X, X12 = harmonics(month, H), harmonics(m12, H)
        ys = np.unique(year)
        jk = np.array([np.linalg.lstsq(X[year != y] * np.sqrt(w[year != y])[:, None],
                                       v[year != y] * np.sqrt(w[year != y]), rcond=None)[0] for y in ys])
        cse = np.sqrt((len(ys) - 1) / len(ys) * ((jk - jk.mean(0)) ** 2).sum(0))
        curve12, curve12_jk = X12 @ coef, jk @ X12.T
        curve_se = np.sqrt((len(ys) - 1) / len(ys) * ((curve12_jk - curve12_jk.mean(0)) ** 2).sum(0))
        names = ["const"] + [f"{f}{h}" for h in range(1, H + 1) for f in ("cos", "sin")]
        cr += [(p, b, z, H, nm, c, e) for nm, c, e in zip(names, coef, cse)]
        dr += [(p, b, z, mo, y, vv, ss, curve12[mo - 1], curve_se[mo - 1], dd)
               for mo, y, vv, ss, dd in zip(month, year, v, se, d)]
        yr.append((p, b, z, H, s2, np.mean(se**2), len(v)))
        # columns in season-year order, Mar..Feb, so lag k is k months apart in time
        D = pd.Series(d, index=pd.MultiIndex.from_arrays([year, month])).unstack().reindex(columns=np.r_[3:13, 1:3])  # (years, 12)
        for k in range(1, max_lag + 1):
            prod = (D.to_numpy()[:, :-k] * D.to_numpy()[:, k:]).ravel()
            prod = prod[np.isfinite(prod)]
            lr.append((p, b, z, k, prod.mean(), len(prod)))
    return (pd.DataFrame(cr, columns=["parameter", "block", "zone", "H", "term", "value", "se"]),
            pd.DataFrame(dr, columns=["parameter", "block", "zone", "month", "year", "value", "se", "curve", "curve_se", "departure"]),
            pd.DataFrame(lr, columns=["parameter", "block", "zone", "lag", "cov", "pairs"]),
            pd.DataFrame(yr, columns=["parameter", "block", "zone", "H", "s2", "se2", "n"]))


def pooled_tail(days, L, n_boot, rng, block_days=BLOCK_DAYS, grouping="season"):
    """Maximum-likelihood 1/nu pooled over the years of each period (errors still standardised per period-year),
    per zone and over all zones, for each 4-h block and the whole day, with the block-bootstrap se.
    grouping 'season' also gives period 'year' (all days). Returns rows (period, block, zone, value, se);
    zone 'all' assumes one nu for every zone."""
    month = days.month.to_numpy()
    key = np.array([SEASON[m] for m in month]) if grouping == "season" else month.astype(str)
    periods = ["winter", "spring", "summer", "autumn", "year"] if grouping == "season" else [str(m) for m in range(1, 13)]
    blk = (days - days[0]).days.to_numpy() // block_days
    W = rng.poisson(1.0, size=(n_boot, blk.max() + 1)).astype(float)[:, blk]
    Lb, Ld = L[grouping]
    rows = []
    for s in periods:
        sel = np.arange(len(days)) if s == "year" else np.flatnonzero(key == s)
        for bname, Ls in [(b, Lb[:, bi]) for bi, b in enumerate(BLOCKS)] + [("all", Ld)]:
            X = Ls[sel]                                                       # (d, Z, G)
            est = np.append(argmax_u(X.sum(0)), argmax_u(X.sum((0, 1))))      # (Z + 1,)
            WX = (W[:, sel] @ X.reshape(len(sel), -1)).reshape((n_boot,) + X.shape[1:])
            bt = np.concatenate([argmax_u(WX), argmax_u(WX.sum(1))[:, None]], axis=1)
            se = np.nanstd(bt, axis=0, ddof=1)
            for zi, z in enumerate(ZONES + ["all"]):
                rows.append((s, bname, z, est[zi], se[zi]))
    return pd.DataFrame(rows, columns=["period", "block", "zone", "value", "se"])


def pooled_tail_acf(days, L, acf, tau, n_boot, rng, grouping="season"):
    """pooled_tail with se = 1-day bootstrap se x sqrt(f(n)): n is the length of one period's run of consecutive
    days (season 91, month 30, 'year' 365), f from the ACF of inv_nu (per zone) or inv_nu_sum (all zones). No
    1/(1 - f/n) term: the pooled estimate is not re-centred in each run. Adds column se_iid."""
    pt = pooled_tail(days, L, n_boot, rng, 1, grouping)
    seg = {"season": 91.0, "month": 30.4}[grouping]
    fac = [acf_factor(acf, tau, "inv_nu_sum" if z == "all" else "inv_nu", b, 365.0 if per == "year" else seg, False)
           for per, b, z in zip(pt.period, pt.block, pt.zone)]
    return pt.assign(se_iid=pt.se, se=pt.se * np.sqrt(fac))


def std_quantiles(df, days, probs):
    """Quantiles at probs (Q,) of the errors standardised per (season-year, 4-h block, zone), as in tail_loglik,
    per zone and pooled ('all'), for the whole day ('all') and each block. Rows (zone, block, prob, q)."""
    w = df.pivot(index="t", columns="zone", values="error")[ZONES].dropna()
    h = w.index.hour.to_numpy() // 4
    cid = season_cell(w.index)
    x = np.empty(w.shape)
    for zi in range(len(ZONES)):
        s = pd.Series(w.to_numpy()[:, zi])
        g = s.groupby([cid, h])
        x[:, zi] = ((s - g.transform("mean")) / g.transform("std", ddof=0)).to_numpy()
    rows = []
    for zi, z in enumerate(ZONES + ["all"]):
        xz = x if z == "all" else x[:, [zi]]
        for bname, m in [("all", np.ones(len(h), bool))] + [(b, h == bi) for bi, b in enumerate(BLOCKS)]:
            q = np.quantile(xz[m].ravel(), probs)
            rows += [(z, bname, p, v) for p, v in zip(probs, q)]
    return pd.DataFrame(rows, columns=["zone", "block", "prob", "q"])


def pooled(x, col):
    """sqrt of the mean over cells of an unclipped variance estimate: clipping each cell at 0 first, then
    taking a median, would leave a floor of about se/2 when the true variation is 0."""
    return np.sqrt(max(x[col].mean(), 0))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=200)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    warnings.filterwarnings("ignore", "invalid value", RuntimeWarning)  # bootstrap cells with no days in a block
    rng = np.random.default_rng(SEED)
    df = load_errors()
    df = df[df.zone.isin(ZONES)]
    days, n, pw, A, C = daily_sums(df)
    L = tail_loglik(df, days)
    par7 = estimate(days, n, pw, A, C, args.boot, rng, L=L)   # 7-day block bootstrap, kept for comparison
    par, acf, tau = acf_se(days, n, pw, A, C, L, args.boot, np.random.default_rng(SEED + 20))
    par = par.merge(par7[["grouping", "period", "year", "block", "zone", "parameter", "se"]]
                    .rename(columns={"se": "se_block7"}), on=["grouping", "period", "year", "block", "zone", "parameter"])
    par.to_parquet(OUT / "params.parquet")
    acf.to_parquet(OUT / "acf.parquet")
    tau.to_parquet(OUT / "tau_int.parquet")
    var = variation(par)
    var.to_parquet(OUT / "variation.parquet")
    sa = par[(par.grouping == "season") & (par.block == "all")]
    var7 = variation(sa.assign(se=sa.se_block7))

    report(f"# Year-to-year uncertainty of the error-model parameters ({NAME} zones)\n")
    report(f"Day-ahead errors, {NAME} ({days.min():%Y-%m-%d} to {days.max():%Y-%m-%d}, "
           f"{len(days)} days, {df.t.nunique():,} hours, {len(df):,} zone-hours, {len(ZONES)} zones). Parameters per (zone, period, year, hour block). se: {args.boot} Poisson "
           f"bootstrap replicates over single days (seed {SEED + 20}) times sqrt of the variance factor from the "
           f"day-to-day autocorrelation (next section). tau: sd of the parameter across years for the "
           f"same period and block; dsd: sd of its change from one year to the next; both net of sampling noise. "
           f"se: rms sampling se of one period-year. b = bias/sd; log_s = log(sd/load); inv_nu = 1/nu of the "
           f"Student-t by maximum likelihood (errors standardised per cell); inv_nu_k = 1/nu of the Student-t with the "
           f"measured excess kurtosis; rho per zone pair. Pooled over zones (55 pairs for rho) unless stated.\n")

    report("## Sampling se from the day-to-day autocorrelation\n")
    report("Each estimate is, to first order, a mean over its days of a daily influence value (params.influence: "
           "the daily mean of z for b, of (z^2 - 1)/2 for log_s, z^3 and z^4 terms for skew and exkurt, z_i z_j for rho, "
           "the day's log-likelihood slope in 1/nu at the cell's MLE for inv_nu; inv_nu_sum is that slope summed over zones, "
           "used for 1/nu pooled over zones; inv_nu_k uses exkurt's). Its autocorrelation r_k at day lags k is pooled "
           "over all years and zones (pairs), from series centred within season-year cells, with the seasonal shape "
           f"shared by all years ({CLIM_HARMONICS} harmonics of the day of year) removed. "
           f"tau_int = 1 + 2 sum_(k<=M) r_k, with Sokal's window: M is the smallest lag with M >= {SOKAL_C} tau_int(M), "
           f"capped at {KMAX} days. se of tau_int: {args.boot} resamples of the {len(YEARS)} season-years.\n")
    report("The se of a cell of n days is the 1-day bootstrap se times sqrt(f(n) / (1 - f(n)/n)), "
           "f(n) = 1 + 2 sum_(k<=min(M, n-1)) (1 - k/n) r_k: f(n)/n is the variance of a mean of n correlated days in "
           "units of one day's, and 1 - f(n)/n corrects the 1-day bootstrap, which resamples days centred on the cell's own "
           "mean. The same r_k serve month cells (~30 days), which are too short to estimate r_k in.\n")
    report("Centring within cells of n days biases each r_k by about -f/n (the variance of the cell mean). tau_int uses "
           "r_k corrected to first order, r_k = r_raw (1 - f/n) + f/n; 'raw' is without the correction, 'first r <= 0' "
           "sums up to the first non-positive r_k instead of Sokal's window. 'bias per lag' is f/n for season-year "
           "cells (n = mean days per cell).\n")
    report("| parameter | tau_int | se | M (days) | raw | first r <= 0 | bias per lag f/n | r_1 | r_2 | r_3 | r_5 | r_7 | r_14 | r_21 | r_30 |\n"
           "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    ta = tau[tau.block == "all"].set_index("parameter")
    for p_ in ta.index:
        t_ = ta.loc[p_]
        r_ = acf[(acf.parameter == p_) & (acf.block == "all")].set_index("lag").acf
        f_ = var_mean_factor(r_.to_numpy()[:int(t_.M)], t_.nbar)
        report(f"| {p_} | {t_.tau_int:.2f} | {t_.se:.2f} | {int(t_.M)}{' (cap)' if t_.M == KMAX else ''} | {t_.tau_raw:.2f} | "
               f"{t_.tau_pos:.2f} | {f_ / t_.nbar:.3f} | " + " | ".join(f"{r_[k]:.3f}" for k in (1, 2, 3, 5, 7, 14, 21, 30)) + " |")
    report()
    report("**tau_int by 4-h block** (± se)\n")
    report("| parameter | " + " | ".join(BLOCKS + ["all"]) + " |\n|---|" + "---|" * (len(BLOCKS) + 1))
    for p_ in ta.index:
        x = tau[tau.parameter == p_].set_index("block")
        report(f"| {p_} | " + " | ".join(f"{x.tau_int[b]:.2f} ± {x.se[b]:.2f}" for b in BLOCKS + ["all"]) + " |")
    report()
    report("**rms se of one cell, whole day**: 1-day bootstrap; autocorrelation-based (used throughout); 7-day block "
           "bootstrap (previously used). In month cells the 7-day bootstrap has only 4-5 blocks.\n")
    report("| parameter | season 1-day | season ACF | season 7-day | month 1-day | month ACF | month 7-day |\n|---|---|---|---|---|---|---|")
    for p_ in PARAMS:
        cells = []
        for g_ in ("season", "month"):
            x = par[(par.grouping == g_) & (par.block == "all") & (par.parameter == p_)]
            cells += [f"{np.sqrt(np.nanmean(x[c] ** 2)):.4f}" for c in ("se_iid", "se", "se_block7")]
        report(f"| {p_} | " + " | ".join(cells) + " |")
    report()

    sea = ["winter", "spring", "summer", "autumn"]
    v = var[(var.grouping == "season") & (var.block == "all")]
    report("## Parameter uncertainty by season, whole day\n")
    report("Per parameter and season: median over zones of the mean value; raw (rms over zones), tau and dsd pooled over zones (sqrt of the mean unclipped variance); median se. Years per cell in the last column.\n")
    report("| parameter | season | mean | raw | tau | dsd | se (one year) | years |\n|---|---|---|---|---|---|---|---|")
    for p in PARAMS:
        for s in sea:
            x = v[(v.parameter == p) & (v.period == s)]
            report(f"| {p} | {s} | {x['mean'].median():.3f} | {np.sqrt((x.raw**2).mean()):.3f} | {pooled(x, 'tau2'):.3f} | {pooled(x, 'd2'):.3f} | "
                   f"{x.se.median():.3f} | {int(x.years.median())} |")
    report()

    report("## Spread over zones of tau (seasons pooled, whole day)\n")
    report("tau per zone, pooled over the four seasons. Shows whether one tau serves all zones.\n")
    report("| zone | " + " | ".join(p for p in PARAMS if p != "rho") + " |\n|---|" + "---|" * (len(PARAMS) - 1))
    for z in ZONES:
        x = v[v.zone == z]
        report(f"| {z} | " + " | ".join(f"{pooled(x[x.parameter == p], 'tau2'):.3f}" for p in PARAMS if p != "rho") + " |")
    report()

    report("## Hour of day\n")
    report("Median over zones of the parameter's mean over years, by season and 4-h block (local time, hour "
           "beginning), and tau pooled over zones. Differences between blocks larger than tau mean the distribution "
           "depends on the hour.\n")
    vb = var[(var.grouping == "season") & (var.block != "all")]
    for p in PARAMS:
        report(f"**{p}** (mean; tau in brackets)\n")
        report("| season | " + " | ".join(BLOCKS) + " |\n|---|" + "---|" * len(BLOCKS))
        for s in sea:
            cells = []
            for bl in BLOCKS:
                x = vb[(vb.parameter == p) & (vb.period == s) & (vb.block == bl)]
                cells.append(f"{x['mean'].median():.3f} ({pooled(x, 'tau2'):.3f})")
            report(f"| {s} | " + " | ".join(cells) + " |")
        report()

    report("## By calendar month, whole day\n")
    report("tau pooled over zones (pairs for rho), and the median mean in brackets.\n")
    vm = var[(var.grouping == "month") & (var.block == "all")]
    report("| month | years | " + " | ".join(PARAMS) + " |\n|---|---|" + "---|" * len(PARAMS))
    for m in range(1, 13):
        x = vm[vm.period == str(m)]
        cells = [f"{pooled(x[x.parameter == p], 'tau2'):.3f} ({x[x.parameter == p]['mean'].median():.3f})" for p in PARAMS]
        report(f"| {m} | {int(x.years.median())} | " + " | ".join(cells) + " |")
    report()

    # Which months are alike? Compare each month's mean over years with the next month's, in units of the
    # combined se of the two means (se of a mean over years = raw / sqrt(years)). About 1 means indistinguishable.
    report("## Neighbouring months\n")
    report(f"Per zone and month, the mean over the {len(YEARS)} season-years of the month-year values (whole day); its se is "
           "raw/sqrt(years). Distance between month m and m+1: rms over zones of (difference / combined se); "
           "about 1 means the two months cannot be distinguished. 'mean' rows: median over zones of the monthly mean.\n")
    vm_ = var[(var.grouping == "month") & (var.block == "all")].assign(sem=lambda x: x.raw / np.sqrt(x.years))
    pairs_ = [(m, m % 12 + 1) for m in range(1, 13)]
    report("| parameter | " + " | ".join(f"{a}-{b}" for a, b in pairs_) + " |\n|---|" + "---|" * 12)
    for p in ["b", "log_s", "inv_nu", "rho"]:
        x = vm_[vm_.parameter == p]
        M = x.pivot(index="zone", columns="period", values="mean")
        S = x.pivot(index="zone", columns="period", values="sem")
        dist = [np.sqrt((((M[str(a)] - M[str(b)]) ** 2) / (S[str(a)] ** 2 + S[str(b)] ** 2)).mean()) for a, b in pairs_]
        report(f"| {p} distance | " + " | ".join(f"{d_:.1f}" for d_ in dist) + " |")
        report(f"| {p} mean (month m) | " + " | ".join(f"{M[str(a)].median():.3f}" for a, _ in pairs_) + " |")
    report()

    # Is a season-year's sampling se small next to tau? Then one season of data pins the parameter for that
    # year, and the uncertainty for a coming year is dominated by the year-to-year variation.
    report("## Sampling error against year-to-year variation\n")
    report("rms se over rms tau (zones and seasons pooled, whole day); below 1: one season of data is more precise than the parameter is stable.\n")
    report("| parameter | se / tau |\n|---|---|")
    for p in PARAMS:
        x = v[v.parameter == p]
        report(f"| {p} | {np.sqrt((x.se**2).mean()) / pooled(x, 'tau2'):.2f} |")
    report()
    # Reblocking: the bootstrap resamples runs of L consecutive days; the se grows with L while errors in
    # different blocks are still correlated, and levels off once blocks are long enough to be nearly independent.
    rb = []
    for bl_ in REBLOCK:
        pl = par7 if bl_ == BLOCK_DAYS else estimate(days, n, pw, A, C, args.boot, np.random.default_rng(SEED + 10 + bl_), bl_, L)
        x = pl[(pl.grouping == "season") & (pl.block == "all")]
        rb += [(bl_, "season-year", p, np.sqrt((x[x.parameter == p].se ** 2).mean())) for p in PARAMS]
        tq = pooled_tail(days, L, args.boot, np.random.default_rng(SEED + 100 + bl_), bl_)
        tq = tq[(tq.block == "all") & (tq.period != "year")]
        rb += [(bl_, "pooled over years, per zone", "inv_nu", np.sqrt((tq[tq.zone != "all"].se ** 2).mean())),
               (bl_, "pooled over years and zones", "inv_nu", np.sqrt((tq[tq.zone == "all"].se ** 2).mean()))]
    rb = pd.DataFrame(rb, columns=["block_days", "estimate", "parameter", "se"])
    rb.to_parquet(OUT / "reblocking.parquet")
    pt = pd.concat([pooled_tail_acf(days, L, acf, tau, args.boot, np.random.default_rng(SEED + 2)).assign(grouping="season"),
                    pooled_tail_acf(days, L, acf, tau, args.boot, np.random.default_rng(SEED + 5), "month").assign(grouping="month")])
    pt.to_parquet(OUT / "tail_pooled.parquet")
    report("## Reblocking: se against bootstrap block length (comparison)\n")
    report("rms bootstrap se (whole day) by the length L of the resampled runs of consecutive days, against the "
           "autocorrelation-based se (last row). The block bootstrap agrees with it up to L of about a week; for longer "
           "blocks it also picks up drift within the season, and season-year cells (~90 days) hold few blocks.\n")
    cols = [("season-year", p) for p in PARAMS] + [("pooled over years, per zone", "inv_nu"), ("pooled over years and zones", "inv_nu")]
    report("| L (days) | " + " | ".join(f"{p} ({'one season-year' if e == 'season-year' else e})" for e, p in cols) + " |\n|---|" + "---|" * len(cols))
    for bl_ in REBLOCK:
        x = rb[rb.block_days == bl_]
        report(f"| {bl_} | " + " | ".join(f"{x[(x.estimate == e) & (x.parameter == p)].se.iloc[0]:.4f}" for e, p in cols) + " |")
    pa = pt[(pt.grouping == "season") & (pt.block == "all") & (pt.period != "year")]
    acf_row = [f"{np.sqrt((sa[sa.parameter == p].se ** 2).mean()):.4f}" for p in PARAMS]
    acf_row += [f"{np.sqrt((pa[pa.zone != 'all'].se ** 2).mean()):.4f}", f"{np.sqrt((pa[pa.zone == 'all'].se ** 2).mean()):.4f}"]
    report("| ACF | " + " | ".join(acf_row) + " |")
    report()

    # Seasonal curve through the month-year values of all years, and each month-year's departure from it.
    fits, data = seasonal_curves(par)
    choice = choose_harmonics(fits)
    coef, dep, lagcov, yearvar = curve_outputs(data, choice)
    coef.to_parquet(OUT / "curve_coef.parquet")
    dep.to_parquet(OUT / "departures.parquet")
    choice.to_parquet(OUT / "harmonics.parquet")
    lagcov.to_parquet(OUT / "departure_lagcov.parquet")
    yearvar.to_parquet(OUT / "curve_yearvar.parquet")
    report("## Seasonal curve and year-to-year departures\n")
    report("Per (zone, parameter, block): a harmonic regression theta(m) = c + sum_(h<=H) a_h cos(h t) + b_h sin(h t), "
           f"t = 2 pi (m - 0.5)/12, through the month-year estimates of all {len(YEARS)} season-years ({12 * len(YEARS)} values), weighted by "
           "1/(se^2 + sigma_yr^2) with the autocorrelation-based se, sigma_yr re-estimated each iteration. "
           "Departure d = month-year value - curve. sigma_yr^2 = sum d^2 / (n - p) - mean se^2: the variance of the "
           "departures net of sampling noise. The curve's se is a jackknife over years (a year's months are left out "
           "together, as their departures are correlated).\n")
    report("**Number of harmonics.** For each H the curve is refitted leaving out one year at a time and that year's "
           "12 months predicted. H is the smallest whose mean squared prediction error (over zones and left-out years) "
           "is within one se of the best H's (one-se rule; se of the mean over zones of the paired difference). "
           "Q = sum_m dbar_m^2 / var(dbar_m), dbar_m the mean departure of month m over years and var(dbar_m) = "
           "(sigma_yr^2 + mean se_m^2)/years, summed over zones, is a second check: about chi2 with zones x (12 - p) df "
           "if the curve fits. Correlation between a year's months, and between zones, makes Q more variable than that, "
           "so its p-value is only a guide. Columns H = h: mean over zones of the leave-one-year-out error minus the "
           "best H's (its se). Whole day:\n")
    report("| parameter | " + " | ".join(f"H={H}: cv − best (se)" for H in HARMONICS) + " | chosen H | Q/df at chosen H | p |\n|---|"
           + "---|" * (len(HARMONICS) + 3))
    for p_ in PARAMS:
        x = choice[(choice.parameter == p_) & (choice.block == "all")].set_index("H")
        hc = int(x.index[x.chosen][0])
        report(f"| {p_} | " + " | ".join(f"{x.dcv[H]:.2g} ({x.dcv_se[H]:.1g})" for H in HARMONICS) +
               f" | {hc} | {x.Q[hc] / x.df[hc]:.2f} | {x.p[hc]:.2g} |")
    report()
    report("**Chosen H by block**\n")
    report("| parameter | " + " | ".join(BLOCKS + ["all"]) + " |\n|---|" + "---|" * (len(BLOCKS) + 1))
    for p_ in PARAMS:
        x = choice[(choice.parameter == p_) & choice.chosen].set_index("block").H
        report(f"| {p_} | " + " | ".join(str(int(x[b])) for b in BLOCKS + ["all"]) + " |")
    report()

    yv = yearvar.assign(raw2=yearvar.s2 + yearvar.se2)
    lc = lagcov.merge(yearvar[["parameter", "block", "zone", "s2"]], on=["parameter", "block", "zone"])
    report("**Year-to-year variation around the curve, whole day.** Pooled over zones (pairs for rho): sigma_yr = "
           "sqrt(mean s2); raw = rms departure; se = rms se of one month-year; curve se = rms over months of the "
           "curve's se. Persistence: correlation of the departures of months k apart in the same year, net of "
           "sampling noise, sum over zones of mean(d_m d_(m+k)) / sum of sigma_yr^2 (sampling errors of different "
           "months are taken as independent). Near 1 at every k: a year's offset is one number for the year; "
           "falling with k: it changes from month to month. '—': sigma_yr^2 <= 0, the departures are no larger than the "
           "sampling noise.\n")
    report("| parameter | sigma_yr | raw | se (one month) | curve se | k=1 | k=2 | k=3 | k=4 | k=5 | k=6 |\n|---|---|---|---|---|---|---|---|---|---|---|")
    pers = {}
    for p_ in PARAMS:
        y_ = yv[(yv.parameter == p_) & (yv.block == "all")]
        dd = dep[(dep.parameter == p_) & (dep.block == "all")]
        cs = np.sqrt((dd.groupby(["zone", "month"]).curve_se.first() ** 2).mean())
        l_ = lc[(lc.parameter == p_) & (lc.block == "all")]
        cor = l_.groupby("lag")["cov"].sum() / y_.s2.sum()
        pers[p_] = cor
        ok_ = y_.s2.mean() > 0
        report(f"| {p_} | {np.sqrt(max(y_.s2.mean(), 0)):.3f} | {np.sqrt(y_.raw2.mean()):.3f} | {np.sqrt(y_.se2.mean()):.3f} | "
               f"{cs:.3f} | " + " | ".join(f"{cor[k]:.2f}" if ok_ else "—" for k in range(1, 7)) + " |")
    report()
    report("**sigma_yr by block** (curve-based, pooled over zones)\n")
    report("| parameter | " + " | ".join(BLOCKS + ["all"]) + " |\n|---|" + "---|" * (len(BLOCKS) + 1))
    for p_ in PARAMS:
        x = yv[yv.parameter == p_].groupby("block").s2.mean()
        report(f"| {p_} | " + " | ".join(f"{np.sqrt(max(x[b], 0)):.3f}" for b in BLOCKS + ["all"]) + " |")
    report()
    report("**Curve-based against season-based year-to-year sd, whole day.** Season tau (the 'Parameter uncertainty "
           "by season' table, seasons and zones pooled) with the 7-day block-bootstrap se used before and with the "
           "autocorrelation-based se; month tau: the same per calendar month; sigma_yr: departures from the seasonal "
           "curve. A season value averages 3 months, so the sd of its departure implied by the month model is "
           "sigma_yr sqrt((3 + 4 c_1 + 2 c_2)/9), c_k the persistence above: equal to sigma_yr if a year's offset is "
           "one number, sigma_yr/sqrt(3) if months are independent.\n")
    report("| parameter | season tau, 7-day se | season tau, ACF se | month tau, ACF se | sigma_yr (curve) | implied season sd | c_1 |\n|---|---|---|---|---|---|---|")
    vm_all = var[(var.grouping == "month") & (var.block == "all")]
    for p_ in PARAMS:
        y_ = yv[(yv.parameter == p_) & (yv.block == "all")]
        l_ = lc[(lc.parameter == p_) & (lc.block == "all")].groupby("lag")["cov"].mean()
        impl = (3 * y_.s2.mean() + 4 * l_[1] + 2 * l_[2]) / 9
        report(f"| {p_} | {pooled(var7[var7.parameter == p_], 'tau2'):.3f} | {pooled(v[v.parameter == p_], 'tau2'):.3f} | "
               f"{pooled(vm_all[vm_all.parameter == p_], 'tau2'):.3f} | {np.sqrt(max(y_.s2.mean(), 0)):.3f} | "
               + (f"{np.sqrt(max(impl, 0)):.3f} | {pers[p_][1]:.2f} |" if y_.s2.mean() > 0 else "— | — |"))
    report()

    ps = pt[pt.grouping == "season"]
    report("## Tail weight 1/nu pooled over years\n")
    report("Maximum-likelihood 1/nu from all years of a period together (errors standardised per period-year, so "
           "year-to-year changes in bias and spread do not fatten the tails), ± se: 1-day bootstrap times sqrt(f(n)) "
           "from the ACF of inv_nu (per zone) or inv_nu_sum (all zones), n = days in one period's run (91 for a season, "
           "30 for a month, 365 for 'year'). Pooling assumes nu "
           "does not change from year to year (tau of inv_nu above). 'all zones' assumes one nu for every zone; "
           "'year' pools all four seasons.\n")
    report("**All zones, by season and 4-h block**\n")
    report("| season | " + " | ".join(BLOCKS + ["all"]) + " |\n|---|" + "---|" * (len(BLOCKS) + 1))
    for s_ in sea + ["year"]:
        x = ps[(ps.period == s_) & (ps.zone == "all")].set_index("block")
        report(f"| {s_} | " + " | ".join(f"{x.value[b]:.3f} ± {x.se[b]:.3f}" for b in BLOCKS + ["all"]) + " |")
    report()
    report("**By zone and season, whole day**; Q = sum ((x - x_w)/se)^2 over zones, 10 df (95% point 18.3)\n")
    report("| zone | " + " | ".join(sea + ["year"]) + " |\n|---|" + "---|" * (len(sea) + 1))
    pz = ps[(ps.block == "all")]
    for z in ZONES:
        report(f"| {z} | " + " | ".join(f"{pz[(pz.zone == z) & (pz.period == s_)].value.iloc[0]:.3f} ± "
                                         f"{pz[(pz.zone == z) & (pz.period == s_)].se.iloc[0]:.3f}" for s_ in sea + ["year"]) + " |")
    qs = []
    for s_ in sea + ["year"]:
        x = pz[(pz.period == s_) & (pz.zone != "all")]
        w = 1 / x.se**2
        qs.append(((x.value - (w * x.value).sum() / w.sum()) ** 2 * w).sum())
    report("| Q | " + " | ".join(f"{q:.1f}" for q in qs) + " |")
    report()
    pm = pt[(pt.grouping == "month") & (pt.block == "all") & (pt.zone == "all")].set_index("period")
    report("**All zones, by calendar month, whole day** (standardised per month-year)\n")
    report("| month | " + " | ".join(str(m) for m in range(1, 13)) + " |\n|---|" + "---|" * 12)
    report("| 1/nu | " + " | ".join(f"{pm.value[str(m)]:.3f} ± {pm.se[str(m)]:.3f}" for m in range(1, 13)) + " |")
    report()

    probs = scipy.special.ndtr(np.linspace(-4.5, 4.5, 181))
    std_quantiles(df, days, probs).to_parquet(OUT / "qq.parquet")

    report("## Check on synthetic data\n")
    report("### Autocorrelation-based se\n")
    phi_, phi_day, w_day = 0.9, 0.7, 0.5
    report(f"params.synthetic with day-to-day persistence: unit-variance Gaussian x = sqrt(1 - w) (hourly AR(1), "
           f"{phi_}) + sqrt(w) d, d constant within a day and AR(1) across days ({phi_day}), w = {w_day}; 12 years, 11 "
           f"independent zones; b = 0, log s = log 0.05, skew, kurtosis and rho 0, all constant. The influence values are "
           f"then Hermite polynomials of x (z, z^2 - 1, z^3 - 3z, z^4 - 6z^2 + 3; z_i z_j for rho), whose daily-mean "
           f"autocovariances are exact (synthetic_daily_acov), giving the exact tau_int and the exact sd of a cell's "
           f"estimate to first order. Empirical sd: spread of the estimates over all cells (the true values are "
           f"constant), ± its se sd/sqrt(2 cells). Same pipeline and seeds as above.\n")
    sy, _, _ = synthetic(phi_day=phi_day, w_day=w_day, b0=0.0, tau_b=0.0, tau_s=0.0)
    sys_ = daily_sums(sy)
    spar, sacf, stau = acf_se(*sys_, None, args.boot, np.random.default_rng(SEED + 6))
    spar7 = estimate(*sys_, args.boot, np.random.default_rng(SEED + 7))
    acov = synthetic_daily_acov(phi_, phi_day, w_day, kmax=3000)
    row = {"b": 0, "log_s": 1, "skew": 2, "exkurt": 3, "rho": 1}
    true_tau = {p_: 1 + 2 * acov[i, 1:].sum() / acov[i, 0] for p_, i in row.items()}
    report("| parameter | tau_int | se | M | exact |\n|---|---|---|---|---|")
    for p_ in row:
        t_ = stau[(stau.parameter == p_) & (stau.block == "all")].iloc[0]
        report(f"| {p_} | {t_.tau_int:.2f} | {t_.se:.2f} | {int(t_.M)} | {true_tau[p_]:.2f} |")
    report()
    # first-order sd of a cell estimate = sd of the cell mean of its influence value: b ~ mean He1,
    # log_s ~ mean He2 / 2, skew ~ mean He3, exkurt ~ mean He4, rho ~ mean z_i z_j (autocovariance c^2 = He2's / 2)
    scale = {"b": 1, "log_s": 0.25, "skew": 1, "exkurt": 1, "rho": 0.5}
    truth = {"b": 0.0, "log_s": np.log(0.05), "skew": 0.0, "exkurt": 0.0, "rho": 0.0}
    report("rms se of one cell (whole day) against the exact and empirical sd of the estimates\n")
    report("| parameter | cells | days | ACF se | 1-day bootstrap | 7-day bootstrap | exact sd | empirical sd |\n|---|---|---|---|---|---|---|---|")
    syn_rows = []
    for g_ in ("month", "season"):
        for p_ in row:
            x = spar[(spar.grouping == g_) & (spar.block == "all") & (spar.parameter == p_)]
            x7 = spar7[(spar7.grouping == g_) & (spar7.block == "all") & (spar7.parameter == p_)]
            nn_ = x.days.to_numpy()
            r_ex = acov[row[p_]]
            k = np.arange(1, len(r_ex))
            vex = np.array([scale[p_] * r_ex[0] / m * (1 + 2 * np.sum(np.where(k < m, (1 - k / m) * r_ex[1:] / r_ex[0], 0))) for m in nn_])
            emp = np.sqrt(np.mean((x.value - truth[p_]) ** 2)) if p_ != "log_s" else x.value.std(ddof=1)
            syn_rows.append((g_, p_, np.sqrt((x.se**2).mean()), np.sqrt(vex.mean()), emp))
            report(f"| {p_} | {g_}-year ({len(x)}) | {nn_.mean():.0f} | {np.sqrt((x.se**2).mean()):.4f} | {np.sqrt((x.se_iid**2).mean()):.4f} | "
                   f"{np.sqrt((x7.se**2).mean()):.4f} | {np.sqrt(vex.mean()):.4f} | {emp:.4f} ± {emp / np.sqrt(2 * len(x)):.4f} |")
    report()
    report("Empirical sd of log_s is about its mean (E log s_hat is slightly below log s); the others are rms about the "
           "true value.\n")

    report("### Year-to-year variation\n")
    report("params.synthetic: Gaussian AR(1) hourly errors (autocorrelation 0.9), 12 season-years, 11 zones; "
           "per year and zone b ~ N(0.5, 0.3) and log s ~ N(log 0.05, 0.15); skew, kurtosis and rho constant 0. "
           "Month cells, whole day, autocorrelation-based se. 'true' is the realised sd of the drawn values across years. "
           "For the constant parameters tau should be 0; its value is the smallest tau that can be distinguished from 0.\n")
    syn, _, _ = synthetic()
    sds = daily_sums(syn)
    sv = variation(acf_se(*sds, tail_loglik(syn, sds[0]), args.boot, np.random.default_rng(SEED + 1))[0])
    sv = sv[(sv.grouping == "month") & (sv.block == "all")]
    r = np.random.default_rng(1)
    tb, ts = 0.5 + 0.3 * r.standard_normal((12, 11)), 0.15 * r.standard_normal((12, 11))  # the draws in synthetic()
    true = {"b": np.sqrt((tb.var(0, ddof=1)).mean()), "log_s": np.sqrt((ts.var(0, ddof=1)).mean())}
    report("| parameter | tau | true | se (one month) |\n|---|---|---|---|")
    for p in PARAMS:
        x = sv[sv.parameter == p]
        report(f"| {p} | {pooled(x, 'tau2'):.3f} | {true.get(p, 0):.3f} | {x.se.median():.3f} |")
    report()

    report("### Tail weight\n")
    report("params.synthetic with nu = 8 (1/nu = 0.125) in every year and zone, b and log s constant; each "
           "zone-day's errors share one chi-square scale, so heavy hours come in whole days. Per cell: mean of the "
           "estimates, raw sd across years (across seasons for the last row), rms se (autocorrelation-based) and tau (true 0). "
           "Pooled: all years of a season together, per zone (mean and sd over zones, mean se) and over all zones.\n")
    syt, _, _ = synthetic(nu=8.0, tau_b=0.0, tau_s=0.0)
    sd_, sn, spw, sA, sC = daily_sums(syt)
    sL = tail_loglik(syt, sd_)
    tpar, tacf, ttau = acf_se(sd_, sn, spw, sA, sC, sL, args.boot, np.random.default_rng(SEED + 3))
    tv = variation(tpar)
    report("| estimator | cell | mean | raw | se | tau |\n|---|---|---|---|---|---|")
    for g in ["month", "season"]:
        for p in ["inv_nu", "inv_nu_k"]:
            x = tv[(tv.grouping == g) & (tv.block == "all") & (tv.parameter == p)]
            report(f"| {p} | {g}-year | {x['mean'].mean():.3f} | {np.sqrt((x.raw**2).mean()):.3f} | "
                   f"{np.sqrt((x.se**2).mean()):.3f} | {pooled(x, 'tau2'):.3f} |")
    tp = pooled_tail_acf(sd_, sL, tacf, ttau, args.boot, np.random.default_rng(SEED + 4))
    tp = tp[(tp.block == "all") & (tp.period != "year")]
    x, xa = tp[tp.zone != "all"], tp[tp.zone == "all"]
    report(f"| inv_nu | season, pooled over years, per zone | {x.value.mean():.3f} | {x.value.std(ddof=1):.3f} | "
           f"{x.se.mean():.3f} | |")
    report(f"| inv_nu | season, pooled over years and zones | {xa.value.mean():.3f} | {xa.value.std(ddof=1):.3f} | "
           f"{xa.se.mean():.3f} | |")
    report()
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
