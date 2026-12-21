"""How well can a day-ahead operator know the current skew-t shape (tail weight 1/nu and skew g) of the NYISO
load-forecast error from recent data?

Sibling of bias_tracking and spread_tracking: same lag (estimate for day t from data through t-2), test
years (period.TEST_YEARS), rolling origin, targets ((i) day t, (ii) days t..t+29, the primary one here), Delta^2 = MSE - noise
+ 2 Cov(estimate, target noise), noise memory <= 14 days, bootstrap over test years. Differences: the daily
observation, and the noise autocovariance. The daily noise variance is 100-300 times the slow (parameter) variance,
and the bias study's estimate (autocovariance minus a quadratic slow part extrapolated from lags 15-90) is too noisy.
Here the slow part is removed locally: r = y - (centred L-day mean of y), L = 61 (the shortest window with
L >= 4M + 1, so every window covers the 14-day noise memory of both days), and the noise autocovariance gamma(d),
|d| <= 14, solves E r(t) r(t + h) = gamma(h) - (1/L) sum_d gamma(d) - (1/L^2) sum_d |d - h| gamma(d) (local_gamma).
The variation of the parameter within L days is counted as noise (a small downward bias in Delta). L = 121, 241
and the quadratic are reported for robustness.

Daily observation (one-step Newton / M-estimator form). Hourly errors standardised per (series, season-year, 4-h
block) as in families / skew_years (all zones; total = sum of the zones' hourly errors, standardised the
same way). Per series, a reference fit theta_0 = SkewT(mu, sigma, nu, g) by maximum likelihood on all its hours
(zones: fits_families.parquet; total: fitted here). Per-hour influence IF_h = N H^-1 s_h(theta_0) (N hours, H the
observed information, s the closed-form score; skew_years.influence), and for parameter p in (1/nu, g)
  y_d = p_0 + mean over the hours of day d of IF_h,p .
A weighted average of y over any set of days is the one-step Newton update of the SkewT fit from theta_0 on those
hours, so every tracker is a weighted mean of y (linear, with known lag weights) and the bias-tracking noise
machinery applies unchanged. The parameter tracked on day t is theta_t = E y_t (= the day's parameter to first order
about theta_0); target (ii) is its 30-day mean, the one-step fit of the next 30 days. The influence is projected
off mu and sigma (H^-1 of the full 4 x 4), so a small error in the standardisation's mean or sd leaves y unchanged
to first order. y is heavy-tailed (single days with errors of 8-11 sd dominate; for light-tailed zones the influence
of 1/nu grows almost like x^4 up to |x| ~ sqrt(nu)); the year bootstrap carries that into the se.

Estimators (data through t-2):
  all-years      p_0, the fit on all years (uses the future; the best fixed value in hindsight)
  long-run       mean of y over all days from the start of the record through t-2 (expanding window)
  curve          harmonic curve (2 harmonics of day of year) of y over the years before the test year
  season last yr mean of y over the 91 days centred on the target's middle day one year earlier
  trail n        mean of y over days t-n-1..t-2 (n = 90, 180, 365)
  ewma h         exponentially weighted mean through t-2, half-life h days
  curve+ewma h   curve + ewma of y - curve
Lag weights at lags <= 30 (the only ones the noise correction uses): trail and ewma exact; long-run 1/(days to date),
averaged over the test year's days; curve and season last year 0.

Checks: (a) one-step against refit: p_0 + mean y over a season-year against that year's maximum-likelihood fit
(skew_years.parquet). (b) synthetic: hourly SkewT errors with known, slowly drifting 1/nu and g (seasonal + AR(1),
correlated across series), within-day and day-to-day dependence through a Gaussian copula (spread_tracking.
unit_shape), 11 series; not standardised, so the truth is exactly the generating parameter (standardising per
season-year cell shrinks the variation of the observable 1/nu: the parameter of the data is that of the
standardised errors, as in skew_years); reference = the true time-average parameters; recovered Delta^2 (no access
to the truth) against the exact mean (estimate - true parameter)^2, and the year-bootstrap se against the scatter
over N_SYN replicates.

Writes results/<DATASET>_shape_tracking/:
  daily.parquet      date, series, y_inv_nu, y_g (the daily observations)
  delta.parquet      param, noise_method ('local 61' primary; 'local 121', 'local 241', 'quadratic' for a subset of
                     estimators), estimator, target, series (zone, 'zones' = mean over the 11, TOTAL): mse, noise,
                     cov, delta2, delta, se_delta, rbar, rbar_se (half the 16-84% bootstrap range), d2_vs_longrun,
                     d2_vs_longrun_se (paired)
  boot.parquet       param, noise_method, estimator, target, rep (0 = point): zones and total Delta^2, rbar
  noise.parquet      param, noise_method, series, lag, noise autocovariance (point)
  year.parquet       param, estimator, target, series, year, mse, n, noise: per test season-year tracking MSE (primary noise method)
  onestep.parquet    param, zone, year: one-step value, refit, se of the refit
  synthetic.parquet  replicate, seed, param, estimator, target: exact and recovered Delta^2 (zones pooled), its
                     bootstrap se, recovered and exact rbar
  summary.md

Run:  uv run python experiments/shape_tracking.py [--boot 1000] [--syn 30]
"""

import argparse
import time
from pathlib import Path

import functools

import numpy as np
import pandas as pd
import scipy.signal

from experiments.tracking_common import fmt, make_report, year_rows
from experiments import bias_tracking as nbt
from experiments import spread_tracking as nst
from experiments.dataset import HIGHLIGHT, NAME, PARAMS_DIR, TOTAL, ZONES, load_errors
from experiments.families import fit
from experiments.period import YEARS, calendar, fold_index, season_cell, season_year
from experiments.skew_years import influence
from lmpsens.distributions import SkewT, _jf_ab, _jf_from_score, jf_moments

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / f"{NAME}_shape_tracking"
SEED = 20261221
SYN_SEED = 20261222
N_SYN = 30
SYN_BOOT = 100
PARAMS = {"inv_nu": 4, "g": 3}             # column of influence() output
LABEL = {"inv_nu": "1/nu", "g": "g"}
TRAIL = [90, 180, 365]
HALF_LIVES = [30, 60, 90, 180, 365]
L_LOCAL = 61                               # centred window for the local noise estimate (days)
SEASON_HALF = 45                           # season last year: +- 45 days around the target's middle day
TARGETS = nbt.TARGETS
NAMES = ZONES + [TOTAL]
Z = len(ZONES)

lines = []


report = make_report(lines)


fmt = functools.partial(fmt, d=4)


# ---------------------------------------------------------------- data and daily observations

def standardise(w):
    """Hourly errors w (H, S) DataFrame with DatetimeIndex -> standardised per (column, season-year, 4-h block)
    by the cell's mean and sd (ddof 0), as families.standardised. (H, S) array."""
    h = w.index.hour.to_numpy() // 4
    cid = season_cell(w.index)
    g = w.groupby([cid, h])
    return ((w - g.transform("mean")) / g.transform("std", ddof=0)).to_numpy()


def load_hourly(df):
    """Standardised hourly x (H, 12: zones + total) and its timestamps (H,), hours where every zone is present."""
    w = df.pivot(index="t", columns="zone", values="error")[ZONES].dropna()
    w[TOTAL] = w[ZONES].sum(1)
    return standardise(w), w.index


def reference_fits(x):
    """theta_0 per series: zones from fits_families.parquet (same standardisation, all hours), total fitted here."""
    fam = pd.read_parquet(PARAMS_DIR / "fits_families.parquet")
    F = fam[fam.family == "skewt"].set_index("zone")
    refs = [dict(mu=F.loc[z, "mu"], sigma=F.loc[z, "sigma"], nu=F.loc[z, "nu"], g=F.loc[z, "g"]) for z in ZONES]
    par, _ = fit("skewt", x[:, -1])
    return refs + [par]


def daily_obs(x, t, refs, min_hours=nbt.MIN_HOURS):
    """y_d = p_0 + mean_h N psi_h,p per series and parameter on the full calendar. x (H, S), t (H,) timestamps, refs
    list of S parameter dicts. Returns days (T,), {param: (T, S)}."""
    day = t.normalize()
    days = pd.date_range(day.min(), day.max())
    out = {p: np.full((len(days), x.shape[1]), np.nan) for p in PARAMS}
    for s, ref in enumerate(refs):
        IF = len(x) * influence(x[:, s], ref)
        for p, c in PARAMS.items():
            p0 = 1 / ref["nu"] if p == "inv_nu" else ref["g"]
            g = pd.Series(IF[:, c]).groupby(day)
            out[p][:, s] = (p0 + g.mean().where(g.count() >= min_hours)).reindex(days).to_numpy()
    return days, out


# ---------------------------------------------------------------- estimators

def expanding(Y):
    """Mean of y over all days through t-2, and the count of finite days through t-2. (T, S) each."""
    ok = np.isfinite(Y)
    n = np.cumsum(ok, 0).astype(float)
    m = np.cumsum(np.where(ok, Y, 0), 0) / np.where(n > 0, n, np.nan)
    return nbt.lagged(m), nbt.lagged(n)


def season_last_year(days, Y, shift=0):
    """Mean of y over the 91 days centred on (day + shift) one year earlier (at least 70 present). (T, S)."""
    m = pd.DataFrame(Y).rolling(2 * SEASON_HALF + 1, center=True, min_periods=70).mean().to_numpy()
    out = np.full_like(m, np.nan)
    k = 365 - shift
    out[k:] = m[:-k]
    return out


def long_run(days, Y, test_years=nbt.TEST_YEARS):
    """Long-run estimate (expanding mean through t-2) (T, S) and its lag weights (Yn, S, KW + 1): weight 1/(days to
    date) on every lag >= LAG, averaged over the fold's days."""
    year = season_year(days)
    P, n = expanding(Y)
    W = np.zeros((len(test_years), Y.shape[1], nbt.KW + 1))
    for i, y in enumerate(test_years):
        W[i, :, nbt.LAG:] = np.nanmean(1 / n[year == y], 0)[:, None]
    return P, W


def estimators(days, Y, test_years=nbt.TEST_YEARS):
    """name -> target -> (estimate (T, S), lag weights (Yn, S, KW + 1)); plus the per-fold curves."""
    T, S = Y.shape
    Yn = len(test_years)
    year = season_year(days)
    kw = nbt.KW + 1

    def const_w(w):
        return np.broadcast_to(w, (Yn, S, kw)).copy()

    zero_w = const_w(np.zeros(kw))
    est = {"all-years": {tg: (np.broadcast_to(np.nanmean(Y, 0), (T, S)).copy(), zero_w) for tg in TARGETS}}
    est["long-run"] = {tg: long_run(days, Y, test_years) for tg in TARGETS}
    D = nbt.harmonics_doy(days)
    curves = [nbt.fit_curve(D, Y, year < y) for y in test_years]
    cf = {"i": curves, "ii": [nbt.forward(c, min_n=1) for c in curves]}

    def per_fold(f):
        out = np.full((T, S), np.nan)
        for i in range(Yn):
            out[year == test_years[i]] = f(i)[year == test_years[i]]
        return out

    est["curve"] = {tg: (per_fold(lambda i: cf[tg][i]), zero_w) for tg in TARGETS}
    est["season last yr"] = {"i": (season_last_year(days, Y), zero_w),
                             "ii": (season_last_year(days, Y, (nbt.HORIZON - 1) // 2), zero_w)}
    for m in TRAIL:
        est[f"trail {m}"] = {tg: (nbt.trailing(Y, m), const_w(nbt.trail_weights(m))) for tg in TARGETS}
    for h in HALF_LIVES:
        est[f"ewma {h}"] = {tg: (nbt.ewma(Y, h), const_w(nbt.ewma_weights(h))) for tg in TARGETS}
    for h in HALF_LIVES:
        dev = [nbt.ewma(Y - c, h) for c in curves]
        est[f"curve+ewma {h}"] = {tg: (per_fold(lambda i: cf[tg][i] + dev[i]), const_w(nbt.ewma_weights(h)))
                                  for tg in TARGETS}
    return est


def common_days(Y, est, fold):
    """Per target: test-year days where the target and every estimate are finite (T, S)."""
    targ = {"i": Y, "ii": nbt.forward(Y)}
    ok = {}
    for tg in TARGETS:
        o = (fold >= 0)[:, None] & np.isfinite(targ[tg])
        for nm in est:
            o &= np.isfinite(est[nm][tg][0])
        ok[tg] = o
    return targ, ok


def local_sums(days, Y, test_years=nbt.TEST_YEARS, L=L_LOCAL, M=nbt.M_NOISE):
    """Per test year: sums of r_z(t) r_w(t + h), h = -M..M, r = y - (centred L-day mean of y), t in the year, and pair
    counts. Returns G, C (Yn, S, S, 2M + 1)."""
    r = Y - pd.DataFrame(Y).rolling(L, center=True, min_periods=int(0.8 * L)).mean().to_numpy()
    ok = np.isfinite(r)
    r0 = np.where(ok, r, 0)
    year = season_year(days)
    T, S = Y.shape
    G = np.zeros((len(test_years), S, S, 2 * M + 1))
    C = np.zeros_like(G)
    for i, y in enumerate(test_years):
        idx = np.flatnonzero(year == y)
        for h in range(-M, M + 1):
            t = idx[(idx + h >= 0) & (idx + h < T)]
            G[i, :, :, h + M] = r0[t].T @ r0[t + h]
            C[i, :, :, h + M] = ok[t].T.astype(float) @ ok[t + h]
    return G, C


def local_gamma(Gs, Cs, L=L_LOCAL, M=nbt.M_NOISE, K=nbt.SLOW_FIT[1]):
    """Noise autocovariance gamma_zw(d), d = 0..K (zero beyond M), from the lag products of the locally centred y
    (R, S, S, 2M + 1). For noise with memory M and an L-day centred mean (L >= 4M + 1, so every window covers the
    noise memory of both days), E r(t) r(t + h) = gamma(h) - (1/L) sum_d gamma(d) - (1/L^2) sum_d |d - h| gamma(d),
    d, h = -M..M; solved for gamma. The slow part left in r (its variation within L days) is neglected."""
    lag = np.arange(-M, M + 1)
    B = np.eye(2 * M + 1) - 1 / L - np.abs(lag[None, :] - lag[:, None]) / L**2     # B[h, d]
    g = (Gs / Cs) @ np.linalg.inv(B).T
    out = np.zeros(g.shape[:-1] + (K + 1,))
    out[..., :M + 1] = g[..., M:]
    return out


def run(days, Y, n_boot, rng, truth=None, test_years=nbt.TEST_YEARS, noise="local", L=L_LOCAL, est_names=None,
        est=None, reduce=False):
    """Delta^2 (R, S, S) per (estimator, target): MSE - noise + cov with the year bootstrap, as nbt.analyse. noise:
    'local' (local_gamma, window L days) or 'quadratic' (nbt.noise_acov: slow part a quadratic over lags 15-90).
    Also point MSE, noise and cov per series, and the exact Delta^2 against truth (T, S) if given. est: estimators
    (name -> target -> (estimate, weights); default this module's). est_names: keep only these estimators (default
    all). reduce: keep only the diagonal of d2 and exact (R, S), plus 'pooled' (key -> nst.pooled_corr (R,) each),
    for many series."""
    est = estimators(days, Y, test_years) if est is None else est
    if est_names is not None:
        est = {k: v for k, v in est.items() if k in est_names}
    Yn = len(test_years)
    fold = fold_index(days, test_years)
    targ, ok = common_days(Y, est, fold)
    sel = np.vstack([np.ones(Yn), rng.multinomial(Yn, np.full(Yn, 1 / Yn), size=n_boot)]).astype(float)
    if noise == "local":
        G, C = local_sums(days, Y, test_years, L)
        gam_of = lambda sc: local_gamma(np.einsum("ry,yzwh->rzwh", sc, G), np.einsum("ry,yzwh->rzwh", sc, C), L)
    else:
        G, C = nbt.acov_sums(days, Y, test_years)
        gam_of = lambda sc: nbt.noise_acov(np.einsum("ry,yzwh->rzwh", sc, G), np.einsum("ry,yzwh->rzwh", sc, C))[2]
    sums = {}
    for tg in TARGETS:
        for nm in est:
            P, W = est[nm][tg]
            sums[(nm, tg)] = (*nbt.error_sums(np.where(ok[tg], P - targ[tg], np.nan), fold, Yn), W)
    diag = lambda v: np.diagonal(v, axis1=1, axis2=2) if reduce else v
    d2 = {k: [] for k in sums}
    pool = {k: [] for k in sums}
    for c in range(0, len(sel), nst.CHUNK):
        sc = sel[c:c + nst.CHUNK]
        nt = nst.light_noise_terms(gam_of(sc), ("i", "ii"))
        for (nm, tg), (CP, NP, W) in sums.items():
            v = nbt.delta2(sc, CP, NP, W, nt[tg])[0]
            d2[(nm, tg)].append(diag(v))
            if reduce:
                pool[(nm, tg)].append(np.stack(nst.pooled_corr(v)))
    d2 = {k: np.concatenate(v) for k, v in d2.items()}
    pool = {k: tuple(np.concatenate(v, 1)) for k, v in pool.items()} if reduce else None
    gam = gam_of(sel[:1])
    nt = nst.light_noise_terms(gam, ("i", "ii"))
    parts = {}
    for (nm, tg), (CP, NP, W) in sums.items():
        _, mse, noi, cov = nbt.delta2(sel[:1], CP, NP, W, nt[tg])
        parts[(nm, tg)] = (np.diagonal(mse[0]), np.diagonal(noi[0]), np.diagonal(cov[0]))
    nty = nst.light_noise_terms(gam_of(np.eye(Yn)), ("i", "ii"))
    d2y = {k: np.diagonal(nbt.delta2(np.eye(Yn), CP, NP, W, nty[k[1]])[0], axis1=1, axis2=2) for k, (CP, NP, W) in sums.items()}
    exact = nst.light_exact(days, Y, truth, est, sel, test_years=test_years) if truth is not None else None
    if exact is not None and reduce:
        exact = {k: diag(v) for k, v in exact.items()}
    return dict(d2=d2, pooled=pool, sel=sel, gam=gam[0], parts=parts, exact=exact, est=est, ok=ok, fold=fold,
                sums={k: v[:2] for k, v in sums.items()}, d2y=d2y)


# ---------------------------------------------------------------- synthetic check

def synthetic(seed, years=YEARS, S=4, inv_nu0=0.13, amp_nu=0.025, sd_nu=0.03, tau_nu=180.0,
              g0=0.01, sd_g=0.015, tau_g=365.0, r_slow=0.4, w_day=0.4, phi_day=0.5, phi_h=0.9, r_e=0.3,
              std=True):
    """Hourly SkewT(0, 1, nu_t, g_t) errors, standardised per (series, season-year, 4-h block). 1/nu_t = inv_nu0 +
    amp_nu cos(season) + AR(1) (time constant tau_nu, sd sd_nu); g_t = g0 + AR(1) (tau_g, sd_g); slow innovations
    correlated r_slow across series; clipped inside the parameter space. Hours: x = F^-1(Phi(z)), z the unit shape of
    nst.unit_shape (daily common AR(1) part, hourly AR(1), innovations correlated r_e across series).
    Returns days, {param: daily y (T, S)}, {param: truth (T, S)}."""
    rng = np.random.default_rng(seed)
    days = calendar(years)
    T, burn = len(days), 2000

    def ar(tau, sd):
        e = np.sqrt(r_slow) * rng.standard_normal((T + burn, 1)) + np.sqrt(1 - r_slow) * rng.standard_normal((T + burn, S))
        p = np.exp(-1 / tau)
        return scipy.signal.lfilter([np.sqrt(1 - p**2) * sd], [1, -p], e, axis=0)[burn:]

    tt = 2 * np.pi * (days.day_of_year.to_numpy() - 0.5) / 365.25
    inv_nu = np.clip(inv_nu0 + amp_nu * np.cos(tt)[:, None] + ar(tau_nu, sd_nu), 0.03, 0.30)
    g = np.clip(g0 + ar(tau_g, sd_g), -2 * inv_nu + 0.01, 2 * inv_nu - 0.01)
    z = nst.unit_shape(rng, T, S, w_day, phi_day, phi_h, r_e)                 # (24 T, S)
    a, b, _, _ = _jf_ab(np.repeat(1 / inv_nu, 24, 0), np.repeat(g, 24, 0))
    m, s, _, _ = jf_moments(a, b)
    x = (_jf_from_score(z, a, b) - m) / s
    t = pd.DatetimeIndex(np.repeat(days.to_numpy(), 24)) + pd.to_timedelta(np.tile(np.arange(24), T), unit="h")
    xs = standardise(pd.DataFrame(x, index=t)) if std else x
    ref = dict(mu=0.0, sigma=1.0, nu=1 / inv_nu.mean(), g=g.mean())
    _, Y = daily_obs(xs, t, [ref] * S)
    return days, Y, {"inv_nu": inv_nu, "g": g}


def synthetic_check(n_syn, est_names, n_boot=SYN_BOOT):
    """Recovered against exact Delta^2 (zones pooled), rbar, and the year-bootstrap se of the recovered Delta^2,
    n_syn replicates of synthetic(S = 11). DataFrame."""
    rows = []
    for k in range(n_syn):
        days, Y, truth = synthetic(SYN_SEED + k, S=Z, std=False)
        for p in PARAMS:
            r = run(days, Y[p], n_boot, np.random.default_rng([SYN_SEED, k]), truth=truth[p], est_names=est_names)
            for (nm, tg), d2 in r["d2"].items():
                rz, _, rb = nbt.summarise_d2(d2, Z)
                ez, _, eb = nbt.summarise_d2(r["exact"][(nm, tg)], Z)
                rows.append(dict(replicate=k, seed=SYN_SEED + k, param=p, estimator=nm, target=tg, recovered=rz[0],
                                 exact=ez[0], boot_se=np.std(rz[1:], ddof=1), rbar=rb[0], exact_rbar=eb[0]))
        print("synthetic", k, flush=True)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- one-step against refit

def onestep_check(days, Y):
    """p_0 + mean y over each season-year (one-step from the all-years fit) against the year's MLE refit."""
    sy = pd.read_parquet(PARAMS_DIR / "skew_years.parquet")
    sy = sy[sy.grouping == "year"].set_index(["zone", "year"])
    rows = []
    yr = season_year(days)
    for p in PARAMS:
        col, se = ("inv_nu", "se_inv_nu") if p == "inv_nu" else ("g", "se_g")
        for zi, z in enumerate(ZONES):
            for y in np.unique(yr):
                rows.append(dict(param=p, zone=z, year=y, onestep=np.nanmean(Y[p][yr == y, zi]),
                                 refit=sy.loc[(z, y), col], se_refit=sy.loc[(z, y), se]))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- main

def delta_rows(p, r, method):
    """Rows of delta.parquet for one parameter and noise method: per series and zones pooled, both targets."""
    d2 = r["d2"]
    rows, boot = [], []
    for (nm, tg), v in d2.items():
        pz, pn, rb = nbt.summarise_d2(v, Z)
        lz = nbt.summarise_d2(d2[("long-run", tg)], Z)[0]
        ls = np.diagonal(d2[("long-run", tg)], axis1=1, axis2=2)
        mse, noise, cov = r["parts"][(nm, tg)]
        dg = np.diagonal(v, axis1=1, axis2=2)
        base = dict(param=p, noise_method=method, estimator=nm, target=tg)
        for s, nmz in enumerate(NAMES):
            dd = dg[:, s] - ls[:, s]
            rows.append(dict(base, series=nmz, mse=mse[s], noise=noise[s], cov=cov[s], delta2=dg[0, s],
                             delta=np.sqrt(max(dg[0, s], 0)), se_delta=np.std(np.sqrt(np.maximum(dg[1:, s], 0)), ddof=1),
                             rbar=np.nan, rbar_se=np.nan, d2_vs_longrun=dd[0], d2_vs_longrun_se=np.std(dd[1:], ddof=1)))
        dd = pz - lz
        rows.append(dict(base, series="zones", mse=mse[:Z].mean(), noise=noise[:Z].mean(), cov=cov[:Z].mean(),
                         delta2=pz[0], delta=np.sqrt(max(pz[0], 0)), se_delta=np.std(np.sqrt(np.maximum(pz[1:], 0)), ddof=1),
                         rbar=rb[0], rbar_se=nbt.robust_se(rb[1:]), d2_vs_longrun=dd[0],
                         d2_vs_longrun_se=np.std(dd[1:], ddof=1)))
        boot.append(pd.DataFrame(dict(base, rep=np.arange(len(pz)), zones=pz, total=pn, rbar=rb)))
    return rows, boot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--syn", type=int, default=N_SYN)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()

    df = load_errors()
    x, t = load_hourly(df)
    refs = reference_fits(x)
    days, Y = daily_obs(x, t, refs)
    pd.concat([pd.DataFrame(dict(date=days, series=nm, y_inv_nu=Y["inv_nu"][:, s], y_g=Y["g"][:, s]))
               for s, nm in enumerate(NAMES)]).to_parquet(OUT / "daily.parquet")
    print(f"daily observations {time.perf_counter() - t_start:.1f} s", flush=True)

    lead = ["all-years", "long-run", "curve", "trail 365", "ewma 180", "ewma 365", "curve+ewma 365"]
    methods = [("local", L_LOCAL), ("local", 121), ("local", 241), ("quadratic", None)]
    rows, boot, noise_rows, gam0, years = [], [], [], {}, []
    for pi, p in enumerate(PARAMS):
        for mi, (meth, L) in enumerate(methods):
            name = f"local {L}" if meth == "local" else "quadratic"
            r = run(days, Y[p], args.boot, np.random.default_rng([SEED, pi, mi]), noise=meth, L=L or L_LOCAL,
                    est_names=None if mi == 0 else lead)
            rr, bb = delta_rows(p, r, name)
            rows += rr
            boot += bb
            if mi == 0:
                gam0[p] = r["gam"]
                nt0 = nst.light_noise_terms(r["gam"][None], ("i", "ii"))
                years += [year_rows(*r["sums"][(nm, tg)], np.diagonal(nt0[tg][0][0]), NAMES, nbt.TEST_YEARS, r["d2y"][(nm, tg)], param=p, estimator=nm, target=tg)
                          for nm, tg in r["sums"]]
            for s, nmz in enumerate(NAMES):
                noise_rows.append(pd.DataFrame(dict(param=p, noise_method=name, series=nmz, lag=np.arange(nbt.M_NOISE + 1),
                                                    noise=r["gam"][s, s, :nbt.M_NOISE + 1])))
        print(f"{p} done {time.perf_counter() - t_start:.1f} s", flush=True)
    delta = pd.DataFrame(rows)
    delta.to_parquet(OUT / "delta.parquet")
    pd.concat(years).to_parquet(OUT / "year.parquet")
    pd.concat(boot).to_parquet(OUT / "boot.parquet")
    pd.concat(noise_rows).to_parquet(OUT / "noise.parquet")
    ones = onestep_check(days, Y)
    ones.to_parquet(OUT / "onestep.parquet")

    t0 = time.perf_counter()
    syn_names = ["all-years", "long-run", "curve", "trail 90", "ewma 60", "ewma 365"]
    syn = synthetic_check(args.syn, syn_names)
    syn.to_parquet(OUT / "synthetic.parquet")
    t_syn = time.perf_counter() - t0

    steps = pd.read_parquet(PARAMS_DIR / "skew_steps.parquet").set_index(["grouping", "parameter", "unit"])
    step_key = {"inv_nu": "inv_nu_jf", "g": "g"}
    prim = f"local {L_LOCAL}"
    D = delta[(delta.noise_method == prim)]

    def q(p, nm, s, tg="ii", d=D):
        return d[(d.param == p) & (d.estimator == nm) & (d.series == s) & (d.target == tg)].iloc[0]

    # ------------------------------------------------------------ summary
    report("# Tracking the current skew-t shape (1/nu, g) of the NYISO day-ahead load-forecast error")
    report()
    report("Hourly errors (actual - forecast, MW) standardised per (series, season-year, 4-h block) by the cell's mean "
           "and sd, as skew_years (all zones; total = sum of the zones' hourly errors, standardised the same way); "
           f"season-years {YEARS[0]}-{YEARS[-1]}, hours with every zone present; days with < 20 hours missing. Reference theta_0: the SkewT "
           "maximum-likelihood fit of the series on all hours (zones: fits_families.parquet; total fitted here, "
           f"nu = {refs[-1]['nu']:.2f}, g = {refs[-1]['g']:+.4f}). Daily observation y_d = p_0 + mean over the day's "
           "hours of the influence N H^-1 s_h(theta_0) (p = 1/nu or g; mu and sigma projected out): a weighted mean of "
           "y over a set of days is the one-step Newton update of the SkewT fit on those hours. Parameters are "
           f"dimensionless, at fixed mean and sd. Lag 2 (data through t-2), test years {nbt.TEST_YEARS[0]}-{nbt.TEST_YEARS[-1]}, rolling origin, year "
           f"bootstrap ({args.boot} replicates, seeds [{SEED}, param 0/1, noise method 0-3]), as bias_tracking.")
    report()
    report("Targets: (ii) the parameter of days t..t+29 (E of the 30-day mean of y; the one-step 30-day fit), the "
           "primary one, and (i) the parameter of day t. Delta^2 = MSE - noise + 2 Cov(estimate, target noise). Noise: "
           f"autocovariance of y about its centred {L_LOCAL}-day mean at lags <= 14, corrected for the centring "
           "(local_gamma). The slow part is removed locally instead of by the bias study's quadratic over lags 15-90: "
           f"the daily noise variance is 100-300 times the slow variance, and {L_LOCAL} days is the shortest window that "
           "covers the 14-day noise memory on both sides (L >= 57), so the least slow variation is counted as noise. "
           "The robustness table gives the other choices; target (i) depends on them much more than (ii).")
    report()

    report("## One-step observation against refits")
    report()
    report("p_0 + mean of y over a season-year (one-step from the all-years fit) against that year's maximum-"
           f"likelihood refit (skew_years.parquet), all zones x {len(YEARS)} season-years.")
    report()
    report("| parameter | rms (one-step - refit) | rms se of refit | corr(one-step, refit) | sd of refits | mean (one-step - refit) |")
    report("|---|---|---|---|---|---|")
    for p in PARAMS:
        o = ones[ones.param == p]
        dlt = o.onestep - o.refit
        report(f"| {LABEL[p]} | {np.sqrt(np.mean(dlt**2)):.4f} | {np.sqrt(np.mean(o.se_refit**2)):.4f} | "
               f"{np.corrcoef(o.onestep, o.refit)[0, 1]:.3f} | {o.refit.std(ddof=1):.4f} | {dlt.mean():+.4f} |")
    report()

    report("## Noise of the daily observation")
    report()
    report(f"From the locally centred y (window {L_LOCAL} days, test years): noise variance gamma(0), autocorrelations, "
           "tau_int = 1 + 2 sum_(k<=14) r_k, noise variance of the 30-day target, and the excess kurtosis of y "
           f"(median over zones). Zones: mean over the {len(ZONES)}.")
    report()
    report("| parameter | series | gamma(0) | r_1 | r_2 | r_7 | tau_int | 30-day noise var | kurtosis of y |")
    report("|---|---|---|---|---|---|---|---|---|")
    for p in PARAMS:
        g = gam0[p]
        kurt = pd.DataFrame(Y[p]).kurt().to_numpy()
        n30 = nst.light_noise_terms(g[None], ("ii",))["ii"][0][0]
        for lab, idx in (("zones", np.arange(Z)), (TOTAL, np.array([Z]))):
            gz = np.mean([g[s, s, :nbt.M_NOISE + 1] for s in idx], 0)
            rk = gz / gz[0]
            report(f"| {LABEL[p]} | {lab} | {gz[0]:.4f} | {rk[1]:.3f} | {rk[2]:.3f} | {rk[7]:.3f} | "
                   f"{1 + 2 * rk[1:].sum():.2f} | {np.mean(np.diagonal(n30)[idx]):.5f} | {np.median(kurt[idx]):.0f} |")
    report()

    for p in PARAMS:
        d = D[(D.param == p) & (D.target == "ii")]
        d_i = D[(D.param == p) & (D.target == "i")]
        report(f"## Delta for {LABEL[p]}")
        report()
        report(f"Delta ± se ({LABEL[p]} units); best (ii) per column in bold. 'vs long-run': Delta^2 minus the long-run estimator's Delta^2 (zones; "
               "negative = better than the long-run value), paired over the same bootstrap replicates. rbar: between-zone "
               "correlation of the tracking errors (mean off-diagonal / mean diagonal Delta^2 over the all zones; se: half "
               "the 16-84% range of the bootstrap, the ratio being heavy-tailed). MSE, "
               f"noise, cov: zones pooled. all-years is the fit on all {len(YEARS)} season-years (uses the future): its Delta is the sd of "
               "the 30-day parameter about the all-years value, the parameter's own spread on this time scale.")
        report()
        report("| estimator | (ii) zones | (ii) total | (ii) Delta^2 vs long-run | (ii) rbar | (i) zones | (i) total | "
               "(i) Delta^2 vs long-run | (ii) MSE | (ii) noise | (ii) cov |")
        report("|---|---|---|---|---|---|---|---|---|---|---|")
        names = list(d.estimator.unique())
        best = {s: d[(d.series == s) & (d.estimator != "all-years")].sort_values("delta2").estimator.iloc[0]
                for s in ("zones", TOTAL)}
        for nm in names:
            a, b = q(p, nm, "zones"), q(p, nm, TOTAL)
            ca, cb = fmt(a.delta, a.se_delta), fmt(b.delta, b.se_delta)
            ca = f"**{ca}**" if best["zones"] == nm else ca
            cb = f"**{cb}**" if best[TOTAL] == nm else cb
            c, e = q(p, nm, "zones", "i"), q(p, nm, TOTAL, "i")
            report(f"| {nm} | {ca} | {cb} | {a.d2_vs_longrun:+.5f} ± {a.d2_vs_longrun_se:.5f} | "
                   f"{fmt(a.rbar, a.rbar_se, d=2)} | {fmt(c.delta, c.se_delta)} | {fmt(e.delta, e.se_delta)} | "
                   f"{c.d2_vs_longrun:+.5f} ± {c.d2_vs_longrun_se:.5f} | {a.mse:.5f} | {a.noise:.5f} | {a['cov']:.6f} |")
        report()
        b = q(p, best["zones"], "zones")
        bi = d_i[(d_i.series == "zones") & (d_i.estimator != "all-years")].sort_values("delta2").iloc[0]
        lr, ay = q(p, "long-run", "zones"), q(p, "all-years", "zones")
        report(f"**Best tracker (ii, zones): {best['zones']}**, Delta {b.delta:.4f} ± {b.se_delta:.4f} against "
               f"{lr.delta:.4f} for the long-run value: Delta^2 {b.d2_vs_longrun:+.5f} ± {b.d2_vs_longrun_se:.5f} "
               f"({b.d2_vs_longrun / b.d2_vs_longrun_se:+.1f} se). The all-years value (hindsight) has Delta "
               f"{ay.delta:.4f} ({ay.d2_vs_longrun:+.5f} ± {ay.d2_vs_longrun_se:.5f} against the long-run value). "
               f"Target (i): best {bi.estimator}, Delta {bi.delta:.4f} ± {bi.se_delta:.4f} "
               f"({bi.d2_vs_longrun:+.5f} ± {bi.d2_vs_longrun_se:.5f} against the long-run value). Between-zone "
               f"correlation of the errors (ii): {fmt(b.rbar, b.rbar_se, d=2)}.")
        report()
        report("Year-to-year references (skew_steps.parquet, pooled over zones): one-year change sd sigma_D, the sd of "
               "cell values across years sigma_yr, and the se of one cell.")
        report()
        report("| cell | sigma_D ± se | separable from noise | 95% bound | sigma_yr | se of one cell |")
        report("|---|---|---|---|---|---|")
        for grp in ("year", "season"):
            st = steps.loc[(grp, step_key[p], "pooled")]
            report(f"| {grp} | {fmt(st.sigma, st.se)} | {'yes' if st.separable else 'no'} | {st.upper:.4f} | "
                   f"{st.sigma_yr:.4f} | {st.se_cell:.4f} |")
        report()
        report(f"**Delta per zone** (± se), {LABEL[p]}, target ii" + (f"; zones pooled without {HIGHLIGHT} in the last row." if HIGHLIGHT else "."))
        report()
        per = ["all-years", "long-run", "ewma 365"]
        report("| zone | " + " | ".join(per) + " |")
        report("|---|" + "---|" * len(per))
        for s in NAMES:
            report(f"| {s} | " + " | ".join(fmt(q(p, nm, s).delta, q(p, nm, s).se_delta) for nm in per) + " |")
        if HIGHLIGHT:
            ex = [z for z in ZONES if z != HIGHLIGHT]
            report(f"| zones ex {HIGHLIGHT} | " + " | ".join(
                f"{np.sqrt(max(d[(d.estimator == nm) & d.series.isin(ex)].delta2.mean(), 0)):.4f}" for nm in per) + " |")
        report()

    report("## Robustness to the noise estimate")
    report()
    report("Delta (zones / total) by noise method: local centring with windows of 61, 121 and 241 days (a longer window "
           "leaves more slow variation in the 'noise', lowering Delta), and the bias study's quadratic slow part over "
           "lags 15-90. Target ii unless marked.")
    report()
    report("| parameter | noise method | all-years | long-run | ewma 365 | long-run, target i |")
    report("|---|---|---|---|---|---|")
    for p in PARAMS:
        for meth in delta.noise_method.unique():
            dm = delta[delta.noise_method == meth]
            cells = []
            for nm, tg in (("all-years", "ii"), ("long-run", "ii"), ("ewma 365", "ii"), ("long-run", "i")):
                a, b = q(p, nm, "zones", tg, dm), q(p, nm, TOTAL, tg, dm)
                cells.append(f"{fmt(a.delta, a.se_delta)} / {b.delta:.4f}")
            report(f"| {LABEL[p]} | {meth} | " + " | ".join(cells) + " |")
    report()

    report("## Synthetic check")
    report()
    report(f"{args.syn} replicates (seeds {SYN_SEED}..{SYN_SEED + args.syn - 1}), {len(ZONES)} series, season-years {YEARS[0]}-{YEARS[-1]} hourly SkewT(0, 1, "
           "nu_t, g_t): 1/nu_t = 0.13 + 0.025 cos(season) + AR(1) (time constant 180 days, sd 0.03), g_t = 0.01 + AR(1) "
           "(365 days, sd 0.015), slow parts correlated 0.4 across series; Gaussian copula with a daily common AR(1) "
           "part (weight 0.4, phi 0.5) and hourly AR(1) (0.9), innovations correlated 0.3 across series. Not "
           "standardised (so the truth is exactly the generating parameter; standardising per season-year cell, as the "
           "data are, shrinks the variation of the observable 1/nu to about 0.6-0.7 of the generating one). Reference = "
           "the true time-average parameters. Recovered: the noise-corrected Delta^2 (local, "
           f"{L_LOCAL} days; no access to the truth), pooled over series; exact: mean (estimate - true parameter)^2 on "
           f"the same days. Mean over replicates ± se of the mean; boot se: rms of the year-bootstrap se ({SYN_BOOT} "
           "replicates each) against the sd of the recovered Delta^2 over replicates.")
    report()
    report("| parameter | estimator | target | exact Delta | recovered Delta | recovered - exact Delta^2 | sd over replicates | rms boot se | exact rbar | recovered rbar (median) |")
    report("|---|---|---|---|---|---|---|---|---|---|")
    for p in PARAMS:
        for nm in syn_names:
            for tg in TARGETS:
                v = syn[(syn.param == p) & (syn.estimator == nm) & (syn.target == tg)]
                dv = v.recovered - v.exact
                report(f"| {LABEL[p]} | {nm} | {tg} | {np.sqrt(v.exact.mean()):.4f} | "
                       f"{np.sqrt(max(v.recovered.mean(), 0)):.4f} | {dv.mean():+.6f} ± {dv.std(ddof=1) / np.sqrt(len(v)):.6f} | "
                       f"{v.recovered.std(ddof=1):.6f} | {np.sqrt(np.mean(v.boot_se**2)):.6f} | {v.exact_rbar.mean():.3f} | "
                       f"{v.rbar.median():.3f} |")
    report()
    report(f"Run time: {time.perf_counter() - t_start:.0f} s (synthetic check {t_syn:.0f} s).")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
