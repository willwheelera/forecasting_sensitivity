"""How well can a day-ahead operator know the current spread (log s) of the NYISO load-forecast error from recent data?

Sibling of experiments/bias_tracking.py, whose estimators, targets, noise correction and bootstrap it reuses
unchanged (nbt.analyse). Only the daily series differs:
  x_h = error_h (MW) / trailing sd(series, calendar month)       (as in bias_tracking; total = sum of the zones)
  z_h = x_h - beta_hat_t                                 beta_hat: the tracked bias, curve + ewma 30 through day t-2
  y_t = log(mean over the day's hours of z_h^2) / 2      the day's log sd about the bias, in units of the month's sd
s_t: the sd of the errors about the bias, relative to the calendar month's trailing sd (fixed scale). y_t = log s_t + noise,
the noise with a constant negative mean (E log of a mean of squares; absorbed by the curve and by every estimator's
level), so Delta_s = sd of (estimated - true) log s exactly, the relative error of the sd.
The influence value of params, y_t = mean_h (z_h^2 - 1)/2 (= log s to first order), was the first choice. It is
reported as a comparison only: the daily errors are so heavy-tailed (single days with sd 5-10 times the month's)
that its kurtosis is 50-1900 per zone, a few days dominate every MSE, and the Gaussian Kalman fit breaks; the log
version has kurtosis near 0.
The tracked-bias centring is what an operator can do; it adds (beta_hat - beta)^2 / 2 to y. Alternatives, for
comparison: the month-year mean of x (uses the month's future days) and no centring (y = (mean x^2 - 1)/2).
beta_hat for every day (training years too): curve fitted on the years before the day's year (the first season-year: on itself)
plus the ewma (half-life 30 days) of the departures through t-2; equal to bias_tracking's 'curve+ewma 30' on
the test years.

Between-zone correlation of the estimation errors per pair, fits against distance and load (nbt helpers), and
ratios to the forecast-error correlation rho and to rho^2 (for Gaussian errors corr(z_i^2, z_j^2) = rho^2), and to
the hourly size model C and C o C (elementwise square). total consistency: to first order with the correlation of
the errors fixed, d log s_N = sum_z v_z d log s_z, v_z = sum_w Cov_zw / Var_N from the hourly error covariance of the
calendar month, so Delta_N^2 = mean over months of sum_zw v_z v_w Delta_zw.

Synthetic check (synthetic): hourly errors with zero bias and a known slowly varying log s, daily common component
and hourly AR(1); y centred on the true bias 0; truth log s + c, c = E log(mean_h u^2)/2 for the unit shape u
(from a separate long simulation).

Writes results/<DATASET>_spread_tracking/: daily.parquet (x, mean x^2, beta_hat, y and y_infl per series and day), delta.parquet,
boot.parquet, predictions.parquet, noise_acov.parquet, kalman.parquet, kalman_check.parquet, centring.parquet,
pair_corr.parquet, pair_fits.parquet, pair_ratio.parquet, synthetic.parquet, summary.md.

Run:  uv run python experiments/spread_tracking.py [--boot 1000]
"""

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.signal

from experiments.tracking_common import fmt, make_report, year_gamma, year_rows
from experiments import bias_tracking as nbt
from experiments.dataset import NAME, PARAMS_DIR, TOTAL, ZONES, load_errors, season_steps
from experiments.period import YEARS, calendar, fold_index, season_year

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / f"{NAME}_spread_tracking"
SEED = 20261211
SYN_SEED = 20261212
N_SYN = 30
SYN_BOOT = 200
BIAS_HALF_LIFE = 30
TARGETS = nbt.TARGETS
Z = len(ZONES)
PAIRS = [(a, b) for a in range(Z) for b in range(a + 1, Z)]
RHO_HALF_LIVES = [30, 60, 90]
GAP_BOOT = 200                # bootstrap replicates for the many-series parts (memory: chunks of CHUNK)
CHUNK = 25

lines = []


report = make_report(lines)


# ---------------------------------------------------------------- data

def load_hourly(df):
    """Hourly x = error / trailing sd(series, calendar month) (H, S) with hour index, plus days (full calendar), daily mean of
    x (T, S), daily mean of x^2 (T, S), trailing sd per (season-year, month) (C, S), and the month's hourly error covariance
    (12, Z, Z) (MW^2, errors centred within month-year, averaged over ALL years: diagnostics only, not the scale of x), and the daily mean of x_i x_j for the
    zone pairs PAIRS (T, P)."""
    w = df.pivot(index="t", columns="zone", values="error")[ZONES]
    w[TOTAL] = w[ZONES].sum(1, skipna=False)
    g = w.groupby([w.index.year, w.index.month])
    sd_m = nbt.trailing_sd(w)                                                # (C, S) by (season-year, month)
    cen = w[ZONES] - g.transform("mean")[ZONES]
    cov = np.stack([np.cov(cen[cen.index.month == m].dropna().to_numpy().T) for m in range(1, 13)])
    x = w / nbt.sd_at(sd_m, w.index)
    day = x.index.normalize()
    ok = x.groupby(day).count() >= nbt.MIN_HOURS
    days = pd.date_range(day.min(), day.max())
    X = x.groupby(day).mean().where(ok).reindex(days).to_numpy()
    Q = (x**2).groupby(day).mean().where(ok).reindex(days).to_numpy()
    i, j = np.array(PAIRS).T
    xz = x[ZONES].to_numpy()
    P = pd.DataFrame(xz[:, i] * xz[:, j], index=x.index).groupby(day).mean()
    P = P.where(np.broadcast_to(ok[ZONES].all(1).to_numpy()[:, None], P.shape)).reindex(days).to_numpy()
    return days, X, Q, sd_m, cov, P


def tracked_bias(days, X, h=BIAS_HALF_LIFE):
    """beta_hat (T, S) for every day: curve of the years before the day's year (the first year: its own) + ewma of
    the departures through t-2."""
    year = season_year(days)
    D = nbt.harmonics_doy(days)
    out = np.full(X.shape, np.nan)
    for y in np.unique(year):
        mask = year < y if y > year.min() else year == y
        c = nbt.fit_curve(D, X, mask)
        out[year == y] = (c + nbt.ewma(X - c, h))[year == y]
    return out


def month_year_mean(days, X):
    """Mean of x over the day's month-year (T, S)."""
    return pd.DataFrame(X).groupby([days.year, days.month]).transform("mean").to_numpy()


def mean_sq(X, Q, m):
    """mean_h (x_h - m)^2 from daily means of x and x^2, centre m (T, S)."""
    return Q - 2 * m * X + m**2


def obs_log(X, Q, m):
    """Primary daily observation: log(mean_h (x_h - m)^2) / 2, the day's log sd about m (T, S)."""
    return np.log(mean_sq(X, Q, m)) / 2


def obs_infl(X, Q, m):
    """Influence value of log s (params, first order): mean_h ((x_h - m)^2 - 1) / 2 (T, S)."""
    return (mean_sq(X, Q, m) - 1) / 2


def synthetic(seed=SYN_SEED, years=YEARS, S=4, tau=60.0, sd_ls=0.15, r_ls=0.3, amp=0.08,
              w_day=0.4, phi_day=0.5, phi_h=0.9, r_e=0.3):
    """Hourly errors in sd units with zero bias: x_h = s_d u_h, log s_d = amp cos(season) + AR(1) across days (time
    constant tau, sd sd_ls, correlated r_ls across series). u unit variance: sqrt(w_day) c_d + sqrt(1 - w_day) v_h,
    c AR(1) across days (phi_day), v AR(1) across hours (phi_h), both with innovations correlated r_e across series.
    Returns days, daily mean x (T, S), daily mean x^2 (T, S), the true slow part of obs_log, log s + c, and log s."""
    rng = np.random.default_rng(seed)
    days = calendar(years)
    T, burn = len(days), 500

    def cn(n, r):
        return np.sqrt(r) * rng.standard_normal((n, 1)) + np.sqrt(1 - r) * rng.standard_normal((n, S))

    pa = np.exp(-1 / tau)
    a = scipy.signal.lfilter([np.sqrt(1 - pa**2) * sd_ls], [1, -pa], cn(T + burn, r_ls), axis=0)[burn:]
    t = 2 * np.pi * (days.day_of_year.to_numpy() - 0.5) / 365.25
    ls = amp * np.cos(t)[:, None] + a
    u = unit_shape(rng, T, S, w_day, phi_day, phi_h, r_e)
    x = (np.repeat(np.exp(ls), 24, 0) * u).reshape(T, 24, S)
    u_long = unit_shape(np.random.default_rng(seed + 10**6), 20000, 1, w_day, phi_day, phi_h, r_e).reshape(20000, 24)
    c = np.mean(np.log((u_long**2).mean(1))) / 2
    return days, x.mean(1), (x**2).mean(1), ls + c, ls


def unit_shape(rng, T, S, w_day, phi_day, phi_h, r_e, burn=500):
    """Unit-variance hourly shape (24 T, S): sqrt(w_day) c_d + sqrt(1 - w_day) v_h, c AR(1) across days, v AR(1)
    across hours, innovations correlated r_e across series."""
    def cn(n):
        return np.sqrt(r_e) * rng.standard_normal((n, 1)) + np.sqrt(1 - r_e) * rng.standard_normal((n, S))
    c = scipy.signal.lfilter([np.sqrt(1 - phi_day**2)], [1, -phi_day], cn(T + burn), axis=0)[burn:]
    v = scipy.signal.lfilter([np.sqrt(1 - phi_h**2)], [1, -phi_h], cn(24 * T + burn), axis=0)[burn:]
    return np.sqrt(w_day) * np.repeat(c, 24, 0) + np.sqrt(1 - w_day) * v


# ---------------------------------------------------------------- report helpers

def delta_table(r, label):
    """Main Delta table (zones pooled and total, both targets) with MSE and the covariance correction."""
    d = r["delta"]
    piv = d[d.series.isin(["zones", TOTAL])]
    best = {(tg, s): piv[(piv.target == tg) & (piv.series == s)].sort_values("delta2").estimator.iloc[0]
            for tg in TARGETS for s in ("zones", TOTAL)}
    report(f"Delta_s ± se ({label}); best per column in bold. MSE, noise and cov for the zones pooled.\n")
    report("| estimator | (i) zones | (i) total | (ii) zones | (ii) total | (i) MSE | (i) noise | (i) cov | (ii) MSE | (ii) noise | (ii) cov |")
    report("|---|---|---|---|---|---|---|---|---|---|---|")
    for nm in d.estimator.unique():
        cells = []
        for tg in TARGETS:
            for s in ("zones", TOTAL):
                q = piv[(piv.estimator == nm) & (piv.target == tg) & (piv.series == s)].iloc[0]
                c = fmt(q.delta, q.se_delta)
                cells.append(f"**{c}**" if best[(tg, s)] == nm else c)
        mz = {tg: piv[(piv.estimator == nm) & (piv.target == tg) & (piv.series == "zones")].iloc[0] for tg in TARGETS}
        report(f"| {nm} | " + " | ".join(cells) + "".join(f" | {mz[tg].mse:.4f} | {mz[tg].noise:.4f} | {mz[tg]['cov']:.4f}"
                                                         for tg in TARGETS) + " |")
    return piv, best


def paired_diffs(r, piv, best, names_):
    b = r["boot"]
    report("| estimator | (i) zones | (i) total | (ii) zones | (ii) total |")
    report("|---|---|---|---|---|")
    for nm in names_:
        cells = []
        for tg in TARGETS:
            for s in ("zones", TOTAL):
                a = b[(b.estimator == nm) & (b.target == tg)][s].to_numpy()
                c = b[(b.estimator == best[(tg, s)]) & (b.target == tg)][s].to_numpy()
                cells.append(f"{a[0] - c[0]:+.4f} ± {np.std(a[1:] - c[1:], ddof=1):.4f}")
        report(f"| {nm} | " + " | ".join(cells) + " |")


# ---------------------------------------------------------------- between-zone correlation

def rho_step():
    """One-year change sd of rho (season cells, pooled), params step_sizes.parquet; NaN if absent."""
    f = PARAMS_DIR / "step_sizes.parquet"
    return float(season_steps(f).sigma["rho"]) if f.exists() else np.nan


def rho_annual_corr():
    """Between-pair correlation of annual rho departures (departure_corr.parquet, annual_units); NaN if absent."""
    f = PARAMS_DIR / "departure_corr.parquet"
    if not f.exists():
        return np.nan
    d = pd.read_parquet(f)
    return float(d[(d.kind == "annual_units") & (d.parameter == "rho")].estimate.iloc[0])


def sigma_d():
    """One-year change sd of log s, season cells, all hours, pooled over zones, from <dataset>_params/step_sizes.parquet
    (params.py); NaN if that file is absent."""
    f = PARAMS_DIR / "step_sizes.parquet"
    if not f.exists():
        return np.nan
    return float(season_steps(f).sigma["log_s"])


def size_hourly():
    """Hourly forecast-error size model (d0 km, kappa MW): the exponential shape, variant size1 (c(0) = 1), of
    <dataset>_distance/shapes.parquet (distance.py)."""
    f = nbt.hourly_fits()
    return f["d0_size"], f["kappa"]


def pair_section(r, names, cov_m, rec):
    """Per-pair correlation of the estimation errors (target i) for the recommended estimator and kalman, fits
    against distance and load, ratios to rho, rho^2, C and C o C, and the total consistency check."""
    if not all((ROOT / f"{NAME}_distance" / f).exists() for f in ("pairs.parquet", "zone_load.parquet", "shapes.parquet")):
        report("Per-pair correlation section skipped: size-attenuation model fitted for NYISO only "
               "(needs results/<dataset>_distance pairs, zone_load, shapes; distance.py).\n")
        return
    report("Note: the hourly error covariance cov_m used in this section (weights v_z, correlations rho) is fit on all years; "
           "the scale of x is the trailing monthly sd (earlier season-years only).\n")
    pairs = pd.read_parquet(ROOT / f"{NAME}_distance" / "pairs.parquet")
    hourly = pairs[pairs.kind == "hourly"].set_index("pair")
    load = pd.read_parquet(ROOT / f"{NAME}_distance" / "zone_load.parquet").set_index("zone").load_mw
    ij = [(a, b) for a in range(Z) for b in range(a + 1, Z)]
    keys = [f"{ZONES[a]}|{ZONES[b]}" for a, b in ij]
    zi, zj = np.array(ij).T
    km = hourly.loc[keys, "km"].to_numpy()
    li, lj = load.loc[np.array(ZONES)[zi]].to_numpy(), load.loc[np.array(ZONES)[zj]].to_numpy()
    rho = hourly.loc[keys, "corr"].to_numpy()
    d0, kap = size_hourly()
    Cm = np.exp(-km / d0) / np.sqrt((1 + kap / li) * (1 + kap / lj))
    daily = nbt.pair_corr_reps(r["Gam0"][:, :Z, :Z])
    daily_noise = nbt.pair_corr_reps(r["gam"][:, :Z, :Z, 0])
    ests = list(dict.fromkeys([rec, "kalman"]))
    tab = pd.DataFrame(dict(pair=keys, zone_i=np.array(ZONES)[zi], zone_j=np.array(ZONES)[zj], km=km, load_i=li,
                            load_j=lj, rho=rho, rho2=rho**2, C=Cm, CC=Cm**2, daily=daily[0], daily_se=nbt.robust_se(daily[1:]),
                            daily_noise=daily_noise[0], daily_noise_se=nbt.robust_se(daily_noise[1:])))
    d2s = {}
    for nm in ests:
        W, CP, NP = r["errs"][(nm, "i")]
        d2s[nm] = nbt.delta2(r["sel"], CP, NP, W, r["nts"]["i"])[0]
        reps = nbt.pair_corr_reps(d2s[nm][:, :Z, :Z])
        tab[nm], tab[f"{nm} se"] = reps[0], nbt.robust_se(reps[1:])
    tab.to_parquet(OUT / "pair_corr.parquet")

    report("\n## Between-zone correlation of the spread estimation errors (target i)\n")
    report("As for the bias (bias_tracking): per pair corr = Delta_zw / sqrt(Delta_zz Delta_ww), net of the "
           "noise cross-covariances; se half the 16-84% range of the year bootstrap; pairs with se > 0.5 or no "
           "estimate left out of the fits; 1/se^2 weights; jackknife over zones; R^2 weighted, in sample and "
           "leave-one-zone-out. Size model exp(-d/d0) a_i a_j, a_i^2 = 1/(1 + kappa/L_i).\n")
    report(f"Mean over the 55 pairs: " + ", ".join(f"{nm} {np.nanmean(tab[nm]):.3f}" for nm in ests) +
           f"; hourly rho {rho.mean():.3f}, rho^2 {np.mean(rho**2):.3f}; daily y (total) {tab.daily.mean():.3f}, daily y "
           f"noise part {tab.daily_noise.mean():.3f}; pooled rbar ({rec}) {r['delta'].query('series == \"zones\" and target == \"i\" and estimator == @rec').rbar.iloc[0]:.3f}.\n")
    report("| estimator | MHKVL | model | pairs | c0 | d0 (km) | kappa (MW) | R^2 | R^2 LOZO |")
    report("|---|---|---|---|---|---|---|---|---|")
    fits = []
    for nm in ests:
        for mh in ("in", "out"):
            ok = (np.isfinite(tab[nm]) & (tab[f"{nm} se"] < 0.5) & (tab[f"{nm} se"] > 0)).to_numpy()
            if mh == "out":
                ok = ok & ((tab.zone_i != "MHKVL") & (tab.zone_j != "MHKVL")).to_numpy()
            zu = [k for k in range(Z) if mh == "in" or ZONES[k] != "MHKVL"]
            y, w = tab[nm].to_numpy()[ok], 1 / tab[f"{nm} se"].to_numpy()[ok] ** 2
            for md in nbt.DIST_MODELS:
                p, se, r2, r2l, _ = nbt.fit_with_jackknife(md, km[ok], li[ok], lj[ok], y, w, zi[ok], zj[ok], zu)
                fits.append(dict(estimator=nm, mhkvl=mh, model=md, pairs=int(ok.sum()), c0=p[0], c0_se=se[0], d0=p[1],
                                 d0_se=se[1], kappa=p[2], kappa_se=se[2], r2=r2, r2_lozo=r2l))
                c0 = f"{p[0]:.2f} ± {se[0]:.2f}" if md == "c0 exp(-d/d0)" else "1"
                kp = (f"{p[2]:.0f} ± {se[2]:.0f}" if md == "size, kappa free" else
                      (f"{nbt.kappa_hourly():.0f} (fixed)" if md == "size, kappa fixed" else "-"))
                report(f"| {nm} | {mh} | {md} | {int(ok.sum())} | {c0} | {p[1]:.0f} ± {se[1]:.0f} | {kp} | {r2:.2f} | {r2l:.2f} |")
    fits = pd.DataFrame(fits)
    fits.to_parquet(OUT / "pair_fits.parquet")

    report("\n**Ratio to the forecast-error correlation**: y = c x through the origin, weights 1/se_y^2, jackknife se "
           "over zones; chi2/df of the residuals; weighted R^2 of y = c x (1 - SSR/SST about the weighted mean; "
           "negative: worse than a constant); correlation over pairs. x: hourly rho; rho^2; the hourly size model C "
           f"(d0 {d0:.0f} km, kappa {kap:.0f} MW) and C o C; corr of the daily y series (total, and its noise part).\n")
    report("| estimator | x | c ± se | chi2/df | R^2 | corr(y, x) | median ratio | mean x |")
    report("|---|---|---|---|---|---|---|---|")
    rows = []
    for nm in ests:
        ok = (np.isfinite(tab[nm]) & (tab[f"{nm} se"] < 0.5) & (tab[f"{nm} se"] > 0)).to_numpy()
        for xn in ("rho", "rho2", "C", "CC", "daily", "daily_noise"):
            x, y, w = tab[xn].to_numpy()[ok], tab[nm].to_numpy()[ok], 1 / tab[f"{nm} se"].to_numpy()[ok] ** 2
            c = np.sum(w * x * y) / np.sum(w * x**2)
            jk = np.array([np.sum(w[k] * x[k] * y[k]) / np.sum(w[k] * x[k] ** 2)
                           for k in [~((zi[ok] == z) | (zj[ok] == z)) for z in range(Z)]])
            cse = np.sqrt((Z - 1) / Z * np.sum((jk - jk.mean()) ** 2))
            ssr = np.sum(w * (y - c * x) ** 2)
            r2 = 1 - ssr / np.sum(w * (y - np.sum(w * y) / np.sum(w)) ** 2)
            rows.append(dict(estimator=nm, x=xn, c=c, c_se=cse, chi2_df=ssr / (len(y) - 1), r2=r2,
                             corr=np.corrcoef(x, y)[0, 1], median_ratio=np.median(y / x), mean_x=x.mean()))
            report(f"| {nm} | {xn} | {c:.2f} ± {cse:.2f} | {ssr / (len(y) - 1):.2f} | {r2:.2f} | "
                   f"{np.corrcoef(x, y)[0, 1]:.2f} | {np.median(y / x):.2f} | {x.mean():.3f} |")
    pd.DataFrame(rows).to_parquet(OUT / "pair_ratio.parquet")

    # total consistency, first order: v_z = sum_w Cov_zw / Var_N per calendar month
    v = cov_m.sum(2) / cov_m.sum((1, 2))[:, None]                             # (12, Z)
    vw = v[:, :, None] * v[:, None, :]
    report("\n**Consistency: total Delta_s from the all zones.** To first order, with the error correlation fixed, "
           "d log s_N = sum_z v_z d log s_z, v_z = sum_w Cov_zw / Var_N (hourly error covariance of the calendar "
           "month, MW^2); Delta_N^2 = mean over months of sum_zw v_z v_w Delta_z Delta_w corr_zw. corr: measured "
           "per pair (cross Delta^2 directly), fitted models (MHKVL in), the hourly C and C o C (not fitted), 0, 1. "
           f"v_z: mean over months {', '.join(f'{ZONES[k]} {v[:, k].mean():.2f}' for k in range(Z))}.\n")
    hdr = ["measured corr"] + list(nbt.DIST_MODELS) + ["C hourly", "C o C hourly", "corr 0", "corr 1"]
    report("| estimator | total own Delta | " + " | ".join(hdr) + " |")
    report("|---|---|" + "---|" * len(hdr))
    for nm in ests:
        d2r = d2s[nm]
        own = np.sqrt(np.maximum(d2r[:, -1, -1], 0))
        meas = np.sqrt(np.maximum(np.einsum("zw,rzw->r", vw.mean(0), d2r[:, :Z, :Z]), 0))
        dz = np.sqrt(np.maximum(np.diagonal(d2r[0])[:Z], 0))
        out = [fmt(meas[0], np.std(meas[1:], ddof=1))]
        mats = []
        for md in nbt.DIST_MODELS:
            fr = fits[(fits.estimator == nm) & (fits.mhkvl == "in") & (fits.model == md)].iloc[0]
            t = {"c0 exp(-d/d0)": [fr.c0, np.log(fr.d0)], "size, kappa free": [np.log(fr.d0), np.log(fr.kappa)],
                 "size, kappa fixed": [np.log(fr.d0)]}[md]
            mats.append(nbt.DIST_MODELS[md][0](np.array(t), km, li, lj))
        mats += [Cm, Cm**2, np.zeros(len(km)), np.ones(len(km))]
        for cvec in mats:
            C = np.eye(Z)
            C[zi, zj] = C[zj, zi] = cvec
            out.append(f"{np.sqrt(np.mean(np.sum(vw * np.outer(dz, dz) * C, (1, 2)))):.3f}")
        report(f"| {nm} | {fmt(own[0], np.std(own[1:], ddof=1))} | " + " | ".join(out) + " |")
    rr = pd.DataFrame(rows)
    rr = rr[rr.estimator == rec].set_index("x")
    fr_ = fits[(fits.estimator == rec) & (fits.mhkvl == "in")]  # the rows tabulated above for rec, MHKVL included
    r2r = rr.r2
    best = rr.chi2_df.idxmin()
    lo = lambda a, b_: a if rr.loc[a].chi2_df < rr.loc[b_].chi2_df else b_
    report(f"\nReading ({rec}), computed from the tables above: in-sample R^2 of the distance/size fits "
           f"{fr_.r2.min():.2f} to {fr_.r2.max():.2f}, leave-one-zone-out R^2 {fr_.r2_lozo.min():.2f} to "
           f"{fr_.r2_lozo.max():.2f}. Weighted R^2 of y = c x ranges {r2r.min():+.2f} to {r2r.max():+.2f} over x "
           f"({'all positive' if (r2r > 0).all() else 'some negative: worse than a constant for ' + ', '.join(r2r.index[r2r <= 0])}). "
           f"chi2/df (lower is a better fit): rho {rr.loc['rho'].chi2_df:.2f}, rho^2 {rr.loc['rho2'].chi2_df:.2f} "
           f"({lo('rho', 'rho2')} fits better); C {rr.loc['C'].chi2_df:.2f}, C o C {rr.loc['CC'].chi2_df:.2f} "
           f"({lo('C', 'CC')} fits better); lowest overall: {best} ({rr.chi2_df.min():.2f}). "
           "The zones' first-order total is compared with the total's own Delta_s in the consistency table; "
           "any gap there is not attributed to a cause here.\n")



# ---------------------------------------------------------------- many series: correlation tracking and the total gap

def cross_mean(X, P, b, pairs=PAIRS):
    """M_ij = mean_h (x_i - b_i)(x_j - b_j) = P_ij - b_i X_j - b_j X_i + b_i b_j for pairs (T, P), from daily means
    of x (T, S) and x_i x_j (T, P) and centres b (T, S)."""
    i, j = np.array(pairs).T
    return P - b[:, i] * X[:, j] - b[:, j] * X[:, i] + b[:, i] * b[:, j]


def fisher_obs(X, Q, P, b, pairs=PAIRS):
    """Daily Fisher z of the correlation of hourly z = x - beta_hat between pairs (T, P): r = M_ij / sqrt(M_ii M_jj)
    (cross_mean, mean_sq)."""
    i, j = np.array(pairs).T
    S = int(np.max(pairs)) + 1
    Mii = mean_sq(X[:, :S], Q[:, :S], b[:, :S])
    r = cross_mean(X, P, b, pairs) / np.sqrt(Mii[:, i] * Mii[:, j])
    return np.arctanh(np.clip(r, -0.999, 0.999))


def simple_estimators(days, Y, halves, curve=True, test_years=nbt.TEST_YEARS):
    """ewma h and (curve=True) curve + ewma h of each column of Y (T, S), both targets.
    Returns name -> target -> (estimate (T, S), lag weights (Yn, S, KW + 1))."""
    T, S = Y.shape
    Yn = len(test_years)
    year = season_year(days)
    est = {}
    if curve:
        D = nbt.harmonics_doy(days)
        curves = [nbt.fit_curve(D, Y, year < y) for y in test_years]
    for h in halves:
        W = np.broadcast_to(nbt.ewma_weights(h), (Yn, S, nbt.KW + 1)).copy()
        P = nbt.ewma(Y, h)
        est[f"ewma {h}"] = {"i": (P, W), "ii": (P, W)}
        if curve:
            out = {"i": np.full((T, S), np.nan), "ii": np.full((T, S), np.nan)}
            for k, y in enumerate(test_years):
                m = year == y
                dev = nbt.ewma(Y - curves[k], h)[m]
                out["i"][m] = curves[k][m] + dev
                out["ii"][m] = nbt.forward(curves[k], min_n=1)[m] + dev
            est[f"curve+ewma {h}"] = {tg: (out[tg], W) for tg in out}
    return est


def light_noise_terms(gam, targets):
    """As nbt.noise_terms, without the (30 x) stacked copy: the 30-day mean of gamma(k + j) by cumulative sums."""
    out = {}
    if "i" in targets:
        out["i"] = (gam[..., 0], gam[..., :nbt.KW + 1])
    if "ii" in targets:
        H = nbt.HORIZON
        lags = np.arange(1, H)
        n30 = (H * gam[..., 0] + np.sum((H - lags) * (gam[..., 1:H] + gam.swapaxes(1, 2)[..., 1:H]), -1)) / H**2
        pad = np.concatenate([np.zeros(gam.shape[:-1] + (1,)), gam, np.zeros(gam.shape[:-1] + (nbt.KW + H,))], -1)
        cs = np.cumsum(pad, -1)
        k = np.arange(nbt.KW + 1)
        out["ii"] = (n30, (cs[..., k + H] - cs[..., k]) / H)
    return out


def light_delta(days, Y, est, n_boot, rng, targets=("i", "ii"), test_years=nbt.TEST_YEARS, sel=None, yearly=None):
    """Delta^2 matrices (R, S, S) per (estimator, target) for many series, as nbt.analyse (same noise correction and
    year bootstrap) but with the replicates processed in chunks. Days: test years where the target and every
    estimate are finite, per series. Returns dict (name, target) -> Delta^2 (R, S, S), the selection (R, Yn), and the
    point noise autocovariance gamma (S, S, K + 1). yearly: dict that receives (name, target) -> (CP, NP, noise (S,)) of
    the point estimate (tracking_common.year_rows)."""
    Yn = len(test_years)
    fold = fold_index(days, test_years)
    targ = {"i": Y, "ii": nbt.forward(Y)}
    G, C = nbt.acov_sums(days, Y, test_years)
    if sel is None:
        sel = np.vstack([np.ones(Yn), rng.multinomial(Yn, np.full(Yn, 1 / Yn), size=n_boot)]).astype(float)
    sums = {}
    for tg in targets:
        ok = (fold >= 0)[:, None] & np.isfinite(targ[tg])
        for nm in est:
            ok &= np.isfinite(est[nm][tg][0])
        for nm in est:
            P, W = est[nm][tg]
            sums[(nm, tg)] = (*nbt.error_sums(np.where(ok, P - targ[tg], np.nan), fold, Yn), W)
    out = {k: [] for k in sums}
    gam0 = None
    for c in range(0, len(sel), CHUNK):
        sc = sel[c:c + CHUNK]
        _, _, gam = nbt.noise_acov(np.einsum("ry,yzwh->rzwh", sc, G), np.einsum("ry,yzwh->rzwh", sc, C))
        if gam0 is None:
            gam0 = gam[0]
        nt = light_noise_terms(gam, targets)
        if yearly is not None and c == 0:
            nty = light_noise_terms(year_gamma((G, C)), targets)
        for (nm, tg), (CP, NP, W) in sums.items():
            out[(nm, tg)].append(nbt.delta2(sc, CP, NP, W, nt[tg])[0])
            if yearly is not None and c == 0:
                yearly[(nm, tg)] = (CP, NP, np.diagonal(nt[tg][0][0]),
                                    np.diagonal(nbt.delta2(np.eye(Yn), CP, NP, W, nty[tg])[0], axis1=1, axis2=2))
    return {k: np.concatenate(v) for k, v in out.items()}, sel, gam0


def pooled_corr(d2):
    """(R, S, S) -> pooled Delta^2 (mean diagonal) and rbar (mean off-diagonal / mean diagonal), each (R,)."""
    S = d2.shape[1]
    dg = np.diagonal(d2, axis1=1, axis2=2).mean(1)
    i, j = np.triu_indices(S, 1)
    return dg, d2[:, i, j].mean(1) / dg


def rho_lookup(w_day=0.4, phi_day=0.5, phi_h=0.9, n_days=20000, seed=SYN_SEED + 2):
    """E[Fisher z of the daily correlation | rho] on a grid of rho, for two series sqrt(rho) f + sqrt(1 - rho) e
    with f, e independent unit shapes (unit_shape), centred on the true mean 0. Returns (grid, values)."""
    rng = np.random.default_rng(seed)
    grid = np.linspace(0, 0.95, 39)
    f = unit_shape(rng, n_days, 1, w_day, phi_day, phi_h, 0.0)[:, 0]
    e = unit_shape(rng, n_days, 2, w_day, phi_day, phi_h, 0.0)
    vals = []
    for rho in grid:
        a = np.sqrt(rho) * f + np.sqrt(1 - rho) * e[:, 0]
        b = np.sqrt(rho) * f + np.sqrt(1 - rho) * e[:, 1]
        a, b = a.reshape(n_days, 24), b.reshape(n_days, 24)
        r = (a * b).mean(1) / np.sqrt((a**2).mean(1) * (b**2).mean(1))
        vals.append(np.mean(np.arctanh(np.clip(r, -0.999, 0.999))))
    return grid, np.array(vals)


def synthetic_rho(seed, lookup, years=YEARS, S=4, tau=60.0, sd_l=0.12, l0=0.55,
                  w_day=0.4, phi_day=0.5, phi_h=0.9, bias=None):
    """Hourly unit-variance errors with a slowly varying correlation: u_i = l_i f + sqrt(1 - l_i^2) e_i, loadings
    l_i = l0 + AR(1) (time constant tau, sd sd_l), clipped to [0.05, 0.95]; f, e_i independent unit shapes. rho_ij =
    l_i l_j. Returns days, daily Fisher z of the pairs (T, P), and the truth E[obs | rho_t] from the lookup (T, P).
    bias: None (hours centred on the true mean 0), or dict(mean, amp, tau, sd) for a slow daily bias b_i(t) = mean +
    amp cos(season) + AR(1) (time constant tau days, sd sd) added to every hour, drawn after everything else (same
    stream otherwise); the hours are then centred on tracked_bias of the daily means (through t-2), as the real data."""
    rng = np.random.default_rng(seed)
    days = calendar(years)
    T = len(days)
    pa = np.exp(-1 / tau)
    l = l0 + scipy.signal.lfilter([np.sqrt(1 - pa**2) * sd_l], [1, -pa], rng.standard_normal((T + 500, S)), axis=0)[500:]
    l = np.clip(l, 0.05, 0.95)
    f = unit_shape(rng, T, 1, w_day, phi_day, phi_h, 0.0)
    e = unit_shape(rng, T, S, w_day, phi_day, phi_h, 0.0)
    lh = np.repeat(l, 24, 0)
    u = (lh * f + np.sqrt(1 - lh**2) * e).reshape(T, 24, S)
    pr = [(a, b) for a in range(S) for b in range(a + 1, S)]
    i, j = np.array(pr).T
    if bias is None:
        r = (u[:, :, i] * u[:, :, j]).mean(1) / np.sqrt((u[:, :, i] ** 2).mean(1) * (u[:, :, j] ** 2).mean(1))
        obs = np.arctanh(np.clip(r, -0.999, 0.999))
    else:
        pb = np.exp(-1 / bias["tau"])
        a = scipy.signal.lfilter([np.sqrt(1 - pb**2) * bias["sd"]], [1, -pb], rng.standard_normal((T + 500, S)),
                                 axis=0)[500:]
        tt = 2 * np.pi * (days.day_of_year.to_numpy() - 0.5) / 365.25
        x = u + (bias["mean"] + bias["amp"] * np.cos(tt)[:, None] + a)[:, None, :]
        X, Q, P = x.mean(1), (x**2).mean(1), (x[:, :, i] * x[:, :, j]).mean(1)
        obs = fisher_obs(X, Q, P, tracked_bias(days, X), pr)
    truth = np.interp(l[:, i] * l[:, j], *lookup)
    return days, obs, truth


def light_exact(days, Y, truth, est, sel, targets=("i", "ii"), test_years=nbt.TEST_YEARS):
    """Exact Delta^2 against a known truth (synthetic), same days as light_delta: (name, target) -> (R, S, S)."""
    Yn = len(test_years)
    fold = fold_index(days, test_years)
    targ = {"i": Y, "ii": nbt.forward(Y)}
    tru = {"i": truth, "ii": nbt.forward(truth)}
    out = {}
    for tg in targets:
        ok = (fold >= 0)[:, None] & np.isfinite(targ[tg])
        for nm in est:
            ok &= np.isfinite(est[nm][tg][0])
        for nm in est:
            CP, NP = nbt.error_sums(np.where(ok, est[nm][tg][0] - tru[tg], np.nan), fold, Yn)
            out[(nm, tg)] = np.einsum("ry,yzw->rzw", sel, CP) / np.einsum("ry,yzw->rzw", sel, NP)
    return out


def loo_years(days, Y, errs, items, test_years=nbt.TEST_YEARS):
    """Delta^2 (S,) with each test year left out, for (estimator, target) items, from nbt.analyse's per-year sums.
    Returns dict item -> (Yn, S) (row k: year k left out)."""
    Yn = len(test_years)
    G, C = nbt.acov_sums(days, Y, test_years)
    sel = 1 - np.eye(Yn)
    _, _, gam = nbt.noise_acov(np.einsum("ry,yzwh->rzwh", sel, G), np.einsum("ry,yzwh->rzwh", sel, C))
    nt = light_noise_terms(gam, ("i", "ii"))
    out = {}
    for nm, tg in items:
        W, CP, NP = errs[(nm, tg)]
        out[(nm, tg)] = np.diagonal(nbt.delta2(sel, CP, NP, W, nt[tg])[0], axis1=1, axis2=2)
    return out


def gap_sections(days, X, Q, Pp, bh, Ylog, sd_m, cov_m, names, r, rec):
    """Correlation tracking (synthetic check, NYISO pairs), the total spread gap (linearised and direct), and Delta
    with each test year left out."""
    rng = np.random.default_rng(SEED + 5)
    report("Note: the scale of x is the trailing monthly sd (earlier season-years only); the diagnostics here that use the "
           "hourly error covariance cov_m (gap weights, noise-correction composite) use all years.\n")
    i, j = np.array(PAIRS).T
    rho_m = cov_m / np.sqrt(np.einsum("mii,mjj->mij", cov_m, cov_m))       # (12, Z, Z)
    rho_p = rho_m[:, i, j]                                                  # (12, P)
    keys = [f"{ZONES[a]}|{ZONES[b]}" for a, b in PAIRS]

    # ---- synthetic check of the correlation tracking
    lookup = rho_lookup()
    syn = []
    for k in range(20):
        sd_, obs, truth = synthetic_rho(SYN_SEED + 100 + k, lookup)
        est = simple_estimators(sd_, obs, RHO_HALF_LIVES)
        d2, sel, _ = light_delta(sd_, obs, est, 50, np.random.default_rng(k))
        ex = light_exact(sd_, obs, truth, est, sel)
        for key in d2:
            a, ra = pooled_corr(d2[key])
            b, rb = pooled_corr(ex[key])
            syn.append(dict(seed=k, estimator=key[0], target=key[1], recovered=a[0], exact=b[0], diff=a[0] - b[0],
                            boot_se=np.std(np.sqrt(np.maximum(a[1:], 0)), ddof=1), rbar=ra[0], exact_rbar=rb[0]))
    syn = pd.DataFrame(syn)
    syn.to_parquet(OUT / "rho_synthetic.parquet")

    # ---- NYISO: daily Fisher z of the 55 pairs
    Yr = fisher_obs(X, Q, Pp, bh)
    est_r = simple_estimators(days, Yr, RHO_HALF_LIVES)
    yearly_r = {}
    d2r, sel_r, gam_r = light_delta(days, Yr, est_r, GAP_BOOT, rng, yearly=yearly_r)
    pd.concat([year_rows(CP, NP, nz, keys, nbt.TEST_YEARS, dy, estimator=nm, target=tg)
               for (nm, tg), (CP, NP, nz, dy) in yearly_r.items()]).to_parquet(OUT / "rho_year.parquet")
    rows = []
    a1 = (1 - rho_p**2).mean(0)                                              # (P,) dz -> drho
    for (nm, tg), d2 in d2r.items():
        dz, rb = pooled_corr(d2)
        drho = np.einsum("p,rp->r", a1**2, np.diagonal(d2, axis1=1, axis2=2)) / len(a1)
        rows.append(dict(estimator=nm, target=tg, delta_z=np.sqrt(max(dz[0], 0)),
                         se_z=np.std(np.sqrt(np.maximum(dz[1:], 0)), ddof=1), delta_rho=np.sqrt(max(drho[0], 0)),
                         se_rho=np.std(np.sqrt(np.maximum(drho[1:], 0)), ddof=1), rbar=rb[0],
                         rbar_se=nbt.robust_se(rb[1:, None])[0]))
    rd = pd.DataFrame(rows)
    rd.to_parquet(OUT / "rho_delta.parquet")
    best_r = rd[rd.target == "i"].sort_values("delta_z").estimator.iloc[0]
    dg = np.diagonal(d2r[(best_r, "i")][0])
    pd.DataFrame(dict(pair=keys, rho_hourly=rho_p.mean(0), delta_z=np.sqrt(np.maximum(dg, 0)),
                      delta_rho=np.sqrt(np.maximum(dg, 0)) * a1)).to_parquet(OUT / "rho_delta_pairs.parquet")

    report("\n## Tracking the between-zone correlation\n")
    report("Daily observation per zone pair: Fisher z of the day's correlation of the hourly z = x - beta_hat (tracked "
           "bias, as for the spread), r = mean_h z_i z_j / sqrt(mean_h z_i^2 mean_h z_j^2). Estimators ewma and curve + "
           f"ewma (half-lives {RHO_HALF_LIVES}), same targets, test years, lag, noise correction and year bootstrap "
           f"({GAP_BOOT} replicates, seed {SEED + 5}). Delta_z: pooled over the 55 pairs (mean Delta^2, then sqrt), Fisher "
           "units; Delta_rho: in correlation units, each pair's Delta_z times (1 - rho^2) with rho the pair's hourly "
           "correlation (mean over calendar months). rbar: mean between-pair correlation of the tracking errors (mean "
           "off-diagonal / mean diagonal Delta^2; se half the 16-84% range). References: one-year change sd of rho "
           f"{rho_step():.3f} (season cells, params); between-pair correlation of annual departures "
           f"{rho_annual_corr():.2f}.\n")
    report(f"Mean daily Fisher z over pairs and test days {np.nanmean(Yr[np.isin(season_year(days), nbt.TEST_YEARS)]):.3f} "
           f"(tanh: {np.tanh(np.nanmean(Yr[np.isin(season_year(days), nbt.TEST_YEARS)])):.3f}); mean hourly rho over pairs "
           f"{rho_p.mean():.3f}. Noise variance of the daily Fisher z (pairs pooled) {np.mean(np.diagonal(gam_r[..., 0])):.3f}.\n")
    report("| estimator | target | Delta_z ± se | Delta_rho ± se | rbar ± se |")
    report("|---|---|---|---|---|")
    for _, q in rd.iterrows():
        report(f"| {q.estimator} | {q.target} | {fmt(q.delta_z, q.se_z)} | {fmt(q.delta_rho, q.se_rho)} | {fmt(q.rbar, q.rbar_se)} |")
    g = syn.groupby(["target", "estimator"], sort=False)
    sm = g.agg(ex=("exact", "mean"), rc=("recovered", "mean"), dd=("diff", "mean"), dds=("diff", "std"),
               er=("exact_rbar", "mean"), rr=("rbar", "mean"))
    sm["z"] = sm.dd / (sm.dds / np.sqrt(syn.seed.nunique()))
    report(f"\n**Synthetic check** ({syn.seed.nunique()} realisations, seeds {SYN_SEED + 100}..): 4 series, hourly "
           "u_i = l_i f + sqrt(1 - l_i^2) e_i, loadings 0.55 + AR(1) (time constant 60 days, sd 0.12), so rho_ij = "
           "l_i l_j varies slowly; f, e the unit shapes of the spread check. Truth: E[daily Fisher z | rho] from a "
           "20000-day lookup on a grid of rho (the daily Fisher z is biased for atanh rho). Pooled over the 6 pairs; "
           "recovered - exact ± se over realisations.\n")
    report("| estimator | target | exact Delta_z | recovered Delta_z | recovered - exact Delta^2 | z | exact rbar | recovered rbar |")
    report("|---|---|---|---|---|---|---|---|")
    for (tg, nm), q in sm.iterrows():
        report(f"| {nm} | {tg} | {np.sqrt(q.ex):.3f} | {np.sqrt(max(q.rc, 0)):.3f} | {q.dd:+.5f} ± "
               f"{q.dds / np.sqrt(syn.seed.nunique()):.5f} | {q.z:+.1f} | {q.er:.3f} | {q.rr:.3f} |")

    # ---- the total gap, linearised: joint tracking errors of 11 spreads, 55 pair Fisher z, and the total spread
    hs = int(rec.split()[-1]) if rec.startswith("ewma") else 60
    J = np.concatenate([Ylog[:, :Z], Yr, Ylog[:, -1:]], 1)                    # (T, 67)
    es = simple_estimators(days, Ylog, [hs], curve=False)[f"ewma {hs}"]
    er = est_r[best_r]
    mixed = {"mixed": {tg: (np.concatenate([es[tg][0][:, :Z], er[tg][0], es[tg][0][:, -1:]], 1),
                            np.concatenate([es[tg][1][:, :Z], er[tg][1], es[tg][1][:, -1:]], 1)) for tg in ("i",)}}
    d2j, sel_j, _ = light_delta(days, J, mixed, GAP_BOOT, np.random.default_rng(SEED + 6), targets=("i",))
    Sig = d2j[("mixed", "i")]                                                # (R, 67, 67)
    sdz = np.sqrt(np.einsum("mii->mi", cov_m))                               # (12, Z) MW
    varT = cov_m.sum((1, 2))
    w = cov_m.sum(2) / varT[:, None]                                         # (12, Z)
    u = sdz[:, i] * sdz[:, j] / varT[:, None] * (1 - rho_p**2)               # (12, P), per unit Fisher z
    A = np.concatenate([w, u, np.zeros((12, 1))], 1)                         # (12, 67)
    sp, rp = slice(0, Z), slice(Z, Z + len(PAIRS))
    parts = {
        "spread": np.einsum("ma,rab,mb->r", A[:, sp], Sig[:, sp, sp], A[:, sp]) / 12,
        "rho": np.einsum("ma,rab,mb->r", A[:, rp], Sig[:, rp, rp], A[:, rp]) / 12,
        "cross": 2 * np.einsum("ma,rab,mb->r", A[:, sp], Sig[:, sp, rp], A[:, rp]) / 12,
    }
    total = parts["spread"] + parts["rho"] + parts["cross"]
    own = Sig[:, -1, -1]
    gaprow = dict(own=own, implied=total, **parts)
    pd.DataFrame({k: v for k, v in gaprow.items()}).assign(rep=np.arange(len(own))).to_parquet(OUT / "gap_linear.parquet")

    # ---- the total gap, direct: implied total log sd from the tracked spreads and correlations each day
    year = season_year(days)
    mo = days.month.to_numpy() - 1
    sdm = nbt.sd_at(sd_m, days)                                              # (T, S) MW
    lh = es["i"][0][:, :Z]
    rh = np.tanh(er["i"][0])
    sdd = sdm[:, :Z] * np.exp(lh)                                        # (T, Z)
    var_hat = (sdd**2).sum(1) + 2 * np.sum(sdd[:, i] * sdd[:, j] * rh, 1)
    L = 0.5 * np.log(var_hat) - np.log(sdm[:, -1])
    yT = Ylog[:, -1]
    Lc = np.full(len(days), np.nan)
    for y in nbt.TEST_YEARS:
        tr = (year >= YEARS[1]) & (year < y) & np.isfinite(L) & np.isfinite(yT)
        Lc[year == y] = L[year == y] - np.mean(L[tr] - yT[tr])
    # noise correction through the linear composite of the daily inputs (same weights as the linearisation)
    cs = np.einsum("ti,ti->t", Ylog[:, :Z], w[mo])
    cr = np.einsum("tp,tp->t", Yr, u[mo])
    comp = np.stack([cs, cr, yT], 1)
    fold = fold_index(days, nbt.TEST_YEARS)
    ok = (fold >= 0) & np.isfinite(Lc) & np.isfinite(yT)
    E = np.where(ok, Lc - yT, np.nan)[:, None]
    CP, NP = nbt.error_sums(E, fold, len(nbt.TEST_YEARS))
    Gc, Cc = nbt.acov_sums(days, comp)
    wsk = nbt.ewma_weights(hs)
    wrk = er["i"][1][0, 0]                                                   # the correlation estimator's lag weights
    dd = []
    for c in range(0, len(sel_j), CHUNK):
        sc = sel_j[c:c + CHUNK]
        _, _, gc = nbt.noise_acov(np.einsum("ry,yzwh->rzwh", sc, Gc), np.einsum("ry,yzwh->rzwh", sc, Cc))
        mse = np.einsum("ry,y->r", sc, CP[:, 0, 0]) / np.einsum("ry,y->r", sc, NP[:, 0, 0])
        cov = 2 * (np.einsum("k,rk->r", wsk[:nbt.KW + 1], gc[:, 0, 2, :nbt.KW + 1])
                   + np.einsum("k,rk->r", wrk, gc[:, 1, 2, :nbt.KW + 1]))
        dd.append(mse - gc[:, 2, 2, 0] + cov)
    direct = np.concatenate(dd)
    pd.DataFrame(dict(rep=np.arange(len(direct)), direct=direct)).to_parquet(OUT / "gap_direct.parquet")

    def sq(v):
        x = np.sqrt(np.maximum(v, 0))
        return fmt(x[0], np.std(x[1:], ddof=1))

    report("\n## Closing the total spread gap\n")
    report(f"Linearised: d log sd_T = sum_i w_i d log s_i + sum_(i<j) (sd_i sd_j / sd_T^2) d rho_ij, w_i = sum_j Cov_ij / "
           f"Var_T (hourly error covariance of the calendar month), d rho = (1 - rho^2) d z. Delta_T^2 = mean over "
           f"months of a' Sigma a, Sigma the joint covariance of the tracking errors (net of noise, target i) of the 11 "
           f"spreads (ewma {hs}), the 55 Fisher z ({best_r}) and the total spread (ewma {hs}), from one bootstrap "
           f"({GAP_BOOT} replicates, seed {SEED + 6}). Parts: spreads only (a' Sigma_ss a), correlations only, and "
           "twice the spread-correlation cross term.\n")
    report("| quantity | Delta (sqrt of Delta^2) ± se | Delta^2 |")
    report("|---|---|---|")
    report(f"| total own (measured) | {sq(own)} | {own[0]:.5f} |")
    report(f"| implied, total | {sq(total)} | {total[0]:.5f} |")
    for k, v in parts.items():
        report(f"| part: {k} | {sq(v)} | {v[0]:+.5f} |")
    report(f"| direct: implied total log sd from the tracked s_i and rho_ij | {sq(direct)} | {direct[0]:.5f} |")
    gap_d = np.sqrt(np.maximum(own, 0)) - np.sqrt(np.maximum(total, 0))
    gap_dd = np.sqrt(np.maximum(own, 0)) - np.sqrt(np.maximum(direct, 0))
    report(f"\nOwn minus linearised implied Delta: {fmt(gap_d[0], np.std(gap_d[1:], ddof=1))}; own minus direct: "
           f"{fmt(gap_dd[0], np.std(gap_dd[1:], ddof=1))} (the direct estimate's replicates use the same year draws). "
           "Direct: each day sd_T,hat^2 = sum_ij sd_i sd_j s_i,hat s_j,hat rho_ij,hat (sd_i the month's sd, MW; "
           "s_hat = exp of the tracked log s; rho_hat = tanh of the tracked Fisher z), minus log of the total month sd; "
           "its constant offset to the total observation (both observations have Jensen offsets) is removed with the "
           "mean over the training years (the second season-year to the year before), as an operator would; noise correction through "
           "the linear composites of the inputs.\n")

    # ---- each test year left out
    rb = nbt.analyse(days, X, names, Z, 1, np.random.default_rng(SEED))
    items_b = [("curve+ewma 30", "i"), ("curve+ewma 30", "ii")]
    items_s = [(rec, "i"), (rec, "ii")]
    lb = loo_years(days, X, rb["errs"], items_b)
    ls = loo_years(days, Ylog, r["errs"], items_s)
    full = {}
    one = np.ones((1, len(nbt.TEST_YEARS)))
    for items, rr_, Ys in ((items_b, rb, X), (items_s, r, Ylog)):
        G_, C_ = nbt.acov_sums(days, Ys)
        nt = light_noise_terms(nbt.noise_acov(G_.sum(0)[None], C_.sum(0)[None])[2], ("i", "ii"))
        for nm, tg in items:
            W, CP, NP = rr_["errs"][(nm, tg)]
            full[(nm, tg)] = np.diagonal(nbt.delta2(one, CP, NP, W, nt[tg])[0][0])
    cols = [("bias", it) for it in items_b] + [("spread", it) for it in items_s]
    loo = {**{("bias", k): v for k, v in lb.items()}, **{("spread", k): v for k, v in ls.items()}}
    rows = []
    report("\n## Delta with each test year left out\n")
    report("Recommended estimators: bias curve+ewma 30 (bias_tracking), spread " + rec + ". Delta zones pooled / "
           "total, with the noise autocovariance re-estimated without the year. Last rows: all years, and the jackknife se "
           "over years.\n")
    report("| left out | " + " | ".join(f"{p} {nm} ({tg})" for p, (nm, tg) in cols) + " |")
    report("|---|" + "---|" * len(cols))

    def cell(v):
        return f"{np.sqrt(max(v[:Z].mean(), 0)):.3f} / {np.sqrt(max(v[-1], 0)):.3f}"
    for k, y in enumerate(nbt.TEST_YEARS):
        report(f"| {y} | " + " | ".join(cell(loo[(p, it)][k]) for p, it in cols) + " |")
        for p, it in cols:
            v = loo[(p, it)][k]
            rows.append(dict(parameter=p, estimator=it[0], target=it[1], left_out=y, zones=np.sqrt(max(v[:Z].mean(), 0)),
                             total=np.sqrt(max(v[-1], 0))))
    report("| none | " + " | ".join(cell(full[it]) for p, it in cols) + " |")
    n = len(nbt.TEST_YEARS)
    jk = []
    for p, it in cols:
        a = np.array([[np.sqrt(max(v[:Z].mean(), 0)), np.sqrt(max(v[-1], 0))] for v in loo[(p, it)]])
        se = np.sqrt((n - 1) / n * ((a - a.mean(0)) ** 2).sum(0))
        jk.append(f"{se[0]:.3f} / {se[1]:.3f}")
    report("| jackknife se | " + " | ".join(jk) + " |")
    pd.DataFrame(rows).to_parquet(OUT / "loo_years.parquet")


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=1000)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()

    # synthetic check
    syn = []
    for k in range(N_SYN):
        sd_, sX, sQ, sm, sls = synthetic(seed=SYN_SEED + k)
        y = obs_log(sX, sQ, 0.0)
        res = nbt.analyse(sd_, y, ["S0", "S1", "S2", "TOT"], 3, SYN_BOOT, np.random.default_rng(SYN_SEED + k), beta=sm)
        q = res["delta"]
        q = q[q.series == "zones"].copy()
        syn.append(q.assign(seed=SYN_SEED + k))
    syn = pd.concat(syn)
    syn.to_parquet(OUT / "synthetic.parquet")

    df = load_errors()
    days, X, Q, sd_m, cov_m, Pp = load_hourly(df)
    names = ZONES + [TOTAL]
    bh = tracked_bias(days, X)
    cen = {"tracked bias": bh, "month-year mean": month_year_mean(days, X), "none": np.zeros_like(X)}
    Y = {k: obs_log(X, Q, m) for k, m in cen.items()}
    Yi = obs_infl(X, Q, bh)
    pd.concat([pd.DataFrame(dict(series=s, date=days, x=X[:, i], x2=Q[:, i], beta_hat=bh[:, i], y=Y["tracked bias"][:, i],
                                 y_infl=Yi[:, i])) for i, s in enumerate(names)]).to_parquet(OUT / "daily.parquet")
    r = nbt.analyse(days, Y["tracked bias"], names, Z, args.boot, np.random.default_rng(SEED))
    d = r["delta"]
    d.to_parquet(OUT / "delta.parquet")
    r["boot"].to_parquet(OUT / "boot.parquet")
    r["preds"].to_parquet(OUT / "predictions.parquet")
    r["nacov"].to_parquet(OUT / "noise_acov.parquet")
    r["kcheck"].to_parquet(OUT / "kalman_check.parquet")
    kp = r["kpar"]
    kpar = pd.concat([pd.DataFrame(dict(year=y, series=names, **{k: v[i] for k, v in kp.items()}))
                      for i, y in enumerate(nbt.TEST_YEARS)])
    kpar.to_parquet(OUT / "kalman.parquet")

    # consistency with the bias study's estimator on the test years
    from experiments.bias_tracking import estimators
    est_b = estimators(days, X)[0]["curve+ewma 30"]["i"][0]
    test = np.isin(season_year(days), nbt.TEST_YEARS)
    bias_check = np.nanmax(np.abs(est_b[test] - bh[test]))

    report("# Tracking the current spread (log s) of the NYISO day-ahead load-forecast error\n")
    report("Daily y = log(mean over the day's hours of (x_h - beta_hat_t)^2) / 2, x_h = error_h / sd(series, calendar "
           "month) (MW/MW; total = sum of the zones' errors in its own sd), beta_hat_t = the tracked bias "
           f"(bias_tracking's curve + ewma {BIAS_HALF_LIFE}, data through t-2; max difference from that study's "
           f"estimate on the test years {bias_check:.1e}). y = log s + noise, s the sd of the day's errors "
           "about the bias relative to the calendar month's sd (fixed scale); the noise has a constant negative mean "
           "(about -0.2), absorbed by every estimator's level. So Delta_s is the sd of the error in log s, i.e. the "
           "relative error of the sd. (The influence value (z^2 - 1)/2 of params is a comparison below; it is "
           "unusable here because of the daily tails.) Same estimators, targets ((i) day t, (ii) days t..t+29), test years "
           f"{nbt.TEST_YEARS[0]}-{nbt.TEST_YEARS[-1]}, lag {nbt.LAG}, rolling origin, noise correction (slow part a "
           f"quadratic over lags {nbt.SLOW_FIT[0]}-{nbt.SLOW_FIT[1]} days, noise for lags <= {nbt.M_NOISE}) and "
           f"bootstrap over test years ({args.boot} replicates, seed {SEED}) as bias_tracking. Reference: "
           f"sigma_D = {sigma_d():.3f} (one-year change sd of log s, season cells, pooled; used now in case118).\n")

    gam0 = r["gam"][0]
    gz = np.array([gam0[s, s] for s in range(Z)]).mean(0)
    rk = gz / gz[0]
    nn = r["nacov"]
    report("## Noise of the daily observation\n")
    report(f"Zones pooled: noise variance {gz[0]:.4f}, slow variance at lag 0 "
           f"{nn[nn.series.isin(ZONES) & (nn.lag == 0)].slow.mean():.4f} (slow sd "
           f"{np.sqrt(nn[nn.series.isin(ZONES) & (nn.lag == 0)].slow.mean()):.3f}), total {nn[nn.series.isin(ZONES) & (nn.lag == 0)].acov.mean():.4f}; "
           f"tau_int = {1 + 2 * rk[1:nbt.M_NOISE + 1].sum():.2f} (params, log_s whole day: {nbt.params_tau_int('log_s')[0]:.2f} ± {nbt.params_tau_int('log_s')[1]:.2f}). total: noise "
           f"{gam0[-1, -1, 0]:.4f}, slow {nn[(nn.series == TOTAL) & (nn.lag == 0)].slow.iloc[0]:.4f}.\n")
    ks = [1, 2, 3, 5, 7, 10, 14]
    ref = pd.read_parquet(PARAMS_DIR / "acf.parquet")
    ref = ref[(ref.parameter == "log_s") & (ref.block == "all")].set_index("lag").acf
    report("| lag k | " + " | ".join(map(str, ks)) + " |")
    report("|---|" + "---|" * len(ks))
    report("| r_k here, zones | " + " | ".join(f"{rk[k]:.3f}" for k in ks) + " |")
    report("| r_k params (log_s) | " + " | ".join(f"{ref.get(k, np.nan):.3f}" for k in ks) + " |")
    report(f"| r_k here, total | " + " | ".join(f"{gam0[-1, -1, k] / gam0[-1, -1, 0]:.3f}" for k in ks) + " |")

    report("\n## Delta_s by estimator\n")
    piv, best = delta_table(r, "tracked-bias centring")
    tot = piv.groupby("estimator").delta2.sum(min_count=4).dropna().sort_values()
    rec = tot.index[0]
    report(f"\n**Recommended: {rec}** (lowest Delta^2 summed over the four columns; then {', '.join(tot.index[1:4])}).\n")
    lead = list(tot.index[:8])
    report("**Paired differences in Delta^2 against the best of each column** (bootstrap se):\n")
    paired_diffs(r, piv, best, lead)
    report("\n**Delta_s per zone** (± se), leading estimators; zones pooled without MHKVL in the last row.\n")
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
    report("\n**Pooled between-zone correlation rbar** (mean off-diagonal / mean diagonal Delta^2 over zones; se half "
           "the 16-84% range of the bootstrap):\n")
    report("| estimator | (i) | (ii) |")
    report("|---|---|---|")
    bt = r["boot"]
    for nm in lead:
        cells = []
        for tg in TARGETS:
            v = bt[(bt.estimator == nm) & (bt.target == tg)].rbar.to_numpy()
            cells.append(fmt(v[0], nbt.robust_se(v[1:, None])[0]))
        report(f"| {nm} | " + " | ".join(cells) + " |")

    # centring
    report("\n## Does the centring matter?\n")
    report("Delta_s (zones pooled / total) with y centred on the tracked bias (operational), on the month-year mean of "
           "x (as params; uses the month's future days) and not centred. Same seeds.\n")
    show = list(dict.fromkeys([rec, "kalman", "trail 30", "curve", "zero"]))
    report("| centring | " + " | ".join(f"{nm} ({tg})" for nm in show for tg in TARGETS) + " |")
    report("|---|" + "---|" * (2 * len(show)))
    crow = []
    for k in cen:
        rr = r if k == "tracked bias" else nbt.analyse(days, Y[k], names, Z, 200, np.random.default_rng(SEED))
        dd = rr["delta"]
        cells = []
        for nm in show:
            for tg in TARGETS:
                a = dd[(dd.estimator == nm) & (dd.target == tg) & (dd.series == "zones")].iloc[0]
                b_ = dd[(dd.estimator == nm) & (dd.target == tg) & (dd.series == TOTAL)].iloc[0]
                cells.append(f"{a.delta:.3f} / {b_.delta:.3f}")
                crow.append(dict(centring=k, estimator=nm, target=tg, zones=a.delta, total=b_.delta,
                                 mean_y=np.nanmean(Y[k][np.isin(season_year(days), nbt.TEST_YEARS)][:, :Z])))
        report(f"| {k} | " + " | ".join(cells) + " |")
    pd.DataFrame(crow).to_parquet(OUT / "centring.parquet")
    report(f"\nMean y over zones and test days: " + ", ".join(f"{k} {np.nanmean(Y[k][np.isin(season_year(days), nbt.TEST_YEARS)][:, :Z]):+.4f}" for k in cen) + ".\n")

    # influence version
    ri = nbt.analyse(days, Yi, names, Z, 200, np.random.default_rng(SEED))
    ri["delta"].to_parquet(OUT / "delta_influence.parquet")
    kurt = pd.DataFrame(Yi[:, :Z]).kurt().mean(), pd.DataFrame(Y["tracked bias"][:, :Z]).kurt().mean()
    report("## Comparison: the influence value (z^2 - 1)/2\n")
    report(f"Mean excess kurtosis of the daily observation over zones: influence {kurt[0]:.0f}, log {kurt[1]:.2f}. "
           "Delta (zones / total) with the influence value (tracked-bias centring, 200 replicates); nan where the "
           "Kalman fit failed. The few days with sd 5-10 times the month's (e.g. 2016-12-26) dominate.\n")
    report("| observation | " + " | ".join(f"{nm} ({tg})" for nm in show for tg in TARGETS) + " |")
    report("|---|" + "---|" * (2 * len(show)))
    for lab, dd in (("log (main)", r["delta"]), ("influence", ri["delta"])):
        cells = []
        for nm in show:
            for tg in TARGETS:
                a = dd[(dd.estimator == nm) & (dd.target == tg) & (dd.series == "zones")].iloc[0]
                b_ = dd[(dd.estimator == nm) & (dd.target == tg) & (dd.series == TOTAL)].iloc[0]
                cells.append(f"{a.delta:.3f} / {b_.delta:.3f}")
        report(f"| {lab} | " + " | ".join(cells) + " |")
    report("")

    # Kalman
    kc = r["kcheck"]
    report("## Kalman model: fit and calibration\n")
    med = kpar.groupby("series")[list(kp)].median()
    report("Medians over test years, mean over zones. Persistence of log s is lower than of b (month-to-month 0.59 "
           "against 0.84), so phi_a and the realised/predicted ratio are the checks.\n")
    report("| series | phi_a | time constant (days) | slow sd | noise var (model) | noise var (nonparam.) |")
    report("|---|---|---|---|---|---|")
    n1 = r["nts"]["i"][0][0]
    for lab, ss in (("zones", ZONES), (TOTAL, [TOTAL])):
        m = med.loc[ss].mean()
        idx = [names.index(s) for s in ss]
        report(f"| {lab} | {m.phi_a:.4f} | {-1 / np.log(m.phi_a):.0f} | {np.sqrt(m.slow_var):.3f} | {m.noise_var:.4f} | "
               f"{np.mean([n1[i, i] for i in idx]):.4f} |")
    report("\n| target | series | realised MSE | predicted MSE | ratio | model Delta^2 | nonparametric Delta^2 |")
    report("|---|---|---|---|---|---|---|")
    for tg in TARGETS:
        for lab, ss in (("zones", ZONES), (TOTAL, [TOTAL])):
            q = kc[(kc.target == tg) & kc.series.isin(ss)]
            npd = piv[(piv.estimator == "kalman") & (piv.target == tg) & (piv.series == lab)].delta2.iloc[0]
            report(f"| {tg} | {lab} | {q.mse_x.mean():.4f} | {q.pred_mse_x.mean():.4f} | "
                   f"{q.mse_x.mean() / q.pred_mse_x.mean():.3f} | {q.model_delta2.mean():.4f} | {npd:.4f} |")

    pair_section(r, names, cov_m, rec)
    gap_sections(days, X, Q, Pp, bh, Y["tracked bias"], sd_m, cov_m, names, r, rec)

    # synthetic
    report("\n## Synthetic check (known spread)\n")
    report(f"spread_tracking.synthetic, {N_SYN} realisations (seeds {SYN_SEED}..{SYN_SEED + N_SYN - 1}): 4 series, "
           f"season-years {YEARS[0]}-{YEARS[-1]}, hourly errors with zero bias, log s = 0.08 cos(season) + AR(1) (time constant 60 days, sd 0.15, "
           "correlated 0.3 across series); unit-variance shape: daily common part (40% of variance, AR(1) 0.5 across "
           "days) + hourly AR(1) 0.9, correlated 0.3 across series. y = log(mean_h x^2)/2 centred on the true bias 0; "
           "truth log s + c, c = E log(mean_h u^2)/2 from a separate 20000-day simulation. Pooled over the first 3 series; recovered - exact ± se over realisations; sd over "
           f"realisations of the recovered Delta against the mean bootstrap se ({SYN_BOOT} replicates each); rbar.\n")
    report("| estimator | target | exact Delta | recovered Delta | recovered - exact Delta^2 | z | sd of Delta | mean boot se | exact rbar | recovered rbar |")
    report("|---|---|---|---|---|---|---|---|---|---|")
    g = syn.groupby(["target", "estimator"], sort=False)
    sm = g.agg(ex=("exact_zones", "mean"), d2=("delta2", "mean"), dd=("diff_zones", "mean"), dds=("diff_zones", "std"),
               dsd=("delta", "std"), bse=("se_delta", "mean"), er=("exact_rbar", "mean"), rr=("rbar", "mean"))
    sm["z"] = sm.dd / (sm.dds / np.sqrt(N_SYN))
    for (tg, nm), q in sm.iterrows():
        if nm in ["zero", "trail 30", "curve", "ewma 14", "curve+ewma 14", "curve+ewma 30", "curve+ewma 60",
                  "reg3", "blup", "kalman"]:
            report(f"| {nm} | {tg} | {np.sqrt(q.ex):.3f} | {np.sqrt(max(q.d2, 0)):.3f} | {q.dd:+.4f} ± "
                   f"{q.dds / np.sqrt(N_SYN):.4f} | {q.z:+.1f} | {q.dsd:.3f} | {q.bse:.3f} | {q.er:.3f} | {q.rr:.3f} |")
    report(f"\nAll {len(sm)} rows: max |z| = {sm.z.abs().max():.1f}; recovered - exact Delta^2 from {sm.dd.min():+.4f} "
           f"to {sm.dd.max():+.4f} (mean {sm.dd.mean():+.4f}); mean boot se / sd over realisations = "
           f"{(sm.bse / sm.dsd).median():.2f} (median over rows).\n")
    report(f"Run time: {time.perf_counter() - t0:.0f} s. No OPF solves.")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
