"""Spread (log s) tracking by 4-hour block and by single hour (sibling of experiments/spread_tracking.py, whose
whole-day results are unchanged; hour machinery from experiments/bias_hour.py).

Observations (z standardised by the block's or hour's month sd, centred by the tracked bias of the same resolution):
  block k:  y_k,t = log(mean over the block's 4 hours of z^2) / 2,  z = x_h sd_h/sd_k - beta_hat_k,t
            beta_hat_k: block curve + block ewma 30 (bias_hourblock's best)
  hour h:   y_h,t = log(z^2) / 2,  z = x_h - beta_hat_h,t      (z^2 floored at FLOOR^2 so the log is finite)
            beta_hat_h: hour curve + ewma 30 of the departure pooled over neighbouring hours, bandwidth 1 h
            (bias_hour's best)
  V = mean z^2 (block) or z^2 (hour): the same squares, for the variance-EWMA estimators below.
y = log s + noise with a constant mean (the Jensen offset of a log of 4 or 1 squares), s the sd about the bias
relative to the block's / hour's month sd. A single-hour log z^2 is the log of one chi^2_1-like value: noise variance
about pi^2/8 = 1.23 for Gaussian z, a long left tail (z near 0), 10-60 times the slow variance. The synthetic check
tests whether the noise removal still recovers Delta_s for it.
Estimators (lag 2; offsets fitted on the second season-year to the year before the test year, as an operator would):
  day ewma60            the whole-day tracker of spread_tracking (ewma 60 of its daily log sd) + offset
  block ewma h          ewma of the block's y (for hour targets: the block containing the hour) [+ offset]
  block var-ewma h      log(ewma of the block's V)/2 + offset: the variance tracked, the log taken at the end
  hour ewma h           ewma of the hour's own y
  hour var-ewma h       log(ewma of the hour's V)/2 + offset
  kernel ewma h         ewma of the y of neighbouring hours (Gaussian kernel, bandwidth 1 h) + offset
  kernel var-ewma h     log(ewma of the kernel-pooled V)/2 + offset
  half-lives h in HALF_LIVES days.
Delta_s^2 = MSE - noise + cov as in bias_tracking, noise autocovariance per target (block or hour), jointly
with the source series each estimator draws on (own, day, block, kernel composite). The var-ewma estimators are
not linear in y; their cov term uses the ewma weights on the log series (first order), checked by the synthetic data.
Pooled: Delta^2 averaged over the targets (6 blocks or 24 hours) and the all zones, then sqrt. rbar: mean
off-diagonal / mean diagonal Delta^2 over zones, after averaging over targets. Bootstrap over the test years
(period.TEST_YEARS; the same draws for every target); one extra row leaves the COVID season-year (period.COVID_YEAR) out.

Writes results/<DATASET>_spread_tracking/: hour_delta.parquet (resolution, estimator, target, series: delta2, delta,
se, delta_no2020), hour_pooled.parquet, hour_synthetic.parquet, hour_noise.parquet, hour_year.parquet (per test season-year mean squared tracking
error per resolution, estimator, target, series, with the noise variance), hour_summary.md.

Run:  uv run python experiments/spread_hour.py [--boot 1000] [--syn 10]
"""

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.signal
import scipy.special

from experiments import bias_hour as nh
from experiments import bias_hourblock as hb
from experiments.tracking_common import fmt, make_report, year_delta2, year_gamma, year_rows
from experiments import bias_tracking as nbt
from experiments import spread_tracking as nst
from experiments.dataset import NAME, PARAMS_DIR, TOTAL, ZONES, load_errors
from experiments.period import COVID_YEAR, YEARS, calendar, fold_index, season_year

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / f"{NAME}_spread_tracking"
SEED = 20261241
SYN_SEED = 20261242
SYN_BOOT = 50
H, NB = 24, 6
HALF_LIVES = [30, 60, 90, 180]
FLOOR = 1e-3                  # z floor (sd units) for log z^2 of a single hour
CHUNK = 100
Z = len(ZONES)
K1 = nh.kernel(1.0)
C1 = (scipy.special.digamma(0.5) + np.log(2)) / 2      # E log(u^2)/2, u ~ N(0, 1)

lines = []


report = make_report(lines)


# ---------------------------------------------------------------- observations

def tracked_bias_hour(days, Xh, r_h):
    """Hour bias for every day (H, T, S): hour curve of the years before the day's year (the first year: its own) +
    ewma 30 of the departure pooled over neighbouring hours (MW via r_h = sd_h/sd_day per day (H, T, S))."""
    year = season_year(days)
    D = nbt.harmonics_doy(days)
    out = np.full(Xh.shape, np.nan)
    for y in np.unique(year):
        mask = year < y if y > year.min() else year == y
        c = np.stack([nbt.fit_curve(D, Xh[h], mask) for h in range(H)])
        dep = (Xh - c) * r_h
        m = year == y
        for h in range(H):
            pooled_dep = np.tensordot(K1[h], dep, 1) / r_h[h]
            out[h, m] = (c[h] + nbt.ewma(pooled_dep, 30))[m]
    return out


def observations(Xh, bias_b, bias_h, rb_h):
    """Block and hour observations. Xh (H, T, S) hour units; bias_b (NB, T, S) block units; bias_h (H, T, S);
    rb_h (H, T, S) = sd_h / sd_block(h). Returns y_b, V_b (NB, T, S), y_h, V_h (H, T, S), share of floored hours."""
    zb = Xh * rb_h - np.repeat(bias_b, 4, 0)
    T, S = Xh.shape[1:]
    sqb = zb.reshape(NB, 4, T, S) ** 2
    n = np.isfinite(sqb).sum(1)
    V_b = np.where(n >= 3, np.nanmean(sqb, 1), np.nan)
    zh = Xh - bias_h
    V_h = zh**2
    floored = np.nanmean(V_h < FLOOR**2)
    V_h = np.where(np.isfinite(V_h), np.maximum(V_h, FLOOR**2), np.nan)
    return np.log(V_b) / 2, V_b, np.log(V_h) / 2, V_h, floored


def synthetic(seed=SYN_SEED, years=YEARS, S=3, tau=60.0, sd_a=0.15, sd_b=0.06, sd_h=0.06,
              w_day=0.4, phi_day=0.5, phi_h=0.9, r_e=0.3):
    """Hourly x = s_h(t) u with zero bias and a known hour-dependent spread: log s_h = 0.1 cos(2 pi h/24) +
    0.05 sin(2 pi h/24) cos(season) + a(t) + d_block(h)(t) + d_h(t); a common (AR(1), tau days, sd_a, correlated
    0.3 across series), d block- and hour-specific (same tau, sd_b, sd_h). u: spread_tracking.unit_shape.
    Returns days, x (H, T, S), and truths: day, block (NB, T, S), hour (H, T, S) slow parts of the log observations
    (log of the rms s over the hours plus the Jensen offset of the unit shape, from a 20000-day simulation; hour:
    log s_h + E log(u^2)/2)."""
    rng = np.random.default_rng(seed)
    days = calendar(years)
    T, burn = len(days), 1000

    def ar1(sd_, shape):
        z = np.sqrt(0.3) * rng.standard_normal(shape[:-1] + (1,)) + np.sqrt(0.7) * rng.standard_normal(shape)
        pa = np.exp(-1 / tau)
        return scipy.signal.lfilter([np.sqrt(1 - pa**2) * sd_], [1, -pa], z, axis=-2)[..., burn:, :]
    t = 2 * np.pi * (days.day_of_year.to_numpy() - 0.5) / 365.25
    h = np.arange(H)[:, None, None]
    ls = (0.1 * np.cos(2 * np.pi * h / H) + 0.05 * np.sin(2 * np.pi * h / H) * np.cos(t)[None, :, None]
          + ar1(sd_a, (T + burn, S))[None] + ar1(sd_b, (NB, T + burn, S))[np.arange(H) // 4] + ar1(sd_h, (H, T + burn, S)))
    u = nst.unit_shape(rng, T, S, w_day, phi_day, phi_h, r_e).reshape(T, H, S).transpose(1, 0, 2)
    x = np.exp(ls) * u
    ul = nst.unit_shape(np.random.default_rng(seed + 10**6), 20000, 1, w_day, phi_day, phi_h, 0.0).reshape(20000, H)
    c24 = np.mean(np.log((ul**2).mean(1))) / 2
    c4 = np.mean(np.log((ul.reshape(20000, NB, 4) ** 2).mean(2))) / 2
    s2 = np.exp(2 * ls)
    truth = dict(day=np.log(s2.mean(0)) / 2 + c24, block=np.log(s2.reshape(NB, 4, T, S).mean(1)) / 2 + c4,
                 hour=ls + C1)
    return days, x, truth


# ---------------------------------------------------------------- estimators and Delta

def calibrate(raw, y, days, test_years=nbt.TEST_YEARS):
    """raw (T, S) + per-fold offset: mean of y - raw over the second season-year .. year before the test year (per series)."""
    year = season_year(days)
    out = np.full(raw.shape, np.nan)
    for yt in test_years:
        tr = (year >= YEARS[1]) & (year < yt)
        out[year == yt] = raw[year == yt] + np.nanmean((y - raw)[tr], 0)
    return out


def estimator_sets(days, Y_day, y_b, V_b, y_h, V_h, test_years=nbt.TEST_YEARS):
    """Per resolution and target: (estimators name -> (estimate, lag weights, source), sources name -> series)."""
    Yn, (T, S) = len(test_years), Y_day.shape

    def W(hl):
        return np.broadcast_to(nbt.ewma_weights(hl), (Yn, S, nbt.KW + 1)).copy()
    day60 = nbt.ewma(Y_day, 60)
    out = {"block": [], "hour": []}
    for k in range(NB):
        e = {"day ewma60": (calibrate(day60, y_b[k], days), W(60), "day")}
        for hl in HALF_LIVES:
            e[f"block ewma {hl}"] = (nbt.ewma(y_b[k], hl), W(hl), "own")
            e[f"block var-ewma {hl}"] = (calibrate(np.log(nbt.ewma(V_b[k], hl)) / 2, y_b[k], days), W(hl), "own")
        out["block"].append((e, {"own": y_b[k], "day": Y_day}))
    for h in range(H):
        k = h // 4
        ylog_k = np.tensordot(K1[h], y_h, 1)
        V_k = np.tensordot(K1[h], V_h, 1)
        e = {"day ewma60": (calibrate(day60, y_h[h], days), W(60), "day")}
        for hl in HALF_LIVES:
            e[f"block ewma {hl}"] = (calibrate(nbt.ewma(y_b[k], hl), y_h[h], days), W(hl), "block")
            e[f"hour ewma {hl}"] = (nbt.ewma(y_h[h], hl), W(hl), "own")
            e[f"hour var-ewma {hl}"] = (calibrate(np.log(nbt.ewma(V_h[h], hl)) / 2, y_h[h], days), W(hl), "own")
            e[f"kernel ewma {hl}"] = (calibrate(nbt.ewma(ylog_k, hl), y_h[h], days), W(hl), "kernel")
            e[f"kernel var-ewma {hl}"] = (calibrate(np.log(nbt.ewma(V_k, hl)) / 2, y_h[h], days), W(hl), "kernel")
        out["hour"].append((e, {"own": y_h[h], "day": Y_day, "block": y_b[k], "kernel": ylog_k}))
    return out


def res_delta(days, sets, sel, truth=None, test_years=nbt.TEST_YEARS, yearly=None):
    """Delta^2 (R, S, S) per (estimator, target) for one resolution; exact too if truth (n_targets, T, S) given.
    yearly: list that receives (estimator, target, CP, NP, noise (S,)) of the point estimate (tracking_common.year_rows)."""
    Yn = len(test_years)
    fold = fold_index(days, test_years)
    d2, ex = {}, ({} if truth is not None else None)
    for k, (est, src) in enumerate(sets):
        tgt = src["own"]
        S = tgt.shape[1]
        ok = (fold >= 0)[:, None] & np.isfinite(tgt)
        for P, _, _ in est.values():
            ok &= np.isfinite(P)
        G = {sn: nbt.acov_sums(days, tgt if sn == "own" else np.concatenate([tgt, s], 1), test_years)
             for sn, s in src.items() if sn == "own" or any(v[2] == sn for v in est.values())}
        sums = {}
        for nm, (P, Wt, sn) in est.items():
            CP, NP = nbt.error_sums(np.where(ok, P - tgt, np.nan), fold, Yn)
            sums[nm] = (CP, NP, Wt, sn)
            if truth is not None:
                CPt, _ = nbt.error_sums(np.where(ok, P - truth[k], np.nan), fold, Yn)
                ex[(nm, k)] = np.einsum("ry,yzw->rzw", sel, CPt) / np.einsum("ry,yzw->rzw", sel, NP)
        acc = {nm: [] for nm in sums}
        for c in range(0, len(sel), CHUNK):
            sc = sel[c:c + CHUNK]
            gam = {sn: nbt.noise_acov(np.einsum("ry,yzwh->rzwh", sc, Gs), np.einsum("ry,yzwh->rzwh", sc, Cs))[2]
                   for sn, (Gs, Cs) in G.items()}
            noise = gam["own"][:, :, :, 0]
            if yearly is not None and c == 0:
                gy = {sn: year_gamma(Gs_) for sn, Gs_ in G.items()}
            for nm, (CP, NP, Wt, sn) in sums.items():
                off = 0 if sn == "own" else S
                acc[nm].append(nbt.delta2(sc, CP, NP, Wt, (noise, gam[sn][:, off:off + S, :S, :nbt.KW + 1]))[0])
                if yearly is not None and c == 0:
                    yearly.append((nm, k, CP, NP, np.diagonal(noise[0]), year_delta2(gy[sn], 0 if sn == "own" else S, CP, NP, Wt)))
        for nm in acc:
            d2[(nm, k)] = np.concatenate(acc[nm])
    return d2, ex


def pool(d2, nm, ntarget, zones):
    """Pooled over targets: zones Delta^2, total Delta^2 (last series if present), rbar over zones; each (R,)."""
    M = np.mean([d2[(nm, k)] for k in range(ntarget)], 0)                  # (R, S, S)
    dz = np.diagonal(M[:, :zones, :zones], axis1=1, axis2=2).mean(1)
    i, j = np.triu_indices(zones, 1)
    nyca = M[:, -1, -1] if M.shape[1] > zones else np.full(len(M), np.nan)
    return dz, nyca, M[:, i, j].mean(1) / dz


def make_sel(n_boot, rng, test_years=nbt.TEST_YEARS):
    """Rows: all years; COVID_YEAR left out; n_boot bootstrap draws over the test years."""
    Yn = len(test_years)
    loo = np.ones(Yn)
    if COVID_YEAR in test_years:   # else (e.g. ERCOT) the row equals the all-years row
        loo[test_years.index(COVID_YEAR)] = 0
    return np.vstack([np.ones(Yn), loo, rng.multinomial(Yn, np.full(Yn, 1 / Yn), size=n_boot)]).astype(float)


def sq(v):
    """sqrt of the full-sample value and its bootstrap se (rows 2:)."""
    x = np.sqrt(np.maximum(v, 0))
    return x[0], np.std(x[2:], ddof=1)


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--syn", type=int, default=10)
    args = ap.parse_args()
    t0 = time.perf_counter()

    # ---- synthetic check
    syn = []
    for s in range(args.syn):
        sd_, x, tru = synthetic(seed=SYN_SEED + s)
        V_h = np.maximum(x**2, FLOOR**2)
        V_b = (x.reshape(NB, 4, *x.shape[1:]) ** 2).mean(1)
        Y_day = np.log((x**2).mean(0)) / 2
        sets = estimator_sets(sd_, Y_day, np.log(V_b) / 2, V_b, np.log(V_h) / 2, V_h)
        sel = make_sel(SYN_BOOT, np.random.default_rng(s))
        for res, n, truth in (("block", NB, tru["block"]), ("hour", H, tru["hour"])):
            d2, ex = res_delta(sd_, sets[res], sel, truth=truth)
            for nm in sets[res][0][0]:
                a, _, _ = pool(d2, nm, n, 2)
                b, _, _ = pool(ex, nm, n, 2)
                syn.append(dict(seed=SYN_SEED + s, resolution=res, estimator=nm, recovered=a[0], exact=b[0],
                                boot_se=np.std(np.sqrt(np.maximum(a[2:], 0)), ddof=1)))
    syn = pd.DataFrame(syn)
    syn.to_parquet(OUT / "hour_synthetic.parquet")
    t_syn = time.perf_counter() - t0

    # ---- NYISO
    df = load_errors()
    days, Xh, Xb, X, r_h, r_b, whole, sdd, names, mo = nh.load_hours(df)
    rh = np.stack([r_h[mo, h] for h in range(H)])                            # sd_h / sd_day (H, T, S)
    rb_h = np.stack([r_h[mo, h] / r_b[mo, h // 4] for h in range(H)])        # sd_h / sd_block
    bias_b = np.stack([nst.tracked_bias(days, Xb[k]) for k in range(NB)])
    bias_h = tracked_bias_hour(days, Xh, rh)
    y_b, V_b, y_h, V_h, floored = observations(Xh, bias_b, bias_h, rb_h)
    _, Xd, Qd, _, _, _ = nst.load_hourly(df)
    Y_day = nst.obs_log(Xd, Qd, nst.tracked_bias(days, Xd))
    sets = estimator_sets(days, Y_day, y_b, V_b, y_h, V_h)
    sel = make_sel(args.boot, np.random.default_rng(SEED))
    res = {}
    yearly = {}
    for r_, n in (("block", NB), ("hour", H)):
        yearly[r_] = []
        res[r_] = (res_delta(days, sets[r_], sel, yearly=yearly[r_])[0], n)
    pd.concat([year_rows(CP, NP, nz, names, nbt.TEST_YEARS, dy, resolution=r_, estimator=nm, target=k)
               for r_, v in yearly.items() for nm, k, CP, NP, nz, dy in v]).to_parquet(OUT / "hour_year.parquet")

    rows, prow = [], []
    for r_, (d2, n) in res.items():
        for (nm, k), v in d2.items():
            for s, sn in enumerate(names):
                x = np.sqrt(np.maximum(v[:, s, s], 0))
                rows.append(dict(resolution=r_, estimator=nm, target=k, series=sn, delta2=v[0, s, s], delta=x[0],
                                 se=np.std(x[2:], ddof=1), delta_no2020=x[1]))
        for nm in sets[r_][0][0]:
            dz, dn, rb = pool(d2, nm, n, Z)
            prow.append(dict(resolution=r_, estimator=nm, zones=sq(dz)[0], zones_se=sq(dz)[1], total=sq(dn)[0],
                             total_se=sq(dn)[1], zones_no2020=np.sqrt(max(dz[1], 0)), total_no2020=np.sqrt(max(dn[1], 0)),
                             rbar=rb[0], rbar_se=nbt.robust_se(rb[2:, None])[0]))
    pd.DataFrame(rows).to_parquet(OUT / "hour_delta.parquet")
    pt = pd.DataFrame(prow)
    pt.to_parquet(OUT / "hour_pooled.parquet")

    # noise diagnostics: lag-0 noise and slow variance, and kurtosis of the observations (zones, test years)
    test = np.isin(season_year(days), nbt.TEST_YEARS)
    nd = []
    for lab, Y in (("day", Y_day[None]), ("block", y_b), ("hour", y_h)):
        g0, sl = [], []
        for Yk in Y:
            G, C = nbt.acov_sums(days, Yk[:, :Z])
            Gam, line, gam = nbt.noise_acov(G.sum(0)[None], C.sum(0)[None])
            g0.append(np.diagonal(gam[0, :, :, 0]).mean())
            sl.append(np.diagonal(line[0, :, :, 0]).mean())
        nd.append(dict(observation=lab, noise_var=np.mean(g0), slow_var=np.mean(sl),
                       kurtosis=pd.DataFrame(Y[:, test, :Z].reshape(-1, Z)).kurt().mean(),
                       skew=pd.DataFrame(Y[:, test, :Z].reshape(-1, Z)).skew().mean()))
    nd = pd.DataFrame(nd)
    nd.to_parquet(OUT / "hour_noise.parquet")

    # ---- report
    report("# Spread tracking by 4-hour block and single hour (sibling of spread_tracking)\n")
    report("Observations: block y = log(mean over the block's hours of z^2)/2, hour y = log(z^2)/2 (z floored at "
           f"{FLOOR:g} sd; {100 * floored:.3f}% of hours), z = error / (block or hour month sd) minus the tracked bias "
           "of the same resolution (block: block curve + block ewma 30; hour: hour curve + kernel ewma 30, bandwidth 1 "
           f"h). Target (i), day t. Lag 2, test years {nbt.TEST_YEARS[0]}-{nbt.TEST_YEARS[-1]}, noise correction per target, year bootstrap "
           f"({args.boot} replicates, seed {SEED}; same draws for all targets) plus a row without season-year {COVID_YEAR}. Offsets of the "
           "calibrated estimators fitted on the second season-year to the year before the test year. Delta_s in log s (relative error "
           "of the sd); see the docstring for the estimators.\n")
    report("## Noise of the observations (zones, pooled over targets)\n")
    report("| observation | noise variance | slow variance (lag 0) | noise / slow | excess kurtosis | skewness |")
    report("|---|---|---|---|---|---|")
    for _, q in nd.iterrows():
        report(f"| {q.observation} | {q.noise_var:.3f} | {q.slow_var:.4f} | {q.noise_var / q.slow_var:.0f} | "
               f"{q['kurtosis']:.2f} | {q['skew']:.2f} |")
    report(f"\nGaussian reference for one hour: noise variance pi^2/8 = {np.pi**2 / 8:.3f}, skewness -1.5, excess "
           "kurtosis 4 (log chi^2_1 / 2).\n")

    for r_, (d2, n) in res.items():
        q = pt[pt.resolution == r_].copy()
        base = "day ewma60"
        q["sum"] = q.zones**2 + q.total**2
        q = q.sort_values("sum")
        rec = q.estimator.iloc[0]
        report(f"## {r_.capitalize()} targets: Delta_s pooled over the {n} {r_}s\n")
        report(f"Delta_s ± se; paired Delta^2 difference against the whole-day tracker (day ewma60) ± se; without {COVID_YEAR}; "
               "rbar (between-zone correlation of the tracking errors) ± se.\n")
        report(f"| estimator | zones | total | Delta^2 - day, zones | Delta^2 - day, total | zones / total without {COVID_YEAR} | rbar |")
        report("|---|---|---|---|---|---|---|")
        bz, bn, _ = pool(d2, base, n, Z)
        for _, e in q.iterrows():
            az, an, _ = pool(d2, e.estimator, n, Z)
            dz_, dn_ = az - bz, an - bn
            report(f"| {e.estimator} | {fmt(e.zones, e.zones_se)} | {fmt(e.total, e.total_se)} | "
                   f"{dz_[0]:+.4f} ± {np.std(dz_[2:], ddof=1):.4f} | {dn_[0]:+.4f} ± {np.std(dn_[2:], ddof=1):.4f} | "
                   f"{e.zones_no2020:.3f} / {e.total_no2020:.3f} | {fmt(e.rbar, e.rbar_se)} |")
        report(f"\n**Best: {rec}.** Range over the {n} {r_}s (zones pooled / total), and the target with the largest "
               "gain over the whole-day tracker:\n")
        report("| estimator | min | max |")
        report("|---|---|---|")
        for nm in (rec, base):
            vz = [np.sqrt(max(np.diagonal(d2[(nm, k)][0])[:Z].mean(), 0)) for k in range(n)]
            vn = [np.sqrt(max(d2[(nm, k)][0][-1, -1], 0)) for k in range(n)]
            report(f"| {nm} | {min(vz):.3f} ({np.argmin(vz)}) / {min(vn):.3f} ({np.argmin(vn)}) | "
                   f"{max(vz):.3f} ({np.argmax(vz)}) / {max(vn):.3f} ({np.argmax(vn)}) |")
        gain = [np.sqrt(max(np.diagonal(d2[(base, k)][0])[:Z].mean(), 0)) - np.sqrt(max(np.diagonal(d2[(rec, k)][0])[:Z].mean(), 0))
                for k in range(n)]
        report(f"\n(target index in brackets: block 0 = hours 0-3; hour = local hour beginning.) Largest gain of {rec} "
               f"over the whole-day tracker: target {int(np.argmax(gain))} ({max(gain):+.3f} in Delta, zones).\n")

    # synthetic
    g = syn.assign(diff=syn.recovered - syn.exact).groupby(["resolution", "estimator"], sort=False)
    sm = g.agg(ex=("exact", "mean"), rc=("recovered", "mean"), dd=("diff", "mean"), dds=("diff", "std"),
               bse=("boot_se", "mean"))
    ns = syn.seed.nunique()
    sm["z"] = sm.dd / (sm.dds / np.sqrt(ns))
    report("## Synthetic check (known hour-dependent spread)\n")
    report(f"spread_hour.synthetic, {ns} realisations (seeds {SYN_SEED}..{SYN_SEED + ns - 1}), {SYN_BOOT} "
           "bootstrap replicates each: 3 series (pooled over the first 2), zero bias, x = s_h(t) u, log s_h = 0.1 cos(2 pi "
           "h/24) + 0.05 sin(2 pi h/24) cos(season) + common slow (AR(1), 60 days, sd 0.15) + block- and hour-specific "
           "slow departures (sd 0.06 each); u the unit shape of spread_tracking (daily common part, hourly AR(1) "
           "0.9). Observations centred on the true bias 0. Truth: hour log s_h + E log(u^2)/2; block log of the rms s "
           "over its hours + the Jensen offset of the unit shape (from a 20000-day simulation). Recovered - exact ± se "
           "over realisations.\n")
    report("| resolution | estimator | exact Delta | recovered Delta | recovered - exact Delta^2 | z | sd of recovered Delta | mean boot se |")
    report("|---|---|---|---|---|---|---|---|")
    sdr = syn.assign(d=np.sqrt(np.maximum(syn.recovered, 0))).groupby(["resolution", "estimator"], sort=False).d.std()
    for (r_, nm), q in sm.iterrows():
        report(f"| {r_} | {nm} | {np.sqrt(q.ex):.3f} | {np.sqrt(max(q.rc, 0)):.3f} | {q.dd:+.4f} ± "
               f"{q.dds / np.sqrt(ns):.4f} | {q.z:+.1f} | {sdr[(r_, nm)]:.3f} | {q.bse:.3f} |")
    report(f"\nmax |z| = {sm.z.abs().max():.1f} over {len(sm)} rows.\n")
    mres = syn.assign(d=syn.recovered - syn.exact).groupby("resolution")
    sr = syn.assign(dl=np.sqrt(syn.recovered.clip(0))).groupby(["resolution", "estimator"])
    ratio = (sr.boot_se.mean() / sr.dl.std()).median()
    best_h = pt[pt.resolution == "hour"].assign(t=lambda q: q.zones**2 + q.total**2).sort_values("t").estimator.iloc[0]
    neg = int(sum(res["hour"][0][(best_h, k)][0][-1, -1] < 0 for k in range(H)))
    md, mse_, mex = mres.d.mean(), mres.d.std() / np.sqrt(ns), mres.exact.mean()
    report("## Reading\n")
    report(f"- The single-hour log z^2/2 is usable: its noise is close to Gaussian log chi^2_1 (variance "
           f"{nd.set_index('observation').noise_var['hour']:.2f} against {np.pi**2 / 8:.2f}; the log compresses the outlier "
           f"days), and the synthetic check recovers Delta^2 with a mean offset of {md['hour']:+.4f} ± {mse_['hour']:.4f} "
           f"(exact {mex['hour']:.4f}, so Delta about {100 * (1 - np.sqrt(1 + md['hour'] / mex['hour'])):.0f}% low); block "
           f"{md['block']:+.4f} ± {mse_['block']:.4f} (exact {mex['block']:.4f}). The variance-ewma estimators (log taken "
           "at the end) beat ewma of the logs clearly only at half-life 30; from 60 days on they are within 0.003 in "
           "Delta, so the robust alternative is not needed.\n"
           "- Single-hour Delta values are individually noisy: the hour's noise variance (about 1.3) is 50 times the "
           "slow variance, so one hour's noise estimate is uncertain by about 0.01-0.02 in Delta^2 (total Delta^2 < 0, shown "
           f"as 0, in {neg} of 24 hours for {best_h}). Use the pooled values; per-hour ranges are indicative.\n"
           "- sd normalisation: z is divided by the block's or hour's month sd, which removes the seasonal and diurnal "
           "shape of the sd, so the trackers follow only departures from that climatology; the calibrated estimators' "
           "offsets absorb the Jensen offsets (one hour, 4 hours, 24 hours) and the constant differences between "
           "the whole-day and the block or hour normalisation. Delta_s is unit-free (log s). With a whole-record sd "
           "instead, the trackers would also have to follow the diurnal and seasonal sd shape.\n"
           f"- The bootstrap se is {ratio:.2f} (median) of the spread over synthetic realisations (8 year blocks); "
           "treat the se as about 20% low.\n")
    report(f"Run time: {time.perf_counter() - t0:.0f} s (synthetic {t_syn:.0f} s). No OPF solves.")
    (OUT / "hour_summary.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
