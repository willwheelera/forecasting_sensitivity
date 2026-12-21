"""Bias tracking by single hour (extension of bias_tracking and bias_hourblock; their results are unchanged).

A 4-hour block mean also averages away part of each hour's own bias departure. Target: day t's error at hour h
(local hour beginning, 24 targets), in units of that hour's trailing sd for the calendar month (rms over earlier season-years
of the within-month-year sd of the hour's errors, per series). Same lag-2 rolling origin, test years and noise correction
(noise autocovariance per hour). Estimators (data through t-2; fits on years < Y):
  (a) day c+e30           whole-day curve + ewma 30 (bias_tracking), times sd_day / sd_h of the month
  (c) block c+e30         the hour's 4-h block curve + block ewma 30 (bias_hourblock), times sd_block / sd_h
  (f) hour c+e h          hour-specific curve + ewma (half-life h) of the hour's own departures
  (g) hour curve+block e30  hour curve + the block's ewma-30 departure (MW, converted): the recent departure
                          smoothed over the block
  (h) hour curve+kernel e30 b  hour curve + ewma 30 of the departure pooled over neighbouring hours (MW, Gaussian
                          kernel in circular hour distance, bandwidth b hours), converted
Noise correction: Cov(beta_hat(t), eps_h(t)) through the noise cross-covariance of the target with the source series
each estimator draws on (the hour, the whole day, the block, or the kernel composite, in hour-h units).
Pooled: Delta^2 averaged over the 24 hours (and the all zones), then sqrt; the same year bootstrap in every hour.
Conversion to MW: Delta_MW / sd_day = sqrt(mean over hours and months of Delta_h^2 (sd_h / sd_day)^2), sd_day the
whole-day month sd of bias_tracking; also the ratio of sd_day (rms over test-year cells) to the whole-record sd of the
hourly errors (the sd case118's bus sds are built from).

Writes results/<DATASET>_bias_hour/: hour_delta.parquet, hour_boot.parquet, hour_ratios.parquet,
hour_synthetic.parquet, hour_year.parquet (per test season-year mean squared tracking error
per estimator, hour, series, with the noise variance), hour_summary.md.

Run:  uv run python experiments/bias_hour.py [--boot 1000]
"""

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.signal

from experiments import bias_hourblock as hb
from experiments.tracking_common import fmt, make_report, year_delta2, year_gamma, year_rows
from experiments import bias_tracking as nbt
from experiments.dataset import NAME, PARAMS_DIR, TOTAL, ZONES, load_errors
from experiments.period import YEARS, calendar, fold_index, season_year

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / f"{NAME}_bias_hour"
SEED = 20261231
SYN_SEED = 20261232
N_SYN = 12
SYN_BOOT = 50
H = 24
HALF_LIVES = [14, 30, 60, 90]
BANDWIDTHS = [1.0, 2.0]
CHUNK = 100
PEAK = [16, 17, 18, 19]
Z = len(ZONES)

lines = []


report = make_report(lines)


# ---------------------------------------------------------------- data

def load_hours(df):
    """Hour series Xh (H, T, S) in hour-month sd units; the hour-block data of bias_hourblock (Xb, X, fac_b);
    sd ratios r_h = sd_h / sd_day and r_b = sd_block / sd_day per (season-year, month) cell and series (C, H, S), (C, NB, S)
    (trailing sds); the whole-record sd of the hourly errors (S,), the whole-day trailing sd (C, S) and the cell row (T,) of each day."""
    days, Xb, X, fac_b, names = hb.load_blocks(df)
    _, _, _, sd_m = nbt.load_daily(df)
    w = df.pivot(index="t", columns="zone", values="error")[ZONES]
    w[TOTAL] = w[ZONES].sum(1, skipna=False)
    hr = w.index.hour.to_numpy()
    day = w.index.normalize()
    Xh, sdh = [], []
    for h in range(H):
        wh = w[hr == h]
        s = nbt.trailing_sd(wh)
        Xh.append((wh / nbt.sd_at(s, wh.index)).groupby(day[hr == h]).mean().reindex(days).to_numpy())
        sdh.append(s.reindex(sd_m.index).to_numpy())
    sdd = sd_m.to_numpy()                                                    # (C, S), C = (season-year, month) cells
    r_h = np.stack(sdh, 1) / sdd[:, None, :]                                 # (C, H, S)
    blk = hr // 4
    r_b = np.stack([nbt.trailing_sd(w[blk == k]).reindex(sd_m.index).to_numpy() for k in range(hb.NB)], 1) / sdd[:, None, :]  # (C, NB, S)
    cell = nbt.cell_of(sd_m, days)                                           # (T,) row of each day's cell
    if (cell < 0).any():
        raise ValueError(f"{int((cell < 0).sum())} days fall in no (season-year, month) cell of the hourly errors")
    whole = w.std(ddof=0).to_numpy()
    return days, np.stack(Xh), Xb, X, r_h, r_b, whole, sdd, names, cell


def synthetic_hours(seed=SYN_SEED, years=YEARS, S=3, tau=120.0, sd_a=0.35, sd_b=0.12, sd_h=0.12,
                    tau_d=60.0, var_e=0.8, r_day=0.3, phi_hr=0.85, phi=(0.45, -0.1), r_e=0.3):
    """Hourly series with a known bias, all sd factors 1: beta_h(t) = 0.6 + shape_h(season) + a(t) + d_block(h)(t) +
    d_h(t); a common slow level (AR(1), tau days, sd_a, correlated across series), d block- and hour-specific slow
    departures (AR(1), tau_d days, sd_b, sd_h); shape_h = 0.3 cos(2 pi h/24) + 0.2 sin(2 pi h/24) cos(season). Noise:
    within a day a common part (share r_day) plus an AR(1) chain over hours (phi_hr), each AR(2) across days,
    correlated r_e across series; variance var_e. Day and block series are the means of their hours.
    Returns days, Xh (H, T, S), Xb (NB, T, S), X (T, S), beta (H, T, S)."""
    rng = np.random.default_rng(seed)
    days = calendar(years)
    T, burn = len(days), 1000

    def ar1(tau_, sd_, shape):
        z = np.sqrt(0.4) * rng.standard_normal(shape[:-1] + (1,)) + np.sqrt(0.6) * rng.standard_normal(shape)
        pa = np.exp(-1 / tau_)
        return scipy.signal.lfilter([np.sqrt(1 - pa**2) * sd_], [1, -pa], z, axis=-2)[..., burn:, :]
    a = ar1(tau, sd_a, (T + burn, S))
    db = ar1(tau_d, sd_b, (hb.NB, T + burn, S))
    dh = ar1(tau_d, sd_h, (H, T + burn, S))
    t = 2 * np.pi * (days.day_of_year.to_numpy() - 0.5) / 365.25
    h = np.arange(H)[:, None, None]
    shape = 0.3 * np.cos(2 * np.pi * h / H) + 0.2 * np.sin(2 * np.pi * h / H) * np.cos(t)[None, :, None]
    beta = 0.6 + shape + a[None] + db[np.arange(H) // 4] + dh

    def innov(shape_s):
        com = rng.standard_normal((1,) + shape_s[1:])
        ch = rng.standard_normal(shape_s)
        for k in range(1, H):
            ch[k] = phi_hr * ch[k - 1] + np.sqrt(1 - phi_hr**2) * ch[k]
        return np.sqrt(r_day) * com + np.sqrt(1 - r_day) * ch
    z = np.sqrt(r_e) * innov((H, T + burn, 1)) + np.sqrt(1 - r_e) * innov((H, T + burn, S))
    p1, p2 = phi
    g0 = (1 - p2) / ((1 + p2) * ((1 - p2) ** 2 - p1**2))
    e = scipy.signal.lfilter([np.sqrt(var_e / g0)], [1, -p1, -p2], z, axis=1)[:, burn:]
    Xh = beta + e
    Xb = Xh.reshape(hb.NB, 4, T, S).mean(1)
    return days, Xh, Xb, Xh.mean(0), beta


# ---------------------------------------------------------------- estimators and Delta

def kernel(b):
    """(H, H) row-normalised Gaussian weights in circular hour distance, bandwidth b hours."""
    d = np.abs(np.arange(H)[:, None] - np.arange(H)[None, :])
    d = np.minimum(d, H - d)
    K = np.exp(-0.5 * (d / b) ** 2)
    return K / K.sum(1, keepdims=True)


def hour_delta(days, Xh, Xb, X, fac_d, fac_b, fac_h, n_boot, rng, beta=None, test_years=nbt.TEST_YEARS, yearly=None):
    """Delta^2 per (estimator, hour) (R, S, S), same bootstrap draws in every hour; exact too if beta (H, T, S) given.
    fac_d (H, T, S) = sd_day / sd_h; fac_b (H, T, S) = sd_block / sd_h; fac_h (H, T, S) = sd_h (any common unit,
    for pooling MW departures over hours). yearly: list that receives (estimator, hour, CP, NP, noise (S,)) of the point
    estimate (per-year tracking-error sums, tracking_common.year_rows)."""
    T, S = X.shape
    Yn = len(test_years)
    year = season_year(days)
    fold = fold_index(days, test_years)
    sel = np.vstack([np.ones(Yn), rng.multinomial(Yn, np.full(Yn, 1 / Yn), size=n_boot)]).astype(float)
    D = nbt.harmonics_doy(days)

    def per_fold(arrs):
        out = np.full((T, S), np.nan)
        for i in range(Yn):
            out[fold == i] = arrs[i][fold == i]
        return out

    est_d, *_ = nbt.estimators(days, X, test_years)
    W30 = np.broadcast_to(nbt.ewma_weights(30), (Yn, S, nbt.KW + 1)).copy()
    curves_h = [[nbt.fit_curve(D, Xh[h], year < y) for y in test_years] for h in range(H)]
    curves_b = [[nbt.fit_curve(D, Xb[k], year < y) for y in test_years] for k in range(hb.NB)]
    dep_b = [[nbt.ewma(Xb[k] - curves_b[k][i], 30) for i in range(Yn)] for k in range(hb.NB)]
    # MW departures of every hour (in units of fac_h), per fold, for the kernel pooling
    depMW = [[(Xh[h] - curves_h[h][i]) * fac_h[h] for i in range(Yn)] for h in range(H)]
    Ks = {b: kernel(b) for b in BANDWIDTHS}
    d2, ex = {}, ({} if beta is not None else None)
    for h in range(H):
        k = h // 4
        tgt = Xh[h]
        ch = per_fold(curves_h[h])
        sources = {"own": tgt, "day": X * fac_d[h], "block": Xb[k] * fac_b[h]}
        est = {"(a) day c+e30": (est_d["curve+ewma 30"]["i"][0] * fac_d[h], W30, "day"),
               "(c) block c+e30": (per_fold([(curves_b[k][i] + dep_b[k][i]) for i in range(Yn)]) * fac_b[h], W30, "block"),
               "(g) hour curve+block e30": (ch + per_fold(dep_b[k]) * fac_b[h], W30, "block")}
        for hl in HALF_LIVES:
            est[f"(f) hour c+e {hl:g}"] = (per_fold([curves_h[h][i] + nbt.ewma(tgt - curves_h[h][i], hl) for i in range(Yn)]),
                                         np.broadcast_to(nbt.ewma_weights(hl), (Yn, S, nbt.KW + 1)).copy(), "own")
        for b, K in Ks.items():
            pooled_dep = [sum(K[h, j] * depMW[j][i] for j in range(H)) / fac_h[h] for i in range(Yn)]
            est[f"(h) hour curve+kernel e30 b={b:g}"] = (ch + per_fold([nbt.ewma(p, 30) for p in pooled_dep]), W30, f"k{b:g}")
            sources[f"k{b:g}"] = sum(K[h, j] * Xh[j] * fac_h[j] for j in range(H)) / fac_h[h]
        ok = (fold >= 0)[:, None] & np.isfinite(tgt)
        for P, _, _ in est.values():
            ok &= np.isfinite(P)
        G = {}
        for sn, src in sources.items():
            J = tgt if sn == "own" else np.concatenate([tgt, src], 1)
            G[sn] = nbt.acov_sums(days, J, test_years)
        sums = {}
        for nm, (P, W, sn) in est.items():
            CP, NP = nbt.error_sums(np.where(ok, P - tgt, np.nan), fold, Yn)
            sums[nm] = (CP, NP, W, sn)
            if beta is not None:
                CPt, _ = nbt.error_sums(np.where(ok, P - beta[h], np.nan), fold, Yn)
                ex[(nm, h)] = np.einsum("ry,yzw->rzw", sel, CPt) / np.einsum("ry,yzw->rzw", sel, NP)
        acc = {nm: [] for nm in sums}
        for c in range(0, len(sel), CHUNK):
            sc = sel[c:c + CHUNK]
            gam = {sn: nbt.noise_acov(np.einsum("ry,yzwh->rzwh", sc, Gs), np.einsum("ry,yzwh->rzwh", sc, Cs))[2]
                   for sn, (Gs, Cs) in G.items()}
            noise = gam["own"][:, :, :, 0]
            if yearly is not None and c == 0:
                gy = {sn: year_gamma(Gs_) for sn, Gs_ in G.items()}
            for nm, (CP, NP, W, sn) in sums.items():
                off = 0 if sn == "own" else S
                acc[nm].append(nbt.delta2(sc, CP, NP, W, (noise, gam[sn][:, off:off + S, :S, :nbt.KW + 1]))[0])
                if yearly is not None and c == 0:
                    yearly.append((nm, h, CP, NP, np.diagonal(noise[0]), year_delta2(gy[sn], 0 if sn == "own" else S, CP, NP, W)))
        for nm in acc:
            d2[(nm, h)] = np.concatenate(acc[nm])
    return d2, ex, sel


def pooled(d2, names_est, hours=range(H), zones=Z, weights=None):
    """Per estimator: Delta^2 pooled over hours (optionally weighted per hour and series: weights (H, S)) for the
    zones (mean over zones) and total (last series), each (R,)."""
    out = {}
    for nm in names_est:
        hs = list(hours)
        dg = np.stack([np.diagonal(d2[(nm, h)], axis1=1, axis2=2) for h in hs], 1)   # (R, nh, S)
        if weights is not None:
            dg = dg * weights[hs][None]
        out[nm] = (dg[:, :, :zones].mean((1, 2)), dg[:, :, -1].mean(1) if dg.shape[2] > zones else np.full(len(dg), np.nan))
    return out


def sq(v):
    x = np.sqrt(np.maximum(v, 0))
    return x[0], np.std(x[1:], ddof=1)


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=1000)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()

    syn = []
    for s in range(N_SYN):
        sd_, Xh_, Xb_, X_, b_ = synthetic_hours(seed=SYN_SEED + s)
        one = np.ones_like(Xh_)
        d2, ex, _ = hour_delta(sd_, Xh_, Xb_, X_, one, one, one, SYN_BOOT, np.random.default_rng(s), beta=b_)
        nms = sorted({nm for nm, _ in d2})
        pr, pe = pooled(d2, nms, zones=2), pooled(ex, nms, zones=2)
        syn += [dict(seed=s, estimator=nm, recovered=pr[nm][0][0], exact=pe[nm][0][0]) for nm in nms]
    syn = pd.DataFrame(syn)
    syn.to_parquet(OUT / "hour_synthetic.parquet")

    df = load_errors()
    days, Xh, Xb, X, r_h, r_b, whole, sdd, names, mo = load_hours(df)
    cw = nbt.cell_weights(mo, days, r_h.shape[0])                            # (C,) test-year day shares
    fac_d = np.stack([1 / r_h[mo, h] for h in range(H)])                     # sd_day / sd_h  (H, T, S)
    fac_b = np.stack([r_b[mo, h // 4] / r_h[mo, h] for h in range(H)])       # sd_block / sd_h
    fac_h = np.stack([r_h[mo, h] for h in range(H)])                         # sd_h in sd_day units
    yearly = []
    d2, _, sel = hour_delta(days, Xh, Xb, X, fac_d, fac_b, fac_h, args.boot, np.random.default_rng(SEED), yearly=yearly)
    pd.concat([year_rows(CP, NP, nz, names, nbt.TEST_YEARS, dy, estimator=nm, target=h) for nm, h, CP, NP, nz, dy in yearly]
              ).to_parquet(OUT / "hour_year.parquet")
    nms = list(dict.fromkeys(nm for nm, _ in d2))
    pz = pooled(d2, nms)
    rows = []
    for (nm, h), v in d2.items():
        for s, sn in enumerate(names):
            x = np.sqrt(np.maximum(v[:, s, s], 0))
            rows.append(dict(estimator=nm, hour=h, series=sn, delta2=v[0, s, s], delta=x[0], se=np.std(x[1:], ddof=1)))
    pd.DataFrame(rows).to_parquet(OUT / "hour_delta.parquet")
    pd.concat([pd.DataFrame(dict(estimator=nm, rep=np.arange(len(a)), zones=a, total=b)) for nm, (a, b) in pz.items()]
              ).to_parquet(OUT / "hour_boot.parquet")
    rat = pd.concat([pd.DataFrame(dict(kind="hour", index=h, series=names, ratio=np.sqrt(np.tensordot(cw, r_h[:, h] ** 2, 1))))
                     for h in range(H)] +
                    [pd.DataFrame(dict(kind="block", index=k, series=names, ratio=np.sqrt(np.tensordot(cw, r_b[:, k] ** 2, 1))))
                     for k in range(hb.NB)] +
                    [pd.DataFrame(dict(kind="day/whole-record", index=0, series=names,
                                       ratio=np.sqrt(cw @ sdd**2) / whole))])
    rat.to_parquet(OUT / "hour_ratios.parquet")

    report("# Bias tracking by single hour (extension of bias_tracking / bias_hourblock)\n")
    report("Target: day t's error at hour h (local hour beginning), in units of the hour's sd for the calendar month (rms "
           "over years of the within-month-year sd of that hour's errors). Lag-2 rolling origin, test years "
           f"{nbt.TEST_YEARS[0]}-{nbt.TEST_YEARS[-1]}, noise correction per hour (jointly with the source series each "
           f"estimator draws on), year bootstrap ({args.boot} replicates, seed {SEED}; same draws in every hour). "
           "Pooled: Delta^2 averaged over the 24 hours (and all zones), then sqrt. Estimators: see the script docstring.\n")
    base = "(c) block c+e30"
    order = sorted(nms, key=lambda nm: pz[nm][0][0] + pz[nm][1][0])
    rec = order[0]
    report("## Delta pooled over the 24 hours (hour-sd units)\n")
    report("| estimator | zones | total | Delta^2 - (c), zones | Delta^2 - (c), total |")
    report("|---|---|---|---|---|")
    for nm in order:
        a, b = pz[nm]
        da, db = a - pz[base][0], b - pz[base][1]
        report(f"| {nm} | {fmt(*sq(a))} | {fmt(*sq(b))} | {da[0]:+.4f} ± {np.std(da[1:], ddof=1):.4f} | "
               f"{db[0]:+.4f} ± {np.std(db[1:], ddof=1):.4f} |")
    report(f"\n**Recommended: {rec}** (lowest pooled Delta^2, zones + total).\n")

    show = list(dict.fromkeys(["(a) day c+e30", base, rec, "(f) hour c+e 30", "(g) hour curve+block e30"]))
    report("## Delta per hour (zones pooled / total)\n")
    report("| hour | " + " | ".join(show) + " |")
    report("|---|" + "---|" * len(show))
    for h in range(H):
        cells = []
        for nm in show:
            v = d2[(nm, h)][0]
            cells.append(f"{np.sqrt(max(np.diagonal(v)[:Z].mean(), 0)):.3f} / {np.sqrt(max(v[-1, -1], 0)):.3f}")
        report(f"| {h} | " + " | ".join(cells) + " |")

    # ratios and conversion
    rh = np.sqrt(np.tensordot(cw, r_h**2, 1))                                # (H, S) rms over test-year cells
    rb = np.sqrt(np.tensordot(cw, r_b**2, 1))                                           # (NB, S)
    report("\n## Converting to MW\n")
    report("Ratios of the month sds (rms over test-year cells): sd_hour / sd_day and sd_block / sd_day, sd_day the whole-day "
           "month sd of bias_tracking; zones mean / total. Also sd_day (rms over test-year cells) / whole-record sd of "
           "the hourly errors (case118's bus sds come from whole-record zone sds).\n")
    report("| ratio | all hours (rms) | hours 16-19 (rms) |")
    report("|---|---|---|")
    pk = np.array(PEAK)
    report(f"| sd_hour / sd_day | {np.sqrt((rh[:, :Z] ** 2).mean()):.3f} / {np.sqrt((rh[:, -1] ** 2).mean()):.3f} | "
           f"{np.sqrt((rh[pk, :Z] ** 2).mean()):.3f} / {np.sqrt((rh[pk, -1] ** 2).mean()):.3f} |")
    report(f"| sd_block / sd_day | {np.sqrt((rb[:, :Z] ** 2).mean()):.3f} / {np.sqrt((rb[:, -1] ** 2).mean()):.3f} | "
           f"{np.sqrt((rb[4, :Z] ** 2).mean()):.3f} / {rb[4, -1]:.3f} |")
    wr = np.sqrt(cw @ sdd**2) / whole
    report(f"| sd_day / whole-record sd | {wr[:Z].mean():.3f} / {wr[-1]:.3f} | same |")
    w2 = rh**2                                                               # (H, S): Delta_MW^2 / sd_day^2 = Delta_h^2 r_h^2
    report("\n**Delta_MW / sd_day** (= sqrt(mean over hours of Delta_h^2 (sd_h/sd_day)^2), month ratios rms) ± se, "
           "and Delta_MW / whole-record sd (times sd_day/whole-record):\n")
    report("| estimator | all hours: zones / total | hours 16-19: zones / total | all hours / whole-record sd: zones / total |")
    report("|---|---|---|---|")
    for nm in list(dict.fromkeys([rec, base, "(a) day c+e30"])):
        a = pooled(d2, [nm], weights=w2)[nm]
        p = pooled(d2, [nm], hours=PEAK, weights=w2)[nm]
        wz, wn = (wr[:Z] ** 2).mean(), wr[-1] ** 2
        report(f"| {nm} | {fmt(*sq(a[0]))} / {fmt(*sq(a[1]))} | {fmt(*sq(p[0]))} / {fmt(*sq(p[1]))} | "
               f"{fmt(*sq(a[0] * wz))} / {fmt(*sq(a[1] * wn))} |")
    report("\nFor comparison, the whole-day tracker's Delta in sd_day units is 0.200 (zones) / 0.146 (total) for the "
           "daily mean (bias_tracking summary.md); the hourly target adds each hour's own departure.\n")

    # synthetic
    diff = (syn.recovered - syn.exact).groupby(syn.estimator)
    sm = pd.DataFrame(dict(ex=syn.groupby("estimator").exact.mean(), rc=syn.groupby("estimator").recovered.mean(),
                           dd=diff.mean(), dds=diff.std()))
    sm["z"] = sm.dd / (sm.dds / np.sqrt(N_SYN))
    report("## Synthetic check (known hour shape)\n")
    report(f"bias_hour.synthetic_hours, {N_SYN} realisations (seeds {SYN_SEED}..): 3 series (pooled over the "
           "first 2), beta_h(t) = 0.6 + 0.3 cos(2 pi h/24) + 0.2 sin(2 pi h/24) cos(season) + common slow level (AR(1), "
           "120 days, sd 0.35) + block- and hour-specific slow departures (AR(1), 60 days, sd 0.12 each); noise "
           "variance 0.8, within a day a common part (30%) plus an AR(1) chain over hours (0.85), AR(2) across days, "
           "correlated 0.3 across series; day and block series are means of their hours, all sd factors 1. Exact: "
           "mean (beta_hat - beta_h)^2. Recovered - exact ± se over realisations.\n")
    report("| estimator | exact Delta | recovered Delta | recovered - exact Delta^2 | z |")
    report("|---|---|---|---|---|")
    for nm, q in sm.sort_values("ex").iterrows():
        report(f"| {nm} | {np.sqrt(q.ex):.3f} | {np.sqrt(max(q.rc, 0)):.3f} | {q.dd:+.4f} ± {q.dds / np.sqrt(N_SYN):.4f} | {q.z:+.1f} |")
    report(f"\nmax |z| = {sm.z.abs().max():.1f} over {len(sm)} estimators.\n")
    report(f"Run time: {time.perf_counter() - t0:.0f} s. No OPF solves.")
    (OUT / "hour_summary.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
