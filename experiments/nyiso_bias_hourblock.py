"""Bias tracking by 4-hour block (extension of experiments/nyiso_bias_tracking.py; the whole-day results are unchanged).

Möbius et al. (mobius2025) track the forecast bias with rolling hour-of-week means. Here the target is day t's mean
error in block k (0-3, ..., 20-23, local hour beginning), in units of that block's sd for the calendar month
(rms over years of the within-month-year sd of the block's hourly errors, per series):
  x_k,t = mean over the block's hours of error / sd_k(series, month)        (>= 3 of the 4 hours present)
Same lag-2 rolling origin, test years 2018-2025 and noise correction as nyiso_bias_tracking, with the noise
autocovariance per block. Target (i) only (day t). Estimators of x_k,t from data through t-2, years < Y for fits:
  (a) day c+e30         the whole-day curve + ewma 30 of nyiso_bias_tracking, the same MW bias for every block
                        (converted to block units: times sd_day / sd_k of the month)
  (b) block curve+day e30   block-specific seasonal curve + the whole-day ewma-30 departure (in MW, converted)
  (c) block c+e h       block curve + ewma (half-life h) of the block's own departures
  (d) block trail n     Möbius-style rolling mean of the block over the last n days (n = 91, 182, 365), and the same
                        over days of the same type only (weekday / weekend: 'wd/we trail n')
  (e) block curve+day kalman  block curve + the whole-day Kalman level (nyiso_bias_tracking's model), converted
  block curve           the block curve alone (reference)
Noise correction: Cov(beta_hat(t), eps_k(t)) = sum_l W(l) gamma(src, k; l), src the series the estimator draws on (the
block itself, or the whole-day series in block units for (a), (b), (e)), gamma from the joint noise autocovariance
of the block and whole-day series (nbt.noise_acov). For the weekday/weekend means the lag weights are taken as the
plain trailing mean's (their correction is < 0.001 at these window lengths).
Pooled: Delta^2 averaged over the 6 blocks (and the 11 zones), then sqrt; se from the same year bootstrap in every
block. Synthetic check: synthetic_blocks, a bias with a known seasonal hour shape.

Writes results/nyiso_bias_tracking/: hourblock_delta.parquet (estimator, block, series: delta2, delta, se),
hourblock_boot.parquet (pooled Delta^2 per replicate), hourblock_synthetic.parquet, hourblock_summary.md.

Run:  uv run python experiments/nyiso_bias_hourblock.py [--boot 1000]
"""

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.signal

from experiments import nyiso_bias_tracking as nbt
from experiments.nyiso_errors import ZONES

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / "nyiso_bias_tracking"
SEED = 20261221
SYN_SEED = 20261222
N_SYN = 20
SYN_BOOT = 100
BLOCKS = ["0-3", "4-7", "8-11", "12-15", "16-19", "20-23"]
NB = len(BLOCKS)
HALF_LIVES = [7, 14, 30, 60, 90]
WINDOWS = [91, 182, 365]
CHUNK = 100
Z = len(ZONES)

lines = []


def report(s=""):
    print(s)
    lines.append(s)


def fmt(v, se):
    return f"{v:.3f} ± {se:.3f}"


# ---------------------------------------------------------------- data

def load_blocks(df):
    """Block series Xb (NB, T, S) in block-month sd units, whole-day X (T, S) in day-month sd units (as
    nbt.load_daily), and the factor sd_day / sd_k per block and day (NB, T, S)."""
    days, X, names, sd_m = nbt.load_daily(df)
    w = df.pivot(index="t", columns="zone", values="error")[ZONES]
    w["NYCA"] = w[ZONES].sum(1, skipna=False)
    blk = w.index.hour.to_numpy() // 4
    day = w.index.normalize()
    Xb, fac = [], []
    for k in range(NB):
        wk = w[blk == k]
        sdk = np.sqrt((wk.groupby([wk.index.year, wk.index.month]).std(ddof=0) ** 2).groupby(level=1).mean())
        xk = wk / sdk.loc[wk.index.month].to_numpy()
        dk = day[blk == k]
        mk = xk.groupby(dk).mean().where(xk.groupby(dk).count() >= 3).reindex(days).to_numpy()
        Xb.append(mk)
        fac.append(sd_m.loc[days.month].to_numpy() / sdk.loc[days.month].to_numpy())
    return days, np.stack(Xb), X, np.stack(fac), names


def synthetic_blocks(seed=SYN_SEED, years=range(2015, 2026), S=4, tau=120.0, sd_a=0.35, r_a=0.4, sd_d=0.15,
                     tau_d=60.0, var_e=0.6, r_blk=0.5, phi=(0.45, -0.1), r_e=0.3):
    """Block series with a known bias: beta_k(t) = 0.6 + shape_k(season) + a(t) + d_k(t); a the common slow level
    (AR(1), time constant tau, sd sd_a, correlated r_a across series), d_k a smaller block-specific slow departure
    (sd sd_d, time constant tau_d), shape_k = 0.3 cos(2 pi k / 6) + 0.2 sin(2 pi k / 6) cos(season). Noise: AR(2)
    across days, correlated r_blk between blocks of a day and r_e across series, variance var_e. All sd factors 1;
    the whole-day series is the mean of the blocks. Returns days, Xb (NB, T, S), X (T, S), fac (NB, T, S), beta
    (NB, T, S)."""
    rng = np.random.default_rng(seed)
    days = pd.date_range(f"{min(years)}-01-01", f"{max(years)}-12-31")
    T, burn = len(days), 1000

    def ar1(tau_, sd_, shape, r):
        z = np.sqrt(r) * rng.standard_normal(shape[:-1] + (1,)) + np.sqrt(1 - r) * rng.standard_normal(shape)
        pa = np.exp(-1 / tau_)
        return scipy.signal.lfilter([np.sqrt(1 - pa**2) * sd_], [1, -pa], z, axis=-2)[..., burn:, :]
    a = ar1(tau, sd_a, (T + burn, S), r_a)
    d = ar1(tau_d, sd_d, (NB, T + burn, S), 0.3)
    t = 2 * np.pi * (days.day_of_year.to_numpy() - 0.5) / 365.25
    k = np.arange(NB)[:, None, None]
    shape = 0.3 * np.cos(2 * np.pi * k / NB) + 0.2 * np.sin(2 * np.pi * k / NB) * np.cos(t)[None, :, None]
    beta = 0.6 + shape + a[None] + d
    p1, p2 = phi
    g0 = (1 - p2) / ((1 + p2) * ((1 - p2) ** 2 - p1**2))
    z = (np.sqrt(r_blk) * rng.standard_normal((1, T + burn, 1)) + np.sqrt(1 - r_blk) * rng.standard_normal((NB, T + burn, 1))) * np.sqrt(r_e) \
        + np.sqrt(1 - r_e) * (np.sqrt(r_blk) * rng.standard_normal((1, T + burn, S)) + np.sqrt(1 - r_blk) * rng.standard_normal((NB, T + burn, S)))
    e = scipy.signal.lfilter([np.sqrt(var_e / g0)], [1, -p1, -p2], z, axis=1)[:, burn:]
    Xb = beta + e
    return days, Xb, Xb.mean(0), np.ones_like(Xb), beta


# ---------------------------------------------------------------- estimators

def trailing_by_type(Xk, n, typ):
    """Mean of Xk (T, S) over the days of the target day's type (typ (T,) int) within days t-n-1..t-2."""
    out = np.full(Xk.shape, np.nan)
    for c in np.unique(typ):
        m = (typ == c)[:, None] & np.isfinite(Xk)
        num = pd.DataFrame(np.where(m, Xk, 0)).rolling(n, min_periods=1).sum().to_numpy()
        cnt = pd.DataFrame(m.astype(float)).rolling(n, min_periods=1).sum().to_numpy()
        mean = nbt.lagged(np.where(cnt >= 0.5 * n * m.mean(0), num / np.maximum(cnt, 1), np.nan))
        out[typ == c] = mean[typ == c]
    return out


def block_estimators(days, Xb, X, fac, test_years=nbt.TEST_YEARS):
    """Per block k: dict name -> (estimate (T, S), lag weights (Yn, S, KW + 1), source 'own' or 'day')."""
    T, S = X.shape
    Yn = len(test_years)
    year = days.year.to_numpy()
    fold = np.full(T, -1)
    for i, y in enumerate(test_years):
        fold[year == y] = i
    est_d, *_ = nbt.estimators(days, X, test_years)
    cday = est_d["curve"]["i"][0]
    dep_e30 = est_d["curve+ewma 30"]["i"][0] - cday
    dep_kal = est_d["kalman"]["i"][0] - cday
    W_e30 = np.broadcast_to(nbt.ewma_weights(30), (Yn, S, nbt.KW + 1)).copy()
    W_kal = est_d["kalman"]["i"][1]
    zero = np.zeros((Yn, S, nbt.KW + 1))
    typ = (days.dayofweek.to_numpy() >= 5).astype(int)
    D = nbt.harmonics_doy(days)
    out = []
    for k in range(NB):
        Xk, f = Xb[k], fac[k]
        curves = [nbt.fit_curve(D, Xk, year < y) for y in test_years]
        ck = np.full((T, S), np.nan)
        for i in range(Yn):
            ck[fold == i] = curves[i][fold == i]
        e = {"(a) day c+e30": (est_d["curve+ewma 30"]["i"][0] * f, W_e30, "day"),
             "block curve": (ck, zero, "own"),
             "(b) block curve+day e30": (ck + dep_e30 * f, W_e30, "day"),
             "(e) block curve+day kalman": (ck + dep_kal * f, W_kal, "day")}
        for h in HALF_LIVES:
            P = np.full((T, S), np.nan)
            for i in range(Yn):
                P[fold == i] = (curves[i] + nbt.ewma(Xk - curves[i], h))[fold == i]
            e[f"(c) block c+e {h}"] = (P, np.broadcast_to(nbt.ewma_weights(h), (Yn, S, nbt.KW + 1)).copy(), "own")
        for n in WINDOWS:
            Wn = np.broadcast_to(nbt.trail_weights(n), (Yn, S, nbt.KW + 1)).copy()
            e[f"(d) block trail {n}"] = (nbt.trailing(Xk, n), Wn, "own")
            e[f"(d) wd/we trail {n}"] = (trailing_by_type(Xk, n, typ), Wn, "own")
        out.append(e)
    return out


# ---------------------------------------------------------------- Delta

def block_delta(days, Xb, X, fac, n_boot, rng, beta=None, test_years=nbt.TEST_YEARS):
    """Delta^2 per (estimator, block): (R, S, S) with the same bootstrap draws in every block; exact too if beta
    (NB, T, S) is given. Returns d2 {(name, k): (R, S, S)}, exact {(name, k): (R, S, S)} or None, sel."""
    S = X.shape[1]
    Yn = len(test_years)
    year = days.year.to_numpy()
    fold = np.full(len(days), -1)
    for i, y in enumerate(test_years):
        fold[year == y] = i
    sel = np.vstack([np.ones(Yn), rng.multinomial(Yn, np.full(Yn, 1 / Yn), size=n_boot)]).astype(float)
    ests = block_estimators(days, Xb, X, fac, test_years)
    d2, ex = {}, ({} if beta is not None else None)
    for k in range(NB):
        tgt = Xb[k]
        J = np.concatenate([tgt, X * fac[k]], 1)                             # block, and whole day in block units
        G, C = nbt.acov_sums(days, J, test_years)
        ok = (fold >= 0)[:, None] & np.isfinite(tgt)
        for P, _, _ in ests[k].values():
            ok &= np.isfinite(P)
        sums = {}
        for nm, (P, W, src) in ests[k].items():
            CP, NP = nbt.error_sums(np.where(ok, P - tgt, np.nan), fold, Yn)
            sums[nm] = (CP, NP, W, 0 if src == "own" else S)
            if beta is not None:
                CPt, _ = nbt.error_sums(np.where(ok, P - beta[k], np.nan), fold, Yn)
                ex[(nm, k)] = np.einsum("ry,yzw->rzw", sel, CPt) / np.einsum("ry,yzw->rzw", sel, NP)
        acc = {nm: [] for nm in sums}
        for c in range(0, len(sel), CHUNK):
            sc = sel[c:c + CHUNK]
            _, _, gam = nbt.noise_acov(np.einsum("ry,yzwh->rzwh", sc, G), np.einsum("ry,yzwh->rzwh", sc, C))
            noise = gam[:, :S, :S, 0]
            for nm, (CP, NP, W, off) in sums.items():
                Gk = gam[:, off:off + S, :S, :nbt.KW + 1]                      # Cov(source_z(t - l), eps_k,w(t))
                acc[nm].append(nbt.delta2(sc, CP, NP, W, (noise, Gk))[0])
        for nm in acc:
            d2[(nm, k)] = np.concatenate(acc[nm])
    return d2, ex, sel


def pooled(d2, names_est, blocks=range(NB), zones=Z):
    """Per estimator: pooled-over-blocks Delta^2 for the zones (mean of zone diagonals) and NYCA (last), each (R,)."""
    out = {}
    for nm in names_est:
        dz = np.mean([np.diagonal(d2[(nm, k)], axis1=1, axis2=2)[:, :zones].mean(1) for k in blocks], 0)
        dn = np.mean([d2[(nm, k)][:, -1, -1] for k in blocks], 0) if d2[(nm, 0)].shape[1] > zones else np.full(len(dz), np.nan)
        out[nm] = (dz, dn)
    return out


def sq(v):
    x = np.sqrt(np.maximum(v, 0))
    return x[0], np.std(x[1:], ddof=1)


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=1000)
    args = ap.parse_args()
    t0 = time.perf_counter()

    # synthetic check
    syn = []
    for s in range(N_SYN):
        sd_, Xb_, X_, f_, b_ = synthetic_blocks(seed=SYN_SEED + s)
        d2, ex, _ = block_delta(sd_, Xb_, X_, f_, SYN_BOOT, np.random.default_rng(s), beta=b_)
        nms = sorted({nm for nm, _ in d2})
        pr, pe = pooled(d2, nms, zones=3), pooled(ex, nms, zones=3)
        for nm in nms:
            syn.append(dict(seed=s, estimator=nm, recovered=pr[nm][0][0], exact=pe[nm][0][0],
                            boot_se=np.std(np.sqrt(np.maximum(pr[nm][0][1:], 0)), ddof=1)))
    syn = pd.DataFrame(syn)
    syn.to_parquet(OUT / "hourblock_synthetic.parquet")

    df = pd.read_parquet(ROOT / "nyiso_errors" / "errors.parquet")
    days, Xb, X, fac, names = load_blocks(df)
    d2, _, sel = block_delta(days, Xb, X, fac, args.boot, np.random.default_rng(SEED))
    nms = list(dict.fromkeys(nm for nm, _ in d2))
    pz = pooled(d2, nms)
    rows = []
    for (nm, k), v in d2.items():
        for s, sn in enumerate(names):
            x = np.sqrt(np.maximum(v[:, s, s], 0))
            rows.append(dict(estimator=nm, block=BLOCKS[k], series=sn, delta2=v[0, s, s], delta=x[0],
                             se=np.std(x[1:], ddof=1)))
        for lab, vv in (("zones", np.diagonal(v, axis1=1, axis2=2)[:, :Z].mean(1)),):
            x = np.sqrt(np.maximum(vv, 0))
            rows.append(dict(estimator=nm, block=BLOCKS[k], series=lab, delta2=vv[0], delta=x[0], se=np.std(x[1:], ddof=1)))
    delta = pd.DataFrame(rows)
    delta.to_parquet(OUT / "hourblock_delta.parquet")
    pd.concat([pd.DataFrame(dict(estimator=nm, rep=np.arange(len(a)), zones=a, NYCA=b)) for nm, (a, b) in pz.items()]
              ).to_parquet(OUT / "hourblock_boot.parquet")

    report("# Bias tracking by 4-hour block (extension of nyiso_bias_tracking)\n")
    report("Target: day t's mean error in block k (local hour beginning 0-3, ..., 20-23), in units of the block's sd for "
           "the calendar month (rms over years of the within-month-year sd of the block's hourly errors). Same lag-2 "
           f"rolling origin, test years {nbt.TEST_YEARS[0]}-{nbt.TEST_YEARS[-1]}, noise correction (noise "
           "autocovariance per block, jointly with the whole-day series for estimators that draw on it) and year "
           f"bootstrap ({args.boot} replicates, seed {SEED}; the same draws in every block). Target (i) only. All "
           "estimators scored on the same days per block. Pooled: Delta^2 averaged over the 6 blocks (and the 11 "
           "zones), then sqrt. Estimators: see the script's docstring; (a) is the current whole-day tracker applied to "
           "every block (the same MW bias in every hour).\n")
    base = "(a) day c+e30"
    report("## Delta pooled over blocks\n")
    report("Delta ± se; paired difference in Delta^2 against (a) ± se (negative: better than the whole-day tracker).\n")
    report("| estimator | zones | NYCA | Delta^2 - (a), zones | Delta^2 - (a), NYCA |")
    report("|---|---|---|---|---|")
    order = sorted(nms, key=lambda nm: pz[nm][0][0] + pz[nm][1][0])
    for nm in order:
        a, b = pz[nm]
        da, db = a - pz[base][0], b - pz[base][1]
        report(f"| {nm} | {fmt(*sq(a))} | {fmt(*sq(b))} | {da[0]:+.4f} ± {np.std(da[1:], ddof=1):.4f} | "
               f"{db[0]:+.4f} ± {np.std(db[1:], ddof=1):.4f} |")
    rec = order[0]
    report(f"\n**Recommended: {rec}** (lowest pooled Delta^2, zones + NYCA).\n")

    # weekday/weekend
    report("**Weekday/weekend split** (Delta^2 of the split minus the plain rolling mean, same window):\n")
    report("| window (days) | zones | NYCA |")
    report("|---|---|---|")
    for n in WINDOWS:
        a = pz[f"(d) wd/we trail {n}"]
        b = pz[f"(d) block trail {n}"]
        report(f"| {n} | {a[0][0] - b[0][0]:+.4f} ± {np.std(a[0][1:] - b[0][1:], ddof=1):.4f} | "
               f"{a[1][0] - b[1][0]:+.4f} ± {np.std(a[1][1:] - b[1][1:], ddof=1):.4f} |")

    # per block
    show = list(dict.fromkeys([base, "(b) block curve+day e30", "(e) block curve+day kalman", rec,
                               "(d) block trail 91", "(d) wd/we trail 91"]))
    report("\n## Delta per block (zones pooled / NYCA)\n")
    report("| block | " + " | ".join(show) + " | gain of the recommended over (a), Delta (zones / NYCA) |")
    report("|---|" + "---|" * (len(show) + 1))
    gains = []
    for k in range(NB):
        cells = []
        for nm in show:
            v = d2[(nm, k)][0]
            cells.append(f"{np.sqrt(max(np.diagonal(v)[:Z].mean(), 0)):.3f} / {np.sqrt(max(v[-1, -1], 0)):.3f}")
        va, vr = d2[(base, k)][0], d2[(rec, k)][0]
        gz = np.sqrt(max(np.diagonal(va)[:Z].mean(), 0)) - np.sqrt(max(np.diagonal(vr)[:Z].mean(), 0))
        gn = np.sqrt(max(va[-1, -1], 0)) - np.sqrt(max(vr[-1, -1], 0))
        gains.append((BLOCKS[k], gz, gn))
        report(f"| {BLOCKS[k]} | " + " | ".join(cells) + f" | {gz:+.3f} / {gn:+.3f} |")
    gk = max(gains, key=lambda g: g[1] + g[2])
    report(f"\nLargest gain of {rec} over (a): block {gk[0]} ({gk[1]:+.3f} zones, {gk[2]:+.3f} NYCA in Delta).\n")

    # synthetic
    g = syn.groupby("estimator")
    sm = g.agg(ex=("exact", "mean"), rc=("recovered", "mean"), dd=("recovered", lambda v: 0), bse=("boot_se", "mean"))
    diff = (syn.recovered - syn.exact).groupby(syn.estimator)
    sm["dd"], sm["dds"] = diff.mean(), diff.std()
    sm["z"] = sm.dd / (sm.dds / np.sqrt(N_SYN))
    report("## Synthetic check (known hour shape)\n")
    report(f"nyiso_bias_hourblock.synthetic_blocks, {N_SYN} realisations (seeds {SYN_SEED}..): 4 series, 6 blocks, "
           "beta_k(t) = 0.6 + 0.3 cos(2 pi k/6) + 0.2 sin(2 pi k/6) cos(season) + common slow level (AR(1), 120 days, "
           "sd 0.35) + block-specific slow departure (AR(1), 60 days, sd 0.15); noise AR(2) across days (variance 0.6), "
           "correlated 0.5 between blocks and 0.3 across series; whole-day series = mean of the blocks. Exact: mean "
           "(beta_hat - beta_k)^2. Pooled over blocks and the first 3 series; recovered - exact ± se over realisations.\n")
    report("| estimator | exact Delta | recovered Delta | recovered - exact Delta^2 | z |")
    report("|---|---|---|---|---|")
    for nm, q in sm.sort_values("ex").iterrows():
        report(f"| {nm} | {np.sqrt(q.ex):.3f} | {np.sqrt(max(q.rc, 0)):.3f} | {q.dd:+.4f} ± {q.dds / np.sqrt(N_SYN):.4f} | {q.z:+.1f} |")
    report(f"\nmax |z| = {sm.z.abs().max():.1f} over {len(sm)} estimators.\n")
    report(f"Run time: {time.perf_counter() - t0:.0f} s. No OPF solves.")
    (OUT / "hourblock_summary.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
