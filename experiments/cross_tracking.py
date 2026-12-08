"""Correlation between the tracking errors of different NYISO error-model parameters in the same zone.

For each zone, the tracking errors of the bias b, the log spread log s, the tail index 1/nu and the skewness g are
e_p(t) = estimate_p(t) - target_p(t), each parameter tracked by the whole-day tracker the notes recommend:
bias curve+ewma 30 (bias_tracking), log s ewma 60 (spread_tracking), 1/nu and g ewma 365
(shape_tracking). The target is the parameter itself, not the noisy daily observation, so the between-parameter
Delta^2 is, as in bias_tracking's between-zone section,

    Delta_pq = cross MSE(estimate_p - y_p, estimate_q - y_q) - Cov(eps_p, eps_q)_target + C_pq + C_qp,
    C_pq = sum_k w_p(k) Cov(y_p(t - k), eps_q,target),

with y the daily observations and eps their short-memory noise. The observations of the four parameters are columns
of one (T, 4 S) matrix; the noise cross-covariance between parameters at each lag is estimated from it exactly as the
existing studies estimate a series' own noise autocovariance, either 'quadratic' (nbt.noise_acov: autocovariance of
y about the all-years seasonal curve minus a quadratic fitted over lags 15-90, lags <= 14 counted as noise) or 'local'
(nsh.local_gamma: lag products about a centred 61-day mean, deconvolved for the centring). Same-zone correlation:
mean over zones of Delta_pq / sqrt(mean Delta_pp x mean Delta_qq) (zones pooled, as rbar), and the total's own.

Observations are read from the saved daily files of the two studies (results/<DATASET>_spread_tracking/daily.parquet:
x, y; results/<DATASET>_shape_tracking/daily.parquet: y_inv_nu, y_g), period season-years, test years period.TEST_YEARS, rolling
origin, lag 2, year bootstrap (seed SEED). Synthetic check: observations = slow truth + AR(2) noise with known
correlations between parameters, recovered against the exact Delta^2 computed from the truth (seeds SYN_SEED + k).

Writes results/<DATASET>_cross_tracking/: corr.parquet (point, se per pair, target, noise method), boot.parquet
(per-replicate pooled correlations), cross_zone.parquet, synthetic.parquet, summary.md.

Run:  uv run python experiments/cross_tracking.py [--boot 1000] [--syn 30]
"""

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.signal

from experiments import bias_tracking as nbt
from experiments import shape_tracking as nsh
from experiments import spread_tracking as nst
from experiments.dataset import NAME, PARAMS_DIR, TOTAL, ZONES, load_errors
from experiments.tracking_common import make_report
from experiments.period import YEARS, calendar, fold_index

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / f"{NAME}_cross_tracking"
SEED = 20261231
SYN_SEED = 20261232
N_SYN = 30
SYN_BOOT = 200
PARAMS = ["bias", "log_s", "inv_nu", "g"]
LABEL = {"bias": "bias", "log_s": "log s", "inv_nu": "1/nu", "g": "g"}
TRACKER = {"bias": "curve+ewma 30", "log_s": "ewma 60", "inv_nu": "ewma 365", "g": "ewma 365"}
PAIRS = [("bias", "log_s"), ("bias", "inv_nu"), ("log_s", "inv_nu"), ("bias", "g"), ("log_s", "g")]
NOISE = ["quadratic", "local"]
NAMES = ZONES + [TOTAL]
Z = len(ZONES)
TARGETS = nbt.TARGETS

LINES = []


report = make_report(LINES, flush=True)


def fmt(v, se, d=3):
    """'+v ± se', or 'n/a' (no se) when v is undefined (a recovered diagonal Delta^2 <= 0)."""
    return f"{v:+.{d}f} ± {se:.{d}f}" if np.isfinite(v) else "n/a"


# ---------------------------------------------------------------- data and trackers

def load_obs():
    """days (full calendar) and {param: daily observation (T, S)}, series NAMES, from the saved daily files."""
    sp = pd.read_parquet(ROOT / f"{NAME}_spread_tracking" / "daily.parquet")
    sh = pd.read_parquet(ROOT / f"{NAME}_shape_tracking" / "daily.parquet")
    days = pd.date_range(sp.date.min(), sp.date.max())

    def wide(df, col):
        return df.pivot(index="date", columns="series", values=col)[NAMES].reindex(days).to_numpy()
    return days, {"bias": wide(sp, "x"), "log_s": wide(sp, "y"), "inv_nu": wide(sh, "y_inv_nu"), "g": wide(sh, "y_g")}


def tracker(days, Y, name, test_years=nbt.TEST_YEARS):
    """'ewma h' or 'curve+ewma h' of each column of Y (T, S): target -> (estimate (T, S), lag weights (Yn, S, KW + 1))."""
    h = int(name.split()[-1])
    return nst.simple_estimators(days, Y, [h], curve=name.startswith("curve"), test_years=test_years)[name]


def stack(days, Ys, trackers, test_years=nbt.TEST_YEARS):
    """Columns of the parameters side by side: Y (T, nP S) and est {'tracker': target -> (P (T, nP S),
    W (Yn, nP S, KW + 1))}, parameter p's series in columns p S .. p S + S - 1."""
    ests = [tracker(days, Ys[p], trackers[p], test_years) for p in Ys]
    est = {tg: (np.hstack([e[tg][0] for e in ests]), np.concatenate([e[tg][1] for e in ests], 1)) for tg in TARGETS}
    return np.hstack(list(Ys.values())), {"tracker": est}


def noise_fn(days, Y, method, test_years=nbt.TEST_YEARS):
    """sel (R, Yn) -> noise autocovariance gamma (R, S, S, K + 1), gamma_zw(d) = Cov(eps_z(s), eps_w(s + d)), from
    the year-weighted lag products of Y (T, S): 'quadratic' (nbt.noise_acov) or 'local' (nsh.local_gamma)."""
    if method == "local":
        G, C = nsh.local_sums(days, Y, test_years)
        return lambda sc: nsh.local_gamma(np.einsum("ry,yzwh->rzwh", sc, G), np.einsum("ry,yzwh->rzwh", sc, C))
    G, C = nbt.acov_sums(days, Y, test_years)
    return lambda sc: nbt.noise_acov(np.einsum("ry,yzwh->rzwh", sc, G), np.einsum("ry,yzwh->rzwh", sc, C))[2]


def cross_delta(days, Y, est, sel, method, test_years=nbt.TEST_YEARS):
    """Delta^2 matrices (R, S, S) per target for the year multiplicities sel (R, Yn), as nst.light_delta (same days:
    test years where the target and the estimate are finite, per column) with the noise method switch. Also the
    point noise autocovariance gamma (S, S, K + 1)."""
    Yn = len(test_years)
    fold = fold_index(days, test_years)
    targ = {"i": Y, "ii": nbt.forward(Y)}
    sums = {}
    for tg in TARGETS:
        P, W = est["tracker"][tg]
        ok = (fold >= 0)[:, None] & np.isfinite(targ[tg]) & np.isfinite(P)
        sums[tg] = (*nbt.error_sums(np.where(ok, P - targ[tg], np.nan), fold, Yn), W)
    gam_of = noise_fn(days, Y, method, test_years)
    out = {tg: [] for tg in TARGETS}
    for c in range(0, len(sel), nst.CHUNK):
        sc = sel[c:c + nst.CHUNK]
        nt = nst.light_noise_terms(gam_of(sc), tuple(TARGETS))
        for tg, (CP, NP, W) in sums.items():
            out[tg].append(nbt.delta2(sc, CP, NP, W, nt[tg])[0])
    return {tg: np.concatenate(v) for tg, v in out.items()}, gam_of(sel[:1])[0]


def same_zone(d2, p, q, S, zones=Z):
    """Same-zone correlation of parameters p, q (block indices) from Delta^2 (R, nP S, nP S): zones pooled,
    mean_z D_pq,zz / sqrt(mean_z D_pp,zz mean_z D_qq,zz), and total (series S - 1) D_pq / sqrt(D_pp D_qq). Each (R,);
    nan where a diagonal is <= 0."""
    dg = np.diagonal(d2, axis1=1, axis2=2)
    a, b = p * S + np.arange(zones), q * S + np.arange(zones)
    num = d2[:, a, b].mean(1)
    den = dg[:, a].mean(1) * dg[:, b].mean(1)
    n = p * S + S - 1, q * S + S - 1
    nden = dg[:, n[0]] * dg[:, n[1]]
    with np.errstate(invalid="ignore"):
        return (np.where(den > 0, num / np.sqrt(np.abs(den)), np.nan),
                np.where(nden > 0, d2[:, n[0], n[1]] / np.sqrt(np.abs(nden)), np.nan))


def cross_zone(d2, p, q, S, groups, zones=Z):
    """Between-zone correlation of p in zone i with q in zone j (i != j, both orders), pooled within each group of
    unordered zone pairs: mean over the group's ordered pairs of D_pi,qj / sqrt(mean_z D_pp,zz mean_z D_qq,zz).
    groups: list of index arrays into the zone pairs (i < j) in np.triu_indices order. Returns (R, n_groups)."""
    i, j = np.triu_indices(zones, 1)
    dg = np.diagonal(d2, axis1=1, axis2=2)
    den = np.sqrt(np.abs(dg[:, p * S:p * S + zones].mean(1) * dg[:, q * S:q * S + zones].mean(1)))
    v = (d2[:, p * S + i, q * S + j] + d2[:, p * S + j, q * S + i]) / 2
    return np.stack([v[:, g].mean(1) for g in groups], 1) / den[:, None]


# ---------------------------------------------------------------- synthetic check

SYN_SPEC = {                     # slow truth: AR(1) time constant (days), sd, seasonal amplitude, mean; noise AR(2)
    "bias": dict(tau=120.0, sd=0.35, amp=0.30, mean=0.6, phi=(0.45, -0.10), var_e=0.50),
    "log_s": dict(tau=60.0, sd=0.15, amp=0.08, mean=-0.2, phi=(0.28, 0.03), var_e=0.22),
    "inv_nu": dict(tau=180.0, sd=0.03, amp=0.025, mean=0.13, phi=(0.21, -0.03), var_e=0.24),
    # g: noise gamma(0) 0.049, r_1 0.28, r_2 0.03 as on the data (shape_tracking); slow part as its synthetic
    "g": dict(tau=365.0, sd=0.02, amp=0.005, mean=0.01, phi=(0.29, -0.05), var_e=0.049),
}
# between parameters of a series, order bias, log s, 1/nu, g; bias-g noise +0.3 as the data's lag-0 noise corr (+0.31)
SYN_R_SLOW = np.array([[1.0, -0.5, 0.3, 0.3], [-0.5, 1.0, 0.3, -0.2], [0.3, 0.3, 1.0, 0.1], [0.3, -0.2, 0.1, 1.0]])
SYN_R_NOISE = np.array([[1.0, 0.4, 0.2, 0.3], [0.4, 1.0, -0.2, -0.05], [0.2, -0.2, 1.0, 0.0], [0.3, -0.05, 0.0, 1.0]])
SYN_TRACKER = {"bias": "curve+ewma 30", "log_s": "ewma 60", "inv_nu": "ewma 365", "g": "ewma 365"}


def kron_normal(rng, n, Rp, r_s, S):
    """Standard normals (n, nP S) with correlation Rp (between parameters) x equicorrelation r_s (between series),
    column p S + s."""
    Rs = np.full((S, S), r_s) + (1 - r_s) * np.eye(S)
    L = np.kron(np.linalg.cholesky(Rp), np.linalg.cholesky(Rs))
    return rng.standard_normal((n, L.shape[0])) @ L.T


def synthetic_cross(seed, years=YEARS, S=Z, spec=SYN_SPEC, R_slow=SYN_R_SLOW, R_noise=SYN_R_NOISE,
                    r_slow=0.4, r_noise=0.3):
    """Daily observations y_p = truth_p + eps_p per parameter p (spec order) and series. truth_p = mean + amp
    cos(season) + AR(1) (tau, sd); eps_p AR(2) (phi) of variance var_e. Innovations correlated R_slow (slow) and
    R_noise (noise) between the parameters of a series, r_slow / r_noise between series. The noise AR(2) differs by
    parameter, so the noise cross-covariance is asymmetric in the lag. Returns days, {p: y (T, S)}, {p: truth (T, S)}."""
    rng = np.random.default_rng(seed)
    days = calendar(years)
    T, burn = len(days), 2000
    ua = kron_normal(rng, T + burn, R_slow, r_slow, S)
    ue = kron_normal(rng, T + burn, R_noise, r_noise, S)
    tt = 2 * np.pi * (days.day_of_year.to_numpy() - 0.5) / 365.25
    Y, truth = {}, {}
    for k, (p, c) in enumerate(spec.items()):
        cols = slice(k * S, (k + 1) * S)
        pa = np.exp(-1 / c["tau"])
        a = scipy.signal.lfilter([np.sqrt(1 - pa**2) * c["sd"]], [1, -pa], ua[:, cols], axis=0)[burn:]
        p1, p2 = c["phi"]
        g0 = (1 - p2) / ((1 + p2) * ((1 - p2) ** 2 - p1**2))
        e = scipy.signal.lfilter([np.sqrt(c["var_e"] / g0)], [1, -p1, -p2], ue[:, cols], axis=0)[burn:]
        truth[p] = c["mean"] + c["amp"] * np.cos(tt)[:, None] + a
        Y[p] = truth[p] + e
    return days, Y, truth


def synthetic_pairs(spec=SYN_SPEC):
    return [(a, b) for k, a in enumerate(spec) for b in list(spec)[k + 1:]]


def synthetic_check(n_syn, n_boot=SYN_BOOT, S=Z):
    """Recovered (both noise methods) against exact same-zone pooled correlation and Delta^2_pq, n_syn replicates of
    synthetic_cross. DataFrame, one row per replicate, pair, target, method."""
    rows = []
    plist = list(SYN_SPEC)
    for k in range(n_syn):
        days, Ys, truth = synthetic_cross(SYN_SEED + k, S=S)
        Y, est = stack(days, Ys, SYN_TRACKER)
        Yn = len(nbt.TEST_YEARS)
        sel = np.vstack([np.ones(Yn), np.random.default_rng([SYN_SEED, k]).multinomial(
            Yn, np.full(Yn, 1 / Yn), size=n_boot)]).astype(float)
        ex = nst.light_exact(days, Y, np.hstack(list(truth.values())), est, sel[:1])
        for m in NOISE:
            d2, _ = cross_delta(days, Y, est, sel, m)
            for tg in TARGETS:
                for a, b in synthetic_pairs():
                    p, q = plist.index(a), plist.index(b)
                    rc, _ = same_zone(d2[tg], p, q, S)
                    ec, _ = same_zone(ex[("tracker", tg)], p, q, S)
                    i = np.arange(S)
                    e = ex[("tracker", tg)][0]
                    den = np.sqrt(np.diagonal(e)[p * S + i].mean() * np.diagonal(e)[q * S + i].mean())
                    rows.append(dict(replicate=k, seed=SYN_SEED + k, pair=f"{a}|{b}", target=tg, noise=m,
                                     recovered=rc[0], exact=ec[0], boot_se=nbt.robust_se(rc[1:, None])[0],
                                     d2_rec=d2[tg][0, p * S + i, q * S + i].mean(), d2_exact=e[p * S + i, q * S + i].mean(),
                                     cross_err=(d2[tg][0, p * S + i, q * S + i].mean() - e[p * S + i, q * S + i].mean()) / den))
        print("synthetic", k, flush=True)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--syn", type=int, default=N_SYN)
    ap.add_argument("--syn-boot", type=int, default=SYN_BOOT)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    days, Ys = load_obs()
    S = len(NAMES)
    Y, est = stack(days, Ys, TRACKER)
    Yn = len(nbt.TEST_YEARS)
    sel = np.vstack([np.ones(Yn), np.random.default_rng(SEED).multinomial(Yn, np.full(Yn, 1 / Yn),
                                                                        size=args.boot)]).astype(float)
    d2, gam = {}, {}
    for m in NOISE:
        d2[m], gam[m] = cross_delta(days, Y, est, sel, m)
    print(f"real data done {time.time() - t0:.0f} s", flush=True)

    report("# Correlation between the tracking errors of different error-model parameters (NYISO, same zone)\n")
    report(f"Daily observations (season-years {YEARS[0]}-{YEARS[-1]}, all zones + total): bias x = daily mean of error / sd(series, calendar month); "
           "log s y = log(mean_h (x_h - beta_hat)^2) / 2 (results/<DATASET>_spread_tracking/daily.parquet); 1/nu and g: "
           "one-step SkewT influence means, hours standardised per (series, season-year, 4-h block) "
           "(results/<DATASET>_shape_tracking/daily.parquet). Trackers (whole-day, as the notes recommend): "
           + ", ".join(f"{LABEL[p]} {TRACKER[p]}" for p in PARAMS)
           + f". Lag 2, test years {nbt.TEST_YEARS[0]}-{nbt.TEST_YEARS[-1]}, rolling origin. Targets: (i) the parameter of day t, (ii) of days t..t+29.")
    report("")
    report("Delta_pq = cross MSE - noise cross-covariance of the targets + sum_k w_p(k) gamma_pq(k) + sum_k w_q(k) "
           "gamma_qp(k) (the between-zone construction of bias_tracking, with p, q different parameters). The four "
           "parameters' observations are columns of one matrix, so the noise cross-covariance gamma_pq(d) = "
           "Cov(eps_p(s), eps_q(s + d)), d = 0..14 (both signs of the lag, through gamma_qp), is estimated as each "
           "study estimates its own: 'quadratic' = lag products of y about the all-years seasonal curve, minus a "
           "quadratic in d fitted over d = 15-90 to the symmetrised cross-covariance (bias and spread studies); "
           "'local' = lag products about the centred 61-day mean, deconvolved for the centring (shape study). "
           "Primary: quadratic for bias-log s, local for pairs with a shape parameter. Correlation: zones pooled, "
           "mean_z Delta_pq / sqrt(mean_z Delta_pp mean_z Delta_qq); total its own ratio. "
           f"se: half the 16-84% range of the year bootstrap ({args.boot} replicates, seed {SEED}), which resamples "
           f"the {Yn} test years {min(nbt.TEST_YEARS)}-{max(nbt.TEST_YEARS)} with replacement; the noise is "
           "re-estimated in each replicate. 'n/a': undefined, a recovered diagonal Delta^2 <= 0.")

    # diagonal check against the single-parameter studies
    report("\n## Own Delta, against the single-parameter studies (zones pooled, sqrt of mean Delta^2)\n")
    report("| parameter | tracker | noise | (i) | (ii) |")
    report("|---|---|---|---|---|")
    for k, p in enumerate(PARAMS):
        for m in NOISE:
            v = [np.sqrt(np.diagonal(d2[m][tg][0])[k * S:k * S + Z].mean()) for tg in TARGETS]
            report(f"| {LABEL[p]} | {TRACKER[p]} | {m} | {v[0]:.4f} | {v[1]:.4f} |")
    report("\nSingle-parameter studies: bias curve+ewma 30 0.200 (i) / 0.221 (ii) (quadratic); log s ewma 60 0.111 (i) "
           "(quadratic); 1/nu ewma 365 0.0530 (i) / 0.0464 (ii) (local); g ewma 365 0.0289 (ii) (local).")

    # main table
    rows, boot = [], []
    for a, b in PAIRS:
        p, q = PARAMS.index(a), PARAMS.index(b)
        for m in NOISE:
            for tg in TARGETS:
                zc, nc = same_zone(d2[m][tg], p, q, S)
                g0 = gam[m][..., 0]
                gz = np.diagonal(g0)
                i = np.arange(Z)
                ncorr = g0[p * S + i, q * S + i].mean() / np.sqrt(gz[p * S + i].mean() * gz[q * S + i].mean())
                rows.append(dict(pair=f"{a}|{b}", noise=m, target=tg, primary=(m == "quadratic") == (b == "log_s"),
                                 corr=zc[0], se=nbt.robust_se(zc[1:, None])[0], nyca=nc[0],
                                 nyca_se=nbt.robust_se(nc[1:, None])[0], noise_corr0=ncorr))
                boot.append(pd.DataFrame(dict(replicate=np.arange(len(sel)), pair=f"{a}|{b}", noise=m, target=tg,
                                              zones=zc, nyca=nc)))
    tab = pd.DataFrame(rows)
    tab.to_parquet(OUT / "corr.parquet")
    pd.concat(boot).to_parquet(OUT / "boot.parquet")

    hz = tab.set_index(["pair", "noise", "target"]).loc[("bias|log_s", "quadratic", "ii")]
    report("\n## Same-zone correlation of the tracking errors\n")
    report(f"Headline, bias - log s (target ii, quadratic noise): zones pooled {fmt(hz["corr"], hz["se"], 2)}, total "
           f"{fmt(hz["nyca"], hz["nyca_se"], 2)}.")
    report("")
    report("The interval's r = -0.46 (results/<DATASET>_params/summary.md, b - log_s net) is the correlation of the slow "
           "month-to-year movements of the two parameters, after the sampling noise of the monthly fits is removed. "
           "The trackers follow those slow movements; the tracking errors are what they leave. The interval's Delta_b and "
           "Delta_s are tracking errors, so their correlation is the one in this table (about 0 for the zones), not "
           "-0.46.")
    report("")
    report("Primary noise method per pair in bold. 'noise corr': lag-0 correlation of the two observations' noise "
           "(zones pooled, point estimate), i.e. how much the correction removes.")
    report("")
    report("| pair | noise | (i) zones | (i) total | (ii) zones | (ii) total | noise corr |")
    report("|---|---|---|---|---|---|---|")
    for (pr, m), g in tab.groupby(["pair", "noise"], sort=False):
        g = g.set_index("target")
        cell = lambda tg, c: fmt(g.loc[tg, c], g.loc[tg, c + "_se" if c == "nyca" else "se"], 2)
        bold = (lambda s: f"**{s}**") if g.primary.iloc[0] else (lambda s: s)
        a, b = pr.split("|")
        report(f"| {LABEL[a]} - {LABEL[b]} | {m} | {bold(cell('i', 'corr'))} | {cell('i', 'nyca')} | "
               f"{bold(cell('ii', 'corr'))} | {cell('ii', 'nyca')} | {g.noise_corr0.iloc[0]:+.3f} |")

    # cross-zone bias - log s against distance
    pairs = pd.read_parquet(ROOT / f"{NAME}_distance" / "pairs.parquet")
    hourly = pairs[pairs.kind == "hourly"].set_index("pair")
    i, j = np.triu_indices(Z, 1)
    km = hourly.loc[[f"{ZONES[a]}|{ZONES[b]}" for a, b in zip(i, j)], "km"].to_numpy()
    edges = np.quantile(km, [0, 1 / 3, 2 / 3, 1])
    bins = np.clip(np.searchsorted(edges, km, side="right") - 1, 0, 2)
    groups = [np.flatnonzero(bins == k) for k in range(3)]
    cz_rows = []
    report("\n## Between-zone bias - log s correlation against distance\n")
    report("Zone i bias with zone j log s, both orders averaged, pooled over the zone pairs in each distance tercile "
           "(load-centre great-circle km, results/<DATASET>_distance): mean Delta_b(i),s(j) / sqrt(mean_z Delta_b mean_z "
           "Delta_s). Same zone (0 km) from the table above.")
    report("")
    report("| distance (km) | pairs | noise | (i) | (ii) |")
    report("|---|---|---|---|---|")
    for m in NOISE:
        res = {tg: cross_zone(d2[m][tg], 0, 1, S, groups) for tg in TARGETS}
        sz = {tg: same_zone(d2[m][tg], 0, 1, S)[0] for tg in TARGETS}
        report(f"| 0 | {Z} | {m} | {fmt(sz['i'][0], nbt.robust_se(sz['i'][1:, None])[0], 2)} | "
               f"{fmt(sz['ii'][0], nbt.robust_se(sz['ii'][1:, None])[0], 2)} |")
        for k in range(3):
            lo, hi = km[groups[k]].min(), km[groups[k]].max()
            se = {tg: nbt.robust_se(res[tg][1:, k:k + 1])[0] for tg in TARGETS}
            report(f"| {lo:.0f}-{hi:.0f} | {len(groups[k])} | {m} | {fmt(res['i'][0, k], se['i'], 2)} | "
                   f"{fmt(res['ii'][0, k], se['ii'], 2)} |")
            for tg in TARGETS:
                cz_rows.append(dict(noise=m, target=tg, km_lo=lo, km_hi=hi, n_pairs=len(groups[k]),
                                    corr=res[tg][0, k], se=se[tg]))
    pd.DataFrame(cz_rows).to_parquet(OUT / "cross_zone.parquet")

    # synthetic
    if args.syn > 0:
        syn = synthetic_check(args.syn, args.syn_boot)
        syn.to_parquet(OUT / "synthetic.parquet")
        report("\n## Synthetic check\n")
        sp = list(SYN_SPEC)
        ij = [(a, b) for a in range(len(sp)) for b in range(a + 1, len(sp))]
        corrs = lambda R: ", ".join(f"{LABEL[sp[a]]}-{LABEL[sp[b]]} {R[a, b]:+.2f}" for a, b in ij)
        report(f"{args.syn} replicates of synthetic_cross (11 series, season-years {YEARS[0]}-{YEARS[-1]}; seeds {SYN_SEED} + k, bootstrap "
               f"seeds [{SYN_SEED}, k], {args.syn_boot} replicates resampling the {Yn} test years): observations = "
               "slow truth (AR(1) + seasonal) + AR(2) noise, one block per parameter-like series ("
               + ", ".join(f"{LABEL[p]}: noise variance {c['var_e']}, slow sd {c['sd']}" for p, c in SYN_SPEC.items())
               + f"). Slow innovations correlated {corrs(SYN_R_SLOW)}; noise innovations {corrs(SYN_R_NOISE)} "
               "between the parameters of a series; noise AR(2) differs by parameter, so the noise cross-covariance is "
               "lag-asymmetric. Trackers as on the data. Exact: the same pooled correlation with the errors taken "
               "against the truth. The 1/nu- and g-like Delta^2 are small against their noise (as on the data), so "
               "their recovered value can be <= 0 and the correlation undefined ('n/a': share of such replicates). "
               "cross error: (recovered - exact "
               "cross Delta^2_pq) / sqrt(exact Delta^2_pp Delta^2_qq), i.e. the error of the numerator in correlation "
               "units, mean ± se over replicates. corr error: recovered - exact correlation over the defined "
               "replicates, mean ± se, and its rms; mean boot se of the recovered correlation.")
        report("")
        report("| pair | target | noise | exact corr | median recovered | n/a | cross error | corr error | rms | "
               "mean boot se |")
        report("|---|---|---|---|---|---|---|---|---|---|")
        for (pr, tg, m), g in syn.groupby(["pair", "target", "noise"], sort=False):
            dlt = (g.recovered - g.exact).dropna()
            ce = g.cross_err
            a, b = pr.split("|")
            sem = lambda v: v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan
            report(f"| {LABEL[a]} - {LABEL[b]} | {tg} | {m} | {g.exact.mean():+.3f} | {g.recovered.median():+.3f} | "
                   f"{g.recovered.isna().mean():.2f} | {fmt(ce.mean(), sem(ce), 3)} | "
                   f"{fmt(dlt.mean(), sem(dlt), 3)} | {np.sqrt((dlt**2).mean()):.3f} | {g.boot_se.mean():.3f} |")

    report(f"\nRun time {time.time() - t0:.0f} s.")
    (OUT / "summary.md").write_text("\n".join(LINES) + "\n")


if __name__ == "__main__":
    main()
