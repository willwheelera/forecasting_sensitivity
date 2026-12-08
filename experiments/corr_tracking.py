"""How well can a day-ahead operator know the current between-zone correlation of the load-forecast errors from recent data?

Sibling of experiments/bias_tracking.py, spread_tracking.py and shape_tracking.py: same lag (estimate for day t from
data through t-2), test years (period.TEST_YEARS), rolling origin, targets ((i) the parameter on day t, (ii) its mean
over days t..t+29), Delta^2 = MSE - noise + 2 Cov(estimate, target noise) with noise memory <= 14 days, and bootstrap
over whole test years. Only the daily series differs; one series per zone pair (P = Z(Z-1)/2), no total.

Daily observation per zone pair (i, j):
  x_h = error_h (MW) / sd(zone, calendar month)                 (spread_tracking.load_hourly)
  z_h = (x_h - beta_hat_t) / s_hat_t                            beta_hat, s_hat: tracked bias and spread through t-2
  r_t = mean_h z_i z_j / sqrt(mean_h z_i^2 mean_h z_j^2)        the day's 24-hour sample correlation
  y_t = atanh(r_t)                                              its Fisher z (spread_tracking.fisher_obs)
s_hat is constant within the day, so it cancels from r_t: the Fisher z needs only the tracked bias (curve + ewma 30
through t-2, spread_tracking.tracked_bias), and an error in the tracked spread cannot enter it. The alternative, the
mean product y_t = mean_h z_i z_j (E = rho s_i s_j / (s_hat_i s_hat_j)), does depend on s_hat (here exp of curve +
ewma 30 of spread_tracking's log observation). It inherits the heavy tails of the hourly errors, as spread_tracking's
squared-error influence value did: its excess kurtosis over pairs is in the tens to hundreds (summary.md; kurtosis is
scale-free, so the level of s_hat does not matter), against about 0 for the Fisher z (bounded |r| <= 1, and atanh
nearly symmetrises it). The Fisher z is the primary observation; the product is reported only through its kurtosis.

What is tracked. The 24 hours are autocorrelated (hourly AR near 0.9 plus a common daily part), so y_t is far noisier
than 1/(24 - 3), and its mean is not atanh(rho_t): within-day dependence and the error of beta_hat (which adds
d_i d_j to the cross moment and d_i^2 to the squares) both shift it. The parameter is theta_t, the slowly varying part
of E[y_t], which the noise correction separates from the day-to-day noise; every Delta is in Fisher units of theta.
The noise variance and autocovariance over days are estimated from the data by the quadratic slow-part method of
bias_tracking (nbt.noise_acov), as for spread_tracking. beta_hat uses x through t-2, so y_t's noise is also linked to
earlier days through beta_hat; that link is spread over the ewma's memory (half-life 30 days) and its share of any one
lag is small, and the synthetic check below includes it. shape_tracking's local 61-day noise method is not used on
real data: on the synthetic check it is biased low in Delta^2 (summary.md), because a slowly varying correlation
(time constant 60 days) still moves within a 61-day window and local_gamma counts that movement as noise.

Correlation units. Delta_rho = Delta / g'(rho), g(rho) = E[y | rho] from spread_tracking.rho_lookup (no bias,
synthetic within-day dependence), at the pair's hourly correlation rho (mean over calendar months). g' is about 1.2
atanh'(rho) on the lookup, so Delta (1 - rho^2) would overstate Delta_rho by about 20%. The lookup's dependence
structure is not fitted to the data; Delta_rho is a conversion of scale, Delta is the measured quantity.

Estimators: bias_tracking's full set (zero, trail n, month last year, curve, ewma h, curve+ewma h, shrink, reg30,
reg3, blup) plus long-run (shape_tracking.long_run). The Kalman filter (bias_tracking) is evaluated separately on the
pairs where its estimates and lag weights are finite in every fold ('where it fits'), against long-run and the best
estimator on the same pairs.

Synthetic check (spread_tracking.synthetic_rho with a slow bias SYN_BIAS, in sd units): 4 series, hourly u_i = l_i f +
sqrt(1 - l_i^2) e_i with loadings 0.55 + AR(1) (time constant 60 days, sd 0.12), so rho_ij = l_i l_j varies slowly
and is known; x = u + bias, centred by tracked_bias through t-2 as the real data. Truth g(rho_t) from the 20000-day
lookup (seed nst.SYN_SEED + 2). Recovered (no access to the truth) against the exact pooled Delta^2, for the quadratic
noise method and, as a diagnostic, the local 61-day method.

Writes results/<dataset>_corr_tracking/:
  daily.parquet      date, pair, y (Fisher z), prod (mean product)
  delta.parquet      estimator, target, series (pair 'A|B', 'pairs' = pooled): mse, noise, cov, delta2, delta, se_delta,
                     delta_rho, delta_rho_se, rbar, rbar_se, d2_vs_longrun(_se), d2_vs_best(_se) (paired)
  boot.parquet       estimator, target, rep (0 = point): pooled Delta^2, rbar
  kalman.parquet     the Kalman comparison (pooled over the pairs where it fits)
  noise.parquet      pair, lag, noise autocovariance (quadratic, point)
  synthetic.parquet  seed, noise_method, estimator, target: exact and recovered pooled Delta^2, bootstrap se
  summary.md

Run:  DATASET=nyiso uv run python experiments/corr_tracking.py [--boot 1000] [--syn 20]
"""

import argparse
import time
from pathlib import Path

import functools

import numpy as np
import pandas as pd

from experiments.tracking_common import fmt, make_report
from experiments import bias_tracking as nbt
from experiments import shape_tracking as nsh
from experiments import spread_tracking as nst
from experiments.dataset import NAME, ZONES, load_errors
from experiments.period import TEST_YEARS, fold_index, season_year

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / f"{NAME}_corr_tracking"
SEED = 20261231
SYN_SEED = 20261232
N_SYN = 20
SYN_BOOT = 50
SYN_BIAS = dict(mean=0.3, amp=0.15, tau=120.0, sd=0.2)
TARGETS = nbt.TARGETS
PAIRS = nst.PAIRS
KEYS = [f"{ZONES[a]}|{ZONES[b]}" for a, b in PAIRS]
SYN_METHODS = {"quadratic": dict(noise="quadratic"), "local 61": dict(noise="local", L=61)}
SYN_EST = ["long-run", "curve", "trail 90", "ewma 30", "ewma 90", "ewma 365", "curve+ewma 90"]
lines = []


report = make_report(lines)


fmt = functools.partial(fmt, d=4)


# ---------------------------------------------------------------- daily observations

def tracked_spread(days, X, Q, bh):
    """s_hat (T, Z) = exp(curve + ewma 30 through t-2 of log(mean_h (x - beta_hat)^2) / 2) (nst.tracked_bias)."""
    return np.exp(nst.tracked_bias(days, np.log(nst.mean_sq(X, Q, bh)) / 2))


def product_obs(X, Q, P, bh, sh):
    """Mean product mean_h z_i z_j of z = (x - beta_hat) / s_hat for PAIRS (T, P): nst.cross_mean / (s_hat_i s_hat_j)."""
    i, j = np.array(PAIRS).T
    return nst.cross_mean(X, P, bh) / (sh[:, i] * sh[:, j])


# ---------------------------------------------------------------- estimators and Delta

def estimators(days, Y, test_years=TEST_YEARS):
    """bias_tracking's estimators of each column of Y (T, S) plus long-run. Returns est (name -> target ->
    (estimate (T, S), lag weights (Yn, S, KW + 1))) without the Kalman filter, and the Kalman entry separately."""
    est = nbt.estimators(days, Y, test_years)[0]
    kal = est.pop("kalman")
    lr = nsh.long_run(days, Y, test_years)
    est["long-run"] = {tg: lr for tg in TARGETS}
    return est, kal


def kalman_fits(days, kal, test_years=TEST_YEARS):
    """Series (S,) bool where the Kalman estimates are finite on every test day and its lag weights are finite,
    both targets."""
    fold = fold_index(days, test_years)
    fit = True
    for tg in TARGETS:
        fit = fit & np.isfinite(kal[tg][0][fold >= 0]).all(0) & np.isfinite(kal[tg][1]).all((0, 2))
    return fit


def sqrt_se(v):
    """se of sqrt(Delta^2) over bootstrap replicates (R - 1, ...)."""
    return np.std(np.sqrt(np.maximum(v, 0)), ddof=1, axis=0)


def delta_rows(r, names, a1, exclude=()):
    """Rows of delta.parquet and boot.parquet from shape_tracking.run(reduce=True). a1 (S,): 1 / g'(rho) per series
    (Fisher -> rho). Best per target over estimators not in exclude."""
    d2, pz = r["d2"], r["pooled"]
    best = {tg: min((k for k in d2 if k[1] == tg and k[0] not in exclude), key=lambda k: pz[k][0][0])[0]
            for tg in TARGETS}
    rows, boot = [], []
    for (nm, tg), v in d2.items():
        lr, bs = d2[("long-run", tg)], d2[(best[tg], tg)]
        mse, noi, cov = r["parts"][(nm, tg)]
        base = dict(estimator=nm, target=tg)
        for s, key in enumerate(names):
            dl, db = v[:, s] - lr[:, s], v[:, s] - bs[:, s]
            rows.append(dict(base, series=key, mse=mse[s], noise=noi[s], cov=cov[s], delta2=v[0, s],
                             delta=np.sqrt(max(v[0, s], 0)), se_delta=sqrt_se(v[1:, s]),
                             delta_rho=np.sqrt(max(v[0, s], 0)) * a1[s], delta_rho_se=sqrt_se(v[1:, s]) * a1[s],
                             rbar=np.nan, rbar_se=np.nan,
                             d2_vs_longrun=dl[0], d2_vs_longrun_se=np.std(dl[1:], ddof=1),
                             d2_vs_best=db[0], d2_vs_best_se=np.std(db[1:], ddof=1)))
        p, rb = pz[(nm, tg)]
        dl, db = p - pz[("long-run", tg)][0], p - pz[(best[tg], tg)][0]
        rho_units = (v * a1**2).mean(1)
        rows.append(dict(base, series="pairs", mse=mse.mean(), noise=noi.mean(), cov=cov.mean(), delta2=p[0],
                         delta=np.sqrt(max(p[0], 0)), se_delta=sqrt_se(p[1:]), delta_rho=np.sqrt(max(rho_units[0], 0)),
                         delta_rho_se=sqrt_se(rho_units[1:]), rbar=rb[0], rbar_se=nbt.robust_se(rb[1:, None])[0],
                         d2_vs_longrun=dl[0], d2_vs_longrun_se=np.std(dl[1:], ddof=1),
                         d2_vs_best=db[0], d2_vs_best_se=np.std(db[1:], ddof=1)))
        boot.append(pd.DataFrame(dict(base, rep=np.arange(len(p)), pairs=p, rbar=rb)))
    return pd.DataFrame(rows), pd.concat(boot), best


# ---------------------------------------------------------------- synthetic check

def synthetic_check(n_syn, n_boot=SYN_BOOT):
    """Recovered against exact pooled Delta^2 on n_syn realisations of spread_tracking.synthetic_rho with bias
    SYN_BIAS (seeds SYN_SEED + k, bootstrap seeds [SYN_SEED, k, method]). Returns rows and the lookup (grid, g)."""
    lookup = nst.rho_lookup()
    rows = []
    for k in range(n_syn):
        days, obs, truth = nst.synthetic_rho(SYN_SEED + k, lookup, bias=SYN_BIAS)
        est, kal = estimators(days, obs)
        est = {nm: v for nm, v in est.items() if nm in SYN_EST}
        if kalman_fits(days, kal).all():
            est["kalman"] = kal
        for mi, (method, kw) in enumerate(SYN_METHODS.items()):
            r = nsh.run(days, obs, n_boot, np.random.default_rng([SYN_SEED, k, mi]), truth=truth, est=est,
                        reduce=True, **kw)
            for key, v in r["d2"].items():
                rec, ex = v.mean(1), r["exact"][key].mean(1)
                rows.append(dict(seed=SYN_SEED + k, noise_method=method, estimator=key[0], target=key[1],
                                 exact=ex[0], recovered=rec[0], diff=rec[0] - ex[0], boot_se=np.std(rec[1:], ddof=1)))
    return pd.DataFrame(rows), lookup


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--syn", type=int, default=N_SYN)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()

    days, X, Q, sd_m, cov_m, P = nst.load_hourly(load_errors())
    Z = len(ZONES)
    bh = nst.tracked_bias(days, X)
    Y = nst.fisher_obs(X, Q, P, bh)                                          # (T, P)
    prod = product_obs(X, Q, P, bh, tracked_spread(days, X[:, :Z], Q[:, :Z], bh[:, :Z]))
    pd.concat([pd.DataFrame(dict(date=days, pair=key, y=Y[:, s], prod=prod[:, s])) for s, key in enumerate(KEYS)]
              ).to_parquet(OUT / "daily.parquet")
    i, j = np.array(PAIRS).T
    rho_m = cov_m / np.sqrt(np.einsum("mii,mjj->mij", cov_m, cov_m))
    rho_p = rho_m[:, i, j].mean(0)                                           # (P,) hourly correlation
    grid, gv = nst.rho_lookup()
    gp = np.gradient(gv, grid)
    a1 = 1 / np.interp(rho_p, grid, gp)                                      # 1 / g'(rho)
    kz = pd.DataFrame(Y).kurt(), pd.DataFrame(prod).kurt()
    test = np.isin(season_year(days), TEST_YEARS)

    t0 = time.perf_counter()
    est, kal = estimators(days, Y)
    t_est = time.perf_counter() - t0
    t0 = time.perf_counter()
    r = nsh.run(days, Y, args.boot, np.random.default_rng([SEED, 0]), noise="quadratic", est=est, reduce=True)
    delta, boot, best = delta_rows(r, KEYS, a1)
    gam = r["gam"]
    pd.concat([pd.DataFrame(dict(pair=key, lag=np.arange(nbt.M_NOISE + 1), noise=gam[s, s, :nbt.M_NOISE + 1]))
               for s, key in enumerate(KEYS)]).to_parquet(OUT / "noise.parquet")
    t_delta = time.perf_counter() - t0
    delta.to_parquet(OUT / "delta.parquet")
    boot.to_parquet(OUT / "boot.parquet")

    # Kalman where it fits; best among the other estimators on the same pairs
    fit = kalman_fits(days, kal)
    krows, kbest = [], {}
    if fit.any():
        kest = {nm: {tg: (e[tg][0][:, fit], e[tg][1][:, fit]) for tg in TARGETS}
                for nm, e in {**est, "kalman": kal}.items()}
        rk = nsh.run(days, Y[:, fit], args.boot, np.random.default_rng([SEED, 9]), noise="quadratic", est=kest,
                     reduce=True)
        _, _, kbest = delta_rows(rk, [k for k, f in zip(KEYS, fit) if f], a1[fit], exclude=("kalman",))
        for tg in TARGETS:
            pk = rk["pooled"][("kalman", tg)][0]
            for nm in ("long-run", kbest[tg]):
                pr = rk["pooled"][(nm, tg)][0]
                krows.append(dict(target=tg, against=nm, pairs=int(fit.sum()), kalman=np.sqrt(max(pk[0], 0)),
                                  kalman_se=sqrt_se(pk[1:]), other=np.sqrt(max(pr[0], 0)), other_se=sqrt_se(pr[1:]),
                                  d2_diff=pk[0] - pr[0], d2_diff_se=np.std(pk[1:] - pr[1:], ddof=1)))
    kt = pd.DataFrame(krows)
    kt.to_parquet(OUT / "kalman.parquet")

    t0 = time.perf_counter()
    syn, _ = synthetic_check(args.syn)
    syn.to_parquet(OUT / "synthetic.parquet")
    t_syn = time.perf_counter() - t0

    # ---------------------------------------------------------------- summary
    report(f"# {NAME.upper()} between-zone correlation tracking\n")
    report(f"{len(KEYS)} zone pairs; test years {TEST_YEARS[0]}..{TEST_YEARS[-1]}; estimate for day t from data through "
           f"t-{nbt.LAG}; bootstrap over test years, {args.boot} replicates (seed [{SEED}, 0]); Kalman comparison seed "
           f"[{SEED}, 9]. Noise: quadratic slow-part method (nbt.noise_acov). Delta in Fisher units of theta_t, the "
           "slowly varying part of E[daily Fisher z]; Delta_rho = Delta / g'(rho), g the synthetic lookup "
           "E[Fisher z | rho], rho the pair's hourly correlation. Pooled: mean Delta^2 over pairs, then sqrt. Runtime: "
           f"estimators {t_est:.0f} s, Delta {t_delta:.0f} s, synthetic {t_syn:.0f} s, total "
           f"{time.perf_counter() - t_start:.0f} s.\n")
    report("## Daily observation\n")
    report("y_t = atanh of the day's 24-hour sample correlation of z = (x - beta_hat)/s_hat (tracked bias, curve + ewma "
           "30 through t-2; s_hat cancels). Excess kurtosis of the daily series over pairs (mean, min, max): Fisher z "
           f"{kz[0].mean():.2f} ({kz[0].min():.2f}, {kz[0].max():.2f}); mean product z_i z_j {kz[1].mean():.0f} "
           f"({kz[1].min():.0f}, {kz[1].max():.0f}). Fisher z chosen.\n")
    yt = Y[test]
    report(f"Test days: mean y {np.nanmean(yt):.3f} (tanh {np.tanh(np.nanmean(yt)):.3f}); mean hourly rho over pairs "
           f"{rho_p.mean():.3f}; noise variance of y (pairs pooled) {np.mean(np.diagonal(gam[..., 0])):.3f} against "
           f"1/(24 - 3) = {1 / 21:.3f} for independent Gaussian hours. 1/g'(rho) over pairs {a1.min():.3f}..{a1.max():.3f} "
           f"(1 - rho^2: {(1 - rho_p**2).min():.3f}..{(1 - rho_p**2).max():.3f}).\n")
    report("## Delta, pairs pooled\n")
    report("Best per target in bold. 'vs long-run', 'vs best': paired Delta^2 differences over the same replicates "
           "(negative = better than long-run).\n")
    report("| estimator | target | Delta ± se | Delta_rho ± se | vs long-run (Delta^2) | vs best (Delta^2) | rbar ± se |")
    report("|---|---|---|---|---|---|---|")
    d = delta[delta.series == "pairs"]
    for _, q in d.sort_values(["target", "delta2"]).iterrows():
        c = fmt(q.delta, q.se_delta)
        c = f"**{c}**" if q.estimator == best[q.target] else c
        report(f"| {q.estimator} | {q.target} | {c} | {fmt(q.delta_rho, q.delta_rho_se)} | "
               f"{q.d2_vs_longrun:+.5f} ± {q.d2_vs_longrun_se:.5f} | {q.d2_vs_best:+.5f} ± {q.d2_vs_best_se:.5f} | "
               f"{fmt(q.rbar, q.rbar_se, d=3)} |")
    report("\n## Headline\n")
    dq = d.set_index(["estimator", "target"])
    for tg in TARGETS:
        b, lr = dq.loc[(best[tg], tg)], dq.loc[("long-run", tg)]
        report(f"- Target ({tg}): best {best[tg]}, Delta {fmt(b.delta, b.se_delta)} (Delta_rho "
               f"{fmt(b.delta_rho, b.delta_rho_se)}) against long-run {fmt(lr.delta, lr.se_delta)} (Delta_rho "
               f"{fmt(lr.delta_rho, lr.delta_rho_se)}); Delta^2 difference {b.d2_vs_longrun:+.5f} ± "
               f"{b.d2_vs_longrun_se:.5f} ({b.d2_vs_longrun / b.d2_vs_longrun_se:+.1f} se).")
    report("\n## Per pair: best and long-run (Delta, Fisher units)\n")
    dp = delta[delta.series != "pairs"].set_index(["estimator", "target", "series"])
    report(f"| pair | rho | (i) {best['i']} | (i) long-run | (ii) {best['ii']} | (ii) long-run |")
    report("|---|---|---|---|---|---|")
    for s, key in enumerate(KEYS):
        cells = [fmt(dp.loc[(nm, tg, key)].delta, dp.loc[(nm, tg, key)].se_delta, d=3)
                 for tg in TARGETS for nm in (best[tg], "long-run")]
        report(f"| {key} | {rho_p[s]:.2f} | " + " | ".join(cells) + " |")
    report(f"\n## Kalman where it fits ({int(fit.sum())} of {len(KEYS)} pairs)\n")
    if len(kt):
        report("Best: among the other estimators on the same pairs.\n")
        report("| target | against | Kalman Delta | other Delta | Delta^2 Kalman - other |")
        report("|---|---|---|---|---|")
        for _, q in kt.iterrows():
            report(f"| {q.target} | {q.against} | {fmt(q.kalman, q.kalman_se)} | {fmt(q.other, q.other_se)} | "
                   f"{q.d2_diff:+.5f} ± {q.d2_diff_se:.5f} |")
    else:
        report("The Kalman filter fits on no pair.")
    n = syn.seed.nunique()
    report(f"\n## Synthetic check ({n} realisations, seeds {SYN_SEED}.., {SYN_BOOT} bootstrap replicates)\n")
    report("spread_tracking.synthetic_rho: 4 series (6 pairs), rho_ij = l_i l_j with loadings 0.55 + AR(1) (60 days, sd "
           f"0.12), slow bias {SYN_BIAS} (sd units) centred by tracked_bias through t-2; truth g(rho_t) from the "
           "20000-day lookup. Pooled Delta^2: exact (mean over realisations), recovered - exact ± se over "
           "realisations, z, and the mean bootstrap se against the sd of recovered - exact. 'local 61' is a "
           "diagnostic only (not used on the real data).\n")
    report("| noise | estimator | target | exact Delta | recovered - exact Delta^2 | z | boot se / sd |")
    report("|---|---|---|---|---|---|---|")
    for (m, nm, tg), q in syn.groupby(["noise_method", "estimator", "target"], sort=False):
        se = q["diff"].std(ddof=1) / np.sqrt(n)
        report(f"| {m} | {nm} | {tg} | {np.sqrt(q.exact.mean()):.4f} | {q['diff'].mean():+.5f} ± {se:.5f} | "
               f"{q['diff'].mean() / se:+.1f} | {q.boot_se.mean() / q['diff'].std(ddof=1):.2f} |")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
