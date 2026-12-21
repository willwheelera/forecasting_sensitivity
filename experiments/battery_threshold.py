"""Battery threshold strategy at NY bus 1486 from the per-sample inner prices of a nested run (case118_nested --save-inner).

Strategy per day: 1 MWh battery, N hours; sell in the first hour whose price exceeds the threshold c, else at the end at
the base price b ($/MWh). Hours are treated as INDEPENDENT draws from the one-hour price distribution lambda (an
approximation: real hourly prices are correlated). With p = P(lambda > c), T = E[lambda | lambda > c]:
    q = 1 - (1 - p)^N,   R(c) = q T + (1 - q) b    ($/day per MWh).
Inner-IS samples enter with weights w = exp(logw) (p = mean(w 1{lambda > c}), T = mean(w lambda 1{lambda > c}) / p).
Writes results/ny_nested/<tag>/battery/{summary.md, curves.parquet}.
Reads either inner.parquet (inner-IS run with weights) or, if absent, nested_samples.parquet (plain inner draws, weights 1, variant 'all',
lmp0 = bus 1486) plus samples.parquet for theta0 (lmp_1486). The 'hours 16-19' are the summer 16-19 cell, one pooled error distribution.
Commit/keep decision: commit pays K, keep pays V(theta) = R_theta(c0) at the threshold c0 that is best at theta0.
    uv run python experiments/battery_threshold.py [--tag nested_all_T_corr3]"""
import argparse
import pathlib

import numpy as np
import pandas as pd

from lmpsens.dcopf import capped_lmp

ROOT = pathlib.Path(__file__).resolve().parents[1]
NY_VOLL = 2000.0  # $/MWh, lmpsens.matpower.ny_case default; main caps the saved raw prices at this (2026-12-09); --voll inf: raw
SEED_BOOT = 20261140 + 400  # bootstrap of the inner samples (seeds the multinomial counts)
BASE, N_HOURS = 32.0, 4


def revenue_from_sums(P, E, N, b):
    """R(c) from p = P (..., C) and E = E[lambda 1{lambda > c}] (..., C): q = 1 - (1 - p)^N, T = E / p, R = q T + (1 - q) b
    = (1 - (1 - p)^N) E / p + (1 - p)^N b; R = b where p = 0."""
    with np.errstate(divide="ignore", invalid="ignore"):
        T = np.where(P > 0, E / P, 0.0)
    q = 1 - (1 - np.clip(P, 0, 1)) ** N
    return q * T + (1 - q) * b


def revenue_curve(lmp, w, cs, N=N_HOURS, b=BASE, counts=None):
    """R(c) ($/MWh per day, MWh battery) at thresholds cs (C,) from samples lmp (R,) $/MWh with weights w (R,) (E_q[w] = 1);
    counts (nb, R) optional bootstrap multiplicities (then returns (nb, C)). Uses strict exceedance lambda > c."""
    o = np.argsort(lmp)
    x, w = lmp[o], w[o]
    pos = np.searchsorted(x, cs, side="right")  # samples at index >= pos exceed c
    cw = w if counts is None else counts[..., o] * w
    cw = cw / len(x)
    suf = lambda a: np.concatenate([np.cumsum(a[..., ::-1], axis=-1)[..., ::-1], np.zeros(a.shape[:-1] + (1,))], axis=-1)
    P, E = suf(cw)[..., pos], suf(cw * x)[..., pos]
    return revenue_from_sums(P, E, N, b)


def price_levels(lmp0, lo_q=0.5, hi_q=0.999):
    """Distinct values of theta0 samples lmp0 (n,) between the lo_q and hi_q quantiles (prices are piecewise constant, so
    lambda > level changes only at these values)."""
    u = np.unique(lmp0)
    return u[(u >= np.quantile(lmp0, lo_q)) & (u <= np.quantile(lmp0, hi_q))]


def analyse(inner, nboot=200, seed=SEED_BOOT, N=N_HOURS, b=BASE, variant=None):
    """inner: long table (variant, draw, lmp, logw) with draw -1 = theta0. Returns dict with levels, R0 (C,), Rd (B, C),
    boot_sd (B, C) bootstrap sd of each draw's R(c) over inner samples, and boot_diff_sd (B,) of R_d(c_alt) - R_d(c0), c_alt, c0."""
    rng = np.random.default_rng(seed)
    if variant is None and inner.variant.nunique() > 1:
        raise ValueError(f"several variants {sorted(inner.variant.unique())}: pass variant=")
    if variant is not None:
        inner = inner[inner.variant == variant]
    t0 = inner[inner.draw == -1]
    cs = price_levels(t0.lmp.to_numpy())
    R0 = revenue_curve(t0.lmp.to_numpy(), np.ones(len(t0)), cs, N, b)
    i0 = int(np.argmax(R0))
    draws = np.sort(inner[inner.draw >= 0].draw.unique())
    Rd = np.empty((len(draws), len(cs)))
    grp = {d: g for d, g in inner[inner.draw >= 0].groupby("draw")}
    cnt = {d: rng.multinomial(len(grp[d]), np.full(len(grp[d]), 1 / len(grp[d])), size=nboot).astype(float) for d in draws}
    boots = np.empty((len(draws), nboot, len(cs)))
    for j, d in enumerate(draws):
        g, w = grp[d].lmp.to_numpy(), np.exp(grp[d].logw.to_numpy())
        Rd[j] = revenue_curve(g, w, cs, N, b)
        boots[j] = revenue_curve(g, w, cs, N, b, counts=cnt[d])
    best = Rd.argmax(1)
    vals, freq = np.unique(best, return_counts=True)
    med_i = int(np.sort(best)[len(best) // 2])  # a draw's own best index (upper median)
    alt = med_i if med_i != i0 else int(vals[vals != i0][np.argmax(freq[vals != i0])]) if (vals != i0).any() else i0
    diff = Rd[:, alt] - Rd[:, i0]
    dboot = boots[:, :, alt] - boots[:, :, i0]
    return dict(cs=cs, R0=R0, i0=i0, Rd=Rd, best=best, alt=alt, diff=diff, diff_se=dboot.std(1, ddof=1), draws=draws,
                boot_sd=boots.std(1, ddof=1), nboot=nboot, seed=seed, N=N, b=b)


def payoff_sd(lmp, w, c, N=N_HOURS, b=BASE):
    """Sd of the one-day payoff X ($/MWh per day) of the threshold strategy at threshold c, hours independent: X = first price above c
    in N hours, else b. lmp (R,) $/MWh, weights w (R,) with E[w] = 1. E[X] = q T + (1 - q) b, E[X^2] = q E[l^2 | l > c] + (1 - q) b^2."""
    hit = lmp > c
    p = np.mean(w * hit)
    q = 1 - (1 - p) ** N
    ex = np.mean(w * lmp * hit) / p if p > 0 else 0.0
    ex2 = np.mean(w * lmp**2 * hit) / p if p > 0 else 0.0
    mean = q * ex + (1 - q) * b
    return np.sqrt(q * ex2 + (1 - q) * b**2 - mean**2)


def load_nested(d, theta0_col="lmp_1486", theta0_dir=None):
    """(variant, draw, lmp, logw) long table: nested_samples.parquet draws (weights 1) and theta0 samples as draw -1, read from
    theta0_dir / samples.parquet (default d: the same run; a run with a different outer seed reuses the original theta0 run)."""
    ns = pd.read_parquet(d / "nested_samples.parquet", columns=["draw", "lmp0"]).rename(columns={"lmp0": "lmp"})
    t0 = pd.read_parquet((theta0_dir or d) / "samples.parquet", columns=[theta0_col]).rename(columns={theta0_col: "lmp"})
    t0["draw"] = -1
    t = pd.concat([t0, ns], ignore_index=True)
    t["variant"] = "all"
    t["logw"] = 0.0
    return t


def decision_stats(a, inner, nboot=1000, seed=SEED_BOOT + 1):
    """Commit-vs-keep numbers at fixed threshold c0 = theta0 best. V_d = R_d(c0) (B,), V0 = R0(c0). Returns dict with K0 = V0, K_mid
    = (V0 + mean V_d) / 2, shares of draws with V_d > K, the outer sd of V_d (inner noise removed) and the per-sample sd at theta0,
    and n* = n0 V0_se^2 / sigma_dist^2 (variance of one hour-pooled sample of the estimator input over the outer variance, as nstar_grids),
    with bootstrap se over draws (seeded) and over the theta0 samples; n* gets a 5-95% bootstrap quantile interval."""
    i0, N, b = a["i0"], a["N"], a["b"]
    c0 = a["cs"][i0]
    V, se_in, V0 = a["Rd"][:, i0], a["boot_sd"][:, i0], a["R0"][i0]
    B = len(V)
    t0 = inner[inner.draw == -1].lmp.to_numpy()
    rng = np.random.default_rng(seed)
    outer = lambda v, s: np.sqrt(max(np.var(v, ddof=1) - np.mean(s**2), 0.0))  # noqa: E731
    sig = outer(V, se_in)
    sig1 = payoff_sd(t0, np.ones(len(t0)), c0, N, b)
    ib = rng.integers(0, B, (nboot, B))
    sig_b = np.array([outer(V[i], se_in[i]) for i in ib])
    t0b = [t0[rng.integers(0, len(t0), len(t0))] for _ in range(nboot // 5)]
    sig1_b = np.array([payoff_sd(x, np.ones(len(x)), c0, N, b) for x in t0b])
    V0_b = np.array([revenue_curve(x, np.ones(len(x)), np.array([c0]), N, b)[0] for x in t0b])
    v1 = len(t0) * V0_b.var(ddof=1)  # variance of one hour-pooled sample of the estimator input, as in nstar_grids
    ns_b = v1 / sig_b**2  # sampling noise of v1 itself is ignored; the interval is from the outer-sd bootstrap
    K_mid = 0.5 * (V0 + V.mean())
    return dict(c0=c0, V0=V0, V0_se=V0_b.std(ddof=1), Vmean=V.mean(), Vmean_se=V.std(ddof=1) / np.sqrt(B), B=B, V=V, se_in=se_in,
                K0=V0, K_mid=K_mid, sig=sig, sig_se=sig_b.std(ddof=1), sig1=sig1, sig1_se=sig1_b.std(ddof=1),
                nstar=v1 / sig**2, nstar_ci=np.quantile(ns_b, [0.05, 0.95]), n0=len(t0), seed=seed, nboot=nboot)


def decision_lines(d):
    V, se_in, B = d["V"], d["se_in"], d["B"]
    f = lambda k: "%.3f +- %.3f" % binom(k, B)
    lo, hi = d["nstar_ci"]
    L = ["", "## Commit at K $/day vs keep (hours 16-19, threshold strategy at c0)", "",
         f"c0 = {d['c0']:.2f} $/MWh (best at theta0). Keep pays V(theta) = R_theta(c0); commit pays K. theta0: V0 = {d['V0']:.2f} +- {d['V0_se']:.2f} "
         f"(bootstrap over {d['n0']} theta0 samples). Draw average of V over B = {B} draws: {d['Vmean']:.2f} +- {d['Vmean_se']:.2f}; "
         f"draw sd {V.std(ddof=1):.2f}, q05/q50/q95 {np.quantile(V, [.05, .5, .95]).round(1).tolist()}. "
         f"Inner noise: median se of V_d {np.median(se_in):.2f} (bootstrap over inner samples).",
         f"- Flip point at theta0: K0 = V0 = {d['K0']:.2f}. Share of draws with V_d > K0 (keep preferred): {f((V > d['K0']).sum())}; of these, {int(((V > d['K0']) & (V - d['K0'] > 2 * se_in)).sum())} exceed K0 by more than 2 inner se.",
         f"- K_mid = (V0 + draw average) / 2 = {d['K_mid']:.2f}: theta0 says commit; share of draws with V_d > K_mid (keep preferred): {f((V > d['K_mid']).sum())} (binomial se; ignores that K_mid depends on the draw average); more than 2 inner se above: {int((V - d['K_mid'] > 2 * se_in).sum())} of {int((V > d['K_mid']).sum())}.",
         "", "With and without the method (all in $/day per MWh):", "",
         f"- Single assumed distribution (theta0): V0 = {d['V0']:.2f}; sampling se of V0 with n = {d['n0']} samples is {d['V0_se']:.2f}. Per-day payoff sd (one day of the N-hour strategy, not an hour-pooled sample): {d['sig1']:.1f} +- {d['sig1_se']:.1f}.",
         f"- Nested, parameter uncertainty (outer sd of V over draws, inner noise subtracted): sigma_dist = {d['sig']:.2f} +- {d['sig_se']:.2f} (bootstrap over draws).",
         f"- n* = n0 V0_se^2 / sigma_dist^2 = {d['nstar']:.0f} hour-pooled samples (5-95% bootstrap interval {lo:.0f} to {hi:.0f}; sqrt(n*) = {d['nstar'] ** 0.5:.1f}). "
         "With n* hour-pooled theta0 samples the sampling se of V0 equals sigma_dist.",
         f"Bootstrap seed {d['seed']}, {d['nboot']} resamples of draws; theta0 resamples {d['nboot'] // 5}; n* interval from the sigma_dist bootstrap only."]
    return L


def binom(k, n):
    p = k / n
    return p, np.sqrt(p * (1 - p) / n)


def summary_lines(a, tag, voll=np.inf):
    cs, R0, i0, alt, diff, se = a["cs"], a["R0"], a["i0"], a["alt"], a["diff"], a["diff_se"]
    B = len(diff)
    sig = np.abs(diff) > 2 * se
    differ = a["best"] != i0
    flip = diff > 0  # theta0 prefers c0 (its best), a draw prefers c_alt
    f = lambda k: "%.3f +- %.3f" % binom(k, B)
    best_c = cs[a["best"]]
    L = [f"# Battery threshold strategy, NY bus 1486 ({tag})", "",
         f"1 MWh battery, N = {a['N']} hours, sells in the first hour with lambda > c, else at the end at b = {a['b']:g} $/MWh. "
         "Hours are treated as independent draws of the one-hour price (approximation). R(c) = q T + (1 - q) b in $/day per MWh, "
         "q = 1 - (1 - P(lambda > c))^N, T = E[lambda | lambda > c]; inner-IS weights applied. "
         f"Thresholds: the {len(cs)} distinct theta0 price levels between the median and 0.999 quantile ({cs[0]:.2f} to {cs[-1]:.2f} $/MWh), strict exceedance.",
         f"Bootstrap of the inner samples: {a['nboot']} resamples per draw, seed {a['seed']}.",
         (f"Prices capped at VOLL = {voll:g} $/MWh (min(lambda, VOLL) of the saved raw samples, recomputed 2026-12-09, 0 solves)." if np.isfinite(voll)
          else "Raw prices (no VOLL cap)."), "",
         f"- theta0: best c = {cs[i0]:.2f} $/MWh, R = {R0[i0]:.3f} $/day. R at c_alt = {cs[alt]:.2f}: {R0[alt]:.3f}.",
         f"- {B} draws: best c quantiles (5, 50, 95%): {np.quantile(best_c, [.05, .5, .95]).round(2)} $/MWh; R at own best c: mean {a['Rd'].max(1).mean():.3f}, sd {a['Rd'].max(1).std(ddof=1):.3f}.",
         f"- Share of draws whose best c differs from the theta0 best: {f(differ.sum())}.",
         f"- Compared pair: c0 = {cs[i0]:.2f} (theta0 best) vs c_alt = {cs[alt]:.2f} (the median draw's best, or the most frequent differing best if that equals c0). theta0 prefers c0 by {R0[i0] - R0[alt]:.3f} $/day.",
         f"- Share of draws where the order flips (R_d(c_alt) > R_d(c0)): {f((diff > 0).sum())}.",
         f"- Median inner se of R_d(c_alt) - R_d(c0): {np.median(se):.3f} $/day; median |difference| {np.median(np.abs(diff)):.3f}.",
         f"- Draws whose difference exceeds 2 inner se (not inner noise): {f(sig.sum())}; of the flips, {int(((diff > 0) & ~sig).sum())} of {int(flip.sum())} are within 2 inner se."]
    return L


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tag", default="nested_all_T_corr3")
    ap.add_argument("--nboot", type=int, default=200)
    ap.add_argument("--variant", default=None, help="variant to analyse (required if inner.parquet holds several)")
    ap.add_argument("--voll", type=float, default=NY_VOLL, help="cap the prices at VOLL $/MWh (inf: raw)")
    ap.add_argument("--theta0-tag", default=None, help="take the theta0 samples (draw -1) from results/ny_nested/<tag>/samples.parquet "
                    "(default: this run's own)")
    args = ap.parse_args()
    d = ROOT / "results" / "ny_nested" / args.tag
    inner = (pd.read_parquet(d / "inner.parquet", columns=["variant", "draw", "lmp", "logw"]) if (d / "inner.parquet").exists()
             else load_nested(d, theta0_dir=ROOT / "results" / "ny_nested" / args.theta0_tag if args.theta0_tag else None))
    inner = inner.assign(lmp=capped_lmp(inner.lmp.to_numpy(), args.voll))
    a = analyse(inner, args.nboot, variant=args.variant)
    inner = inner if args.variant is None else inner[inner.variant == args.variant]
    out = d / "battery"
    out.mkdir(exist_ok=True)
    B = len(a["draws"])
    pd.DataFrame(dict(c=np.tile(a["cs"], B + 1), draw=np.repeat(np.r_[-1, a["draws"]], len(a["cs"])),
                      R=np.r_[a["R0"], a["Rd"].ravel()], boot_sd=np.r_[np.nan * a["R0"], a["boot_sd"].ravel()])
                 ).to_parquet(out / ("curves.parquet" if np.isinf(args.voll) else "curves_capped.parquet"), index=False)  # curves.parquet (raw, c0 = 34.99) is what outer_direction.load_run and the capped runs use
    lines = summary_lines(a, args.tag, args.voll) + decision_lines(decision_stats(a, inner))
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
