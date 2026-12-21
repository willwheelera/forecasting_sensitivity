"""Bias and skew check of the production importance sampler (case118_is, PROD_SETTING) on single-bus tails at theta0.

One pool of N samples per model (t, skew-t) from the production mixture, drawn by the same call as the production runs
(case118_is.sample_mixture, weights='grid' since 2026-11-17; --weights table --quantile grid-v1 reproduces earlier
runs). Events: x112 beyond 6, 9.5 sd and its scan threshold, and 'any scan
threshold' (union of the axis-scan single-bus tails; its 'exact' is the sum of the tails, an upper bound). No OPF.

  bias: the pool estimate mean(w f) against the exact tail, se = sd(w f)/sqrt(N), and a Poisson-bootstrap se.
  skew: the distribution of a single run of n samples (the production size), from a Poisson bootstrap of the pool
        (each pool sample drawn Poiss(n / N) times; only samples in the event contribute, so only those are drawn):
        mean and median over exact, P(estimate < exact), P(estimate < pool estimate) (the skew alone, free of the
        pool's own error), P(z < 0) with each resample's own se, P(|z| > 2).

Run:  uv run python experiments/case118_is_bias.py [--N 5000000] [--n 100000] [--boot 4000] [--weights grid]
      [--quantile grid]
Writes results/case118_is_bias/: summary.md, hits.parquet (model, event, sample, w for every sample in an event).
"""
import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

from experiments import case118_is as ci
from experiments import case118_nested as cn
from lmpsens import copula as cop

OUT = Path(__file__).resolve().parents[1] / "results" / "case118_is_bias"
SEED = 20261700  # pool t / skew-t SEED + 1 / 2 (chunk i: SEED + 1 + fi, spawned per chunk); bootstrap SEED + 10 + fi


def poisson_boot(wf, N, lam, boot, rng):
    """Poisson bootstrap of mean(w f) over a pool of N samples, wf (h,) the nonzero terms (the samples in the event).
    Each pool sample is drawn Poiss(lam) times, so a resample has about lam N samples; returns (boot,) estimates
    sum(c w f) / sum(c) and their own se (sd of the resample's w f terms, zeros included, / sqrt(size)).
    The resample size sum(c) is drawn as Poiss(lam N) (exact for the total of independent Poisson counts)."""
    c = rng.poisson(lam, (boot, len(wf)))
    size = rng.poisson(lam * N, boot).astype(float)
    s1, s2 = c @ wf, c @ wf**2
    est = s1 / size
    var = (s2 / size - est**2) * size / (size - 1)
    return est, np.sqrt(np.maximum(var, 0) / size)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--N", type=int, default=5_000_000, help="pool size per model")
    ap.add_argument("--n", type=int, default=100_000, help="single-run size (production theta0 runs)")
    ap.add_argument("--boot", type=int, default=4000)
    ap.add_argument("--chunk", type=int, default=100_000)
    ap.add_argument("--weights", choices=ci.WEIGHTS, default="grid",
                    help="sample_mixture path for the heavier draws and weights (grid since 2026-11-17; table before)")
    ap.add_argument("--quantile", choices=cn.QUANTILE_NAMES, default=cop.QUANTILE_DEFAULT,
                    help="method for the Jones-Faddy quantiles T_i(z) (lmpsens.quantile; grid-v1 for earlier runs)")
    args = ap.parse_args()
    cop.set_quantile(args.quantile)
    OUT.mkdir(parents=True, exist_ok=True)
    case, table, _, _ = cn.setup()
    models = {f: ci.family_model(f) for f in ("t", "skewt")}
    inp, m_t = models["t"][0], models["t"][1]
    ids_l = inp["bus_ids"].astype(int)
    rows, _, modes, _, sinfo = ci.run_scan(table, m_t, inp, case)
    comps, members = ci.components(modes)
    axis = [r_ for r_ in rows if r_["family"] == "axis" and r_["shed_region"] >= 0]
    cols_ax = np.array([a_["ray"] for a_ in axis])
    thr_ax = np.array([a_["thr_mw"] for a_ in axis])
    j112 = int(np.flatnonzero(ids_l == 112)[0])
    alpha, c, gamma = ci.PROD_SETTING
    k = len(ids_l)

    out_rows, hit_rows, info = [], [], {}
    for fi, fam in enumerate(("t", "skewt")):
        m = models[fam][1]
        sd, R, nu, g = m["sd"], m["R"], m["nu"], m["g"]
        thr112 = thr_ax[cols_ax == j112][0]
        events = [("x112 > 6 sd", lambda x: x[:, j112] > 6 * sd[j112], ci.exact_tail(6.0, 0.0, 1.0, nu[j112], g[j112])),
                  ("x112 > 9.5 sd", lambda x: x[:, j112] > 9.5 * sd[j112],
                   ci.exact_tail(9.5, 0.0, 1.0, nu[j112], g[j112])),
                  (f"x112 > {thr112 / sd[j112]:.2f} sd (scan threshold)", lambda x: x[:, j112] > thr112,
                   ci.exact_tail(thr112 / sd[j112], 0.0, 1.0, nu[j112], g[j112])),
                  ("any scan threshold (exact = sum, upper bound)", lambda x: (x[:, cols_ax] > thr_ax).any(1),
                   ci.exact_tail(thr_ax / sd[cols_ax], 0.0, 1.0, nu[cols_ax], g[cols_ax]).sum())]
        P = ci.comp_probs(modes, members, np.zeros(k), np.ones(k), sd, R, nu, g)
        pi = ci.mixture_pi(P, gamma)
        tab = cop.shape_table(nu, g)
        rngs = np.random.default_rng(SEED + 1 + fi).spawn(-(-args.N // args.chunk))
        hits = {e[0]: ([], []) for e in events}
        sw, t0 = 0.0, time.perf_counter()
        for ci_, lo in enumerate(range(0, args.N, args.chunk)):
            n_ = min(args.chunk, args.N - lo)
            x, lw, _ = ci.sample_mixture(rngs[ci_], n_, 0.0, 1.0, sd, R, nu, g, comps, pi, alpha, c, tab,
                                         weights=args.weights)
            w = np.exp(lw)
            sw += w.sum()
            for name, f, _ in events:
                i = np.flatnonzero(f(x))
                hits[name][0].append(lo + i)
                hits[name][1].append(w[i])
        info[fam] = dict(t=time.perf_counter() - t0, mean_w=sw / args.N)
        rng_b = np.random.default_rng(SEED + 10 + fi)
        for name, _, ex in events:
            idx, wf = np.concatenate(hits[name][0]), np.concatenate(hits[name][1])
            hit_rows.append(pd.DataFrame({"model": fam, "event": name, "sample": idx, "w": wf}))
            N = args.N
            est = wf.sum() / N
            se = np.sqrt(((wf**2).sum() / N - est**2) / (N - 1))
            bf, _ = poisson_boot(wf, N, 1.0, args.boot, rng_b)
            br, bse = poisson_boot(wf, N, args.n / N, args.boot, rng_b)
            zr = np.where(bse > 0, (br - ex) / np.where(bse > 0, bse, 1), np.nan)
            out_rows.append(dict(model=fam, event=name, exact=ex, hits=len(wf), est=est, se=se, se_boot=bf.std(ddof=1),
                                 z=(est - ex) / se, run_hits=len(wf) * args.n / N,
                                 run_mean=br.mean() / ex, run_median=np.median(br) / ex,
                                 p_below=(br < ex).mean(), p_below_pool=(br < est).mean(), p_zneg=np.nanmean(zr < 0),
                                 p_z2=np.nanmean(np.abs(zr) > 2), p_zero=(br == 0).mean()))
        print(f"{fam}: {info[fam]['t']:.0f} s, mean w {info[fam]['mean_w']:.4f}", flush=True)
    res = pd.DataFrame(out_rows)
    pd.concat(hit_rows, ignore_index=True).to_parquet(OUT / "hits.parquet", index=False)
    write_summary(args, res, info, sinfo)


def write_summary(args, res, info, sinfo):
    L = ["# Bias and skew of the production importance sampler on single-bus tails (118-bus, θ0)\n",
         f"Production mixture of experiments/case118_is (α, c, γ = {ci.PROD_SETTING}), drawn by the production call "
         f"(sample_mixture, weights '{args.weights}', quantile method '{cop.QUANTILE.name}'). Pool of N = {args.N:,} samples per "
         f"model at θ0, in chunks of {args.chunk:,}; no OPF (scan only, {sinfo['solves']} solves, for the thresholds and "
         f"components). Seeds (np.random.default_rng): pool t / skew-t {SEED + 1} / {SEED + 2} (spawned per chunk), "
         f"bootstrap {SEED + 10} / {SEED + 11}. Exact: the marginal Jones-Faddy tail; 'any' exact = sum of the axis-scan "
         "single-bus tails (an upper bound on the union). Errors in units of the bus's base sd (MW).\n",
         "Pool: estimate = mean(w f), se = sd(w f)/√N, se boot = sd of a Poisson(1) bootstrap of the pool "
         f"({args.boot} resamples); z = (estimate − exact)/se.\n",
         f"Single run of n = {args.n:,} (the production θ0 size): Poisson bootstrap with rate n/N, {args.boot} resamples; "
         "mean and median of the run estimate over exact, P(run < exact), P(run < pool estimate) (skew alone), P(z < 0) and P(|z| > 2) with each resample's "
         "own se, P(no hit).\n",
         "| model | event | exact | pool hits | pool estimate / exact | z | se boot / se | run hits | run mean / exact | "
         "run median / exact | P(run < exact) | P(run < pool) | P(z < 0) | P(abs z > 2) | P(no hit) |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in res.itertuples():
        L.append(f"| {r.model} | {r.event} | {r.exact:.4g} | {r.hits:,} | {r.est / r.exact:.4f} ± {r.se / r.exact:.4f} | "
                 f"{r.z:+.2f} | {r.se_boot / r.se:.3f} | {r.run_hits:.1f} | {r.run_mean:.3f} | {r.run_median:.3f} | "
                 f"{r.p_below:.3f} | {r.p_below_pool:.3f} | {r.p_zneg:.3f} | {r.p_z2:.3f} | {r.p_zero:.3f} |")
    L += ["", "Mean weight over the pool (should be 1): " + ", ".join(f"{f} {v['mean_w']:.5f}" for f, v in info.items())
          + ". Sampling time: " + ", ".join(f"{f} {v['t']:.0f} s" for f, v in info.items()) + " (serial).\n",
          "`hits.parquet`: model, event, sample (index in the pool), w, one row per pool sample in the event."]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
