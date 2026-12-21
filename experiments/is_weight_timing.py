"""Time per sample of the 118-bus IS draws and weights (experiments/case118_is.sample_mixture): exact against grid.

Paths (sample_mixture(weights=...); same random numbers, production setting alpha 0.95, c 0.27, gamma 1; components
from the scan of case118_is):
  exact  heavier components' cells by _jf_from_score, weights by mixture_log_weight_sets with exact normal scores
         (the nested runs before 2026-11-17; --nested-weights exact);
  table  heavier cells by per-component quantile evaluators, weights from cached per-shape ScoreTables
         (the theta0 / known runs before 2026-11-17, --weights table; only for shapes reused over many samples);
  grid   heavier cells and the weights' scores from the JF quantile grid, log f in closed form
         (lmpsens.importance.mixture_log_weight_latent; the production path of every run since 2026-11-17).
Target cells come from the quantile grid (lmpsens.quantile.JFGrid defaults, 1/nu_L,R in [0.002, 0.45]) in every path.
Reference: plain grid draws at the same shapes (case118_nested.copula_sample, as in the plain nested loop), with the
grid and with 'grid-v1' (the grid before 2026-11-17, [0.03, 0.45]; shapes below 0.03 computed exactly).

Cases: theta0 (one call of N0 samples, as the theta0 runs; ScoreTable cache cleared first) and nested-like (the first
B theta draws of the allbus runs, seed as in case118_is, R samples each, one call per draw). Per case and path:
draws + weights per sample (sample_mixture end to end; the mixture weights pi per draw are computed outside the timed
part, as in case118_is.draw_samples) and the weight calculation alone on the same E (old: mixture_log_weight_sets;
grid: mixture_log_weight_latent including building q's evaluator and slicing p's, i.e. an upper bound), and a stage
breakdown. Each timing is the median of `--reps` repetitions. Serial, one thread (no parallel processes: timings
distort under parallel load on this machine).

Writes results/is_weight_timing/: summary.md, timing.parquet (case, family, path, stage, seconds, samples, rep).

Run:  uv run python experiments/is_weight_timing.py [--B 50] [--R 1000] [--n0 100000] [--reps 3]
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")  # serial timing, before numpy loads

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

from experiments import case118_is as ci
from experiments import case118_nested as cn
from experiments.case118_is_prod import ALLBUS, family_model
from lmpsens.distributions import _jf_ab, _jf_from_score, jf_moments
from lmpsens.importance import component_cells, mixture_log_weight_latent, mixture_log_weight_sets, score_table
from lmpsens.quantile import quantile_method
from lmpsens import copula as cop

OUT = Path(__file__).resolve().parents[1] / "results" / "is_weight_timing"
SEED = 20261700  # inner samples: theta0 family f SEED + f, nested SEED + 10 + f (f = 0 t, 1 skewt); theta draws as
#                  case118_is (ALLBUS seed + 100)
PATHS = ("exact", "table", "grid")


def draw_and_weigh(rng, n, th, sd, comps, pi, path):
    """sample_mixture end to end for one path; returns seconds."""
    b, s, R, nu, g = th
    t0 = time.perf_counter()
    ci.sample_mixture(rng, n, b, s, sd, R, nu, g, comps, pi, *ci.PROD_SETTING[:2], weights=path)
    return time.perf_counter() - t0


def plain_draw(rng, n, th, sd, method):
    """Plain nested draw at theta (copula_sample with the quantile method `method`), as in case118_nested; returns
    seconds."""
    b, s, R, nu, g = th
    t0 = time.perf_counter()
    cop.copula_sample(rng.standard_normal((n, len(sd))), b, s, sd, R, method.for_shapes(nu, g))
    return time.perf_counter() - t0


def stages(rng, n, th, comps, pi, path):
    """sample_mixture's steps, timed separately (s): rng + Cholesky, target cells (grid), heavier cells, weights."""
    alpha, c = ci.PROD_SETTING[:2]
    b, s, R, nu, g = th
    k = len(nu)
    out, t = {}, time.perf_counter()
    comp = rng.choice(len(comps) + 1, n, p=np.r_[1 - alpha, alpha * pi])
    z = rng.standard_normal((n, k)) @ np.linalg.cholesky(R).T
    out["rng + Cholesky"], t = time.perf_counter() - t, time.perf_counter()
    tab = cop.shape_table(nu, g)
    a, bb, _, _ = _jf_ab(nu, g)
    m, st, _, _ = jf_moments(a, bb)
    E = (tab.T(z) - m) / st
    out["target cells (grid)"], t = time.perf_counter() - t, time.perf_counter()
    nu_q, g_q = ci.heavy_shape(nu, g, c)
    aq, bq, _, _ = _jf_ab(nu_q, g_q)
    mq, sq, _, _ = jf_moments(aq, bq)
    if path == "grid":
        U, H = component_cells(comp, comps)
        ev_q = tab.grid.for_shapes(nu_q[U], g_q[U])
        i, j = np.nonzero(H)
        E[i, U[j]] = (ev_q.T_at(z[i, U[j]], j) - mq[U[j]]) / sq[U[j]]
    else:
        for mi, cols in enumerate(comps):
            i = np.flatnonzero(comp == mi + 1)
            if len(i):
                zc = z[np.ix_(i, cols)]
                Tq = cop.shape_table(nu_q[cols], g_q[cols]).T(zc) if path == "table" else _jf_from_score(zc, aq[cols], bq[cols])
                E[np.ix_(i, cols)] = (Tq - mq[cols]) / sq[cols]
    out["heavier cells"], t = time.perf_counter() - t, time.perf_counter()
    Rinv = np.linalg.inv(R)
    if path == "grid":
        mixture_log_weight_latent(E, z, comp, Rinv, comps, tab.take(U), tab.grid.for_shapes(nu_q[U], g_q[U]), alpha,
                                  pi)
    else:
        mixture_log_weight_sets(E, z, Rinv, comps, (nu, g), (nu_q, g_q), alpha, pi, path == "table")
    out["weights (alone)"] = time.perf_counter() - t
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--B", type=int, default=50, help="theta draws, nested-like case")
    ap.add_argument("--R", type=int, default=1000, help="samples per theta draw")
    ap.add_argument("--n0", type=int, default=100_000, help="samples in the theta0 call")
    ap.add_argument("--reps", type=int, default=3)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    cop.set_quantile("grid")
    old = quantile_method("grid-v1")
    case, table, _, _ = cn.setup()
    rows, info = [], {}
    for fi, fam in enumerate(("t", "skewt")):
        inp, m, rc, groups = family_model(fam)
        if fi == 0:
            _, _, modes, _, sinfo = ci.run_scan(table, m, inp, case)
            comps, members = ci.components(modes)
        sd, k = m["sd"], len(m["sd"])

        def pi_of(th):
            b, s, R, nu, g = th
            return ci.mixture_pi(ci.comp_probs(modes, members, np.broadcast_to(b, k), np.broadcast_to(s, k), sd, R,
                                               nu, g), ci.PROD_SETTING[2])

        th0 = (0.0, 1.0, m["R"], m["nu"], m["g"])
        pi0 = pi_of(th0)
        draws, _ = cn.draw_theta(np.random.default_rng(ALLBUS[fam][1] + 100), m, rc, groups, args.B, {})
        pis = [pi_of(th) for th in draws]
        info[fam] = dict(out_of_grid=np.mean([(~cop.shape_table(th[3], th[4]).inside).sum() for th in draws]),
                         out_of_old=np.mean([(~old.for_shapes(th[3], th[4]).inside).sum() for th in draws]),
                         seed_theta=ALLBUS[fam][1] + 100)
        for rep in range(args.reps):
            for path in PATHS:
                score_table.cache_clear()
                rows.append(dict(case="theta0", family=fam, path=path, stage="draws + weights", rep=rep,
                                 samples=args.n0, seconds=draw_and_weigh(np.random.default_rng(SEED + fi), args.n0,
                                                                         th0, sd, comps, pi0, path)))
                score_table.cache_clear()
                for st_, sec in stages(np.random.default_rng(SEED + fi), args.n0, th0, comps, pi0, path).items():
                    rows.append(dict(case="theta0", family=fam, path=path, stage=st_, rep=rep, samples=args.n0,
                                     seconds=sec))
            for pl, meth in (("plain", cop.QUANTILE), ("plain grid-v1", old)):
                rows.append(dict(case="theta0", family=fam, path=pl, stage="draws + weights", rep=rep,
                                 samples=args.n0,
                                 seconds=plain_draw(np.random.default_rng(SEED + fi), args.n0, th0, sd, meth)))
            for path in ("exact", "grid"):
                rng = np.random.default_rng(SEED + 10 + fi)
                sec = sum(draw_and_weigh(rng, args.R, th, sd, comps, p_, path) for th, p_ in zip(draws, pis))
                rows.append(dict(case="nested", family=fam, path=path, stage="draws + weights", rep=rep,
                                 samples=args.B * args.R, seconds=sec))
                rng, acc = np.random.default_rng(SEED + 10 + fi), {}
                for th, p_ in zip(draws, pis):
                    for st_, sec in stages(rng, args.R, th, comps, p_, path).items():
                        acc[st_] = acc.get(st_, 0.0) + sec
                rows += [dict(case="nested", family=fam, path=path, stage=st_, rep=rep, samples=args.B * args.R,
                              seconds=sec) for st_, sec in acc.items()]
            for pl, meth in (("plain", cop.QUANTILE), ("plain grid-v1", old)):
                rng = np.random.default_rng(SEED + 10 + fi)
                rows.append(dict(case="nested", family=fam, path=pl, stage="draws + weights", rep=rep,
                                 samples=args.B * args.R,
                                 seconds=sum(plain_draw(rng, args.R, th, sd, meth) for th in draws)))
        print(f"{fam} done", flush=True)
    df = pd.DataFrame(rows)
    df.to_parquet(OUT / "timing.parquet", index=False)
    write_summary(df, args, info, sinfo, comps)


def write_summary(df, args, info, sinfo, comps):
    med = df.groupby(["case", "family", "path", "stage"]).apply(
        lambda d: 1e6 * np.median(d.seconds / d.samples), include_groups=False).rename("us")
    U = len(np.unique(np.concatenate(comps)))

    def us(case, fam, path, stage="draws + weights"):
        return med.get((case, fam, path, stage), np.nan)

    L = ["# IS draws and weights: time per sample, exact against grid\n",
         f"118-bus IS mixture of experiments/case118_is (production α, c, γ = {ci.PROD_SETTING}; {len(comps)} components "
         f"over {U} buses from the scan, {sinfo['solves']} scan OPF solves, untimed). Families t and skew-t "
         "(case118_is_prod.family_model). Quantile method 'grid' for the target cells in every path. Times in µs per "
         f"sample, median of {args.reps} repetitions, serial, one thread (OMP/OpenBLAS 1). Seeds "
         f"(np.random.default_rng): inner samples θ0 {SEED} (t) / {SEED + 1} (skew-t), nested {SEED + 10} / {SEED + 11}; "
         f"θ draws {info['t']['seed_theta']} / {info['skewt']['seed_theta']} (the first {args.B} draws of the allbus "
         "runs, as in case118_is). Mixture weights π per draw computed outside the timed part (as in case118_is).\n",
         "Paths (case118_is.sample_mixture(weights=...)): **exact** = heavier cells by the exact inverse, weight "
         "scores by the incomplete beta (nested runs before 2026-11-17; `--nested-weights exact`); **table** = "
         "per-shape score tables (θ0 and known runs before 2026-11-17, `--weights table`; one table per distinct "
         "shape, so not for shapes that change every draw); **grid** = quantile grid for heavier cells and scores, "
         "closed-form log f (**the production path of every run, θ0, known, settings study and nested, since "
         "2026-11-17**); **plain** = plain grid draw at the same shapes (no weights; reference); **plain v1** = the "
         "same with 'grid-v1', the grid before 2026-11-17 (1/ν_L,R in [0.03, 0.45], lighter shapes drawn exactly). "
         f"Target cells in every IS path use the current grid ('{cop.QUANTILE.name}', 1/ν_L,R in "
         f"[{cop.QUANTILE.lo:g}, {cop.QUANTILE.hi:g}], {cop.QUANTILE.n} shape nodes, c = {cop.QUANTILE.c:g}).\n",
         "## Draws + weights per sample (µs)\n",
         "| case | family | samples | exact | table | grid (production) | plain draw | plain draw, v1 | exact / grid | "
         "grid − plain |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for case, n in (("theta0", args.n0), ("nested", args.B * args.R)):
        for fam in ("t", "skewt"):
            L.append(f"| {case}{'' if case == 'theta0' else f' ({args.B} θ × {args.R})'} | {fam} | {n:,} | "
                     f"{us(case, fam, 'exact'):.1f} | "
                     + (f"{us(case, fam, 'table'):.1f}" if case == "theta0" else "–")
                     + f" | {us(case, fam, 'grid'):.1f} | {us(case, fam, 'plain'):.1f} | "
                     f"{us(case, fam, 'plain grid-v1'):.1f} | "
                     f"{us(case, fam, 'exact') / us(case, fam, 'grid'):.1f} | {us(case, fam, 'grid') - us(case, fam, 'plain'):.1f} |")
    L += ["", "## Weight calculation alone (µs per sample, same E)\n",
          "Old: mixture_log_weight_sets (exact scores, or score tables at θ0 with a cold cache). Grid: "
          "mixture_log_weight_latent including building q's grid evaluator and slicing p's (in the full path q's "
          "evaluator is shared with the heavier draws, so this is an upper bound).\n",
          "| case | family | exact | table | grid | exact / grid |", "|---|---|---|---|---|---|"]
    for case in ("theta0", "nested"):
        for fam in ("t", "skewt"):
            e, tb, g = (us(case, fam, p_, "weights (alone)") for p_ in PATHS)
            L.append(f"| {case} | {fam} | {e:.1f} | " + (f"{tb:.1f}" if case == "theta0" else "–") + f" | {g:.1f} | {e / g:.1f} |")
    L += ["", "## Stages (µs per sample)\n",
          "| case | family | path | rng + Cholesky | target cells (grid) | heavier cells | weights |",
          "|---|---|---|---|---|---|---|"]
    for case in ("theta0", "nested"):
        for fam in ("t", "skewt"):
            for p_ in (PATHS if case == "theta0" else ("exact", "grid")):
                L.append(f"| {case} | {fam} | {p_} | " + " | ".join(
                    f"{us(case, fam, p_, st_):.1f}" for st_ in ("rng + Cholesky", "target cells (grid)",
                                                               "heavier cells", "weights (alone)")) + " |")
    L += ["", f"Target cells: shapes outside the grid's range are drawn exactly; per θ draw "
          f"{info['t']['out_of_grid']:.1f} (t) / {info['skewt']['out_of_grid']:.1f} (skew-t) of the 99 buses on "
          f"average with the current grid, {info['t']['out_of_old']:.1f} / {info['skewt']['out_of_old']:.1f} with "
          "grid-v1 (1/ν_L or 1/ν_R < 0.03), each costing R exact inverses. This part is shared with plain drawing "
          "(plain draw against plain draw, v1).\n",
          "## Files\n", "`timing.parquet`: case, family, path, stage, rep, samples, seconds (one row per timed piece)."]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
