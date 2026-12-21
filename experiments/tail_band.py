"""Linear-response range B_T of the tail mean T = c + E[(lambda - c)+] / P(lambda > c) ($/MWh) on the NY / Texas2k
cases (coding_queue item 25), from a stored theta0 delta run (experiments/grid_cases nested_main, results/<case>_nested/<tag>).

No new OPF solves: the theta0 LMPs are read from <tag>/samples.parquet and the per-group scores are regenerated from
the run's seed (same draw order as nested_main; checked by reproducing its delta.parquet B for E[lambda]).
c is the 0.9 quantile of the theta0 LMPs per test bus (as nested_main and experiments/ny_bootstrap.tail_mean_stats).
Errors are raw ISO forecast errors (actual - raw ISO forecast, MW); spread at fixed b (s multiplies the deviation).

T is a ratio, so its gradient needs the vectors, not the two B values:
  grad T = (grad E[(lambda-c)+] - (T - c) grad P(lambda>c)) / P(lambda>c),  B_T^2 = grad T^T Sigma grad T,
Sigma the covariance of the parameter changes of a group (cn.band's C scaled by the Deltas). Equivalently
grad T = E[f_T s] with the per-sample influence f_T = ((lambda-c)+ - (T-c) 1{lambda>c}) / P, so cn.band on f_T gives
B_T with its debiased B^2 and se; the plug-in of E and P in grad T adds the influence terms
dB^2/dE (x - E) + dB^2/dP (1{} - P) to that se (delta method). 'all' pools bias, spread, tail, skew, rho, nug in one
interval call with block-diagonal Sigma (as cn.all_band).

Output: results/<case>_tail_band/{tail_band.parquet (one row per bus x group), grad.parquet (grad T per parameter),
summary.md}.
"""
import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

from experiments import grid_cases as gc
from experiments import nested as nest
from lmpsens import estimators as lest
from lmpsens import opfpool as opool
from lmpsens import zone_theta as zth

ROOT = Path(__file__).resolve().parents[1]
ALL_GROUPS = ("bias", "spread", "tail", "skew", "rho", "nug")  # figures/grids.py LINEAR_GROUPS


def ratio_band(call, lmp, c):
    """B_T per interval row. lmp (n, L) $/MWh, c (L,) thresholds; call(fc, **kw) -> dict row -> cn.band result for fc (n, Q)
    (centred statistics times n / (n - 1)). Returns dict row -> dict of (L,) arrays T, se_T, P, excess, B2 (debiased),
    se_B2, B (sqrt(B2), 0 if B2 <= 0), se_B, B_upper = sqrt(max(B2 + 2 se_B2, 0)), resolved (B2 > 0), B_naive (plug-in
    sqrt(grad^T Sigma grad), not debiased), noise (the subtracted bias tr(Sigma V) of B^2), se_B2_noplugin, and grad
    (P_par, L) d T / d theta, Sigma (P_par, P_par). Asserts that grad T from the E and P gradient vectors gives B_naive.
    The debiasing subtracts tr(Sigma V) of grad T at fixed E, P; the O(1/n) bias from the noise of E-hat and P-hat in
    grad T (rank 2 in (E, P)) is omitted (small: +0.012 +- 0.021 in a review check)."""
    n, L = lmp.shape
    ind = (lmp > c).astype(float)
    x = np.maximum(lmp - c, 0.0)
    P, E = ind.mean(0), x.mean(0)
    T = c + E / P
    k = n / (n - 1)
    rv = call(np.column_stack([x - E, ind - P]) * k, return_cov=True)
    fT = (x - (T - c) * ind) / P  # mean exactly 0 at the plug-in T, P
    rt = call(fT * k, return_infl=True)
    out = {}
    for g, b in rv.items():
        gE, gP, Sig = b["grad"][:, :L], b["grad"][:, L:], b["Sigma"]
        gT = (gE - (T - c) * gP) / P
        SgT = Sig @ gT
        B2v = (gT * SgT).sum(0)
        cross = (SgT * gP).sum(0)  # grad T^T Sigma grad P
        dE, dP = -2 * cross / P**2, -2 * B2v / P + 2 * E * cross / P**3
        r = rt[g]
        assert np.allclose(np.sqrt(np.maximum(B2v, 0.0)), r["B_naive"], rtol=1e-8, atol=1e-12)
        infl = r["infl"] + dE * (x - E) + dP * (ind - P)
        var_infl = np.maximum(infl.var(0, ddof=1) / n - 2 * r["chi2"], 0.0)
        se_B2 = np.sqrt(var_infl + r["chi2"])
        B = np.sqrt(np.maximum(r["B2"], 0.0))
        with np.errstate(divide="ignore", invalid="ignore"):
            se_B = np.where(B > 0, se_B2 / (2 * B), np.nan)
        out[g] = dict(T=T, se_T=fT.std(0, ddof=1) / np.sqrt(n), P=P, excess=E, B=B, se_B=se_B, B2=r["B2"],
                      se_B2=se_B2, B_upper=np.sqrt(np.maximum(r["B2"] + 2 * se_B2, 0.0)), resolved=r["B2"] > 0,
                      B_naive=r["B_naive"], noise=r["noise"], se_B2_noplugin=r["se_B2"], grad=gT, Sigma=Sig)
    return out


def regen_scores(m, dirs, n, seed, block=opool.BLOCK):
    """dict group -> (n, P) scores at theta0, regenerated in nested_main's draw order (rng seed, blocks of `block`)."""
    rng, S = np.random.default_rng(seed), []
    for lo in range(0, n, block):
        _, parts = zth.sample(rng, m, min(block, n - lo))
        S.append(nest.group_scores(m, parts, dirs))
    return {g: np.concatenate([b[g] for b in S]) for g in S[0]}


def all_call(S, rc, n, batch, groups=ALL_GROUPS):
    """call(fc, **kw) -> {'all': cn.band} pooling `groups` (block-diagonal Sigma: bias Delta_b^2 C, zone groups
    equicorrelated (Delta, r), rho / nug the scalar steps)."""
    groups = [g for g in groups if g in S]
    dvec, blocks, i = [], [], 0
    for g in groups:
        p = S[g].shape[1]
        idx = np.arange(i, i + p)
        if g == "bias":
            dvec.append(np.ones(p))
            blocks.append((idx, 0.0, rc["delta"]["bias"] ** 2 * rc["C"]))
        elif g in rc["step"]:
            dvec.append(np.array([abs(rc["step"][g])]))
            blocks.append((idx, 0.0, None))
        else:
            dvec.append(np.full(p, rc["delta"][g]))
            blocks.append((idx, rc["r"][g], None))
        i += p
    dvec = np.concatenate(dvec)
    Sa = np.concatenate([S[g] for g in groups], 1)
    return lambda fc, **kw: {"all": lest.band(lambda lo, hi: Sa[lo:hi], n, fc, dvec, None, batch, blocks=blocks, **kw)}


COLS = ("T", "se_T", "P", "excess", "B", "se_B", "B2", "se_B2", "B_upper", "resolved", "B_naive", "noise",
        "se_B2_noplugin")


def main(args):
    case = args.case
    out = ROOT / "results" / (f"{case}_tail_band" + (f"_n{args.n}" if args.n else ""))
    if args.summary_only:  # rewrite summary.md from the stored table (no scores needed)
        tab = pd.read_parquet(out / "tail_band.parquet")
        write_summary(out, args, tab)
        return
    t0 = time.perf_counter()
    src = ROOT / "results" / f"{case}_nested" / args.tag
    smp = pd.read_parquet(src / "samples.parquet")
    n = args.n or len(smp)
    buses = gc.CASES[case]["buses"]
    lmp_all = smp[[f"lmp_{b}" for b in buses]].to_numpy()
    c_thr = np.quantile(lmp_all, 0.9, axis=0)  # threshold from the full run, also for a small --n run
    lmp = lmp_all[:n]
    cnet, _, zone_all = gc.load_network(case)
    m, rc, ks, dirs = nest.band_setup(case, args.family, cnet, zone_all)
    seed = gc.CASES[case]["seed"] if args.seed is None else args.seed
    S = regen_scores(m, dirs, n, seed, args.block)
    t_sample = time.perf_counter() - t0

    dev = np.nan  # check the regenerated scores: B of E[lambda] per group against the run's delta.parquet
    if n == len(smp):
        fm = (lmp - lmp.mean(0)) * n / (n - 1)
        chk = nest.bands(S, m, rc, fm, args.batch)
        d = pd.read_parquet(src / "delta.parquet")
        dev = max(abs(chk[g]["B"][j] - B0) / max(abs(B0), 1e-12) for g in chk for j, b in enumerate(buses)
                  for B0 in [d[(d.q == f"E[λ{b}]") & (d.group == g)].B.iloc[0]])
        assert dev < 1e-6, f"regenerated scores do not reproduce {src}/delta.parquet (max rel dev {dev:.2e})"

    t1 = time.perf_counter()
    res = ratio_band(lambda fc, **kw: nest.bands(S, m, rc, fc, args.batch, **kw), lmp, c_thr)
    res.update(ratio_band(all_call(S, rc, n, args.batch), lmp, c_thr))
    t_band = time.perf_counter() - t1
    meta = dict(n=n, n_run=len(smp), tag=args.tag, family=args.family, block=args.block, seed=seed, repro_dev=dev,
                t_sample=t_sample, t_band=t_band)
    rows, grows = [], []
    for g, r in res.items():
        for j, b in enumerate(buses):
            rows.append(dict(case=case, bus=b, c=c_thr[j], group=g, **{k: r[k][j] for k in COLS}, **meta))
            grows += [dict(bus=b, group=g, param=p, grad_T=v, sd_change=np.sqrt(r["Sigma"][p, p]))
                      for p, v in enumerate(r["grad"][:, j])]
    tab = pd.DataFrame(rows)
    out.mkdir(parents=True, exist_ok=True)
    tab.to_parquet(out / "tail_band.parquet", index=False)
    pd.DataFrame(grows).to_parquet(out / "grad.parquet", index=False)
    write_summary(out, args, tab)
    print(tab[["bus", "group", "T", "se_T", "B2", "se_B2", "B", "se_B"]].to_string(index=False, float_format="%.4g"))
    print(f"E[lambda] B reproduction max rel dev {dev:.2e}; sample {t_sample:.0f} s, interval {t_band:.0f} s")


def fmt_B(r):
    """B_T cell: 'B ± se' if the debiased B^2 > 0, else 'unresolved (upper bound U): B² = v ± se'."""
    if r.resolved:
        return f"{r.B:.3g} ± {r.se_B:.2g}"
    return f"unresolved (upper bound {r.B_upper:.3g}): B² = {r.B2:.3g} ± {r.se_B2:.2g}"


def write_summary(out, args, tab):
    """summary.md from the tail_band table (meta columns n, n_run, tag, family, block, seed, repro_dev, t_sample, t_band)."""
    mt = tab.iloc[0]
    src = f"results/{args.case}_nested/{mt.tag}"
    chk = (f"check: B of E[lambda] per group reproduces the run's delta.parquet to max relative deviation "
           f"{mt.repro_dev:.1e} (asserted < 1e-6)" if mt.n == mt.n_run else
           f"no reproduction check (n = {mt.n} differs from the run's {mt.n_run}; delta.parquet is for the full run)")
    L = [f"# Linear-response range of the tail mean, {args.case} (raw ISO forecast errors, actual - forecast)", "",
         f"theta0 samples: n = {mt.n} LMPs from {src}/samples.parquet (no new OPF solves; "
         f"the run's {mt.n} theta0 solves are reused). Scores regenerated from seed {mt.seed} "
         f"(np.random.default_rng, blocks of {mt.block}, family {mt.family}); {chk}. "
         f"Time: model + scores {mt.t_sample:.0f} s" + ("" if np.isnan(mt.t_band) else f", intervals {mt.t_band:.1f} s") + ".", "",
         "T = c + E[(lambda - c)+] / P(lambda > c) ($/MWh), c the 0.9 quantile of the theta0 LMPs (as "
         "ny_bootstrap.tail_mean_stats). grad T = (grad E[(lambda-c)+] - (T - c) grad P) / P, B_T = sqrt(grad T^T Sigma grad T) "
         "per parameter group (Sigma the group's covariance of reference changes; rho_up / rho_dn and nug_up / nug_dn the "
         "secant steps; 'all' pools bias, spread, tail, skew, rho, nug with block-diagonal Sigma). "
         "B^2 is debiased (B^2 = grad^T Sigma grad - tr(Sigma V)) with se from cn.band's influence variance applied to the "
         "influence f_T = ((lambda-c)+ - (T-c) 1{lambda>c}) / P, plus the plug-in terms of E-hat and P-hat in grad T "
         "(parquet se_B2; se_B2_noplugin without them). The debiasing omits the O(1/n) bias from the noise of E-hat and "
         "P-hat in grad T (rank 2, small: +0.012 +- 0.021 in a review check). Where the debiased B^2 <= 0 the row is "
         "'unresolved' and shows B^2 ± se with the upper bound sqrt(max(B^2 + 2 se, 0)). B_naive = sqrt(grad T^T Sigma "
         "grad T) not debiased; the last column is sqrt(tr(Sigma V)), the bias subtracted from B_naive^2. "
         "Spread at fixed b. Units: T, se_T, B, se, B_naive in $/MWh; B^2 in ($/MWh)^2.", "",
         "| bus | c | T ± se | group | B_T ± se | B_naive | sqrt(subtracted bias of B²) |", "|---|---|---|---|---|---|---|"]
    for _, r in tab.iterrows():
        L.append(f"| {r.bus} | {r.c:.2f} | {r['T']:.4g} ± {r.se_T:.2g} | {r.group} | {fmt_B(r)} | "
                 f"{r.B_naive:.3g} | {np.sqrt(max(r.noise, 0)):.2g} |")
    (out / "summary.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", choices=("ny", "texas2k"), default="ny")
    ap.add_argument("--tag", default="nested_all_T2", help="results/<case>_nested/<tag> (figures/grids.py METHOD_CASES)")
    ap.add_argument("--family", default="skewt")
    ap.add_argument("--block", type=int, default=opool.BLOCK, help="must match the run's --block (draw order)")
    ap.add_argument("--batch", type=int, default=4000)
    ap.add_argument("--n", type=int, default=0, help="first n samples only (small run; n a multiple of --block)")
    ap.add_argument("--seed", type=int, default=None, help="score seed (default CASES[case]['seed'], the run's)")
    ap.add_argument("--summary-only", action="store_true", help="rewrite summary.md from tail_band.parquet")
    main(ap.parse_args())
