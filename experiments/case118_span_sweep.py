"""Delta-method interval of two bus-49 statistics against the distance scale of the load-error correlation.

Same Gaussian base model and parameter model as `experiments/case118_nested.py --buses all` (parameter model
cn.sweep_reference_changes(), values printed in summary.md), but the Thevenin distances are scaled so the largest load-bus distance equals
`span` (km), for each span in --spans. Statistics Q: E[lambda49] ($/MWh) and P(lambda49 > 35). The bias-error
covariance is Delta_b^2 C, so the span enters both the load errors and the parameter-error covariance.
Common random numbers: the same N(0, I) draws (seed --seed, default 20268000) are
coloured by each span's covariance. B = sqrt(sum over groups of B_g^2) (noise-corrected), n* = (sigma_Q / B)^2.

Writes results/case118_span_sweep/: summary.md, table.parquet.
Run:  uv run python experiments/case118_span_sweep.py [--n 100000] [--spans 250,330,502,730,1000]
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

import argparse
import time

import numpy as np
import pandas as pd

import experiments.case118_nested as cn
from experiments.case118_sampling import Walk

OUT = cn.ROOT / "results" / "case118_span_sweep"
QN = ("E[λ49]", "P(λ49>35)")
THRESH = 35.0  # $/MWh
CALL_SIZE = 10_000  # samples per region look-up call, as case118_nested --call-size


def one_span(span, z, inp, rc, table, bidx):
    """Delta-method rows for one span (km). z (n, k) standard normals. Returns (rows, f): rows is a list of dicts (one per
    statistic), f (n, 2) the per-sample statistics [lambda49, 1{lambda49 > 35}]."""
    n, k = z.shape
    inp = dict(inp, span=span)
    m = cn.base_model(inp)
    sd, R0 = m["sd"], m["R"]
    C0 = np.outer(sd, sd) * R0
    Sinv = np.linalg.inv(C0)
    x = z @ np.linalg.cholesky(C0).T
    cache = Walk(table)
    t0 = time.perf_counter()
    lmp = np.vstack([cn.lookup(cache, table, x[lo:lo + CALL_SIZE], bidx, lo)[1] for lo in range(0, n, CALL_SIZE)])
    t_look = time.perf_counter() - t0
    f = np.column_stack([lmp[:, 0], (lmp[:, 0] > THRESH).astype(float)])
    Q0, sigma_Q = f.mean(0), f.std(0, ddof=1)
    fc = (f - Q0) * n / (n - 1)
    dvecs = cn.delta_vectors(m, rc)
    base_scorer = cn.make_scorer(m, x, Sinv)
    # dQ/d log span: rho_ij = exp(-d_ij/d0) a_i a_j, d_ij proportional to span, so drho_ij/dlog span = -(d_ij/d0) R_ij
    # (the Fisher-z chain gives the same); LR derivative mean_n[(sum_ij S_nij c_ij) f_n]. dQ/dlog d0 = minus this.
    # The rho scores are computed once, inside the rho-group band, and projected on c there.
    iu = np.triu_indices(k, 1)
    c = -(m["km"][iu] / inp["ell"]) * R0[iu]
    proj = {}

    def scorer(g, lo, hi):
        S = base_scorer(g, lo, hi)
        if g == "rho":
            proj[lo] = S @ c
        return S

    bands = {g: cn.group_band(g, x, n, fc, m, rc, Sinv, dvecs, 4000, scorer) for g in cn.GROUPS}
    pool = cn.all_band(x, n, fc, m, rc, Sinv, dvecs, 4000, scorer)
    u = np.concatenate([proj[lo] for lo in sorted(proj)])[:, None] * fc
    dQ, se_dQ = u.mean(0), u.std(0, ddof=1) / np.sqrt(n)
    tot_sd = float(np.sqrt(C0.sum()))
    rows = []
    for qi, q in enumerate(QN):
        B2, se2 = pool["B2"][qi], pool["se_B2"][qi]
        B = np.sqrt(max(B2, 0))
        rows.append(dict(
            span_km=span, q=q, mean_offdiag_rho=float(R0[iu].mean()), total_sd_mw=tot_sd,
            total_sd_ratio=tot_sd / float(np.sqrt((sd**2).sum())), Q0=Q0[qi], se_Q0=sigma_Q[qi] / np.sqrt(n),
            sigma_Q=sigma_Q[qi], B=B, se_B=se2 / (2 * B), **{f"B_{g}": bands[g]["B"][qi] for g in cn.GROUPS},
            **{f"se_B_{g}": bands[g]["se_B"][qi] for g in cn.GROUPS}, nstar=(sigma_Q[qi] / B) ** 2, dQ_dlogspan=dQ[qi], se_dQ_dlogspan=se_dQ[qi],
            solves=len(cache.t_solve), t_lookup=t_look, ell_km=inp["ell"]))
    return rows, f


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n", type=int, default=100_000)
    ap.add_argument("--spans", default="250,330,base,730,1000", help="km; 'base' = the NYISO span of the reference run")
    ap.add_argument("--seed", type=int, default=20268000)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    inp = cn.nyiso_inputs()
    rc = cn.sweep_reference_changes()
    k = len(inp["pd"])
    spans = [inp["span"] if s_ == "base" else float(s_) for s_ in args.spans.split(",")]
    z = np.random.default_rng(args.seed).standard_normal((args.n, k))
    rows, t_all, fs = [], {}, []
    for span in spans:
        t0 = time.perf_counter()
        case, table, bidx, loaded = cn.setup()  # fresh region table: honest solve count per span
        r_, f_ = one_span(span, z, inp, rc, table, [int(np.flatnonzero(case.bus_ids == 49)[0])])
        rows += r_
        fs.append(f_)
        t_all[span] = time.perf_counter() - t0
        print(f"span {span:.0f} km: {rows[-1]['solves']} solves, {t_all[span]:.1f} s", flush=True)
    tab = pd.DataFrame(rows)
    tab["wall_s"] = tab.span_km.map(t_all)
    tab["seed"], tab["n"], tab["base_span_km"] = args.seed, args.n, inp["span"]
    tab["delta_b"], tab["delta_s"], tab["r_s"], tab["delta_z"] = (
        rc["delta"]["bias"], rc["delta"]["spread"], rc["r"]["spread"], rc["delta"]["rho"])
    # derivative of Q in log span at each interior span: three-point formula for uneven spacing, applied per sample
    # to the statistics (same draws), so the se comes from the paired combination
    sp = np.array(spans)
    fd, se_fd = np.full((len(sp), 2), np.nan), np.full((len(sp), 2), np.nan)
    for i in range(1, len(sp) - 1):
        h1, h2 = np.log(sp[i] / sp[i - 1]), np.log(sp[i + 1] / sp[i])
        w = np.array([-h2 / (h1 * (h1 + h2)), (h2 - h1) / (h1 * h2), h1 / (h2 * (h1 + h2))])
        d = w[0] * fs[i - 1] + w[1] * fs[i] + w[2] * fs[i + 1]
        fd[i], se_fd[i] = d.mean(0), d.std(0, ddof=1) / np.sqrt(len(d))
    tab["fd_dQ_dlogspan"] = fd.reshape(-1)  # rows are span-major, then Q
    tab["se_fd"] = se_fd.reshape(-1)
    tab.to_parquet(OUT / "table.parquet", index=False)
    write_summary(tab, args, rc)


def fdtxt(r):
    return "-" if not np.isfinite(r.fd_dQ_dlogspan) else f"{r.fd_dQ_dlogspan:.4g} ± {r.se_fd:.2g}"


def write_summary(tab, args, rc):
    base = tab.base_span_km.iloc[0]
    ref = pd.read_parquet(cn.ROOT / "results/case118_nested/allbus_gauss_B1000/delta.parquet")
    ref = ref[(ref.group == "all") & ref.q.isin(QN)].set_index("q")
    L = ["# Delta interval against the distance scale of the load-error correlation (118-bus, Gaussian)", "",
         f"n = {args.n:,} samples per span, common random numbers (seed {args.seed}); prices $/MWh, loads MW. "
         f"Model as `case118_nested.py --buses all` ({cn.sweep_model_text(rc)}); only the span (largest load-bus distance, km) changes, d0 = {tab.ell_km.iloc[0]:.0f} km. B = total interval, "
         "n* = (sigma_Q / B)^2. Total-load sd ratio is against independent buses.", ""]
    for q in QN:
        t = tab[tab.q == q]
        L += [f"## {q}", "", "| span (km) | mean off-diag rho | total sd (MW) | ratio | Q0 | sigma_Q | B ± se | B bias | B spread "
              "| B rho | n* | dQ/dlog span (LR) | dQ/dlog span (three-point FD) | solves | wall (s) |", "|" + "---|" * 15]
        for _, r in t.iterrows():
            L.append(f"| {r.span_km:.0f} | {r.mean_offdiag_rho:.3f} | {r.total_sd_mw:.1f} | {r.total_sd_ratio:.2f} | "
                     f"{r.Q0:.4g} ± {r.se_Q0:.2g} | {r.sigma_Q:.4g} | {r.B:.4g} ± {r.se_B:.2g} | {r.B_bias:.4g} | "
                     f"{r.B_spread:.4g} | {r.B_rho:.4g} | {r.nstar:.0f} | {r.dQ_dlogspan:.4g} ± {r.se_dQ_dlogspan:.2g} | {fdtxt(r)} | {r.solves} | {r.wall_s:.0f} |")
        L.append("")
    L += ["## Comparison with the earlier reference run results/case118_nested/allbus_gauss_B1000", "",
          "That run used the older hard-coded parameter model (Delta_b 0.23, spread 0.14 r 0.30), so differences are expected "
          "and this is not a reproduction check.", "",
          f"| Q | this run B ({base:.3f} km) | earlier reference B | z |", "|---|---|---|---|"]
    for q in QN:
        t = tab[(tab.q == q) & (tab.span_km == base)]
        if len(t):
            r, e = t.iloc[0], ref.loc[q]
            L.append(f"| {q} | {r.B:.4f} ± {r.se_B:.2g} | {e.B:.4f} ± {e.se_B:.2g} | "
                     f"{(r.B - e.B) / np.hypot(r.se_B, e.se_B):.2f} |")
    d = tab[np.isfinite(tab.fd_dQ_dlogspan)]
    zz = (d.dQ_dlogspan - d.fd_dQ_dlogspan) / np.hypot(d.se_dQ_dlogspan, d.se_fd)
    k_ = zz.abs().idxmax()
    ratios = np.sort(tab.span_km.unique())
    ratios = ratios[1:] / ratios[:-1]
    fmin, fmax = ratios.min(), ratios.max()
    L += ["", "## Derivative check", "",
          "dQ/dlog span (LR) is the likelihood-ratio derivative from the per-pair correlation scores, dQ/dlog d0 is minus it. "
          "The finite-difference column is the three-point formula for uneven spacing in log span, applied per sample to the "
          f"same draws, so its se is from paired differences; it carries curvature error as the spans differ by a factor {fmin:.1f} to {fmax:.1f}. "
          f"Over the {len(d)} interior (span, statistic) pairs, the largest |z| between the two, with se combined as "
          f"sqrt(se_LR^2 + se_FD^2) (conservative, the two share draws), is {abs(zz[k_]):.2f} ({d.q[k_]} at {d.span_km[k_]:.0f} km).", "",
          "## Cost", "",
          f"Region look-ups in calls of {CALL_SIZE:,} samples, a fresh region table per span. OPF solves per span: "
          + ", ".join(f"{r.span_km:.0f} km {r.solves}" for r in tab[tab.q == QN[0]].itertuples())
          + f" (total {int(tab[tab.q == QN[0]].solves.sum())}). Wall time per span (s, in the parquet): "
          + ", ".join(f"{r.wall_s:.0f}" for r in tab[tab.q == QN[0]].itertuples()) + "."]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
