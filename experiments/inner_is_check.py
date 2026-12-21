"""Check of the importance-sampled inner draws (grid_cases.nested_inner ist=) on a few fixed theta draws of `--case`: IS at R = args.R
(args.is_reps independent replicates per theta) against plain inner draws at R_plain = args.R_plain (args.plain_reps replicates), for
E[lambda_1], P(shed), P(lambda_1 > c). Prints and writes results/<case>_inner_is_check/summary.md: difference in se units, inner variance
ratio plain / IS per sample (equal solves; with the one-off scan solves spread over --B outer draws), ESS fraction, max weight.
Thetas: theta0, bias at +-2 Delta_bias (all zones), the largest-spread draw of 100 spread draws, and the first draw of the 'all' variant.
Seeds: model seed [spec seed, 11, variant id] as in nested_main; plain replicate r of theta j uses [seed, 21, j, r], IS [seed, 22, j, r]."""
import argparse
import time

import numpy as np
import pandas as pd

from experiments import grid_cases as gc
from experiments import is_prod as isp
from experiments import nested as nest
from lmpsens import nested as lnest
from lmpsens import opfpool as opool
from lmpsens import zone_theta as zth


def theta_set(m, rc, seed):
    """dict of 5 theta draws (b_zone, log_s, inv_nu, g each (5, Z)) and their labels."""
    Z = m["Z"]
    first = np.array([np.flatnonzero(m["zone"] == z)[0] for z in range(Z)])
    base = dict(b_zone=np.tile(m["b_zone"], (5, 1)), log_s=np.zeros((5, Z)), inv_nu=np.tile(1 / m["nu"][first], (5, 1)),
                g=np.tile(m["g"][first], (5, 1)))
    d = rc["delta"]["bias"]
    base["b_zone"][1] += 2 * d
    base["b_zone"][2] -= 2 * d
    sp = zth.zone_theta(np.random.default_rng([seed, 11, nest.VARIANT_IDS.index("spread")]), m, rc, ("spread",), 100)
    j = int(np.argmax(sp["log_s"].mean(1)))
    base["log_s"][3] = sp["log_s"][j]
    al = zth.zone_theta(np.random.default_rng([seed, 11, nest.VARIANT_IDS.index("all")]), m, rc, nest.NESTED_GROUPS, 1)
    for k_ in base:
        base[k_][4] = al[k_][0]
    return base, ["theta0", "bias +2D", "bias -2D", f"spread (draw {j})", "random (all, draw 0)"]


def run(args):
    spec = gc.CASES[args.case]
    seed = spec["seed"]
    c, net, zone_all = gc.load_network(args.case)
    m, rc, ks, dirs = nest.band_setup(args.case, args.family, c, zone_all)
    cols = np.array([int(np.flatnonzero(c.bus_ids == b)[0]) for b in spec["buses"]])
    args.ref_tag = args.ref_tag or {"ny": "nested_all_T_corr3", "texas2k": "nested_all_T2"}[args.case]  # current theta0 run per case
    ref = pd.read_parquet(gc.ROOT / "results" / f"{args.case}_nested" / args.ref_tag / "samples.parquet")
    thr = np.array([ref[f"lmp_{b}"].quantile(0.9) for b in spec["buses"]])  # as nested_main: 0.9 quantile at theta0
    mon, pilot = opool.start_solver(net, c.pd, m, "monitored", seed)
    pool = opool.make_pool(gc.pool_source(args.case), args.workers, pilot["lines"])
    prop = isp.shed_proposal(net, c.pd, m["loaded"], m, seed)
    n_scan = prop["n_scan"] + prop["n_sys"] + prop["n_cond"]
    lb_ = lambda k_: ref[k_].to_numpy()  # noqa: E731
    Fref = lnest.statistic_matrix(np.column_stack([lb_(f"lmp_{b}") for b in spec["buses"]]), lb_("shed_mw"),
                               lb_(f"lmp_up_{spec['buses'][0]}"), lb_(f"lmp_dn_{spec['buses'][0]}"), thr, excess=True)
    ist = dict(prop=prop, alpha=args.is_alpha, ref=Fref.mean(0))
    th, labels = theta_set(m, rc, seed)
    groups = nest.NESTED_GROUPS
    L = len(thr)
    q = dict(E=0, P=L, shed=2 * L)
    rows, t_tot = [], time.perf_counter()
    try:
        for j, lab in enumerate(labels):
            thj = lambda r: {k_: np.repeat(v[j:j + 1], r, 0) for k_, v in th.items()}  # noqa: E731
            t0 = time.perf_counter()
            Qp, S2p, sp_ = nest.nested_inner(pool, m, thj(args.plain_reps), groups, [seed, 21, j], args.R_plain, thr, m["loaded"], cols,
                                           max(2 * args.workers, 1))
            tp = time.perf_counter() - t0
            t0 = time.perf_counter()
            Qi, S2i, si_, ex = nest.nested_inner(pool, m, thj(args.is_reps), groups, [seed, 22, j], args.R, thr, m["loaded"], cols,
                                               max(2 * args.workers, 1), ist=ist)
            ti = time.perf_counter() - t0
            for name, qi in q.items():
                mp, sep = Qp[:, qi].mean(), np.sqrt(S2p[:, qi].mean() / (args.R_plain * args.plain_reps))
                if name == "shed":  # zero hits give se 0: use the (k + 1) / (n + 2) rate for the se
                    n_, pt = args.R_plain * args.plain_reps, (mp * args.R_plain * args.plain_reps + 1) / (args.R_plain * args.plain_reps + 2)
                    sep = np.sqrt(pt * (1 - pt) / n_)
                mi = Qi[:, qi].mean()
                sei = np.sqrt(S2i[:, qi].mean() / (args.R * args.is_reps))  # from the reported inner s2
                sei_rep = Qi[:, qi].std(ddof=1) / np.sqrt(args.is_reps)  # from the replicate scatter
                v_p, v_i = S2p[:, qi].mean(), S2i[:, qi].mean()
                rows.append(dict(theta=lab, stat=name, plain=mp, plain_se=sep, IS=mi, IS_se=sei, IS_se_rep=sei_rep,
                                 diff_se=(mi - mp) / np.hypot(sep, sei), var_ratio=v_p / v_i if v_i > 0 else np.nan,
                                 var_ratio_scan=v_p / v_i * args.R / (args.R + n_scan / args.B) if v_i > 0 else np.nan))
            for r_ in rows[-3:]:
                r_.update(ess_mean=ex["ess_frac"].mean(), max_w=ex["max_w"].max(), frac_p=ex["frac"][:, 0].mean(),
                          frac_prod=ex["frac"][:, 1].mean(), frac_common=ex["frac"][:, 2].mean(), frac_nom=ex["frac"][:, 3].mean())
            print(f"{lab}: plain {sp_} solves {tp:.0f} s, IS {si_} solves {ti:.0f} s", flush=True)
    finally:
        if pool is not None:
            pool.terminate()
    df = pd.DataFrame(rows)
    out = gc.ROOT / "results" / f"{args.case}_inner_is_check"
    out.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out / "check.parquet", index=False)
    cols_ = ["theta", "stat", "plain", "plain_se", "IS", "IS_se", "IS_se_rep", "diff_se", "var_ratio", "var_ratio_scan"]
    L_ = [f"# Inner importance sampling check, {args.case} {args.family}", "",
          f"IS: R = {args.R} x {args.is_reps} replicates, alpha {args.is_alpha:g}; plain: R = {args.R_plain} x {args.plain_reps} replicates; seed {seed}; "
          f"scan {n_scan} solves ({prop['t_scan']:.0f} s) counted in var_ratio_scan as n_scan / B, B = {args.B}. "
          f"Thresholds c = {np.round(thr, 2).tolist()} $/MWh. diff_se = (IS - plain) / sqrt(se_IS^2 + se_plain^2). var_ratio = plain s2 / IS s2 per sample.", "",
          df[cols_].to_markdown(index=False, floatfmt=".4g"), "",
          df.dropna(subset=["ess_mean"])[["theta", "stat", "ess_mean", "max_w", "frac_p", "frac_prod", "frac_common", "frac_nom"]].drop_duplicates("theta").to_markdown(index=False, floatfmt=".3g")]
    (out / "summary.md").write_text("\n".join(L_) + "\n")
    print("\n".join(L_), f"\ntotal {time.perf_counter() - t_tot:.0f} s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="ny")
    ap.add_argument("--family", default="skewt")
    ap.add_argument("--ref-tag", default=None, help="default: ny nested_all_T_corr3, texas2k nested_all_T2")
    ap.add_argument("--R", type=int, default=1000)
    ap.add_argument("--is-reps", type=int, default=10)
    ap.add_argument("--R-plain", type=int, default=5000)
    ap.add_argument("--plain-reps", type=int, default=6)
    ap.add_argument("--is-alpha", type=float, default=0.5)
    ap.add_argument("--B", type=int, default=100, help="outer draws of the intended nested run (spreads the scan solves)")
    ap.add_argument("--workers", type=int, default=4)
    run(ap.parse_args())
