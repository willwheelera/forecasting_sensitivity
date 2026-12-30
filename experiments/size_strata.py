"""Inner sizes R_h and outer allocation n_h of a stratified nested run (experiments/nested.py --R-strata-from), from a finished
plain run, by the rule used for TX on 2026-12-09 (discussion_log, design A), with no OPF solves.

Rule (per grid, from its own plain run; strata and allocation exactly as nested.strata_setup):
1. Strata: K equal-probability strata on s = u.z, u the combined direction of nested.strata_basis.
2. R_h: per stratum, the inner size at which the median inner sd of each E[λ] and P(shed) row is INNER_FRAC of its outer sd
   sigma_dist, R = median_h(s2) / (INNER_FRAC sigma)^2 (s2 / R = inner variance of Qbar), the largest over those rows; at least
   R_FLOOR and rounded up to a multiple of R_STEP (mix_bus with alpha 0.5: even n0 and n_j, as the half-sample T needs).
   No such target for the T rows (the se targets below govern; decided 12-09).
3. n: the smallest of N_GRID whose cost-aware Neyman allocation (outer_strata.strata_design) has predicted se(E)/|E| <= SE_MEAN
   and se(sigma_dist)/sigma_dist <= SE_SD on every row of u (E[λ], P(shed), T); the largest n with a warning if none does.
Rows whose sigma_dist^2 estimate is <= 0 (no outer spread above the inner noise) are left out of both targets (NaN in sizing.md).
4. Wall time: predicted strata wall = SETUP_S[case] + solves / rate, rate = solves per second of the plain run's nested loop (last
   'draws i/B, N solves, T s' line of its log <dir>.log, same workers), else RATE[case]. If the n of rule 3 predicts more than
   TIME_FRAC of --timeout-s (the strata step's timeout), print a WARNING and take the largest n of N_GRID that fits (the
   smallest n, with a second WARNING, if none does): finishing inside the timeout outranks the se targets.
5. Stop: if any R_h exceeds the plain run's nominal R0, both files are still written, sizing.md and stdout get a STOP line naming
   each such stratum's driving row (median s2, sigma_dist^2, R needed), and the script exits nonzero so the job_queue chain skips
   the strata step (user, 12-09: inflated inner sizes are decided by hand).
Writes strata_sizing.json and sizing.md into the plain run directory; sizing.md names the row that drives R_h in every stratum.

    uv run python experiments/size_strata.py --case texas2k --from results/texas2k_nested/mixbus_T_B2000_ml
"""
import argparse
import json
import re
import warnings
from pathlib import Path

import numpy as np

INNER_FRAC = 0.1  # inner sd target, fraction of sigma_dist (E[λ], P(shed) rows)
SE_MEAN, SE_SD = 0.02, 0.05  # se targets: se(E)/|E| and se(sigma_dist)/sigma_dist
R_FLOOR, R_STEP = 50, 4
N_GRID = (2000, 3000, 4000)
K = 4
TIME_FRAC = 0.8  # predicted wall must stay under this fraction of the strata timeout
RATE = {"texas2k": 3.0e6 / 11950, "ny": 1400.0}  # solves/s at 6 workers when the plain log is missing (TX mixbus_T_B2000; NY job_queue)
SETUP_S = {"texas2k": 1200.0, "ny": 300.0}  # strata-run setup before the nested loop (theta0, scan, pilot, strata_setup), s


def predict_se(Y, S2, h, W, nh, Rh, R0):
    """Predicted relative se (Q, 2) of the stratified mean and sigma_dist of each statistic for a design with nh (K,) draws and
    inner size Rh (K,) per stratum, from plain draws Y (B, Q) (Qbar), S2 (B, Q) (s2, inner variance of Qbar = s2 / R0) and strata
    h (B,); W (K,) stratum probabilities. NaN entries of Y are left out per statistic. With the inner noise at R0 replaced by that at
    R_h, var_h = var(Y_h) + mean(s2_h) (1/R_h - 1/R0):
      var(mean) = sum_h W_h^2 var_h / n_h,
      var(sigma^2) ~ sum_h W_h^2 [var((Y_h - mu)^2) + 4 (mean(Y_h) - mu)^2 mean(s2_h) (1/R_h - 1/R0)] / n_h,
    sigma^2 = var(Y) - mean(S2) / R0. Returns columns se(E)/|E|, se(sigma)/sigma = se(sigma^2) / (2 sigma^2)."""
    mu = np.nanmean(Y, 0)
    vm, vs = np.zeros(Y.shape[1]), np.zeros(Y.shape[1])
    for k in range(len(W)):  # K strata; the statistics are vectorised
        y, s2, dR = Y[h == k], S2[h == k], 1 / Rh[k] - 1 / R0
        vm += W[k] ** 2 * (np.nanvar(y, 0, ddof=1) + np.nanmean(s2, 0) * dR) / nh[k]
        vs += W[k] ** 2 * (np.nanvar((y - mu) ** 2, 0, ddof=1) + 4 * (np.nanmean(y, 0) - mu) ** 2 * np.nanmean(s2, 0) * dR) / nh[k]
    sig2 = np.nanvar(Y, 0, ddof=1) - np.nanmean(S2, 0) / R0
    sig2 = np.where(sig2 > 0, sig2, np.nan)  # no outer spread above the inner noise: no sigma_dist target for the row
    return np.column_stack([np.sqrt(np.maximum(vm, 0)) / np.abs(mu), np.sqrt(np.maximum(vs, 0)) / (2 * sig2)])  # few-draw estimates can dip below 0


def inner_parts(Y, S2, h, R0, K):
    """med (Q, K) median s2 per statistic and stratum, sig2 (Q,) sigma_dist^2 = var(Y) - mean(S2) / R0 (NaN if <= 0)."""
    sig2 = np.nanvar(Y, 0, ddof=1) - np.nanmean(S2, 0) / R0
    med = np.column_stack([np.nanmedian(S2[h == k], 0) for k in range(K)])
    return med, np.where(sig2 > 0, sig2, np.nan)


def inner_R(Y, S2, h, R0, K, frac=INNER_FRAC):
    """(Q, K) inner size per statistic and stratum at which the median inner sd sqrt(s2 / R) of the stratum's draws is frac sigma_dist,
    R = median_h(s2) / (frac sigma)^2, sigma^2 = var(Y) - mean(S2) / R0 (Y, S2 (B, Q), h (B,)); NaN for rows with sigma^2 <= 0."""
    med, sig2 = inner_parts(Y, S2, h, R0, K)
    return med / (frac**2 * sig2[:, None])


def driver_rows(R_rows, med, sig2, rows_n):
    """Per stratum, the row driving R_h (argmax over rows of R_rows (Q, K)): list of dict(row, R, med, sig2); row None if all NaN."""
    out = []
    for k in range(R_rows.shape[1]):
        col = R_rows[:, k]
        if np.all(np.isnan(col)):
            out.append(dict(row=None, R=np.nan, med=np.nan, sig2=np.nan))
            continue
        i = int(np.nanargmax(col))
        out.append(dict(row=rows_n[i], R=float(col[i]), med=float(med[i, k]), sig2=float(sig2[i])))
    return out


def stop_line(Rh, R0, drivers):
    """The STOP line if any R_h (K,) exceeds R0 (rule 5), else None."""
    bad = np.flatnonzero(np.asarray(Rh) > R0)
    if not len(bad):
        return None
    parts = [f"h{k}: R_h {Rh[k]} from {drivers[k]['row']} (median s2 {drivers[k]['med']:.4g}, sigma_dist^2 {drivers[k]['sig2']:.4g}, "
             f"R needed {drivers[k]['R']:.0f})" for k in bad]
    return f"STOP: size_strata: R_h > plain R0 = {R0} in " + "; ".join(parts) + ". Strata step not started; decide the design by hand."


def write_outputs(d, out, md, stop):
    """Write strata_sizing.json and sizing.md into d; then, if stop (str), print it and exit with status 2."""
    import sys
    (Path(d) / "strata_sizing.json").write_text(json.dumps(out, indent=1, ensure_ascii=False))
    (Path(d) / "sizing.md").write_text("\n".join(md))
    if stop:
        print(stop, flush=True)
        sys.exit(2)


def round_R(R, floor=R_FLOOR, step=R_STEP):
    """Inner sizes (K,): at least floor, rounded up to a multiple of step."""
    return (np.ceil(np.maximum(R, floor) / step) * step).astype(int)


def plain_arrays(per, rows):
    """Y (B, Q) Qbar and S2 (B, Q) s2 of the statistics rows, draws in order, and the plain run's R0 (one nominal R)."""
    piv = per.pivot(index="draw", columns="q", values=["Qbar", "s2"]).sort_index()
    R0 = per.R.unique()
    assert len(R0) == 1, "size_strata: the plain run must have one nominal R"
    return piv["Qbar"][rows].to_numpy(), piv["s2"][rows].to_numpy(), int(R0[0])


def fit_time(n_grid, met, wall, limit):
    """Rule 4: n (from n_grid, ascending) and the WARNING lines. met (len,) bool se targets met, wall (len,) predicted wall s,
    limit = TIME_FRAC timeout. The smallest n meeting the targets (else the largest n), unless its wall exceeds limit: then the
    largest n with wall <= limit, else the smallest n."""
    n_grid, met, wall = np.asarray(n_grid), np.asarray(met, bool), np.asarray(wall, float)
    i = int(np.argmax(met)) if met.any() else len(n_grid) - 1
    if wall[i] <= limit:
        return int(n_grid[i]), []
    warn = [f"WARNING: size_strata: n {n_grid[i]} predicts {wall[i] / 3600:.2f} h, over {limit / 3600:.2f} h "
            f"({TIME_FRAC:g} of the strata timeout); taking the largest n that fits"]
    ok = np.flatnonzero(wall <= limit)
    if len(ok):
        return int(n_grid[ok[-1]]), warn
    return int(n_grid[0]), warn + [f"WARNING: size_strata: no n of {n_grid.tolist()} fits ({wall[0] / 3600:.2f} h at n {n_grid[0]}); "
                                   "using it, the strata run will likely hit its timeout"]


def plain_rate(d, case, log=None):
    """Solves per second of the plain run in directory d: from the last 'draws i/B, N solves, T s' line of its log (default d.parent /
    (d.name + '.log'); the cluster's slurm output via --log), else RATE[case]. Returns (rate, source)."""
    log = Path(log) if log else Path(d).parent / f"{Path(d).name}.log"
    if log.exists():
        hits = re.findall(r"draws \d+/\d+, (\d+) solves, ([\d.]+) s", log.read_text())
        if hits and float(hits[-1][1]) > 0:
            return int(hits[-1][0]) / float(hits[-1][1]), str(log)
    return RATE[case], "RATE constant"


def choose(per, z, u, rows_u, rows_n, K=K, n_grid=N_GRID, wall_of=None, limit=np.inf):
    """The rule of the module docstring on the plain run per (latent z (B, D), direction u (D,)); wall_of(nh, Rh) predicted wall s,
    limit = TIME_FRAC timeout (rule 4). Returns dict(Rh, n, nh, W, cuts, met, R_rows (len(rows_n), K) inner sizes by row, se
    (len(rows_u), 2) at the choice, tried [(n, nh, worst se(E), worst se(sigma), wall s)], warn lines)."""
    from scipy import stats
    from experiments import outer_strata as es
    from lmpsens import outer_strata as os_
    h = os_.strata_of(z @ u, stats.norm.ppf(np.arange(1, K) / K))
    Yn, S2n, R0 = plain_arrays(per, rows_n)
    med, sig2 = inner_parts(Yn, S2n, h, R0, K)
    R_rows = med / (INNER_FRAC**2 * sig2[:, None])
    Rh = round_R(np.nanmax(R_rows, 0))
    Y, S2, _ = plain_arrays(per, rows_u)
    wall_of = wall_of or (lambda nh, Rh: 0.0)
    des, tried, mets = [], [], []
    for n in n_grid:  # every n: rule 4 may need a smaller or larger one than rule 3
        cuts, W, nh, _ = es.strata_design(per, z, u, K, n, Rh, rows_n, floor=min(50, n // (2 * K)))
        se = predict_se(Y, S2, h, W, nh, Rh, R0)
        mets.append(bool(np.nanmax(se[:, 0]) <= SE_MEAN and np.nanmax(se[:, 1]) <= SE_SD))  # NaN rows (no spread) carry no target
        des.append((cuts, W, nh, se))
        tried.append((n, nh.tolist(), float(np.nanmax(se[:, 0])), float(np.nanmax(se[:, 1])), float(wall_of(nh, Rh))))
    if not any(mets):
        warnings.warn(f"size_strata: se targets not met at n = {n_grid[-1]}")
    n, warn = fit_time(n_grid, mets, [t[4] for t in tried], limit)
    j = list(n_grid).index(n)
    cuts, W, nh, se = des[j]
    drv = driver_rows(R_rows, med, sig2, rows_n)
    return dict(Rh=Rh, n=n, nh=nh, W=W, cuts=cuts, met=mets[j], R_rows=R_rows, drivers=drv, stop=stop_line(Rh, R0, drv),
                se=se, tried=tried, R0=R0, warn=warn,
                wall=tried[j][4])


def run_meta(d):
    """Seed and family of the plain run in directory d, read back from its summary.md."""
    txt = (Path(d) / "summary.md").read_text()
    return int(re.search(r"seed (\d+) \(np.random.default_rng\)", txt).group(1)), re.search(r"Family (\w+);", txt).group(1)


def sizing_md(case, d, res, rows_u, rows_n, ratio):
    """Lines of sizing.md: the rule, inner sizes by row, the n tried, the predicted se at the choice."""
    L = [f"# Stratum sizing for {case}, from {d}", "",
         f"Rule (experiments/size_strata.py; TX 12-09 design A): K = {K} equal-probability strata on s = u.z; R_h = largest over the "
         f"E[λ] and P(shed) rows of the size where the median inner sd is {INNER_FRAC} sigma_dist, at least {R_FLOOR}, rounded up to a "
         f"multiple of {R_STEP}; n = smallest of {list(N_GRID)} with cost-aware Neyman n_h and predicted se(E)/|E| <= {SE_MEAN:.0%} and "
         f"se(sigma_dist)/sigma_dist <= {SE_SD:.0%} on every row of u. Plain run: nominal R0 = {res['R0']}, {ratio:g} solves per unit R.", "",
         f"**Chosen: R_h {res['Rh'].tolist()}, n {res['n']}, n_h {res['nh'].tolist()}, about {res['solves']:.3g} nested solves; "
         f"targets {'met' if res['met'] else 'NOT met'}; predicted wall {res['wall'] / 3600:.2f} h ({res['rate']:.0f} solves/s from "
         f"{res['rate_src']}, plus {res['setup']:.0f} s setup; strata timeout {res['timeout']:.0f} s, limit {TIME_FRAC:g} of it).**", ""]
    L += ([f"**{res['stop']}**", ""] if res.get("stop") else []) + [f"**{w}**" for w in res["warn"]] + ([""] if res["warn"] else [])
    L += ["| stratum | R_h | driving row | R needed |", "|---|---|---|---|"]
    L += [f"| h{k} | {res['Rh'][k]} | {dv['row']} | {dv['R']:.0f} |" for k, dv in enumerate(res["drivers"])] + [""]
    L += ["| row | " + " | ".join(f"R needed h{k}" for k in range(K)) + " |", "|---|" + "---|" * K]
    L += [f"| {q} | " + " | ".join(f"{r:.0f}" for r in res["R_rows"][i]) + " |" for i, q in enumerate(rows_n)]
    L += ["", "| n | n_h | worst se(E)/E | worst se(sigma)/sigma | solves | wall h |", "|---|---|---|---|---|---|"]
    L += [f"| {n} | {nh} | {a:.2%} | {b:.2%} | {ratio * np.dot(nh, res['Rh']):.3g} | {t / 3600:.2f} |" for n, nh, a, b, t in res["tried"]]
    L += ["", "| row | se(E)/E | se(sigma)/sigma |", "|---|---|---|"]
    L += [f"| {q} | {a:.2%} | {b:.2%} |" for q, (a, b) in zip(rows_u, res["se"])]
    return L + [""]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--case", choices=("ny", "texas2k"), required=True)
    ap.add_argument("--from", dest="plain", required=True, help="finished plain run directory (nested.parquet, summary.md)")
    ap.add_argument("--timeout-s", type=float, default=21600, help="the strata step's timeout, s (rule 4)")
    ap.add_argument("--corr-pairs", default=None, help="as experiments/nested.py (default: the case's; 'none' = independent)")
    ap.add_argument("--log", default=None, help="the plain run's log with its 'draws i/B, N solves, T s' lines (default <dir>.log; the cluster's results/slurm/*.out)")
    ap.add_argument("--season", choices=("summer", "winter"), default="summer", help="season of the plain run (its zone fits, load level and commitment)")
    ap.add_argument("--scarcity", default=None, choices=(None, "iso"), help="price model of the plain run, as experiments/nested.py (reserve curve name)")
    ap.add_argument("--fast-start-mw", type=float, default=None, help="as experiments/nested.py: quick-start MW of the plain run's price model")
    args = ap.parse_args(argv)
    from experiments import grid_cases as gc
    from experiments import nested
    gc.set_season(args.season)
    d = Path(args.plain)
    seed, family = run_meta(d)
    spec = gc.CASES[args.case]
    c, net, zone_all = gc.load_network(args.case, args.scarcity or None, args.fast_start_mw or None)
    m, rc, _, _ = nested.band_setup(args.case, family, c, zone_all)
    cps = spec.get("corr_pairs", "") if args.corr_pairs is None else args.corr_pairs
    if cps and cps != "none":
        nested.corr_pairs_setup(rc, spec, cps)
    import pandas as pd
    per0 = pd.read_parquet(d / "nested.parquet", columns=["q"])
    e_rows = [q for q in dict.fromkeys(per0.q) if re.fullmatch(r"E\[λ\d+\]", q)]
    b = nested.strata_basis(d, m, rc, seed, e_rows)
    per = b["per"]
    ratio = float((per.n_inner / per.R).iloc[0]) if "n_inner" in per and per.n_inner.notna().any() else 1.0
    rate, src = plain_rate(d, args.case, args.log)
    setup = SETUP_S[args.case]
    res = choose(per, b["z"], b["u"], b["rows_u"], b["rows_n"], wall_of=lambda nh, Rh: setup + ratio * float(nh @ Rh) / rate,
                 limit=TIME_FRAC * args.timeout_s)
    res.update(solves=ratio * float(res["nh"] @ res["Rh"]), rate=rate, rate_src=src, setup=setup, timeout=args.timeout_s)
    out = dict(case=args.case, seed=seed, family=family, corr_pairs=cps, plain=str(d), K=K, n=int(res["n"]), Rh=res["Rh"].tolist(),
               nh=res["nh"].tolist(), W=res["W"].tolist(), met=res["met"], solves=res["solves"], R0=res["R0"],
               wall_s=res["wall"], rate=rate, timeout_s=args.timeout_s, warn=res["warn"],
               se=dict(zip(b["rows_u"], res["se"].tolist())), rule=dict(inner_frac=INNER_FRAC, se_mean=SE_MEAN, se_sd=SE_SD,
                                                                        R_floor=R_FLOOR, R_step=R_STEP, n_grid=list(N_GRID),
                                                                        time_frac=TIME_FRAC))
    out.update(drivers=res["drivers"], stop=res["stop"])
    for w in res["warn"]:
        print(w, flush=True)
    j = list(N_GRID).index(out["n"])
    print(f"size_strata {args.case}: R_h {out['Rh']}, n {out['n']}, n_h {out['nh']}, {out['solves']:.3g} solves, predicted wall "
          f"{res['wall'] / 3600:.2f} h at {rate:.0f} solves/s ({src}) + {setup:.0f} s setup (timeout {args.timeout_s / 3600:.1f} h); "
          f"targets {'met' if out['met'] else 'NOT met'}; worst se(E)/E {res['tried'][j][2]:.2%}, se(sigma)/sigma {res['tried'][j][3]:.2%}",
          flush=True)
    write_outputs(d, out, sizing_md(args.case, d, res, b["rows_u"], b["rows_n"], ratio), res["stop"])
    return out


if __name__ == "__main__":
    main()
