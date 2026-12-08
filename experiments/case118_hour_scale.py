"""Linear-response check: the 118-bus delta-method interval and n* when the load-error sd and the bias tracking error
are scaled to a low-uncertainty, evening and peak-uncertainty hour/season cell instead of the all-hours average.

Delta method only (no nested simulation), configuration of results/case118_nested/allbus_gauss_B1000 (tracked bias
Delta_b, spread and rho Delta from cn.grid_reference_changes(), recorded in its rc.parquet), same seed 20268000 and the same standard
normal draws (common random numbers): bus sds are scaled by f_sd, so the errors are scaled by f_sd exactly.

Factors, from results/nyiso_bias_season_block/seasonblock_delta.parquet (experiments/bias_season_block.py, zones,
tracker '(c) block c+e 30'):
  f_sd = sd_ratio: cell total error sd over the all-hours whole-record total sd (the sd the bus sds use), 2018-2025,
    rms over the 11 zones.
  Delta_own: bias tracking error in the cell's own sd units. The model Delta_b is in units of the bus sd, so
    Delta_b = Delta_b0 Delta_own(cell) / Delta_own(all hours, all seasons: rms over blocks of the 'all' season row, 0.2552), and f_D = f_sd Delta_b / Delta_b0 (MW), Delta_b0 the all-hours bias Delta of the allbus run (rc.parquet).
  low / peak: the season x block cells (the 24, not the 'all' margins) with the lowest / highest sd_ratio.
  evening: block 16-19 over all seasons.
n* is also reported at Delta_own +- se (the larger of the bootstrap and jackknife se; only the bias interval changes, the base
case has no range), so the n* ratios inherit this uncertainty.
Writes results/case118_hour_scale/{summary.md, delta.parquet, factors.parquet}.
Run: uv run python experiments/case118_hour_scale.py [--n 100000]
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

import argparse
import time
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd

from experiments import case118_nested as cn
from experiments.period import BLOCKS
from lmpsens.matpower import pglib_case

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "case118_hour_scale"
SRC = ROOT / "results" / "case118_nested" / "allbus_gauss_B1000"
SEED = 20268000
Q_SHOW = ("E[λ49]", "P(λ49>35)")


def factors():
    """(DataFrame (case, cell, f_sd, delta_own, se_own, delta_b, f_D, delta_b_lo, delta_b_hi), seasonblock table, DELTA_ALL).
    Cases base, low, evening, peak. se_own = max(se_boot, se_jack); delta_b_lo/hi at Delta_own -/+ se_own."""
    t = pd.read_parquet(ROOT / "results" / "nyiso_bias_season_block" / "seasonblock_delta.parquet")
    t["se_own"] = t[["se_boot", "se_jack"]].max(axis=1)
    cells = t[(t.season != "all") & (t.block != "all")].set_index(["season", "block"])
    allall = t[(t.season == "all")].set_index("block")
    delta_all = float(np.sqrt((allall.delta_own ** 2).mean()))
    lo, hi = cells.sd_ratio.idxmin(), cells.sd_ratio.idxmax()
    ev = allall.loc["16-19"]
    cols = ["sd_ratio", "delta_own", "se_own"]
    rows = [("base", "all hours, all seasons", 1.0, delta_all, 0.0), ("low", f"{lo[0]} {lo[1]}", *cells.loc[lo, cols]),
            ("evening", "16-19, all seasons", *ev[cols]), ("peak", f"{hi[0]} {hi[1]}", *cells.loc[hi, cols])]
    out = pd.DataFrame(rows, columns=["case", "cell", "f_sd", "delta_own", "se_own"])
    DELTA_B0 = cn.load_run_rc(SRC, "gauss")["delta"]["bias"]
    out["delta_b"] = DELTA_B0 * out.delta_own / delta_all
    out["delta_b_lo"] = DELTA_B0 * np.maximum(out.delta_own - out.se_own, 0) / delta_all
    out["delta_b_hi"] = DELTA_B0 * (out.delta_own + out.se_own) / delta_all
    out["f_D"] = out.f_sd * out.delta_b / DELTA_B0
    return out, t, delta_all


def run_case(fs, fD_bs, n, thr, inp, setup):
    """Delta-method interval at forecast, bus sds x fs, for each Delta_b in fD_bs (point, lo, hi). The sampling and region lookup
    are done once; the bias interval is recomputed per Delta_b, the spread and rho intervals are independent of it.
    Returns (DataFrame, info dict); columns B, nstar are for fD_bs[0], B_lo/B_hi and nstar_hi/nstar_lo for fD_bs[1], fD_bs[2]."""
    t0 = time.perf_counter()
    m = cn.base_model(inp)
    m["sd"] = m["sd"] * fs
    rc = cn.grid_reference_changes()
    rc["delta"]["bias"] = fD_bs[0]
    sd, R0 = m["sd"], m["R"]
    k = len(sd)
    C0 = np.outer(sd, sd) * R0
    Sinv = np.linalg.inv(C0)
    buses = tuple(int(b) for b in pglib_case()[0].bus_ids)
    _, table, bidx, _ = setup
    rng = np.random.default_rng(SEED)
    x = rng.standard_normal((n, k)) @ np.linalg.cholesky(C0).T
    scorer = cn.make_scorer(m, x, Sinv, None)
    cache = cn.make_cache(table, "walk")
    regs, lmps = [], []
    for lo in range(0, n, 10_000):
        r_, l_ = cn.lookup(cache, table, x[lo:lo + 10_000], bidx, lo)
        regs.append(r_), lmps.append(l_)
    reg0, lmp0 = np.concatenate(regs), np.vstack(lmps)
    stats, ev, _ = cn.all_bus_stats(lmp0, reg0, np.array(buses), thr)
    with mock.patch.multiple(cn, BUSES=buses, STATS=stats, QNAMES=[s_[0] for s_ in stats]):
        f = cn.statistics(lmp0)
        qn = list(cn.QNAMES)
        Q0, sigma_Q = f.mean(0), f.std(0, ddof=1)
        fc = (f - Q0) * n / (n - 1)
        dvecs = cn.delta_vectors(m, rc)
        bands = {g: cn.group_band(g, x, n, fc, m, rc, Sinv, dvecs, 4000, scorer) for g in ("spread", "rho")}
        bias = []
        for d in fD_bs:
            rc_d = {**rc, "delta": {**rc["delta"], "bias": float(d)}}
            bias.append(cn.group_band("bias", x, n, fc, m, rc_d, Sinv, dvecs, 4000, scorer))
    rows = []
    for qi, q in enumerate(qn):
        rest = sum(bands[g]["B2"][qi] for g in bands)
        se_rest = sum(bands[g]["se_B2"][qi] ** 2 for g in bands)
        Bs = [np.sqrt(max(rest + b_["B2"][qi], 0)) for b_ in bias]
        se_B = np.sqrt(se_rest + bias[0]["se_B2"][qi] ** 2) / (2 * Bs[0]) if Bs[0] > 0 else np.nan
        ns = [(sigma_Q[qi] / B) ** 2 if B > 0 else np.nan for B in Bs]
        rows.append(dict(q=q, Q0=Q0[qi], sigma_Q=sigma_Q[qi], B=Bs[0], se_B=se_B, B_lo=Bs[1], B_hi=Bs[2],
                         bias_share=bias[0]["B2"][qi] / (rest + bias[0]["B2"][qi]) if Bs[0] > 0 else np.nan,
                         nstar=ns[0], nstar_hi=ns[1], nstar_lo=ns[2]))
    return pd.DataFrame(rows), dict(solves=len(cache.t_solve), wall=time.perf_counter() - t0, regions=len(np.unique(reg0)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=100_000)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    fac, ftab, delta_all = factors()
    print(fac.to_string(), flush=True)
    th = pd.read_parquet(SRC / "thresholds.parquet")
    thr = dict(zip(th.bus.astype(int), th.c.astype(float)))
    inp = cn.nyiso_inputs()
    with mock.patch.object(cn, "BUSES", tuple(int(b) for b in pglib_case()[0].bus_ids)):
        setup = cn.setup()
    res, info = [], {}
    for r in fac.itertuples():
        d, inf = run_case(r.f_sd, (r.delta_b, r.delta_b_lo, r.delta_b_hi), args.n, thr, inp, setup)
        res.append(d.assign(case=r.case))
        info[r.case] = inf
        print(r.case, inf, flush=True)
    delta = pd.concat(res, ignore_index=True)
    delta.to_parquet(OUT / "delta.parquet", index=False)
    fac.assign(solves=[info[c]["solves"] for c in fac.case], wall_s=[info[c]["wall"] for c in fac.case],
               regions=[info[c]["regions"] for c in fac.case], n=args.n, seed=SEED).to_parquet(
        OUT / "factors.parquet", index=False)
    write_summary(fac, ftab, delta, info, args.n, delta_all)


def delta_text(rc):
    """Bias, spread and rho Delta of a recorded parameter model, as prose."""
    return (f"bias Delta_b {rc['delta']['bias']:.4f}, spread Delta_s {rc['delta']['spread']:.4f} / r {rc['r']['spread']:.4f}, "
            f"rho Fisher z {rc['delta']['rho']:.4f}")


def write_summary(fac, ftab, delta, info, n, delta_all):
    b0 = cn.load_run_rc(SRC, "gauss")["delta"]["bias"]
    L = ["# Hour/season scaling of the 118-bus delta-method interval (linear response)", "",
         f"Delta method only, n = {n:,} samples per case at the forecast, seed {SEED} (same normal draws as allbus_gauss, "
         "so each case's errors are the base errors times f_sd). Prices $/MWh. Configuration of "
         "results/case118_nested/allbus_gauss_B1000 (" + delta_text(cn.load_run_rc(SRC, "gauss")) + "; "
         "thresholds from its thresholds.parquet). Script experiments/case118_hour_scale.py.", "",
         "## Factors", "",
         "f_sd: bus sds x f_sd (cell error sd over the all-hours whole-record sd). Delta_own: bias tracking error in the cell's own "
         f"error sd units. Delta_b (model, units of the bus sd) = {b0:.4f} Delta_own / {delta_all:.4f}, where {delta_all:.4f} is Delta_own pooled over all "
         f"hours and seasons (rms over the six blocks of the 'all' season row). f_D = f_sd Delta_b / {b0:.4f} is the MW bias error relative to all hours. "
         "se = the larger of the year-bootstrap and year-jackknife se (8 test years, so rough); the base case is the reference and has no range.", "",
         "| case | cell | f_sd | Delta_own ± se | Delta_b | f_D |", "|---|---|---|---|---|---|"]
    L += [f"| {r.case} | {r.cell} | {r.f_sd:.3f} | {r.delta_own:.3f} ± {r.se_own:.3f} | {r.delta_b:.3f} | {r.f_D:.3f} |" for r in fac.itertuples()]
    ftab = ftab
    c = ftab[(ftab.season != "all") & (ftab.block != "all")]
    lo, hi = c.loc[c.delta_own.idxmin()], c.loc[c.delta_own.idxmax()]
    L += ["", "Low and peak are the cells with the lowest and highest sd ratio among the 24 season x block cells. "
          f"(By Delta_own instead the extremes are {lo.season} {lo.block}, {lo.delta_own:.3f}, and {hi.season} {hi.block}, "
          f"{hi.delta_own:.3f}; not run.) Evening is block 16-19 pooled over seasons.", "",
          "### Bias tracking error Delta_own (boot se / jackknife se) (cell's own error sd units), zones, tracker (c) block c+e 30", "",
          "Test years 2018-2025; se = bootstrap / jackknife over years (8 years, so the cell se's are rough). Seasons as nyiso_errors.SEASON (winter Jan-Mar, spring Apr-Jun, summer Jul-Sep, "
          "autumn Oct-Dec). Source: results/nyiso_bias_season_block/seasonblock_delta.parquet.", "",
          "| season | " + " | ".join(BLOCKS) + " | all blocks |", "|---" * 8 + "|"]
    P = ftab.set_index(["season", "block"])
    for s_ in ["winter", "spring", "summer", "autumn", "all"]:
        L.append(f"| {s_} | " + " | ".join(f"{P.loc[(s_, b), 'delta_own']:.3f} ({P.loc[(s_, b), 'se_boot']:.3f}/{P.loc[(s_, b), 'se_jack']:.3f})" for b in BLOCKS)
                 + f" | {(P.loc[s_].delta_own.pow(2).mean()) ** 0.5:.3f} |")
    L += ["", "### Error sd relative to the all-hours whole-record sd (f_sd)", "",
          "| season | " + " | ".join(BLOCKS) + " |", "|---" * 7 + "|"]
    for s_ in ["winter", "spring", "summer", "autumn", "all"]:
        L.append(f"| {s_} | " + " | ".join(f"{P.loc[(s_, b), 'sd_ratio']:.3f}" for b in BLOCKS) + " |")
    L += [""]
    L += ["## Results", "", "n* = (sigma_Q / B)^2 with B the total interval (bias + spread + rho), se by delta method from se(B^2); bias share = B_bias^2 / B^2.", "",
          "n* range: n* at Delta_own + se (smaller n*) to Delta_own - se (larger n*), only the bias interval changing.", "",
          "| case | statistic | value | sigma_Q | B ± se | bias share | n* | n* range from Delta ± se |", "|---|---|---|---|---|---|---|---|"]
    for c in fac.case:
        d = delta[delta.case == c].set_index("q")
        for q in Q_SHOW:
            r = d.loc[q]
            L.append(f"| {c} | {q} | {r.Q0:.4f} | {r.sigma_Q:.4f} | {r.B:.4f} ± {r.se_B:.4f} | {r.bias_share:.3f} | {r.nstar:,.0f} | {r.nstar_lo:,.0f} to {r.nstar_hi:,.0f} |")
    E = delta[delta.q.str.startswith("E[")].pivot(index="q", columns="case", values="nstar")
    common = E.dropna()
    ratio = common.div(common["base"], axis=0)
    rel = fac[fac.case != "base"].assign(rel=lambda d: d.se_own / d.delta_own)
    L += ["", "The n* ratios to base inherit the uncertainty of Delta_own. Where the bias interval dominates, n* goes as Delta^2, so the "
          "relative se of n* is about twice that of Delta: "
          + ", ".join(f"{r.case} {r.rel:.0%} on Delta, about {2 * r.rel:.0%} on n*" for r in rel.itertuples())
          + ". Only the cell's Delta_own is varied, not the base Delta (itself uncertain)."]
    L += ["", f"## n* relative to base, E[lambda_i] at the {len(common)} buses whose price moves in all four cases", "",
          "| case | median ratio | min | max |", "|---|---|---|---|"]
    L += [f"| {c} | {ratio[c].median():.3f} | {ratio[c].min():.3f} | {ratio[c].max():.3f} |" for c in fac.case]
    L += ["", "## Cost", "", "| case | OPF solves | regions visited | wall time (s) |", "|---|---|---|---|"]
    L += [f"| {c} | {info[c]['solves']} | {info[c]['regions']} | {info[c]['wall']:.0f} |" for c in fac.case]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
