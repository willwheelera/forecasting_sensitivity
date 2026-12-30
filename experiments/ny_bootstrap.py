"""Data-sampling (nonparametric, bootstrap of historical errors) error model on the NY case, with a two-level Bayesian bootstrap over days.

Data: NYISO hourly zonal day-ahead load errors, actual - raw ISO forecast (MW; data/nyiso_errors.parquet through
experiments.dataset.load_errors), all June-August days, hours 16-19 (local hour-beginning; period.BLOCKS '16-19'),
all season-years; only days with all 11 zones and all 4 hours. The 4 hours are pooled raw (no standardising).
Zone -> case scaling: error_z / A_z * L_z, A_z the mean actual load of that zone in the same season-year summer x 16-19
cell (the convention of experiments/params.py, log_s = log(sd / mean actual load of the cell)), L_z the case's zone
load (MW). --denom hour divides by the hour's own actual load instead.
Zone -> bus: lmpsens.bootstrap.spread_zone_totals, the base model's bus covariance (grid_cases.build_model, Gaussian
sd and R, nug 0.5) conditioned on the zone sums equal to the scaled errors; one bus draw per historical hour (seed
SEED). Each of the N hours is solved once (grid_cases.solve_samples, MonitoredOPF; shed 2000 (ny) or 5000 (texas2k) / spill 30 $/MWh).
Bootstrap: lmpsens.bootstrap.two_level_weights (year Dirichlet x within-year day Dirichlet, B replicates, seed SEED + 1),
each day's weight split equally over its 4 hours; E_w and P_w of the nested run's statistics. Comparison with the
delta-method interval of results/ny_nested/<--nested> (default nested_all_T_corr3; same costs, skew-t): Q0 +- 1.645 sqrt(sum_g B2_g) over bias,
spread, rho, with thresholds the 0.9 quantiles of that run's samples.
Seeds: spreading SEED, bootstrap SEED + 1, predictive SEED + 2, monitored-set pilot SEED + 1000 (grid_cases.start_solver).
--step2 adds step 2 (see step2_run): standardised days, target b / log_s put back with parameter-error draws; seeds
STEP2_SEED (parameter-error draws), the step-1 bus residual stream SEED and bootstrap weights SEED + 1 are reused.
--case texas2k: the same with the ERCOT errors (dataset ercot, zones of the Texas2k case, same Jun-Aug x hours 16-19 cell
as the texas2k nested runs, grid_cases.CELL); output results/texas2k_bootstrap/, reference results/texas2k_nested/<--nested>
(default nested_all_T2); step 2 and --tail are NY-only (NotImplementedError).
Output: results/ny_bootstrap/{samples,replicates}.parquet, summary.md. --tail adds tail_check (OPF-free tail check of the
summed error, data vs the skew-t base model; writes tail.parquet and appends a section to summary.md).
"""
import argparse
import datetime
import os
import pickle
import shutil
import sys
import time
from pathlib import Path
from lmpsens import copula as cop
from lmpsens import nested as lnest
from lmpsens import opfpool as opool

# experiments.dataset reads DATASET at import: --case texas2k selects the ERCOT errors (data/ercot_errors_inuse.parquet)
if "--case" in sys.argv and sys.argv[sys.argv.index("--case") + 1] == "texas2k":
    os.environ["DATASET"] = "ercot"

import numpy as np
import pandas as pd

from experiments import dataset as ds
from experiments import grid_cases as gc
from experiments import period as pr
from lmpsens import bootstrap as bs
from lmpsens import transform
from lmpsens.dcopf import DualFace

ROOT = Path(__file__).resolve().parents[1]
SEED = 20262100
HOURS = (16, 17, 18, 19)
Z90 = 1.645  # normal 5-95% half-width
STEP2_SEED = SEED + 10  # step 2 parameter-error draws (b, log_s perturbations)


def load_cell_errors(zones):
    """Complete summer 16-19 hours of the dataset: DataFrame (one row per day x hour; columns day, year, hour) and
    err, act (N, Z) MW (raw ISO forecast errors, actual load) in the order of zones; act_cell (N, Z) the zone's mean
    actual load over its season-year cell. Only days with all zones and all 4 hours."""
    df = ds.load_errors()
    df = df[(df.zone != ds.TOTAL) & df.t.dt.month.isin([6, 7, 8]) & df.t.dt.hour.isin(HOURS)].dropna(subset=["error"])
    e = df.pivot(index="t", columns="zone", values="error")[zones].dropna()
    a = df.pivot(index="t", columns="zone", values="actual")[zones].loc[e.index]
    t = e.index
    day = t.normalize()
    full = pd.Series(1, index=t).groupby(day).transform("sum").to_numpy() == len(HOURS)
    e, a, t, day = e[full], a[full], t[full], day[full]
    year = pr.season_year(t)
    cell = a.groupby(year).transform("mean")  # (N, Z) zone mean over the season-year cell (complete days)
    meta = pd.DataFrame({"day": day.strftime("%Y-%m-%d"), "year": year, "hour": t.hour.to_numpy()})
    return meta, e.to_numpy(), a.to_numpy(), cell.to_numpy()


def scale_to_case(err, act, load_z):
    """Zone errors (N, Z) MW of the case: err / act * load_z, act (N, Z) the denominator load (MW), load_z (Z,) MW."""
    return err / act * load_z


def nested_reference(tag, buses, case="ny"):
    """(names, thr (2,), table, n samples, other groups present) of results/ny_nested/<tag>: per statistic Q0, se_Q, B_tot = sqrt(sum_g B2_g) over
    bias, spread, rho (B2 clipped at 0; no correlated pair among them, so B_corr = B_ind; Bext = rho + the signed sum of bias, spread, tail, skew plus the cross terms of the correlated pairs, clipped after the sum, + nug), and the per-group B; thresholds = 0.9 quantiles of its samples (as nested_main)."""
    d = pd.read_parquet(ROOT / "results" / f"{case}_nested" / tag / "delta.parquet")
    s = pd.read_parquet(ROOT / "results" / f"{case}_nested" / tag / "samples.parquet")
    thr = gc.centre_c(s, buses, SHED_COST[case])  # capped 0.9 quantiles, the same rule and c as family_paired
    names = list(dict.fromkeys(d.q))
    base = ["bias", "spread", "rho"]
    gr = set(d.group)
    raw = d.pivot(index="q", columns="group", values="B2").loc[names]  # signed B2
    b2 = raw.clip(lower=0)
    nug = b2[[g for g in ("nug_up", "nug_dn") if g in gr]].max(axis=1) if gr & {"nug_up", "nug_dn"} else 0.0
    from experiments import cross_group_effect
    four = raw[[g for g in ("bias", "spread", "tail", "skew") if g in gr]].sum(axis=1)  # signed sum of the nested groups (nested_stats convention)
    if cross_group_effect.draw_r(case) and "tail" in gr:  # correlated pairs of the nested draws: cross terms of bias, spread, tail
        four = four + np.nan_to_num(cross_group_effect.cross_b2(case, names, groups=("bias", "spread", "tail"), tag=tag))
    ext = b2[["rho"]].sum(axis=1) + four.clip(lower=0) + nug
    q0 = d[d.group == "bias"].set_index("q").loc[names]
    return names, thr, pd.DataFrame({"Q0": q0.Q0, "se": q0.se_Q, "Btot": np.sqrt(b2[base].sum(axis=1)),
                                     "Bext": np.sqrt(ext),
                                     **{f"B_{c}": np.sqrt(b2[c]) for c in base}}), len(s), sorted(gr - set(base))


TAIL_SEED, TAIL_N, TAIL_BATCH = 20262200, 1_000_000, 10_000


def model_zone_sums(m, rng, n, batch=TAIL_BATCH):
    """Zone sums (n, Z) MW of n draws of the skew-t base model at theta0 (cn.copula_sample, bus level, batched; the
    stream of rng.standard_normal((n, k)) is the same whether drawn at once or in row batches)."""
    tab = cop.shape_table(m["nu"], m["g"])
    W = (m["zone"][:, None] == np.arange(m["Z"])).astype(float)
    k = len(m["sd"])
    return np.concatenate([cop.copula_sample(rng.standard_normal((min(batch, n - lo), k)), m["b"], 1.0, m["sd"], m["R"],
                                            tab, *cop.marg(m))[0] @ W for lo in range(0, n, batch)])


def moments(t):
    """Dict sd, skew, p99, p999 of the 1-D sample t (MW)."""
    d = t - t.mean()
    return dict(mean=t.mean(), sd=t.std(ddof=1), skew=(d**3).mean() / d.std() ** 3, p99=np.quantile(t, 0.99),
                p999=np.quantile(t, 0.999))


def cluster_se(ind, days, day_year):
    """(se by year, se by day) of the mean of ind (N, G) hour indicators/values: sd over year means / day means."""
    cnt = np.bincount(days)
    D = len(cnt)
    Fd = np.stack([np.bincount(days, ind[:, g], minlength=D) for g in range(ind.shape[1])], 1) / cnt[:, None]
    yi = np.unique(day_year, return_inverse=True)[1]
    Fy = np.stack([Fd[yi == y].mean(0) for y in range(yi.max() + 1)])
    return Fy.std(0, ddof=1) / np.sqrt(len(Fy)), Fd.std(0, ddof=1) / np.sqrt(D)


def zone_contrast(zs, tot, shed, k):
    """(Z,) mean zone error of shed rows minus mean over the k non-shed rows nearest in total to each shed row (pooled
    nearest neighbours; zs (n, Z), tot (n,), shed (n,) bool), and the mean absolute total gap of the matches (MW)."""
    ns = np.flatnonzero(~shed)
    near = np.stack([ns[np.argsort(np.abs(tot[ns] - t))[:k]] for t in tot[shed]])
    return zs[shed].mean(0) - zs[near.ravel()].mean(0), np.abs(tot[near] - tot[shed][:, None]).mean()


def tail_check(args, out, m, tgt, shed, days, day_year, c):
    """OPF-free tail check of the summed error: data (case-scaled zone errors tgt (N, Z) MW) vs the skew-t base model
    (TAIL_N draws, seed TAIL_SEED), shedding onset (bootstrap hours and the regenerated results/ny_nested/<--nested>
    samples), exceedance P(total > t), and zone composition of shed hours. Writes tail.parquet, appends to summary.md."""
    tot = tgt.sum(1)
    mod_z = model_zone_sums(m, np.random.default_rng(TAIL_SEED), TAIL_N)
    mt = mod_z.sum(1)
    sd_ = moments(tot), moments(mt)
    # nested samples: same seed and draw order as grid_cases.nested_main (n = rows of its samples.parquet)
    ns = pd.read_parquet(ROOT / "results" / "ny_nested" / args.nested / "samples.parquet")
    nz = model_zone_sums(m, np.random.default_rng(gc.CASES["ny"]["seed"]), len(ns))
    nt, nshed = nz.sum(1), ns.shed_mw.to_numpy() > opool.SHED_TOL
    rows = []
    add = lambda table, source, key, value, se_y=np.nan, se_d=np.nan: rows.append(
        dict(table=table, source=source, key=str(key), value=float(value), se_year=se_y, se_day=se_d))
    for src, mm in zip(("data", "model"), sd_):
        for k_, v in mm.items():
            add("moments", src, k_, v)
    onset = {"bootstrap hours": (tot, shed), "nested samples": (nt, nshed)}
    for src, (t_, sh) in onset.items():
        add("onset", src, "n_shed", sh.sum())
        add("onset", src, "min_total_shed", t_[sh].min())
        add("onset", src, "max_total_nonshed", t_[~sh].max())
        add("onset", src, "n_nonshed_above_min_shed", (~sh & (t_ >= t_[sh].min())).sum())
    on = min(t_[sh].min() for t_, sh in onset.values())
    grid = np.linspace(np.quantile(tot, 0.9), max(on * 1.1, np.quantile(mt, 0.9999)), 12)
    pd_ = (tot[:, None] > grid).astype(float)
    sy, sdy = cluster_se(pd_, days, day_year)
    pm = (mt[:, None] > grid).mean(0)
    for i, t in enumerate(grid):
        add("exceed", "data", f"{t:.0f}", pd_[:, i].mean(), sy[i], sdy[i])
        add("exceed", "model", f"{t:.0f}", pm[i], np.sqrt(pm[i] * (1 - pm[i]) / len(mt)))
    zn = m["zones"]
    contrast = {}
    for src, (zs, t_, sh, k) in {"bootstrap hours": (tgt, tot, shed, 20), "nested samples": (nz, nt, nshed, 20)}.items():
        d, gap = zone_contrast(zs, t_, sh, k)
        contrast[src] = (d, gap)
        for z, v in zip(zn, d):
            add("zone_contrast", src, z, v)
        add("zone_contrast", src, "mean_abs_total_gap", gap)
    # P(shed | total bin) in the nested samples, the tail bins
    edges = np.quantile(nt, [0.99, 0.995, 0.999, 1.0])
    bins = np.digitize(nt, edges[:-1]) - 1
    for b_ in range(3):
        sel = bins == b_
        add("shed_by_total", "nested samples", f"{edges[b_]:.0f}-{edges[b_ + 1]:.0f}", nshed[sel].mean())
    pd.DataFrame(rows).to_parquet(out / "tail.parquet", index=False)
    f = lambda v: f"{v:.4g}"
    L = ["", "## Tail check of the summed error (no OPF)", "",
         f"Total = sum of the case-scaled zone errors (MW, raw ISO forecast). Data: the {len(tot)} bootstrap hours; model: "
         f"skew-t base model at theta0, {TAIL_N} draws, seed {TAIL_SEED}. Nested samples regenerated from seed "
         f"{gc.CASES['ny']['seed']} ({len(ns)} draws; shed flags from results/ny_nested/{args.nested}/samples.parquet).", "",
         "| total error (MW) | data | model |", "|---|---|---|"]
    for k_ in sd_[0]:
        L.append(f"| {k_} | {f(sd_[0][k_])} | {f(sd_[1][k_])} |")
    L += ["", "Shedding onset (total, MW):", "", "| source | shed | min total of shed | max total of non-shed | non-shed at or above the min |", "|---|---|---|---|---|"]
    for src, (t_, sh) in onset.items():
        L.append(f"| {src} | {int(sh.sum())} | {t_[sh].min():.0f} | {t_[~sh].max():.0f} | {int((~sh & (t_ >= t_[sh].min())).sum())} |")
    L += ["", "Exceedance P(total > t); data se clustered by year (day), model se binomial:", "",
          "| t (MW) | data P ± se year (day) | model P ± se |", "|---|---|---|"]
    for i, t in enumerate(grid):
        L.append(f"| {t:.0f} | {pd_[:, i].mean():.4g} ± {sy[i]:.2g} ({sdy[i]:.2g}) | {pm[i]:.4g} ± {np.sqrt(pm[i] * (1 - pm[i]) / len(mt)):.2g} |")
    L += ["", "Zone composition: mean zone error (MW) of shed rows minus that of the 20 non-shed rows nearest in total to each "
          "shed row (a zone-specific cause shows as a large difference at matched total):", "",
          "| zone | " + " | ".join(contrast) + " |", "|---|---|---|"]
    for i, z in enumerate(zn):
        L.append(f"| {z} | " + " | ".join(f"{contrast[s_][0][i]:.0f}" for s_ in contrast) + " |")
    L.append("| mean abs total gap | " + " | ".join(f"{contrast[s_][1]:.0f}" for s_ in contrast) + " |")
    L += ["", "P(shed | total bin) in the nested samples: " + ", ".join(
        f"{edges[b_]:.0f}-{edges[b_ + 1]:.0f} MW: {nshed[bins == b_].mean():.3g}" for b_ in range(3)) + "."]
    with open(out / "summary.md", "a") as fh:
        fh.write("\n".join(L) + "\n")
    downstate_check(args, out, m, tgt, shed, days, day_year, mod_z, nz, nshed)


def best_split_errors(score, shed):
    """Fewest misclassified rows of a single-threshold rule 'shed iff score > t' (score (n,), shed (n,) bool)."""
    o = np.argsort(score)
    sh = shed[o]
    below_shed = np.concatenate([[0], np.cumsum(sh)])
    above_non = (~sh).sum() - np.concatenate([[0], np.cumsum(~sh)])
    return int((below_shed + above_non).min())


def downstate_check(args, out, m, tgt, shed, days, day_year, mod_z, nz, nshed):
    """Same checks as tail_check on D = NYC + LONGIL (MW): moments, exceedance, dependence, shed onset in D, and the
    lowest-total shed nested sample. Appends 'downstate_*' rows to tail.parquet and a section to summary.md."""
    zn = list(m["zones"])
    iN, iL = zn.index("NYC"), zn.index("LONGIL")
    rest = [i for i in range(len(zn)) if i not in (iN, iL)]
    arr = {"data": tgt, "model": mod_z, "nested": nz}
    rows = []
    add = lambda t, src, k, v, se_y=np.nan, se_d=np.nan: rows.append(
        dict(table="downstate_" + t, source=src, key=str(k), value=float(v), se_year=se_y, se_day=se_d))
    D = {k: v[:, iN] + v[:, iL] for k, v in arr.items()}
    T = {k: v.sum(1) for k, v in arr.items()}
    L = ["", "## Downstate (NYC + LONGIL) tail check (no OPF)", "", "D = NYC + LONGIL case-scaled error (MW); same data, model draws and regenerated nested samples as above.", ""]
    mo = {k: moments(D[k]) for k in ("data", "model")}
    L += ["| D (MW) | data | model |", "|---|---|---|"]
    for k_ in mo["data"]:
        for src in mo:
            add("moments", src, k_, mo[src][k_])
        L.append(f"| {k_} | {mo['data'][k_]:.4g} | {mo['model'][k_]:.4g} |")
    for z, i in (("sd NYC", iN), ("sd LONGIL", iL)):
        a, b = tgt[:, i].std(ddof=1), mod_z[:, i].std(ddof=1)
        add("sd", "data", z, a); add("sd", "model", z, b)
        L.append(f"| {z} | {a:.4g} | {b:.4g} |")
    grid = np.linspace(np.quantile(D["data"], 0.9), max(D["data"][shed].min() * 1.2, np.quantile(D["model"], 0.9999)), 12)
    pdat = (D["data"][:, None] > grid).astype(float)
    sy, sdy = cluster_se(pdat, days, day_year)
    pm = (D["model"][:, None] > grid).mean(0)
    L += ["", "Exceedance P(D > t); data se by year (day), model se binomial:", "", "| t (MW) | data | model |", "|---|---|---|"]
    for i, t in enumerate(grid):
        se = np.sqrt(pm[i] * (1 - pm[i]) / len(D["model"]))
        add("exceed", "data", f"{t:.0f}", pdat[:, i].mean(), sy[i], sdy[i]); add("exceed", "model", f"{t:.0f}", pm[i], se)
        L.append(f"| {t:.0f} | {pdat[:, i].mean():.4g} ± {sy[i]:.2g} ({sdy[i]:.2g}) | {pm[i]:.4g} ± {se:.2g} |")
    L += ["", "Dependence:", "", "| quantity | data | model |", "|---|---|---|"]
    dep = {}
    for src in ("data", "model"):
        a = arr[src]
        q = T[src] > np.quantile(T[src], 0.99)
        sh = D[src][q] / T[src][q]
        dep[src] = (np.corrcoef(a[:, iN], a[:, iL])[0, 1], np.corrcoef(D[src], a[:, rest].sum(1))[0, 1], sh.mean(), sh.std(ddof=1) / np.sqrt(q.sum()))
    for j, nm in enumerate(("corr(NYC, LONGIL)", "corr(D, rest-of-NY sum)", "mean D/total, total > own p99")):
        for src in dep:
            add("dependence", src, nm, dep[src][j])
        L.append(f"| {nm} | {dep['data'][j]:.4g} | {dep['model'][j]:.4g} |")
    for src in dep:
        add("dependence", src, "se D/total", dep[src][3])
    L.append(f"| se of D/total (naive) | {dep['data'][3]:.2g} | {dep['model'][3]:.2g} |")
    L += ["", "Shed onset in D (MW) and best single-threshold misclassifications, total vs D:", "",
          "| source | shed | min D shed | max D non-shed | non-shed >= min | errors using D | errors using total |", "|---|---|---|---|---|---|---|"]
    for src, sh in (("data", shed), ("nested", nshed)):
        d, t = D[src], T[src]
        v = (sh.sum(), d[sh].min(), d[~sh].max(), (~sh & (d >= d[sh].min())).sum(), best_split_errors(d, sh), best_split_errors(t, sh))
        for k_, x in zip(("n_shed", "min_D_shed", "max_D_nonshed", "n_nonshed_ge_min", "err_D", "err_total"), v):
            add("onset", src, k_, x)
        L.append(f"| {'bootstrap hours' if src == 'data' else 'nested samples'} | {v[0]} | {v[1]:.0f} | {v[2]:.0f} | {v[3]} | {v[4]} | {v[5]} |")
    edges = np.quantile(D["nested"], [0.99, 0.995, 0.999, 1.0])
    bins = np.digitize(D["nested"], edges[:-1]) - 1
    ps = [nshed[bins == b].mean() for b in range(3)]
    for b in range(3):
        add("shed_by_D", "nested", f"{edges[b]:.0f}-{edges[b + 1]:.0f}", ps[b])
    L += ["", "P(shed | D bin) in nested samples: " + ", ".join(f"{edges[b]:.0f}-{edges[b + 1]:.0f} MW: {ps[b]:.3g}" for b in range(3)) + "."]
    j = np.flatnonzero(nshed)[np.argmin(T["nested"][nshed])]
    shed_mw = pd.read_parquet(ROOT / "results" / "ny_nested" / args.nested / "samples.parquet").shed_mw.to_numpy()[j]
    L += ["", f"Lowest-total shed nested sample (index {j}): total {T['nested'][j]:.0f} MW, D {D['nested'][j]:.0f} MW, shed {shed_mw:.1f} MW. Zone errors (MW):", "",
          "| " + " | ".join(zn) + " |", "|" + "---|" * len(zn), "| " + " | ".join(f"{x:.0f}" for x in nz[j]) + " |"]
    for z, x in zip(zn, nz[j]):
        add("lowest_shed_sample", "nested", z, x)
    pq = out / "tail.parquet"
    pd.concat([pd.read_parquet(pq), pd.DataFrame(rows)], ignore_index=True).to_parquet(pq, index=False)
    with open(out / "summary.md", "a") as fh:
        fh.write("\n".join(L) + "\n")


def standardise_cells(tgt, meta):
    """z (N, Z): case-scaled zone errors tgt (N, Z) MW minus the mean and divided by the sd (ddof 1) of the zone's own
    calendar month x season-year cell (hours 16-19 pooled), so every cell has mean 0 and sd 1 per zone (sd units)."""
    key = [meta.year.to_numpy(), meta.day.str[5:7].to_numpy()]
    g = pd.DataFrame(tgt).groupby(key)
    return ((pd.DataFrame(tgt) - g.transform("mean")) / g.transform("std")).to_numpy()


def parameter_error_draws(rng, K, rc, C, Z):
    """(db, dls) each (K, Z): zone bias change in zone-total sd units ~ N(0, Delta_b^2 C) and zone log sd change
    ~ N(0, Delta_s^2 ((1 - r) I + r 11^T)), the covariances of the parametric delta-method interval (grid_cases.bands)."""
    db = rng.standard_normal((K, Z)) @ np.linalg.cholesky(rc["delta"]["bias"] ** 2 * C).T
    r = rc["r"]["spread"]
    S = rc["delta"]["spread"] ** 2 * ((1 - r) * np.eye(Z) + r)
    return db, rng.standard_normal((K, Z)) @ np.linalg.cholesky(S).T


def step2_targets(z, sd0, b0, db, dls):
    """Zone errors (N, Z) MW with bias and spread put back: sd0 (b0 + db) + sd0 exp(dls) z, sd0 (Z,) = sd_frac L_z MW
    (theta0 zone sd), b0 (Z,) theta0 bias in sd units; db, dls (Z,) one parameter-error draw. The mean is b sd0 at the
    theta0 sd and dls scales the deviation at fixed mean (the nested run's convention)."""
    return sd0 * (b0 + db) + sd0 * np.exp(dls) * z


def step2_run(args, out, c, net, m, meta, tgt, days, day_year, names, thr, ref, buses, cols, mon, face, pilot, S1):
    """Step 2: K + 1 outer draws (draw 0 = theta0, no parameter error); each solves all N hours (the step-1 bus residuals
    reused, only the zone-sum part moves) and gets the step-1 two-level bootstrap. Writes step2{,_params,_replicates}.parquet
    and appends a Step 2 section to summary.md. S1 = dict of step-1 (E, interval, plain, se_year) for the comparison."""
    N, Z, K = len(meta), m["Z"], args.K
    z = standardise_cells(tgt, meta)
    rc = gc.reference_changes(gc.CASES["ny"]["dataset"], "ny")
    C = gc.zone_corr("ny", m["zones"])
    db, dls = parameter_error_draws(np.random.default_rng(STEP2_SEED), K, rc, C, Z)
    db, dls = np.vstack([np.zeros(Z), db]), np.vstack([np.zeros(Z), dls])
    Lz = np.bincount(m["zone"], m["load"], minlength=Z)
    sd0, b0 = m["sd_frac"] * Lz, m["b_zone"]
    W = (m["zone"][:, None] == np.arange(Z)).astype(float)
    Sg = m["sd"][:, None] * m["R"] * m["sd"][None, :]
    A = np.linalg.solve(W.T @ Sg @ W, (Sg @ W).T).T  # (k, Z) = S W G^-1
    e = np.random.default_rng(SEED).standard_normal((N, len(m["sd"]))) @ np.linalg.cholesky(Sg).T
    resid = e - (e @ W) @ A.T  # the step-1 bus residuals (same stream), zero zone sums
    del e
    cnt = np.bincount(days)
    D = len(cnt)
    Wd = bs.two_level_weights(np.random.default_rng(SEED + 1), day_year, args.B)
    yi = np.unique(day_year, return_inverse=True)[1]
    rows, reps, times, solves = [], [], [], 0
    pd_ = out / "step2_parts"  # one pickle per outer draw (draw k depends on seed, K, B and k only), so --resume continues a killed run
    gc.check_resume_meta(pd_, dict(seed=SEED, step2_seed=STEP2_SEED, K=K, B=args.B, N=N, denom=args.denom, limit=args.limit), args.resume)
    t_start, n_done = time.perf_counter(), 0
    for k in range(K + 1):
        t0 = time.perf_counter()
        if args.resume and (pd_ / f"draw_{k:03d}.pkl").exists():
            with open(pd_ / f"draw_{k:03d}.pkl", "rb") as f_:
                r_, rep_, t_, s_ = pickle.load(f_)
            rows += r_
            reps.append(rep_)
            times.append(t_)
            solves += s_
            continue
        tk = step2_targets(z, sd0, b0, db[k], dls[k])
        x = tk @ A.T + resid
        outs = [opool.solve_samples(net, c.pd, m["loaded"], x[lo:lo + opool.PLAIN_CHUNK], cols, cols[0], face, mon, faces=face is not None)
                for lo in range(0, N, opool.PLAIN_CHUNK)]
        lmp = np.concatenate([o[0] for o in outs])
        shed = np.concatenate([o[1] for o in outs])
        up, dn = (np.concatenate([o[3][q] for o in outs]) for q in ("up", "dn"))
        solves += sum(o[2]["lp"] for o in outs)
        F = lnest.statistic_matrix(lmp, shed, up, dn, thr)
        Fd = np.zeros((D, F.shape[1]))
        np.add.at(Fd, days, F)
        Fd /= cnt[:, None]
        E = Wd @ Fd
        Fy = np.stack([Fd[yi == y].mean(0) for y in range(yi.max() + 1)])
        se_y, se_d = Fy.std(0, ddof=1) / np.sqrt(len(Fy)), Fd.std(0, ddof=1) / np.sqrt(D)
        lo_, hi_ = np.quantile(E, [0.05, 0.95], axis=0)
        r_ = [dict(draw=k, statistic=q, plain=F[:, i].mean(), balanced=E[:, i].mean(), se_year=se_y[i], se_day=se_d[i], q05=lo_[i], q95=hi_[i])
              for i, q in enumerate(names)]
        rep_ = pd.DataFrame(E, columns=names).assign(draw=k, replicate=np.arange(args.B))
        s_ = sum(o[2]["lp"] for o in outs)
        times.append(time.perf_counter() - t0)
        rows += r_
        reps.append(rep_)
        tmp = pd_ / f"draw_{k:03d}.tmp"
        with open(tmp, "wb") as f_:
            pickle.dump((r_, rep_, times[-1], s_), f_)
        tmp.replace(pd_ / f"draw_{k:03d}.pkl")
        n_done += 1
        el = time.perf_counter() - t_start
        print(f"step2 draw {k}/{K}: {times[-1]:.0f} s, elapsed {el:.0f} s, ETA {el * (K - k) / n_done:.0f} s, E[lambda {buses[0]}] {F[:, 0].mean():.3f}", flush=True)
    res = pd.DataFrame(rows)
    pd.DataFrame(dict(draw=np.repeat(np.arange(K + 1), Z), zone=np.tile(m["zones"], K + 1), db=db.ravel(),
                      dls=dls.ravel())).to_parquet(out / "step2_params.parquet", index=False)
    res.to_parquet(out / "step2.parquet", index=False)
    rep = pd.concat(reps, ignore_index=True)
    rep.to_parquet(out / "step2_replicates.parquet", index=False)
    step2_summary(out, args, m, rc, names, thr, ref, res, rep, S1, solves, times, N, db, dls)
    shutil.rmtree(pd_, ignore_errors=True)  # complete: the per-draw parts were for --resume


def step2_summary(out, args, m, rc, names, thr, ref, res, rep, S1, solves, times, N, db, dls):
    """Append the Step 2 section to summary.md: per statistic step 1, the shape-only interval (draw 0), the interval across
    parameter-error draws (sd of the draw means; pooled 5-95% over draws x bootstrap replicates) and the parametric interval."""
    K = args.K
    piv = lambda col: res.pivot(index="statistic", columns="draw", values=col).loc[names]
    bal, plain, sey = piv("balanced"), piv("plain"), piv("se_year")
    pooled_pe = {q: np.quantile(rep.loc[rep.draw > 0, q].to_numpy(), [0.05, 0.95]) for q in names}
    L = ["", "## Step 2: standardised days, target bias and spread put back", "",
         "Each historical day is standardised per zone by its own calendar month x season-year cell (hours 16-19 pooled): "
         "z = (e - mean) / sd, e the case-scaled zone error (MW, raw ISO forecast, same scaling as step 1), mean and sd (ddof 1) "
         "of that cell. Errors of outer draw k: e_k = sd0 (b0 + db_k) + sd0 exp(dls_k) z, with b0 = zone_cell b (zone-total sd units), "
         "sd0 = exp(zone_cell log_s) L_z (MW), and (db_k, dls_k) the parameter-error draws: db ~ N(0, Delta_b^2 C) and "
         "dls ~ N(0, Delta_s^2 ((1 - r) I + r 11^T)) over zones, the covariances of the parametric delta-method interval "
         f"(Delta_b {rc['delta']['bias']:.4g}, Delta_s {rc['delta']['spread']:.4g}, r {rc['r']['spread']:.4g}, C the measured zone correlation). "
         "The mean is b sd0 at the theta0 sd and dls scales the deviation at fixed mean, as in the nested run. "
         "Draw 0 has no parameter error (db = dls = 0): the shape-only interval. Bus residuals as step 1 (seed "
         f"{SEED}, same for all draws); the bootstrap weights (seed {SEED + 1}, B = {args.B}) are the step-1 weights, "
         f"common to all draws; parameter-error draws seed {STEP2_SEED} (the nested run is a delta method and has no outer draws, "
         "so there are no nested seeds to reuse).", "",
         "**Step 2 depends on fitted parameters**: the target b and log_s (zone_cell, summer x 16-19 cell fits) and the tracking Delta sizes "
         "and correlations of the parameter-error draws (results/ny_param_table). It is therefore no longer purely nonparametric: only the "
         "shape of the standardised errors, their cross-zone dependence at the zone-sum level, and the hour/day structure come from the data. "
         "The parameter-error draws move bias and spread only; rho and nug are not perturbed, so the parametric comparison column uses "
         "sqrt(B_bias^2 + B_spread^2).", "",
         f"Solves: {K + 1} draws x {N} hours = {(K + 1) * N} OPF solves ({solves} LPs). Time per draw: mean {np.mean(times):.0f} s "
         f"(min {np.min(times):.0f}, max {np.max(times):.0f}); total {np.sum(times):.0f} s. K = {K} perturbed draws.", "",
         "Columns: step 1 = bootstrap mean [5%, 95%] of results above. shape-only = draw 0 (mean of E_w [5%, 95%], se year in brackets). "
         "across draws = mean over the K perturbed draws of the year-balanced mean, sd across draws in brackets (the parameter-error part), "
         "mean within-draw se (year); pooled [5%, 95%] over the K x B replicates. parametric = Q0 -/+ 1.645 sqrt(B_bias^2 + B_spread^2) "
         "(delta method, the draws' counterpart; Q0 with se).", "",
         "| quantity | step 1 | shape-only (draw 0) | across draws: mean (sd), se year | pooled [5%, 95%] | parametric Q0 ± se [interval] |",
         "|---|---|---|---|---|---|"]
    for i, q in enumerate(names):
        x = ref.loc[q]
        Bbs = np.hypot(x.B_bias, x.B_spread)
        pe = bal.loc[q, 1:]
        L.append(f"| {q} | {S1['E'][:, i].mean():.4g} [{S1['band'][0][i]:.4g}, {S1['band'][1][i]:.4g}] | "
                 f"{bal.loc[q, 0]:.4g} [{res[(res.draw == 0) & (res.statistic == q)].q05.iloc[0]:.4g}, "
                 f"{res[(res.draw == 0) & (res.statistic == q)].q95.iloc[0]:.4g}] ({sey.loc[q, 0]:.2g}) | "
                 f"{pe.mean():.4g} ({pe.std(ddof=1):.3g}), {sey.loc[q, 1:].mean():.2g} | "
                 f"[{pooled_pe[q][0]:.4g}, {pooled_pe[q][1]:.4g}] | {x.Q0:.4g} ± {x.se:.2g} "
                 f"[{x.Q0 - Z90 * Bbs:.4g}, {x.Q0 + Z90 * Bbs:.4g}] |")
    L += ["", f"Interval half-widths in sd form: parametric 1.645 sqrt(B_bias^2 + B_spread^2) vs 1.645 x (sd of the {K} draw means), "
          "$/MWh for lambda, unitless for P:", "", "| quantity | parametric | step 2 across draws |", "|---|---|---|"]
    for q in names:
        x = ref.loc[q]
        L.append(f"| {q} | {Z90 * np.hypot(x.B_bias, x.B_spread):.4g} | {Z90 * bal.loc[q, 1:].std(ddof=1):.4g} |")
    L += ["", f"Parameter-error draws: sd over all zone x draw entries of db {db[1:].std():.3g}, of dls {dls[1:].std():.3g} "
          f"(targets {rc['delta']['bias']:.3g}, {rc['delta']['spread']:.3g}); with K = {K} the sd across draws has relative se about "
          f"{1 / np.sqrt(2 * (K - 1)):.2f}."]
    with open(out / "summary.md", "a") as fh:
        fh.write("\n".join(L) + "\n")


def main(args):
    T = {}
    case = args.case
    if case != "ny" and (args.tail or args.step2):
        raise NotImplementedError("--tail and --step2 are NY-specific")
    t0 = time.perf_counter()
    scarcity, fast_start = getattr(args, "scarcity", "") or None, getattr(args, "fast_start_mw", None) or None
    c, net, zone_all = gc.load_network(case, scarcity, fast_start)
    m = gc.build_model(case, "gauss", c, zone_all)
    buses = gc.CASES[case]["buses"]
    cols = np.array([int(np.flatnonzero(c.bus_ids == b)[0]) for b in buses])
    out = ROOT / "results" / gc.tagged("ny_bootstrap" if case == "ny" else f"{case}_bootstrap", scarcity, fast_start)
    out = out.with_name(out.name + args.tag)
    if args.recap:  # no solves: statistics of the saved samples.parquet (raw solver LMPs) under the cap
        meta, lmp, shed, spill, up, dn, lp, T, pilot = load_saved(out, buses)
        if args.subdir:  # write the recapped outputs to out/<subdir>, leaving the cap of the original run untouched
            out = out / args.subdir
            out.mkdir(exist_ok=True)
        N = len(meta)
        days = pd.factorize(meta.day)[0]
        D = days.max() + 1
    else:
        meta, err, act, cell = load_cell_errors(m["zones"])
        Lz = np.bincount(m["zone"], m["load"], minlength=m["Z"])
        tgt = scale_to_case(err, cell if args.denom == "cell" else act, Lz)
        N = len(meta)
        days = pd.factorize(meta.day)[0]
        D = days.max() + 1
        T["data"] = time.perf_counter() - t0
        if args.limit:
            keep = np.arange(N) < args.limit
            meta, tgt, days, err, act, cell = meta[keep], tgt[keep], days[keep], None, None, None
            N, D = len(meta), days.max() + 1
        t0 = time.perf_counter()
        x = bs.spread_zone_totals(np.random.default_rng(SEED), m["sd"], m["R"], m["zone"], tgt)
        T["spread"] = time.perf_counter() - t0
        zs = np.stack([x[:, m["zone"] == z].sum(1) for z in range(m["Z"])], 1)
        assert np.abs(zs - tgt).max() < 1e-6
        mon, pilot = opool.start_solver(net, c.pd, m, "monitored", SEED)
        face = None if scarcity else DualFace(net)  # the dual-face LPs assume the plain model: with scarcity up = dn = the solver LMP
        t0 = time.perf_counter()
        outs = [opool.solve_samples(net, c.pd, m["loaded"], x[lo:lo + opool.PLAIN_CHUNK], cols, cols[0], face, mon, faces=not scarcity)
                for lo in range(0, N, opool.PLAIN_CHUNK)]
        T["solve"] = time.perf_counter() - t0
        lmp = np.concatenate([o[0] for o in outs])
        shed = np.concatenate([o[1] for o in outs])
        spill = np.concatenate([o[2]["spill"] for o in outs])
        up, dn = (np.concatenate([o[3][k] for o in outs]) for k in ("up", "dn"))
        lp = sum(o[2]["lp"] for o in outs)
        print(f"{case} direct sampling: {N} hours, {lp} LP solves, {T['solve']:.0f} s", flush=True)
        out.mkdir(parents=True, exist_ok=True)
        pd.DataFrame({**meta.reset_index(drop=True).to_dict("series"), **{f"lmp_{b}": lmp[:, j] for j, b in enumerate(buses)},
                      f"lmp_up_{buses[0]}": up, f"lmp_dn_{buses[0]}": dn, "shed_mw": shed, "spill_mw": spill}
                     ).to_parquet(out / "samples.parquet", index=False)  # raw solver LMPs; the cap is applied below

    names, thr, ref, n_nested, others = nested_reference(args.nested, buses, case)
    F = lnest.capped_statistics(lmp, shed, up, dn, thr, args.voll, excess=True)  # (N, 2L + 4): prices min(lmp, VOLL); last L = (lmp - thr)^+, $/MWh
    L_ = len(buses)
    n_base = F.shape[1] - L_
    # older nested runs have only the 8 base rows: add the excess names and leave their parametric entries NaN
    names = statistic_names(buses, thr)
    assert len(names) == F.shape[1]
    ref = ref.reindex(names)
    day_year = pd.Series(meta.year.to_numpy()).groupby(days).first().to_numpy()
    cnt = np.bincount(days)
    Wd = bs.two_level_weights(np.random.default_rng(SEED + 1), day_year, args.B)  # (B, D)
    Wp = bs.predictive_weights(np.random.default_rng(SEED + 2), day_year, args.B)
    Fd = np.zeros((D, F.shape[1]))
    np.add.at(Fd, days, F)
    Fd /= cnt[:, None]  # day means: each day's weight split equally over its hours
    E, Ep = Wd @ Fd, Wp @ Fd  # (B, 2L + 4)
    pd.DataFrame(E, columns=names).to_parquet(out / "replicates.parquet", index=False)
    pd.DataFrame(Ep, columns=names).to_parquet(out / "replicates_predictive.parquet", index=False)
    tail = tail_mean_stats(Fd[:, -L_:], Fd[:, L_:2 * L_], thr, Wd, Wp, buses)
    pd.DataFrame(tail["rep"]).to_parquet(out / "replicates_tail.parquet", index=False)
    pd.DataFrame(tail["rep_pred"]).to_parquet(out / "replicates_tail_predictive.parquet", index=False)
    plain = F.mean(0)
    se_day = Fd.std(0, ddof=1) / np.sqrt(D)
    yi = np.unique(day_year, return_inverse=True)[1]
    Fy = np.stack([Fd[yi == y].mean(0) for y in range(yi.max() + 1)])  # (Y, 2L + 4) year means
    se_year = Fy.std(0, ddof=1) / np.sqrt(len(Fy))
    q = lambda A: np.quantile(A, [0.05, 0.95], axis=0)
    write_summary(out, args, dict(
        meta=meta, m=m, names=names, thr=thr, plain=plain, se_day=se_day, se_year=se_year, E=E, band=q(E),
        pband=q(Ep), ref=ref, n_nested=n_nested, N=N, D=D, lp=lp, T=T, pilot=pilot, spill=spill, shed=shed,
        buses=buses, others=others, tail=tail, recap=args.recap))
    if args.tail:
        # the skew-t base model (m above is the Gaussian spreading model, g = 0), as in the nested run
        tail_check(args, out, gc.build_model(case, "skewt", c, zone_all), tgt, shed > opool.SHED_TOL, days, day_year, c)
    if args.step2:
        step2_run(args, out, c, net, m, meta, tgt, days, day_year, names[:n_base], thr, ref.iloc[:n_base], buses, cols, mon, face, pilot,
                  dict(E=E[:, :n_base], band=q(E)[:, :n_base]))


def tail_mean_stats(Xd, Pd, thr, Wd, Wp, buses):
    """Tail mean T = c + E[(lmp - c)+] / P(lmp > c) ($/MWh) per bootstrap replicate; NaN where P = 0.
    Xd (D, L) day means of (lmp - c)+ ($/MWh), Pd (D, L) day means of 1{lmp > c}, thr (L,) = c, Wd / Wp (B, D) day weights
    (two-level / predictive). Returns dict rep, rep_pred (columns excess_<b>, P_<b>, T_<b>, each (B,)) and plain (L,) values
    (equal day weights, = equal hours for equal hours per day)."""
    def stats(W):
        X, P = W @ Xd, W @ Pd
        T = thr + np.where(P > 0, X / np.where(P > 0, P, 1.0), np.nan)
        return {**{f"excess_{b}": X[:, j] for j, b in enumerate(buses)}, **{f"P_{b}": P[:, j] for j, b in enumerate(buses)},
                **{f"T_{b}": T[:, j] for j, b in enumerate(buses)}}
    px, pp = Xd.mean(0), Pd.mean(0)
    return dict(rep=stats(Wd), rep_pred=stats(Wp), plain_excess=px, plain_P=pp, plain_T=thr + px / pp)


# label only: the solves use the case defaults, lmpsens.matpower.ny_case and texas2k_operating_point
SHED_COST = {"ny": 2000, "texas2k": 5000}


def statistic_names(buses, thr):
    """Names of the columns of gc.capped_statistics(..., excess=True), as in the nested delta.parquet: E[lam_b] per bus,
    P(lam_b > c), P(shed), lam_up / lam_dn / difference at the first bus, excess per bus."""
    return ([f"E[λ{b}]" for b in buses] + [f"P(λ{b}>{t:.2f})" for b, t in zip(buses, thr)] + ["P(shed)"]
            + [f"E[λ_up {buses[0]}]", f"E[λ_dn {buses[0]}]", f"E[λ_up−λ_dn {buses[0]}]"]
            + [f"E[(λ{b}−{t:.2f})+]" for b, t in zip(buses, thr)])


def load_saved(out, buses):
    """(meta, lmp (N, L), shed (N,), spill (N,), up (N,), dn (N,), lp, T, pilot) from out/samples.parquet (raw solver LMPs, $/MWh)
    and the LP count, timings and pilot seed of the existing summary.md."""
    import re
    d = pd.read_parquet(out / "samples.parquet")
    txt = (out / "summary.md").read_text()
    mt = re.search(r"LP solves of the bootstrap: (\d+) \((\d+) s, .*?data ([\d.]+) s, spreading ([\d.]+) s", txt)
    pil = re.search(r"seed (\d+) pilot", txt)
    T = dict(solve=float(mt.group(2)), data=float(mt.group(3)), spread=float(mt.group(4)))
    meta = d[[k for k in d.columns if not k.startswith(("lmp", "shed", "spill"))]]
    return (meta, d[[f"lmp_{b}" for b in buses]].to_numpy(), d.shed_mw.to_numpy(), d.spill_mw.to_numpy(),
            d[f"lmp_up_{buses[0]}"].to_numpy(), d[f"lmp_dn_{buses[0]}"].to_numpy(), int(mt.group(1)), T, dict(seed=int(pil.group(1))))


def write_summary(out, args, r):
    """summary.md of main; r: dict of the run's arrays and counters (see main)."""
    meta, m, names, ref, N, D, lp, T = (r[k] for k in ("meta", "m", "names", "ref", "N", "D", "lp", "T"))
    ys = meta.groupby("year").day.nunique()
    L = [f"# Data-sampling error model, {args.case} (raw ISO forecast errors, actual - forecast)", "",
         f"Data: {D} summer (Jun-Aug) days x hours 16-19 = {N} hours, season-years {ys.index.min()}-{ys.index.max()} "
         f"({len(ys)} years, {ys.min()}-{ys.max()} days each), complete days only, hours pooled raw. Zone error scaled by "
         f"L_z / mean actual load of the zone's {'season-year cell (the parametric convention)' if args.denom == 'cell' else 'hour'}. "
         f"Bus draw: Gaussian base-model covariance (nug {m['nug']}) conditioned on the zone sums; seed {SEED}. "
         f"Bootstrap: B = {args.B} replicates, seeds {SEED + 1} (two-level), {SEED + 2} (predictive). "
         f"Costs: shed {SHED_COST[args.case]} $/MWh, spill 30 $/MWh. Solver: MonitoredOPF (seed {r['pilot']['seed']} pilot).", "",
         f"Prices: every statistic uses the capped price min(lmp, VOLL = {args.voll:g} $/MWh) (lmpsens.dcopf.capped_lmp, grid_cases.capped_statistics); "
         f"samples.parquet holds the raw solver LMP. Parametric reference: results/{args.case}_nested/{args.nested} (capped). "
         + (f"Recomputed from the saved samples on {datetime.date.today()} (--recap, 0 new solves; the solve counts and times below are of the original run)." if r.get("recap") else ""), "",
         f"OPF solves: {N} (bootstrap, one per historical hour) vs {r['n_nested']} (parametric theta0 samples, "
         f"results/{args.case}_nested/{args.nested}). LP solves of the bootstrap: {lp} ({T['solve']:.0f} s, "
         f"{1e3 * T['solve'] / N:.2f} ms per hour; data {T['data']:.1f} s, spreading {T['spread']:.1f} s); reweighting is free. "
         f"Sample shed > 0 in {int((r['shed'] > opool.SHED_TOL).sum())} hours, spill > 0 in {int((r['spill'] > 1e-6).sum())}.", "",
         "What the intervals mean. The parametric B uses the tracking Deltas: how far next period's parameters move from the "
         "ones fitted now (delta method on the theta0 samples). The two-level bootstrap is the sampling uncertainty of the "
         f"{len(ys)}-year pooled mean (year weights, then day weights within year). They answer different questions, so "
         "their widths are not expected to agree. The predictive column draws one year uniformly and Dirichlet day weights "
         "within it: the spread of a single future year's mean, if years are exchangeable.", "",
         "Plain mean: equal weights over hours; se clustered by year (headline: years are the top bootstrap level; "
         "the sd of the Y year means over sqrt(Y)) and by day (sd of the D day means over sqrt(D)). Bootstrap: mean and "
         "5-95% interval of E_w. Parametric: Q0 (equal-weight mean of the nested run, se in brackets) and Q0 -/+ 1.645 B. "
         "B = sqrt(B2_bias + B2_spread + B2_rho), B2 clipped at 0: the nug, tail and skew rows are left out by choice. "
         "B+ = sqrt(rho B2 + max(0, signed sum of the bias, spread, tail and skew B2 plus the cross terms of the correlated pairs; clipped after the sum) "
         "+ the larger of the nug_up / nug_dn B2) "
         + ("(tail and skew present in this nested run)" if {"tail", "skew"} <= set(r["others"]) else "(not all of tail and skew present in this nested run)") + ".", "",
         "| quantity | plain mean ± se (year; day) | bootstrap mean [5%, 95%] | predictive [5%, 95%] | parametric Q0 ± se [B interval] | [B+ interval] | B_bias / B_spread / B_rho |",
         "|---|---|---|---|---|---|---|"]
    for i, q in enumerate(names):
        x = ref.loc[q]
        L.append(f"| {q} | {r['plain'][i]:.4g} ± {r['se_year'][i]:.2g}; {r['se_day'][i]:.2g} | "
                 f"{r['E'][:, i].mean():.4g} [{r['band'][0][i]:.4g}, {r['band'][1][i]:.4g}] | "
                 f"[{r['pband'][0][i]:.4g}, {r['pband'][1][i]:.4g}] | {x.Q0:.4g} ± {x.se:.2g} "
                 f"[{x.Q0 - Z90 * x.Btot:.4g}, {x.Q0 + Z90 * x.Btot:.4g}] | "
                 f"[{x.Q0 - Z90 * x.Bext:.4g}, {x.Q0 + Z90 * x.Bext:.4g}] | "
                 f"{x.B_bias:.3g} / {x.B_spread:.3g} / {x.B_rho:.3g} |")
    L += ["", "Thresholds ($/MWh, 0.9 quantile of the nested samples): " + ", ".join(f"{b}: {t:.2f}" for b, t in zip(r['buses'], r['thr'])) +
          ". E[lambda] in $/MWh, P unitless. Mean of E_w over replicates is the year-balanced mean "
          "(equal to the plain mean only for equal days per year)."]
    L += ["", "## Shifted-log and logit intervals of the data sampling statistics", "",
          "Plain mean Q0 with the two-level bootstrap sd B of each statistic: log interval floor 0 for E and the excess (lmpsens.transform.log_interval, "
          "sd of log Q = B / Q0), logit interval for P (lmpsens.transform.logit_interval); 5-95%, $/MWh or probability. Beside them the bootstrap "
          "5-95% interval (the percentile interval, which needs no transform) and the linear Q0 -/+ 1.645 B.", "",
          "| quantity | Q0 | B (bootstrap sd) | linear | shifted log / logit | bootstrap percentile |", "|---|---|---|---|---|---|"]
    for i, q in enumerate(names):
        if "λ_up" in q or "λ_dn" in q or r["plain"][i] <= 0:
            continue
        Q0, B = r["plain"][i], r["E"][:, i].std(ddof=1)
        lo, hi = (transform.logit_interval([Q0], [B]) if q.startswith("P(") else transform.log_interval([Q0], [B], 0.0))
        L.append(f"| {q} | {Q0:.4g} | {B:.3g} | [{Q0 - Z90 * B:.4g}, {Q0 + Z90 * B:.4g}] | [{lo[0]:.4g}, {hi[0]:.4g}] | [{r['band'][0][i]:.4g}, {r['band'][1][i]:.4g}] |")
    tl = r["tail"]
    L += ["", "## Tail mean (data-sampling bar)", "",
          "Excess E[(lambda - c)+] ($/MWh), P(lambda > c) and T = c + E[(lambda - c)+] / P(lambda > c) ($/MWh) with c the "
          "threshold above (as grid_cases). Plain: equal weights over hours. Two-level bootstrap: mean, sd and 5-95% interval of the "
          "B replicates (T computed per replicate from that replicate's excess and P); predictive: sd and interval of a single future year. Replicates with P = 0 have T undefined and are dropped from the T statistics (counts in the last row per bus).", "",
          "| bus | statistic | plain | bootstrap mean | bootstrap sd | bootstrap [5%, 95%] | predictive sd [5%, 95%] |", "|---|---|---|---|---|---|---|"]
    for j, b in enumerate(r["buses"]):
        for lab, key, pl in (("E[(lambda-c)+]", "excess", tl["plain_excess"]), ("P(lambda>c)", "P", tl["plain_P"]),
                             ("T", "T", tl["plain_T"])):
            v, vp = tl["rep"][f"{key}_{b}"], tl["rep_pred"][f"{key}_{b}"]
            lo, hi = np.nanquantile(v, [0.05, 0.95])
            plo, phi = np.nanquantile(vp, [0.05, 0.95])
            L.append(f"| {b} | {lab} | {pl[j]:.4g} | {np.nanmean(v):.4g} | {np.nanstd(v, ddof=1):.3g} | [{lo:.4g}, {hi:.4g}] | "
                     f"{np.nanstd(vp, ddof=1):.3g} [{plo:.4g}, {phi:.4g}] |")
        nu, npred = (int(np.isnan(tl[k][f"T_{b}"]).sum()) for k in ("rep", "rep_pred"))
        L.append(f"| {b} | T undefined (P = 0) | | {nu} of {len(tl['rep'][f'T_{b}'])} | | | {npred} |")
    f = out / "summary.md"
    keep = ""
    if r.get("recap") and f.exists() and "\n## Tail check" in f.read_text():  # sections written by other steps (--tail check, plain-sampling check)
        t = f.read_text()
        keep = "\n" + t[t.index("\n## Tail check") + 1:]
    f.write_text("\n".join(L) + "\n" + keep)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--B", type=int, default=2000)
    ap.add_argument("--case", choices=("ny", "texas2k"), default="ny")
    gc.add_price_model_args(ap)
    ap.add_argument("--nested", default=None, help="results/<case>_nested/<tag> of the parametric reference "
                    "(default: grid_cases.CENTRE_TAG, capped at VOLL)")
    ap.add_argument("--denom", choices=("cell", "hour"), default="cell")
    ap.add_argument("--tail", action="store_true", help="also run the OPF-free tail check of the summed error")
    ap.add_argument("--step2", action="store_true", help="also run step 2 (standardised days + parameter-error draws)")
    ap.add_argument("--K", type=int, default=20, help="step 2: perturbed outer draws (plus the shape-only draw 0)")
    ap.add_argument("--recap", action="store_true", help="no solves: recompute the statistics and summary.md from the saved samples.parquet under the cap")
    ap.add_argument("--voll", type=float, default=None, help="price cap min(lmp, VOLL) $/MWh of every statistic (default: the case's shed cost)")
    ap.add_argument("--subdir", default="", help="--recap only: write summary.md and replicates to results/.../<subdir> (e.g. cap1000)")
    ap.add_argument("--resume", action="store_true", help="--step2: reuse the outer draws saved in step2_parts/ by a killed run (same seed, K, B, N; the solve count of summary.md covers all draws, the times those of the draws solved)")
    ap.add_argument("--tag", default="", help="suffix of the output dir (small runs)")
    ap.add_argument("--limit", type=int, default=0, help="first N hours only (small run)")
    a = ap.parse_args()
    a.nested = a.nested or gc.centre_tag(a.scarcity or None, a.fast_start_mw or None)
    a.voll = SHED_COST[a.case] if a.voll is None else a.voll
    main(a)
