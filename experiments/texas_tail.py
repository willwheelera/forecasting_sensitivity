"""Tail analysis for texas2k as for NY (no new OPF solves): shed direction w (logistic on nested zone errors), exceedance of the
model vs the data along w and along the total, and the decomposition of T(lambda_7293 > c) into shed and non-shed hours.
Reads results/texas2k_bootstrap/samples.parquet and results/texas2k_nested/nested_all_T2/samples.parquet (shed flags, lmp).
Writes results/texas2k_bootstrap/tail.parquet and appends a section to its summary.md.
Seeds: model draws ny_bootstrap.TAIL_SEED, nested regenerated from CASES['texas2k']['seed'], bootstrap weights SEED+1, logistic subsample 0."""
import os
from lmpsens import opfpool as opool
os.environ["DATASET"] = "ercot"
import time

import numpy as np
import pandas as pd
import scipy.optimize

from experiments import grid_cases as gc
from experiments import ny_bootstrap as nb
from lmpsens import bootstrap as bs

CASE, BUS = "texas2k", 7293
OUT = nb.ROOT / "results" / "texas2k_bootstrap"


def skew(x):
    d = x - x.mean()
    return (d**3).mean() / d.std() ** 3


def misclass(score, shed):
    """Fewest errors of a single-threshold rule on score (n,) (either sign)."""
    return min(nb.best_split_errors(score, shed), nb.best_split_errors(-score, shed))


def fit_logit(z, shed, rng, n_non=30000):
    """Logistic shed direction w (Z,) per MW over zone errors z (n, Z): all shed + n_non non-shed rows, standardised, ridge 1e-3."""
    idx = np.concatenate([np.flatnonzero(shed), rng.choice(np.flatnonzero(~shed), n_non, replace=False)])
    sd = z.std(0)
    X, y = z[idx] / sd, shed[idx].astype(float)
    f = lambda p: (np.logaddexp(0, X @ p[1:] + p[0]) - y * (X @ p[1:] + p[0])).sum() + 1e-3 * (p[1:] ** 2).sum()
    return scipy.optimize.minimize(f, np.zeros(X.shape[1] + 1), method="BFGS").x[1:] / sd


def tail_stats(lmp, shed, c, W):
    """(P, E, T) for weights W (B, N) over rows (rows sum to 1): P(lmp>c), E[(lmp-c)+], T = c + E/P; shed hours kept."""
    ex = np.maximum(lmp - c, 0)
    P, E = W @ (lmp > c), W @ ex
    return P, E, c + E / P


def main():
    t0 = time.perf_counter()
    c, net, zone_all = gc.load_network(CASE)
    m = gc.build_model(CASE, "skewt", c, zone_all)
    zn = list(m["zones"])
    meta, err, act, cell = nb.load_cell_errors(zn)
    tgt = nb.scale_to_case(err, cell, np.bincount(m["zone"], m["load"], minlength=m["Z"]))
    bs_ = pd.read_parquet(OUT / "samples.parquet")
    assert (bs_.day.to_numpy() == meta.day.to_numpy()).all() and (bs_.hour.to_numpy() == meta.hour.to_numpy()).all()
    shed_d, lmp_d = bs_.shed_mw.to_numpy() > opool.SHED_TOL, bs_[f"lmp_{BUS}"].to_numpy()
    days = pd.factorize(meta.day)[0]
    D = days.max() + 1
    day_year = pd.Series(meta.year.to_numpy()).groupby(days).first().to_numpy()
    ns = pd.read_parquet(nb.ROOT / "results" / f"{CASE}_nested" / "nested_all_T2" / "samples.parquet")
    nz = nb.model_zone_sums(m, np.random.default_rng(gc.CASES[CASE]["seed"]), len(ns))
    shed_n, lmp_n = ns.shed_mw.to_numpy() > opool.SHED_TOL, ns[f"lmp_{BUS}"].to_numpy()
    mz = nb.model_zone_sums(m, np.random.default_rng(nb.TAIL_SEED), nb.TAIL_N)
    tot_n, tot_d, tot_m = nz.sum(1), tgt.sum(1), mz.sum(1)
    cth = np.quantile(lmp_n, 0.9)
    print(f"Z={len(zn)} zones, nested {len(ns)} shed {shed_n.sum()}, data {len(tgt)} shed {shed_d.sum()}, c={cth:.2f}", flush=True)
    rows = []
    add = lambda table, source, key, value, se=np.nan: rows.append(dict(table=table, source=source, key=str(key), value=float(value), se=se))

    # 1. shed direction
    w = fit_logit(nz, shed_n, np.random.default_rng(0))
    wn = w / np.abs(w).max()
    zmis = {z: misclass(nz[:, i], shed_n) for i, z in enumerate(zn)}
    zbest = min(zmis, key=zmis.get)
    mis = {"total": misclass(tot_n, shed_n), f"best single zone ({zbest})": zmis[zbest], "w": misclass(nz @ w, shed_n)}
    mis_d = {"total": misclass(tot_d, shed_d), f"best single zone ({zbest})": misclass(tgt[:, zn.index(zbest)], shed_d), "w": misclass(tgt @ w, shed_d)}
    for k, v in mis.items():
        add("misclass", "nested", k, v)
    for k, v in mis_d.items():
        add("misclass", "data", k, v)
    for z, v in zip(zn, wn):
        add("w", "nested", z, v)

    # 2. exceedance along w and total
    pw_d, pw_m = tgt @ w, mz @ w
    sw = np.quantile(nz @ w, 1 - shed_n.mean())  # w-projection level where model shed starts on average
    ex = {}
    for name, xd, xm, onset in (("total", tot_d, tot_m, tot_n[shed_n].min()), ("w", pw_d, pw_m, (nz @ w)[shed_n].min())):
        grid = np.linspace(np.quantile(xd, 0.9), max(onset * 1.05, np.quantile(xm, 0.9999)), 10)
        ind = (xd[:, None] > grid).astype(float)
        sy, sdy = nb.cluster_se(ind, days, day_year)
        pm = (xm[:, None] > grid).mean(0)
        ex[name] = (grid, ind.mean(0), sy, sdy, pm, np.sqrt(pm * (1 - pm) / len(xm)))
        for i, t in enumerate(grid):
            add(f"exceed_{name}", "data", f"{t:.4g}", ind[:, i].mean(), sy[i])
            add(f"exceed_{name}", "model", f"{t:.4g}", pm[i], ex[name][5][i])
    mom = {n_: (nb.moments(a), nb.moments(b)) for n_, a, b in (("total", tot_d, tot_m), ("w (per MW score)", pw_d, pw_m))}
    # zone correlations: the zones with the largest |w| share
    top = np.argsort(-np.abs(wn))[:5]
    cd, cm = np.corrcoef(tgt.T), np.corrcoef(mz[:200000].T)
    sdz_d, sdz_m = tgt.std(0), mz.std(0)

    # 3. decomposition of T at bus BUS
    c_ = cth
    def decomp(lmp, shed, W):
        P, E, T = tail_stats(lmp, shed, c_, W)
        ex_ = np.maximum(lmp - c_, 0)
        Ps, Es = W @ ((lmp > c_) & shed), W @ (ex_ * shed)
        Pn, En = P - Ps, E - Es
        return dict(P=P, E=E, T=T, Ps_share=Ps / P, Es_share=Es / E, Pn=Pn, En=En, Tn=c_ + En / Pn, Ts=c_ + Es / Ps, Pshed=W @ shed)
    nW = np.full((1, len(lmp_n)), 1 / len(lmp_n))
    dm = decomp(lmp_n, shed_n, nW)
    Wd = bs.two_level_weights(np.random.default_rng(nb.SEED + 1), day_year, 2000)  # (B, D)
    cnt = np.bincount(days)
    Wh = (Wd / cnt)[:, days]  # (B, N): each day's weight split equally over its hours
    dd = decomp(lmp_d, shed_d, Wh)
    d1 = decomp(lmp_d, shed_d, np.full((1, len(lmp_d)), 1 / len(lmp_d)))
    for k, v in dm.items():
        add("decomp", "model", k, v[0])
    for k, v in dd.items():
        add("decomp", "data_bootstrap_mean", k, np.nanmean(v), np.nanstd(v))
    for k, v in d1.items():
        add("decomp", "data_plain", k, v[0])
    # model se by splitting the 100000 samples into 10 blocks
    blk = np.array_split(np.arange(len(lmp_n)), 10)
    mb = [decomp(lmp_n[b], shed_n[b], np.full((1, len(b)), 1 / len(b))) for b in blk]
    mse = {k: np.std([x[k][0] for x in mb], ddof=1) / np.sqrt(10) for k in mb[0]}
    # expected shed hours in the data record
    N = len(tgt)
    pm_shed, obs = shed_n.mean(), shed_d.sum()
    se_pm = np.sqrt(pm_shed * (1 - pm_shed) / len(shed_n))
    ind = shed_d[:, None].astype(float)
    sy_s, sd_s = nb.cluster_se(ind, days, day_year)
    # days with shed, clustering
    dsh = np.bincount(days, shed_d, minlength=D)
    add("shed_count", "data", "observed hours", obs)
    add("shed_count", "model", "expected hours", pm_shed * N, se_pm * N)
    add("shed_count", "data", "days with shed", (dsh > 0).sum())
    pd.DataFrame(rows).to_parquet(OUT / "tail.parquet", index=False)

    # summary
    g = lambda v: f"{v:.4g}"
    L = ["", "## Tail check and shed decomposition (no OPF), bus 7293", "",
         f"Same steps as the NY tail check, no new solves: shed flags and prices from samples.parquet here (3308 hours) and results/texas2k_nested/nested_all_T2 (100000 theta0 samples, "
         f"zone errors regenerated from seed {gc.CASES[CASE]['seed']}, skew-t base model). Model tail draws: {nb.TAIL_N} at seed {nb.TAIL_SEED}. c = {cth:.2f} $/MWh. "
         f"Bootstrap: two-level, B = 2000, seed {nb.SEED + 1}; logistic subsample seed 0. Z = {len(zn)} zones; errors in MW, raw ISO forecast, case-scaled.", "",
         "### 1. Shed direction", "",
         f"Logistic fit of shed on zone errors in the nested samples ({shed_n.sum()} shed of {len(ns)}). Weights per MW, divided by the largest |weight|:", "",
         "| zone | " + " | ".join(zn) + " |", "|---|" + "---|" * len(zn), "| w | " + " | ".join(f"{v:.2f}" for v in wn) + " |", "",
         "Fewest misclassified rows of a single-threshold rule on the score:", "", "| score | nested (n=100000, shed " + str(int(shed_n.sum())) + ") | data (n=3308, shed " + str(int(obs)) + ") |", "|---|---|---|"]
    for k in mis:
        L.append(f"| {k} | {mis[k]} | {mis_d[k]} |")
    L += ["", "### 2. Exceedance along the total and along w", ""]
    for name in ("total", "w"):
        gr, pd_, sy, sdy, pm, sm = ex[name]
        unit = "MW" if name == "total" else "w-score (logit units per MW x MW)"
        L += [f"Exceedance P({name} > t), {unit}; data se by year (day), model se binomial:", "", "| t | data | model |", "|---|---|---|"]
        for i in range(len(gr)):
            L.append(f"| {gr[i]:.4g} | {pd_[i]:.4g} ± {sy[i]:.2g} ({sdy[i]:.2g}) | {pm[i]:.4g} ± {sm[i]:.2g} |")
        L.append("")
    L += ["Moments (data | model):", "", "| quantity | data | model |", "|---|---|---|"]
    for n_, (a, b) in mom.items():
        for k in ("mean", "sd", "skew", "p99", "p999"):
            L.append(f"| {n_} {k} | {g(a[k])} | {g(b[k])} |")
    L += ["", "Zone sd (MW) and correlations among the 5 zones of largest |w| (data | model):", "",
          "| zone | w | sd data | sd model |", "|---|---|---|---|"]
    for i in top:
        L.append(f"| {zn[i]} | {wn[i]:.2f} | {sdz_d[i]:.0f} | {sdz_m[i]:.0f} |")
    L += ["", "| pair | data | model |", "|---|---|---|"]
    for a_ in range(len(top)):
        for b_ in range(a_ + 1, len(top)):
            L.append(f"| {zn[top[a_]]}-{zn[top[b_]]} | {cd[top[a_], top[b_]]:.3f} | {cm[top[a_], top[b_]]:.3f} |")
    L += ["", "### 3. Decomposition of T(lambda_7293 > c) into shed and non-shed hours", "",
          "Shed share = share of P(lambda>c) (or of E[(lambda-c)+]) from hours with shed > 0. T_nonshed = c + E_nonshed/P_nonshed with the shed hours' contributions set to zero (they stay in the denominator of the average). "
          "Model se by 10 blocks of the nested samples; data: plain value, bootstrap mean ± sd.", "",
          "| quantity | model | data plain | data bootstrap mean ± sd |", "|---|---|---|---|"]
    for k, lab in (("P", "P(lambda>c)"), ("E", "E[(lambda-c)+]"), ("T", "T"), ("Pshed", "P(shed)"), ("Ps_share", "shed share of P(lambda>c)"),
                   ("Es_share", "shed share of excess"), ("Pn", "P(lambda>c), shed removed"), ("En", "E excess, shed removed"), ("Tn", "T, shed removed"), ("Ts", "T given shed hours only")):
        L.append(f"| {lab} | {g(dm[k][0])} ± {g(mse[k])} | {g(d1[k][0])} | {g(np.nanmean(dd[k]))} ± {g(np.nanstd(dd[k]))} |")
    L += ["", f"Shed hours in the data record: observed {int(obs)} of {N} ({(dsh > 0).sum()} days); expected under the model P(shed) = {pm_shed:.4g} ± {se_pm:.2g}: {pm_shed * N:.1f} ± {se_pm * N:.1f}. "
          f"Data P(shed) = {shed_d.mean():.4g} ± {sy_s[0]:.2g} (year), {sd_s[0]:.2g} (day)."]
    with open(OUT / "summary.md", "a") as fh:
        fh.write("\n".join(L) + "\n")
    print(f"done {time.perf_counter() - t0:.0f} s")


if __name__ == "__main__":
    main()
