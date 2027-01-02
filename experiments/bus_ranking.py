"""Ranking of all buses by price susceptibility at the fitted error distribution theta0 (plain Monte Carlo).

The paper's price buses are chosen from this ranking. Model: the current one of the nested and IS production runs
(experiments/grid_cases.py: skew-t copula error model theta0, raw ISO forecast error in MW, summer 16-19 cell; reserve
curve and line penalty `--scarcity iso`; TX on the 6000 MW quick-start base, NY without). Prices are capped at --cap
(default 1000 $/MWh, the paper's cap) after the solver's LMP; VOLL (NY 2000, TX 5000 $/MWh) is recorded in summary.md.

Buses whose capped LMP is identical (to 1e-6 $/MWh) in the forecast solve and in every sample form a price group. Per group
(lam = capped LMP $/MWh, lf = capped LMP at the forecast load):
  mean_rise  mean(lam) - lf, se sd(lam)/sqrt(n);
  sd         sd(lam), se from the sample fourth moment, sqrt((kurt - 1) / 4n) sd;
  tail       T(q90) - lf, T(q90) the mean of the top ceil(n/10) values of lam (the mean above the 0.9 quantile; equal to the
             library's mean of lam given lam > c when there are no ties at c), se from influence values (see `influence`), checked against a bootstrap on the paper buses.
Writes results/bus_ranking/<case>/: summary.md, groups.parquet (one row per group: group, n_buses, rep_bus, lf, the three
metrics with se and rank, 1 = largest), group_of_bus.parquet (bus -> group), paper_buses.parquet (per-sample capped LMP of
the paper's price buses), and the per-chunk progress in the log.

Seed: default_rng([20270310, grid]), grid 0 = ny, 1 = texas2k.
Run:  uv run python experiments/bus_ranking.py --case ny|texas2k [--n 10000] [--workers 4] [--out DIR]
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

from experiments import grid_cases as gc
from lmpsens import copula as cop
from lmpsens import opfpool as opool

ROOT = Path(__file__).resolve().parents[1]
SEED = 20270310
GRID = {"ny": 0, "texas2k": 1}
FAST_START = {"ny": None, "texas2k": 6000}
PAPER_BUSES = {"ny": (1486, 1493, 651, 818), "texas2k": (7293, 7049, 7337, 6320)}
METRICS = ("mean_rise", "sd", "tail")
CHUNK = 1000  # samples drawn and solved at a time


def price_groups(P, decimals=6):
    """Group the columns of P (n + 1, N) capped prices (row 0 the forecast solve) that agree to `decimals` places in every row.
    Returns inv (N,) group index per column, rep (G,) first column of each group (G groups)."""
    _, rep, inv = np.unique(np.round(P, decimals).T, axis=0, return_index=True, return_inverse=True)
    return inv.ravel(), rep


def tail_mean(lam, q=0.9):
    """Mean of the top ceil((1 - q) n) values of each column of lam (n, G): the mean above the q quantile. Returns (G,)."""
    m = int(np.ceil((1 - q) * len(lam) - 1e-9))
    return np.partition(lam, len(lam) - m, axis=0)[len(lam) - m:].mean(0)


def influence(lam, q=0.9):
    """Centred per-sample influence values of the three statistics of each column of lam (n, G) capped LMP $/MWh, as a dict
    metric -> (n, G); the se of a statistic is sd(IF) / sqrt(n), and of a difference of two groups sd(IF_g - IF_top) / sqrt(n)
    (the groups are solved on the same samples). mean: lam - mean. sd: ((lam - mean)^2 - var) / (2 sd), 0 where sd = 0.
    tail (mean above the q quantile c): c + (lam - c)_+ / (1 - q), centred."""
    mu, var = lam.mean(0), lam.var(0, ddof=1)
    s = np.sqrt(var)
    with np.errstate(divide="ignore", invalid="ignore"):
        f_sd = np.where(s > 0, ((lam - mu) ** 2 - var) / (2 * s), 0.0)
    c = np.quantile(lam, q, axis=0, method="higher")
    f_t = c + np.maximum(lam - c, 0) / (1 - q)
    return dict(mean_rise=lam - mu, sd=f_sd, tail=f_t - f_t.mean(0))


def boot_se(lam, rng, nboot, q=0.9):
    """Bootstrap check: se (G,) of tail_mean(lam) over nboot resamples of the rows of lam (n, G)."""
    n = len(lam)
    return np.stack([tail_mean(lam[rng.integers(0, n, n)], q) for _ in range(nboot)]).std(0, ddof=1)


def group_metrics(lam, lf):
    """Metrics of price groups. lam (n, G) capped LMP $/MWh per sample, lf (G,) at the forecast load. Returns a DataFrame with
    columns mean_rise, sd, tail ($/MWh), <metric>_se (influence values) and rank_<metric> (1 = largest, ties by order)."""
    n = len(lam)
    val = dict(mean_rise=lam.mean(0) - lf, sd=lam.std(0, ddof=1), tail=tail_mean(lam) - lf)
    IF = influence(lam)
    d = pd.DataFrame(dict(lf=lf))
    for k in METRICS:
        d[k], d[f"{k}_se"] = val[k], IF[k].std(0, ddof=1) / np.sqrt(n)
    for k in METRICS:
        d[f"rank_{k}"] = (-d[k]).rank(method="first").astype(int)
    return d


def paired_se_to_top(lam, d, metric, block=500):
    """Paired se (G,) of value_g - value_top, top = group with the largest metric: sd(IF_g - IF_top) / sqrt(n), in column blocks."""
    n, G = lam.shape
    top = int(d[metric].values.argmax())
    out = np.empty(G)
    ftop = influence(lam[:, [top]])[metric][:, 0]
    for j in range(0, G, block):
        f = influence(lam[:, j:j + block])[metric]
        out[j:j + block] = (f - ftop[:, None]).std(0, ddof=1) / np.sqrt(n)
    return out


def within_one_se(lam, d, metric):
    """Number of groups whose value is within one paired se of the top group's: value >= top - se_diff (top itself counts)."""
    top = d[metric].values.max()
    return int((d[metric].values >= top - paired_se_to_top(lam, d, metric)).sum())


def sample_errors(rng, m, n):
    """n raw ISO forecast errors (n, k) MW at theta0 of model m (grid_cases.build_model, skewt)."""
    tab0 = cop.shape_table(m["nu"], m["g"])
    return cop.copula_sample(rng.standard_normal((n, len(m["sd"]))), m["b"], 1.0, m["sd"], m["R"], tab0, *cop.marg(m))[0]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--case", choices=("ny", "texas2k"), required=True)
    ap.add_argument("--n", type=int, default=10_000, help="plain MC samples at theta0")
    ap.add_argument("--cap", type=float, default=1000.0, help="price cap $/MWh")
    ap.add_argument("--nboot", type=int, default=200, help="bootstrap resamples for the tail se check on the paper buses")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--out", default=None, help="output dir (default results/bus_ranking/<case>)")
    args = ap.parse_args(argv)
    case = args.case
    out = Path(args.out) if args.out else ROOT / "results" / "bus_ranking" / case
    out.mkdir(parents=True, exist_ok=True)
    fs = FAST_START[case]
    c, net, zone_all = gc.load_network(case, "iso", fs)
    m = gc.build_model(case, "skewt", c, zone_all)
    loaded = m["loaded"]
    N = len(c.bus_ids)
    seed = [SEED, GRID[case]]
    rng = np.random.default_rng(seed)
    pilot_seed = SEED + GRID[case]  # start_solver adds PILOT_SEED_OFFSET; as nested.py passes its run seed
    mon, pilot = opool.start_solver(net, c.pd, m, "monitored", pilot_seed)
    pool = opool.make_pool(gc.pool_source(case, "iso", fs), args.workers, pilot["lines"], False)
    if pool is None:
        opool._W.update(net=net, face=None, pd=c.pd, mon=mon, init=None, faces=False)
    cols = np.arange(N)
    lam = np.empty((args.n, N), float)
    t0, tsolve = time.perf_counter(), 0.0
    try:
        lf = np.minimum(opool.solve_samples(net, c.pd, loaded, np.zeros((1, len(loaded))), cols)[0][0], args.cap)
        nsolve, shed = 0, np.zeros(args.n)
        for lo in range(0, args.n, CHUNK):
            x = sample_errors(rng, m, min(CHUNK, args.n - lo))
            ts = time.perf_counter()
            lmp, sh, st, _ = opool.solve_chunks(pool, (x[j:j + opool.PLAIN_CHUNK] for j in range(0, len(x), opool.PLAIN_CHUNK)), loaded, cols, 0)
            tsolve += time.perf_counter() - ts
            lam[lo:lo + len(x)] = np.minimum(lmp, args.cap)
            shed[lo:lo + len(x)] = sh
            nsolve += len(x)
            el = time.perf_counter() - t0
            print(f"{case}: {nsolve}/{args.n} samples, {el:.0f} s, ETA {el * (args.n - nsolve) / nsolve:.0f} s", flush=True)
    finally:
        if pool is not None:
            pool.terminate()
    inv, rep = price_groups(np.vstack([lf[None], lam]))
    G = len(rep)
    # group means via columns of the representative bus (members have identical prices)
    lg = lam[:, rep]
    d = group_metrics(lg, lf[rep])
    d.insert(0, "n_buses", np.bincount(inv, minlength=G))
    d.insert(0, "rep_bus", c.bus_ids[rep].astype(int))
    d.insert(0, "group", np.arange(G))
    d.to_parquet(out / "groups.parquet", index=False)
    pd.DataFrame(dict(bus=c.bus_ids.astype(int), group=inv)).to_parquet(out / "group_of_bus.parquet", index=False)
    pb = PAPER_BUSES[case]
    pcol = [int(np.flatnonzero(c.bus_ids == b)[0]) for b in pb]
    pd.DataFrame({f"lmp_{b}": lam[:, j] for b, j in zip(pb, pcol)}).rename_axis("sample").reset_index().to_parquet(out / "paper_buses.parquet", index=False)

    boot_seed = [SEED, GRID[case], 99]
    gp = [int(inv[j]) for j in pcol]
    bse = boot_se(lg[:, gp], np.random.default_rng(boot_seed), args.nboot)
    chk = ", ".join(f"{b}: IF {d.tail_se[g]:.3g} vs bootstrap {x:.3g}" for b, g, x in zip(pb, gp, bse))
    npilot = pilot["n"] + 1
    L = [f"# Bus ranking at theta0, {case}", "",
         f"Plain Monte Carlo, n = {args.n} samples, seed default_rng({seed}); skewt model theta0 (summer 16-19), reserve curve (--scarcity iso), "
         f"fast start {fs} MW; capped LMP min(LMP, {args.cap:g}) $/MWh (VOLL {net.voll:g}). {N} buses, {G} price groups, "
         f"{(shed > opool.SHED_TOL).mean():.4f} of samples shed. {nsolve} sample solves + 1 forecast solve + {npilot} pilot/seed solves = {nsolve + 1 + npilot} ({tsolve:.0f} s sample solving, {args.workers} workers; "
         f"{1e3 * tsolve / nsolve:.1f} ms per sample wall), "
         f"Seeds: samples default_rng({seed}); solver pilot {pilot_seed} (+{opool.PILOT_SEED_OFFSET} inside start_solver = {pilot['seed']}); bootstrap check default_rng({boot_seed}). "
         "All se are from per-sample influence values (mean: lam - mean; sd: ((lam - mean)^2 - var) / (2 sd); tail: c + (lam - c)_+ / 0.1). "
         f"Check of the tail se on the paper buses against {args.nboot} bootstrap resamples: {chk}. "
         "Metrics: mean_rise = mean(lam) - lf, sd = sd(lam), tail = T(q90) - lf ($/MWh); rank 1 = largest. "
         "Within one se: paired, value >= top - sd(IF_g - IF_top) / sqrt(n), since all buses are solved on the same samples.", ""]
    for k in METRICS:
        L += [f"## {k}: {within_one_se(lg, d, k)} of {G} groups within one se of the top", "",
              "Paper buses (rank of " + f"{G} groups, value ± se):"]
        for b, j in zip(pb, pcol):
            r = d.iloc[inv[j]]
            L.append(f"- bus {b} (group {int(r.group)}, {int(r.n_buses)} buses): rank {int(r[f'rank_{k}'])}, {r[k]:.3g} ± {r[f'{k}_se']:.2g}")
        L += ["", "Top 10 groups (rep bus, n buses, value ± se):"]
        for r in d.sort_values(f"rank_{k}").head(10).itertuples():
            L.append(f"- rank {getattr(r, f'rank_{k}')}: bus {r.rep_bus} ({r.n_buses} buses): {getattr(r, k):.4g} ± {getattr(r, f'{k}_se'):.2g}")
        L.append("")
    (out / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L[:6]), flush=True)


if __name__ == "__main__":
    main()
