"""Goodness of fit of the production error model (skew-t theta0, grid_cases.build_model) in the tails of the observed
load-forecast errors, per zone and for the grid total (NY also the downstate sum NYC + LONGIL).

Errors are raw ISO forecast errors (actual - ISO forecast, MW), summer June-August hours 16-19, scaled to the case's zone
loads exactly as in ny_bootstrap (error / season-year-cell mean actual load * case zone load). Data: those hours. Model:
N draws of the bus-level copula (ny_bootstrap.model_zone_sums, seed SEED) summed to zones. Data se: bootstrap of whole days
(B resamples of the days with replacement, all 4 hours of a day kept together; weighted statistics) and, for reference, of
whole season-years. Model se: sd over 10 blocks of the draws (negligible relative to the data se is checked in summary.md).

Per statistic: skew, quantiles 0.1, 1, 99, 99.9 % in MW and in data sd units ((q - data mean) / data sd, same for model).
Usage: uv run python experiments/fit_tail_check.py --case ny|texas2k [--n 1000000] [--B 1000] [--out DIR]
Output: results/fit_tail_check/<case>/stats.parquet and summary_<case>.md (summary.md is assembled by --assemble)."""
import argparse
import os
import sys
import time

if "--case" in sys.argv and sys.argv[sys.argv.index("--case") + 1] in ("texas2k", "tx"):
    os.environ["DATASET"] = "ercot"  # experiments.dataset reads DATASET at import

import numpy as np
import pandas as pd

from experiments import grid_cases as gc
from experiments import ny_bootstrap as nb

SEED = 20262300
QS = (0.001, 0.01, 0.99, 0.999)
NBLOCK = 10


def wquantile(x, W, qs):
    """Weighted quantiles. x (N,) values, W (B, N) nonnegative row weights, qs (Q,): (B, Q) quantiles with weights W[b]
    (smallest x whose cumulative weight reaches q of the total; equals np.quantile's order-statistic limit for large N)."""
    o = np.argsort(x)
    cw = np.cumsum(W[:, o], axis=1)
    idx = (cw[:, :, None] < np.asarray(qs) * cw[:, -1:, None]).sum(1)  # (B, Q) first index reaching q
    return x[o][np.minimum(idx, len(x) - 1)]


def wskew(x, W):
    """Weighted skewness of x (N,) under weights W (B, N): (B,)."""
    w = W / W.sum(1, keepdims=True)
    d = x[None] - (w * x).sum(1, keepdims=True)
    return (w * d**3).sum(1) / ((w * d**2).sum(1)) ** 1.5


def stat_vec(x, W):
    """(B, 1 + 1 + 1 + Q) weighted mean, sd, skew, quantiles QS of x (N,) under weights W (B, N)."""
    w = W / W.sum(1, keepdims=True)
    mu = (w * x).sum(1)
    sd = np.sqrt((w * (x[None] - mu[:, None]) ** 2).sum(1))
    return np.column_stack([mu, sd, wskew(x, W), wquantile(x, W, QS)])


NAMES = ["mean", "sd", "skew"] + [f"q{q * 100:g}" for q in QS]


def model_stats(x, nblock=NBLOCK):
    """(nblock + 1, 3 + Q) statistics of model draws x (n,): row 0 all draws, rows 1.. each of nblock consecutive blocks."""
    n = len(x)
    parts = [x] + list(np.array_split(x, nblock))
    return np.stack([stat_vec(p, np.ones((1, len(p))))[0] for p in parts])


def run(case, n, B, out):
    c, net, zone_all = gc.load_network(case)
    m = gc.build_model(case, "skewt", c, zone_all)
    zn = list(m["zones"])
    meta, err, act, cell = nb.load_cell_errors(zn)
    Lz = np.bincount(m["zone"], m["load"], minlength=m["Z"])
    tgt = nb.scale_to_case(err, cell, Lz)  # (N, Z) MW, raw ISO forecast errors
    N = len(meta)
    days = pd.factorize(meta.day)[0]
    D = days.max() + 1
    yr = pd.Series(meta.year.to_numpy()).groupby(days).first().to_numpy()
    rng = np.random.default_rng(SEED)
    Wd = rng.multinomial(D, np.ones(D) / D, size=B)[:, days].astype(float)  # (B, N): day counts copied to its hours
    yv = np.unique(yr)
    cy = rng.multinomial(len(yv), np.ones(len(yv)) / len(yv), size=B)  # (B, Y) season-year counts
    Wy = cy[:, np.searchsorted(yv, meta.year.to_numpy())].astype(float)
    t0 = time.perf_counter()
    mod = nb.model_zone_sums(m, np.random.default_rng(SEED + 1), n)  # (n, Z) MW
    print(f"{case}: {N} data hours, {D} days, {len(yv)} season-years; {n} model draws in {time.perf_counter() - t0:.0f} s", flush=True)
    series = {z: (tgt[:, i], mod[:, i]) for i, z in enumerate(zn)}
    series["TOTAL"] = (tgt.sum(1), mod.sum(1))
    if case == "ny":
        i, j = zn.index("NYC"), zn.index("LONGIL")
        series["DOWNSTATE"] = (tgt[:, i] + tgt[:, j], mod[:, i] + mod[:, j])
    rows = []
    for z, (xd, xm) in series.items():
        pt = stat_vec(xd, np.ones((1, N)))[0]
        sd_ = stat_vec(xd, Wd).std(0, ddof=1)
        sy_ = stat_vec(xd, Wy).std(0, ddof=1)
        ms = model_stats(xm)
        sm_ = ms[1:].std(0, ddof=1) / np.sqrt(NBLOCK)
        for k, nm in enumerate(NAMES):
            rows.append(dict(case=case, zone=z, stat=nm, data=pt[k], se_day=sd_[k], se_year=sy_[k], model=ms[0, k], se_model=sm_[k],
                             data_mean=pt[0], data_sd=pt[1], n_data=N, n_days=D, n_model=n))
    df = pd.DataFrame(rows)
    q = df.stat.str.startswith("q")
    df["data_z"] = np.where(q, (df.data - df.data_mean) / df.data_sd, np.nan)  # percentile in data-sd units
    df["model_z"] = np.where(q, (df.model - df.data_mean) / df.data_sd, np.nan)
    df["diff"] = df.model - df.data
    df["diff_se"] = df["diff"] / df.se_day  # discrepancy in data (day-bootstrap) se
    out.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out / "stats.parquet", index=False)
    return df


def table(df):
    """Markdown text of stats of one case: skew and percentiles, data vs model, se, discrepancy in se and in sd units."""
    L = ["| zone | stat | data | se (day) | model | model - data | in data se | data z | model z |", "|---|---|---|---|---|---|---|---|---|"]
    for r in df[df.stat.isin(["sd", "skew", "q0.1", "q1", "q99", "q99.9"])].itertuples():
        z = "" if np.isnan(r.data_z) else f"{r.data_z:.2f} | {r.model_z:.2f}"
        L.append(f"| {r.zone} | {r.stat} | {r.data:.4g} | {r.se_day:.2g} | {r.model:.4g} | {r.diff:.3g} | {r.diff_se:.1f} | " + (z or " | ") + " |")
    return L


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="ny")
    ap.add_argument("--n", type=int, default=1_000_000)
    ap.add_argument("--B", type=int, default=1000)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    case = "texas2k" if a.case == "tx" else a.case
    out = nb.ROOT / "results" / "fit_tail_check" / case if a.out is None else nb.Path(a.out)
    df = run(case, a.n, a.B, out)
    nm = df[df.stat.str.startswith("q") | (df.stat == "skew")]
    (out / f"summary_{case}.md").write_text("\n".join(table(df)) + "\n")
    print(df[df.zone.isin(["DOWNSTATE", "TOTAL"]) & df.stat.isin(["skew", "q1", "q99", "q99.9"])][["zone", "stat", "data", "se_day", "model", "se_model"]].to_string())
