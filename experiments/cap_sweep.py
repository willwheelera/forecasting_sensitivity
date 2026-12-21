"""Cap sweep: nested-sampling statistics of E[min(lambda, c)] at the first test bus for a sweep of price caps c, recomputed from the saved
per-sample inner results (inner.parquet of a stratified inner-IS run, --save-inner) with no OPF solves.
    uv run python experiments/cap_sweep.py --case ny|texas2k [--tag strata_A_ml_inner_tracker] [--caps 33,35,...] [--nboot 1000]
Per cap: plug-in Q0 (theta0 plain samples) +- se, nested mean +- se, sigma_dist +- se (stratified bootstrap, inner noise removed), mean - Q0 +- se,
n* = sd1^2 / sigma_dist^2 (sd1 = single-sample sd of min(lambda, c) at theta0, as figures/paper_outline_drafts.nstar_table), P(lambda >= c) at theta0.
Writes results/cap_sweep/<case>_<tag>/{cap_sweep.parquet, summary.md}. Units: $/MWh."""
import argparse
import re

import numpy as np
import pandas as pd

from experiments import grid_cases as gc
from experiments import nested as nst
from experiments import outer_strata as es

CAPS = {"ny": [33, 34, 35, 40, 45, 50, 60, 75, 100, 150, 200, 250, 500, 1000, 2000],
        "texas2k": [150, 200, 225, 250, 275, 300, 350, 400, 500, 750, 1000, 1500, 2000, 3000, 5000]}
VOLL = {"ny": 2000.0, "texas2k": 5000.0}


def load_run(case, tag, bus=None):
    """Saved run: dict with groups (list of (draws (g,), lmp (g, N), W (g, N), strat (N,)), one per inner sample count N), th0 (n,) raw theta0 lmp,
    meta (per-draw DataFrame: draw, R nominal inner size, stratum), W (K,) equal stratum probabilities, seed (from summary.md).
    bus: price bus id; None = the first price bus (column lmp of inner.parquet), else column lmp_<bus> of inner_buses.parquet (experiments.inner_buses;
    theta0 samples from samples.parquet, which holds every price bus)."""
    d = gc.ROOT / "results" / f"{case}_nested" / tag
    col = f"lmp_{bus}"
    inner = pd.read_parquet(d / "inner.parquet", columns=["variant", "draw", "sample", "lmp", "logw"])
    if bus is not None:  # the inner.parquet prices are the first bus; replace them by bus's, same (draw, sample) rows
        ib = pd.read_parquet(d / "inner_buses.parquet", columns=["draw", "sample", col])
        inner = inner[inner.variant == "all"].sort_values(["draw", "sample"])
        assert len(ib) == len(inner) and (ib.draw.to_numpy() == inner.draw.to_numpy()).all(), "inner_buses.parquet does not cover every draw of inner.parquet"
        inner = inner.assign(lmp=ib[col].to_numpy())
    th0 = inner[inner.variant == "theta0"].sort_values("sample").lmp.to_numpy(float)
    if bus is not None:  # the theta0 rows of inner.parquet hold the first bus only
        th0 = pd.read_parquet(d / "samples.parquet", columns=["sample", col]).sort_values("sample")[col].to_numpy(float)
    inner = inner[inner.variant == "all"].sort_values(["draw", "sample"])
    nest = pd.read_parquet(d / "nested.parquet")
    nest = nest[(nest.variant == "all") & (nest.q == nest.q.iloc[0])].sort_values("draw")
    frac = nest[[c for c in nest.columns if c.startswith("frac_")]].to_numpy()  # (B, 1 + n_bus) stratum shares of the N inner samples
    N = np.bincount(inner.draw.to_numpy())[nest.draw.to_numpy()]
    counts = np.rint(frac * N[:, None]).astype(int)  # fixed counts per draw: base, then each bus's group, in sample order
    assert (counts.sum(1) == N).all() and (N == nest.n_inner.to_numpy()).all()
    lmp, lw = inner.lmp.to_numpy(float), inner.logw.to_numpy(float)
    off = np.concatenate([[0], np.cumsum(N)])
    groups = []
    for n_ in np.unique(N):
        sel = np.flatnonzero(N == n_)
        assert (counts[sel] == counts[sel[0]]).all()
        rows = off[sel][:, None] + np.arange(n_)
        groups.append((nest.draw.to_numpy()[sel], lmp[rows], np.exp(lw[rows]), np.repeat(np.arange(counts.shape[1]), counts[sel[0]])))
    seed = int(re.search(r"seed (\d+) \(np.random.default_rng\)", (d / "summary.md").read_text()).group(1))
    K = nest.stratum.nunique()
    return dict(groups=groups, th0=th0, meta=nest[["draw", "R", "stratum"]], W=np.full(K, 1 / K), seed=seed)


def per_draw_table(groups, meta, c, ref):
    """Per-draw table (columns q, draw, Qbar, s2, R, stratum) of E[min(lambda, c)] from the inner IS samples: groups as load_run, ref the
    centring constant (the theta0 value of the statistic, as the run's ref = Q0), estimator nested.is_mean_var with R the nominal inner size."""
    parts = []
    for draws, lmp, W, strat in groups:
        R = meta.set_index("draw").R.loc[draws].to_numpy()
        qb, s2 = nst.is_mean_var(np.minimum(lmp, c)[..., None], W, ref, R[:, None], strat)
        parts.append(pd.DataFrame(dict(q=f"E[min(lam, {c:g})]", draw=draws, Qbar=qb[:, 0], s2=s2[:, 0], R=R)))
    out = pd.concat(parts).sort_values("draw", ignore_index=True)
    return out.merge(meta[["draw", "stratum"]], on="draw")


def cap_row(run, c, nboot=1000):
    """Statistics at cap c ($/MWh) from load_run's dict: Q0 (+ se) from the theta0 samples, nested mean, sigma_dist (es.nested_strata_table, stratified
    bootstrap seed [seed, 33], W_h / n_h, inner noise net), mean - Q0 with se hypot (independent runs), n* (+ se = 2 n* se_sigma / sigma), P0 = P(lambda >= c)."""
    x = np.minimum(run["th0"], c)
    q0, q0se, sd1 = x.mean(), x.std(ddof=1) / np.sqrt(len(x)), x.std(ddof=1)
    t = es.nested_strata_table(per_draw_table(run["groups"], run["meta"], c, q0), run["W"], np.random.default_rng([run["seed"], 33]), nboot).iloc[0]
    ns = sd1**2 / t.sigma_dist**2
    return dict(cap=float(c), Q0=q0, Q0_se=q0se, mean=t["mean"], mean_se=t.mean_se, sd=t.sigma_dist, sd_se=t.sigma_dist_se,
                diff=t["mean"] - q0, diff_se=np.hypot(t.mean_se, q0se), sd1=sd1, nstar=ns, nstar_se=2 * ns * t.sigma_dist_se / t.sigma_dist,
                P0=float((run["th0"] >= c).mean()), draws=int(t.draws))


def sweep(run, caps, nboot=1000):
    """DataFrame, one row per cap (cap_row), caps in the order given."""
    return pd.DataFrame([cap_row(run, c, nboot) for c in caps])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True, choices=list(CAPS))
    ap.add_argument("--tag", default="strata_A_ml_inner_tracker")
    ap.add_argument("--caps", default=None, help="comma-separated caps, $/MWh")
    ap.add_argument("--bus", type=int, default=None, help="price bus (default: first; others need experiments.inner_buses output); output dir gets suffix _bus<id>")
    ap.add_argument("--nboot", type=int, default=1000)
    a = ap.parse_args()
    caps = [float(v) for v in a.caps.split(",")] if a.caps else CAPS[a.case]
    run = load_run(a.case, a.tag, a.bus)
    df = sweep(run, caps, a.nboot)
    out = gc.ROOT / "results" / "cap_sweep" / f"{a.case}_{a.tag}{f'_bus{a.bus}' if a.bus else ''}"
    out.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out / "cap_sweep.parquet")
    f = lambda v, s: f"{v:.4g} ± {s:.2g}"  # noqa: E731
    L = [f"# Cap sweep, {a.case} {a.tag}", "",
         f"E[min(lambda, c)] at the first test bus, $/MWh, from inner.parquet of results/{a.case}_nested/{a.tag} (no OPF solves): {len(run['th0'])} theta0 plain samples, "
         f"{df.draws.iloc[0]} stratified outer draws (equal-probability strata, weights W_h / n_h), inner IS estimator nested.is_mean_var centred at the capped Q0. "
         f"Bootstrap within strata, {a.nboot} resamples, seed [{run['seed']}, 33] (stream restarted for each cap). sigma_dist is net of inner noise. "
         "n* = sd1^2 / sigma_dist^2, sd1 the single-sample sd of min(lambda, c) at theta0, se = 2 n* se(sigma_dist) / sigma_dist. P0 = P(lambda >= c) at theta0. "
         "Mean - Q0: se is the hypot of the two (independent runs).", "",
         "| c | Q0 ± se | nested mean ± se | sigma_dist ± se | mean - Q0 ± se | n* ± se | P0 |", "|---|---|---|---|---|---|---|"]
    for r in df.itertuples():
        L.append(f"| {r.cap:g} | {f(r.Q0, r.Q0_se)} | {f(r.mean, r.mean_se)} | {f(r.sd, r.sd_se)} | {f(r.diff, r.diff_se)} | {r.nstar:.3g} ± {r.nstar_se:.2g} | {r.P0:.4f} |")
    (out / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L[-len(df) - 2:]))


if __name__ == "__main__":
    main()
