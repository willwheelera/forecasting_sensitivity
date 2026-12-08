"""Is the parameter direction that drives high battery value V stable across independent sets of outer draws?
V_d = R_d(c0) ($/day per MWh, threshold strategy at the theta0 best c0, from battery/curves.parquet) on two nested runs with different
outer seeds (same settings); regression log(V - OFFSET) on the standardized per-draw parameter changes (total bias MW, mean
log s, mean 1/nu, mean g, mean Fisher z of rho; zone means over zones, from nested.parquet), fitted on each run alone and on both.
Reports coefficients with bootstrap se (resample draws, seeded), the cosine similarity of the two halves' coefficient vectors
(slopes without the intercept, parameters standardized with the pooled sd) and Spearman correlations of V with each parameter.
    uv run python experiments/outer_direction.py [--tags nested_all_T_corr3 nested_all_T_corr3_s2]
Writes results/ny_nested/outer_direction/summary.md."""
import argparse
import pathlib

import numpy as np
import pandas as pd
import scipy.stats

ROOT = pathlib.Path(__file__).resolve().parents[1]
SEED_BOOT = 20262100
OFFSET = 31.9  # $/day per MWh, below every V_d; log(V - OFFSET) is roughly linear in the parameters
PARAMS = ["dbias_total_mw", "dlog_s_zmean", "dinv_nu_zmean", "dg_zmean", "dzbar_rho"]
LABELS = ["total bias", "log s", "1/nu", "g", "rho"]


def load_run(tag, variant="all"):
    """(B, 1 + P) table: draw index, V (curves.parquet R at the theta0 best c) and the PARAMS of each draw of run `tag`."""
    d = ROOT / "results" / "ny_nested" / tag
    cur = pd.read_parquet(d / "battery" / "curves.parquet")
    t0 = cur[cur.draw == -1]
    c0 = t0.c.to_numpy()[np.argmax(t0.R.to_numpy())]
    V = cur[(cur.draw >= 0) & np.isclose(cur.c, c0)].set_index("draw").R
    n = pd.read_parquet(d / "nested.parquet")
    n = n[(n.variant == variant) & (n.q == n.q.iloc[0])].set_index("draw")[PARAMS]
    return n.assign(V=V).reset_index(), c0


def fit(X, V, offset=OFFSET):
    """OLS of log(V - offset) (B,) on X (B, P) (already standardized) with intercept; returns (P + 1,) coefficients, R^2."""
    y = np.log(V - offset)
    A = np.column_stack([np.ones(len(y)), X])
    beta = np.linalg.lstsq(A, y, rcond=None)[0]
    r2 = 1 - np.sum((y - A @ beta) ** 2) / np.sum((y - y.mean()) ** 2)
    return beta, r2


def cosine(a, b):
    return float(a @ b / np.linalg.norm(a) / np.linalg.norm(b))


def analyse(runs, nboot=1000, seed=SEED_BOOT):
    """runs: list of two tables (load_run). Standardize parameters with the pooled mean and sd. Returns dict of fits per set
    ('first', 'second', 'all'), bootstrap se of the coefficients, the cosine (point value, bootstrap se) and Spearman per set."""
    allx = pd.concat(runs, ignore_index=True)
    mu, sd = allx[PARAMS].mean(), allx[PARAMS].std(ddof=1)
    sets = {"first": runs[0], "second": runs[1], "all": allx}
    rng = np.random.default_rng(seed)
    out = {}
    for k, t in sets.items():
        X, V = ((t[PARAMS] - mu) / sd).to_numpy(), t.V.to_numpy()
        beta, r2 = fit(X, V)
        ib = rng.integers(0, len(t), (nboot, len(t)))
        bb = np.array([fit(X[i], V[i])[0] for i in ib])
        out[k] = dict(beta=beta, r2=r2, se=bb.std(0, ddof=1), B=len(t), min_V=V.min(),
                      rho=[scipy.stats.spearmanr(t[p], V)[0] for p in PARAMS])
    f = lambda t: fit(((t[PARAMS] - mu) / sd).to_numpy(), t.V.to_numpy())[0][1:]  # noqa: E731
    ib0, ib1 = (rng.integers(0, len(r), (nboot, len(r))) for r in runs)
    cb = np.array([cosine(f(runs[0].iloc[i]), f(runs[1].iloc[j])) for i, j in zip(ib0, ib1)])
    out["cos"] = (cosine(out["first"]["beta"][1:], out["second"]["beta"][1:]), cb.std(ddof=1), np.quantile(cb, [0.05, 0.95]))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tags", nargs=2, default=["nested_all_T_corr3", "nested_all_T_corr3_s2"])
    ap.add_argument("--nboot", type=int, default=1000)
    args = ap.parse_args()
    loaded = [load_run(t) for t in args.tags]
    assert np.isclose(loaded[0][1], loaded[1][1]), "the runs' curves must use the same theta0 and c0"
    res = analyse([r for r, _ in loaded], args.nboot)
    L = ["# Direction of high battery value across independent outer draws (NY, bus 1486)", "",
         f"Runs: first = {args.tags[0]}, second = {args.tags[1]} (same settings, different outer seed). V = R at c0 = {loaded[0][1]:.2f} $/MWh, "
         "$/day per MWh. Fit: log(V - %.1f) on parameters standardized with the pooled mean and sd of both runs (per-draw zone means of the changes "
         "from theta0: total bias MW, log s, 1/nu, g, Fisher z of rho); OLS with intercept. Coefficient: per pooled sd of the parameter. "
         "se: bootstrap over draws (%d resamples, seed %d)." % (OFFSET, args.nboot, SEED_BOOT), ""]
    L += ["| set | B | min V | R^2 | intercept | " + " | ".join(LABELS) + " |", "|---|---|---|---|---|" + "---|" * len(PARAMS)]
    for k in ("first", "second", "all"):
        r = res[k]
        L.append(f"| {k} | {r['B']} | {r['min_V']:.2f} | {r['r2']:.2f} | " + " | ".join(f"{b:.2f} +- {s:.2f}" for b, s in zip(r["beta"], r["se"])) + " |")
    c, cs, (lo, hi) = res["cos"]
    L += ["", f"Cosine similarity of the first and second fitted slope vectors: {c:.3f} (bootstrap se {cs:.3f}, 5-95% {lo:.3f} to {hi:.3f}, the resampled fits are noisier than the point fit; "
          "both halves resampled independently).", "", "Spearman correlation of V with each parameter:", "",
          "| set | " + " | ".join(LABELS) + " |", "|---|" + "---|" * len(PARAMS)]
    for k in ("first", "second", "all"):
        L.append(f"| {k} | " + " | ".join(f"{x:.2f}" for x in res[k]["rho"]) + " |")
    out = ROOT / "results" / "ny_nested" / "outer_direction"
    out.mkdir(exist_ok=True)
    (out / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
