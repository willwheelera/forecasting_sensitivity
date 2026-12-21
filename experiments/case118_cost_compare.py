"""Wall-clock cost of the 118-bus parameter-error interval: linear response (delta interval) against nested simulation.

Model as experiments/case118_span_sweep.py (`case118_nested.py --buses all`: Gaussian, base span, parameter model
cn.sweep_reference_changes(), values printed in summary.md), statistics E[lambda49] ($/MWh) and
P(lambda49 > 35). Each method gets a fresh region table (cn.setup) and a fresh Walk cache, is timed end to end
(sampling, region look-up, OPF solves, scores/variance, interval, bootstrap) serially on one thread, in the order
linear, nested at R = n* of each statistic.
  linear: N samples at theta0 -> B +- se (cn.group_band, noise-corrected).
  nested: B_draws = N / R draws theta_b ~ N(theta0, Sigma_theta), R samples each, sigma_I^2 = Var(Qbar) - mean(s2) / R
          (cn.nested_variance), se of sigma_I by bootstrap over draws; one run per R = n* of each statistic
          (n* read from results/case118_span_sweep/table.parquet at the base span).
Time to 5% relative se: se ~ 1/sqrt(N) at fixed R, so t_5% = wall * (rel_se / 0.05)^2.

Run:  uv run python experiments/case118_cost_compare.py [--n N] [--n-small N]
"""
import os
from lmpsens import nested as lnest

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import argparse
import time

import numpy as np
import pandas as pd

import experiments.case118_nested as cn
from experiments.case118_sampling import Walk

OUT = cn.ROOT / "results" / "case118_cost_compare"
QN = ("E[λ49]", "P(λ49>35)")
THRESH = 35.0  # $/MWh
CALL_SIZE = 10_000


def n_star():
    """{statistic: n*} rounded, from results/case118_span_sweep/table.parquet at the base span (case118_span_sweep.py)."""
    f = cn.ROOT / "results" / "case118_span_sweep" / "table.parquet"
    if not f.exists():
        raise FileNotFoundError(f"{f} missing: run experiments/case118_span_sweep.py first")
    t = pd.read_parquet(f)
    t = t[np.isclose(t.span_km, t.base_span_km)].set_index("q")
    rc = cn.sweep_reference_changes()
    want = [rc["delta"]["bias"], rc["delta"]["spread"], rc["r"]["spread"], rc["delta"]["rho"]]
    cols = ["delta_b", "delta_s", "r_s", "delta_z"]
    if not set(cols) <= set(t.columns) or not np.allclose(t[cols].iloc[0].to_numpy(float), want):
        raise ValueError(f"{f} was made with a different parameter model than cn.sweep_reference_changes() now gives; "
                         "rerun experiments/case118_span_sweep.py")
    if not set(QN) <= set(t.index):
        raise ValueError(f"{f}: no base-span rows for {QN}; rerun experiments/case118_span_sweep.py")
    return {q: int(round(t.nstar[q])) for q in QN}
SEED_LIN, SEED_THETA, SEED_X, SEED_BOOT = 20268100, 20268200, 20268300, 20268400


def stats49(l):
    """(n, 2) statistics [lambda49, 1{lambda49 > 35}] from LMPs l (n,) $/MWh."""
    return np.column_stack([l, (l > THRESH).astype(float)])


def setup_model():
    inp = cn.nyiso_inputs()
    rc = cn.sweep_reference_changes()
    m = cn.base_model(inp)
    return inp, rc, m


def run_linear(n, inp, rc, m):
    """Whole delta pipeline. Returns dict with wall, solves, per-statistic Q0, B, se_B."""
    t0 = time.perf_counter()
    case, table, _, _ = cn.setup()
    bidx = [int(np.flatnonzero(case.bus_ids == 49)[0])]
    sd, R0 = m["sd"], m["R"]
    k = len(sd)
    C0 = np.outer(sd, sd) * R0
    Sinv = np.linalg.inv(C0)
    x = np.random.default_rng(SEED_LIN).standard_normal((n, k)) @ np.linalg.cholesky(C0).T
    cache = Walk(table)
    lmp = np.vstack([cn.lookup(cache, table, x[lo:lo + CALL_SIZE], bidx, lo)[1] for lo in range(0, n, CALL_SIZE)])
    f = stats49(lmp[:, 0])
    Q0 = f.mean(0)
    fc = (f - Q0) * n / (n - 1)
    dvecs = cn.delta_vectors(m, rc)
    scorer = cn.make_scorer(m, x, Sinv)
    pool = cn.all_band(x, n, fc, m, rc, Sinv, dvecs, 4000, scorer)
    B2, se2 = pool["B2"], pool["se_B2"]
    B = np.sqrt(np.maximum(B2, 0))
    wall = time.perf_counter() - t0
    return dict(wall=wall, solves=len(cache.t_solve), Q0=Q0, est=B, se=se2 / (2 * B), n=n, R=0, B_draws=0)


def run_nested(n, R, inp, rc, m, n_boot=1000):
    """Whole nested pipeline at R samples per draw, n // R draws. est = sigma_I (noise-corrected), se by bootstrap."""
    t0 = time.perf_counter()
    case, table, _, _ = cn.setup()
    bidx = [int(np.flatnonzero(case.bus_ids == 49)[0])]
    sd = m["sd"]
    k = len(sd)
    Bn = n // R
    draws, rej = cn.draw_theta(np.random.default_rng(SEED_THETA + R), m, rc, cn.GROUPS, Bn)
    rng_x = np.random.default_rng(SEED_X + R)
    cache = Walk(table)
    Qbar, s2 = np.empty((Bn, 2)), np.empty((Bn, 2))
    per = max(1, CALL_SIZE // R)
    for lo in range(0, Bn, per):
        hi = min(lo + per, Bn)
        xs = []
        for b, s, Rm, _, _ in draws[lo:hi]:
            ss = s * sd
            xs.append(b * sd + rng_x.standard_normal((R, k)) @ np.linalg.cholesky(np.outer(ss, ss) * Rm).T)
        lmp = cn.lookup(cache, table, np.vstack(xs), bidx, lo * R)[1][:, 0]
        f = stats49(lmp).reshape(hi - lo, R, 2)
        Qbar[lo:hi], s2[lo:hi] = f.mean(1), f.var(1, ddof=1)
    v, _, sig, _ = lnest.nested_variance(Qbar, s2, R)
    brng = np.random.default_rng(SEED_BOOT + R)
    boot = np.array([lnest.nested_variance(Qbar[i], s2[i], R)[2] for i in (brng.integers(0, Bn, Bn) for _ in range(n_boot))])
    wall = time.perf_counter() - t0
    return dict(wall=wall, solves=len(cache.t_solve), Q0=Qbar.mean(0), est=sig, se=boot.std(0, ddof=1), n=Bn * R, R=R,
                B_draws=Bn, rejected=rej)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n", type=int, default=100_000, help="large N, rounded down to a multiple of lcm of the two n*")
    ap.add_argument("--n-small", type=int, default=10_000, help="small N, rounded likewise")
    ap.add_argument("--out", default=None, help="subfolder of results/case118_cost_compare (small runs)")
    args = ap.parse_args()
    N_STAR = n_star()
    R_E, R_P = N_STAR[QN[0]], N_STAR[QN[1]]
    N_UNIT = int(np.lcm(R_E, R_P))
    args.n, args.n_small = (max(N_UNIT, a // N_UNIT * N_UNIT) for a in (args.n, args.n_small))
    if args.n <= args.n_small:
        raise SystemExit(f"--n ({args.n}) must exceed --n-small ({args.n_small}) after rounding to multiples of {N_UNIT}")
    out = OUT / args.out if args.out else OUT
    out.mkdir(parents=True, exist_ok=True)
    inp, rc, m = setup_model()
    # discarded warm-up (imports, Gurobi, numpy, numba), same code paths
    run_linear(2000, inp, rc, m), run_nested(min(10 * N_UNIT, args.n_small), R_E, inp, rc, m, 10)
    methods = {"linear": lambda n: run_linear(n, inp, rc, m), f"nested R={R_E}": lambda n: run_nested(n, R_E, inp, rc, m),
               f"nested R={R_P}": lambda n: run_nested(n, R_P, inp, rc, m)}
    names = list(methods)
    runs, seq = {}, 0
    for pass_, n in enumerate((args.n_small, args.n)):  # method order reversed on the second pass
        for name in (names if pass_ == 0 else names[::-1]):
            seq += 1
            runs[(name, n)] = (seq, methods[name](n))
            print(f"{seq}: {name} N={n} {runs[(name, n)][1]['wall']:.1f} s", flush=True)
    rows = []
    for name in names:
        for qi, q in enumerate(QN):
            (o1, r1), (o2, r2) = runs[(name, args.n_small)], runs[(name, args.n)]
            b = (r2["wall"] - r1["wall"]) / (r2["n"] - r1["n"])
            a = r1["wall"] - b * r1["n"]
            rel = r2["se"][qi] / r2["est"][qi]
            row = dict(method=name, q=q, applies=(r2["R"] == 0 or N_STAR[q] == r2["R"]), N_small=r1["n"], N=r2["n"],
                       order_small=o1, order_large=o2, wall_small_s=r1["wall"], wall_s=r2["wall"], a_s=a, b_ms_per_1000=1e6 * b,
                       solves_small=r1["solves"], solves=r2["solves"], rejected=r2.get("rejected", 0), Q0=r2["Q0"][qi],
                       estimate=r2["est"][qi], se=r2["se"][qi], rel_se=rel, rel_se_small=r1["se"][qi] / r1["est"][qi],
                       seed_linear=SEED_LIN, seed_theta=SEED_THETA + r2["R"], seed_x=SEED_X + r2["R"], seed_boot=SEED_BOOT + r2["R"])
            for tg in (0.05, 0.01):
                nt = r2["n"] * (rel / tg) ** 2
                row[f"N_{int(tg * 100)}pct"] = nt
                row[f"t_{int(tg * 100)}pct_s"] = a + b * nt
            rows.append(row)
    tab = pd.DataFrame(rows)
    tab.to_parquet(out / "table.parquet", index=False)
    lines = ["# Cost of the 118-bus parameter-error interval: linear response against nested simulation", "",
             f"Each method run at N = {args.n_small:,} and N = {args.n:,} (the same N for every method; multiples of {N_UNIT} so R = {R_E} and {R_P} divide it), "
             "after one discarded warm-up, fresh region table and cache per run, serial single thread, method order reversed on the second pass "
             "(order column = run sequence). Wall time = a + b N fitted through the two runs (a: setup, region discovery, interval batches; b: per sample). "
             f"Model as `case118_span_sweep.py` (base span, {cn.sweep_model_text(rc)}). "
             "Interval = B (linear) or sigma_I (nested, noise-corrected, se by bootstrap over draws, 1000 resamples). "
             "N_target = N (rel se / target)^2 from the rel se at the large N (se ~ 1/sqrt(N) at fixed R); time = a + b N_target. Prices $/MWh. "
             f"Nested rows are at R = n* of the statistic ({R_E} for E, {R_P} for P, from case118_span_sweep); the other R is for reference.", "",
             "| method | statistic | order (small, large) | wall small / large (s) | a (s) | b (s per 1000) | OPF solves (large) | rejected theta | interval ± se | rel se (large) | N(5%) | t(5%) (s) | N(1%) | t(1%) (s) |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in tab.itertuples():
        star = "" if r.applies else " (not n*)"
        lines.append(f"| {r.method}{star} | {r.q} | {r.order_small}, {r.order_large} | {r.wall_small_s:.1f} / {r.wall_s:.1f} | {r.a_s:.2f} | "
                     f"{r.b_ms_per_1000 / 1000:.3f} | {r.solves} | {r.rejected} | {r.estimate:.4g} ± {r.se:.2g} | {r.rel_se:.3f} | "
                     f"{r.N_5pct:,.0f} | {r.t_5pct_s:.1f} | {r.N_1pct:,.0f} | {r.t_1pct_s:.1f} |")
    lines += ["", f"N_target outside [{args.n_small:,}, {args.n:,}] is an extrapolation of the fit and of se ~ 1/sqrt(N)."]
    lin = tab[tab.method == "linear"].set_index("q")
    lines += ["", "Ratio nested / linear time (nested at R = n*):", ""]
    for q in QN:
        ne = tab[(tab.q == q) & tab.applies & (tab.method != "linear")].iloc[0]
        lines.append(f"- {q}: 5%: {ne.t_5pct_s:.1f} / {lin.loc[q, 't_5pct_s']:.1f} = {ne.t_5pct_s / lin.loc[q, 't_5pct_s']:.1f}; "
                     f"1%: {ne.t_1pct_s:.1f} / {lin.loc[q, 't_1pct_s']:.1f} = {ne.t_1pct_s / lin.loc[q, 't_1pct_s']:.1f}")
    lines += ["", f"Seeds: linear {SEED_LIN}; nested theta {SEED_THETA} + R; nested x {SEED_X} + R; bootstrap {SEED_BOOT} + R."]
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
