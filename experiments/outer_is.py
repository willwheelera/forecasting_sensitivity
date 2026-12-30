"""Importance sampling of the OUTER (parameter) draws of the NY nested estimator, battery payoff V at bus 1486, against plain outer
sampling at an equal solve budget.
V_d = R(c0) ($/day per MWh) of the threshold strategy (battery_threshold.revenue_curve, N = 4 hours, base 32 $/MWh, c0 the theta0
best threshold) on the R inner samples of draw d. Draws theta_d = zone_theta(latent z_d), z_d in R^D (D = 45: Z = 11 zones x bias,
spread, tail, skew, plus rho; nug is uniform and stays at its prior). NY has no rejection step: clip_shape is part of the map, so the
weight is N(z; 0, I) / q(z), self-normalized (lmpsens.outer_is).
Step 1 refits the direction of high V (log(V - 31.9) and V itself, with and without the floor draws V < 32.01, both runs pooled) and
maps it to a unit vector u in latent space (finite-difference gradient of the five zone-mean parameters in z). Step 2: proposals,
(a) 0.5 N(0, I) + 0.5 N(delta u, I + (kappa^2 - 1) u u^T), (b) N(0, kappa^2 I). Step 3: toy validation (exact lognormal V). Step 4: the
OPF runs.
    uv run python experiments/outer_is.py [--small] [--workers 4]
Writes results/ny_nested/outer_is/{summary.md, draws.parquet}. Seeds: SEED = 20263000; latent draws default_rng([SEED, 11, m]),
nug / inner noise [SEED, 10, m] / [SEED, 12, m] (draw i: [SEED, 12, m, i]), inner bootstrap [SEED, 13, m]; m = 0 plain, 1 mixture,
2 inflated; direction bootstrap [SEED, 14]."""
import argparse
import pathlib
import shutil
import time

import numpy as np
import pandas as pd

from experiments import battery_threshold as bt
from experiments import grid_cases as gc
from experiments import outer_direction as od
from lmpsens import outer_is as oi
from experiments import nested as nest
from lmpsens import opfpool as opool
from lmpsens import zone_theta as zth

ROOT = pathlib.Path(__file__).resolve().parents[1]
SEED = 20263000
METHODS = ("plain", "mixture", "inflated")
FLOOR = 32.01  # V below this is the floor (battery never sells above b = 32): excluded from the refit
LEVEL, QLEV = 60.0, 0.95
NAMES = ["E[V]", "sigma_dist", f"P(V>{LEVEL:g})", f"q{int(100 * QLEV)}(V)"]
GROUPS = ("bias", "spread", "tail", "skew", "rho", "nug")


def setup(case="ny"):
    """(m, rc, spec, c, net): model and reference changes of nested_main with the same corr_pairs setting."""
    spec = gc.CASES[case]
    c, net, zone_all = gc.load_network(case)
    m, rc, _, _ = nest.band_setup(case, "skewt", c, zone_all)
    from experiments import cross_group_effect
    mr = cross_group_effect.measured_r(spec["dataset"])
    rc["corr_pairs"] = {}
    for pr, key in (("log_s|inv_nu", ("spread", "tail")), ("bias|inv_nu", ("bias", "tail"))):
        rc["corr_pairs"][key] = mr[pr][0]
    return m, rc, spec, c, net


def theta_params(th, m):
    """(n, 5) PARAMS (outer_direction) of the draws th (zone_theta): total bias MW, mean log s, mean 1/nu, mean g, Fisher z of rho."""
    first = np.array([np.flatnonzero(m["zone"] == k)[0] for k in range(m["Z"])])
    w = m["bias_scale"] * np.bincount(m["zone"], m["sd"], minlength=m["Z"])
    return np.column_stack([(th["b_zone"] - m["b_zone"]) @ w, th["log_s"].mean(1), (th["inv_nu"] - 1 / m["nu"][first]).mean(1),
                            (th["g"] - m["g"][first]).mean(1), th["dz"]])


def latent_gradient(m, rc, eps=0.5, seed=SEED):
    """(5, D) derivatives of the PARAMS wrt each latent normal (central difference of zone_theta at z = +/- eps e_k), and the R^2 of
    the linear map A z on 300 N(0, I) draws per parameter ((300, 5): 1 - residual / total variance; below 1 where clipping bites)."""
    D = zth.latent_dim(m, GROUPS)
    z = np.concatenate([eps * np.eye(D), -eps * np.eye(D)])
    P = theta_params(zth.zone_theta(np.random.default_rng([seed, 14, 0]), m, rc, GROUPS, 2 * D, latent=z), m)
    A = ((P[:D] - P[D:]) / (2 * eps)).T
    zr = np.random.default_rng([seed, 14, 1]).standard_normal((300, D))
    Pr = theta_params(zth.zone_theta(np.random.default_rng([seed, 14, 2]), m, rc, GROUPS, 300, latent=zr), m)
    P0 = theta_params(zth.zone_theta(np.random.default_rng([seed, 14, 3]), m, rc, GROUPS, 1, latent=np.zeros((1, D))), m)[0]
    r2 = 1 - ((Pr - P0 - zr @ A.T) ** 2).sum(0) / ((Pr - Pr.mean(0)) ** 2).sum(0)
    return A, r2


def direction_fits(runs, A, nboot=1000, seed=SEED):
    """Fits on the pooled draws of `runs` (od.load_run tables): rows for log(V - 31.9) and V, with / without the floor draws.
    Returns list of dicts (name, B, beta (5,) per pooled sd, intercept, se (5,), R2, u (D,) latent unit direction, cos (point,
    boot 5%, 95%) of the bootstrapped u with the point u)."""
    allx = pd.concat(runs, ignore_index=True)
    mu, sd = allx[od.PARAMS].mean().to_numpy(), allx[od.PARAMS].std(ddof=1).to_numpy()
    X, V = (allx[od.PARAMS].to_numpy() - mu) / sd, allx.V.to_numpy()
    rng = np.random.default_rng([seed, 14])

    def fit(X, V, log):
        if log:
            return od.fit(X, V)
        Aa = np.column_stack([np.ones(len(V)), X])
        b = np.linalg.lstsq(Aa, V, rcond=None)[0]
        return b, 1 - np.sum((V - Aa @ b) ** 2) / np.sum((V - V.mean()) ** 2)

    def unit(b):
        g = A.T @ (b[1:] / sd)
        return g / np.linalg.norm(g)

    out = []
    for floor in (True, False):
        k = np.ones(len(V), bool) if floor else V >= FLOOR
        for log in (True, False):
            b, r2 = fit(X[k], V[k], log)
            ib = rng.integers(0, k.sum(), (nboot, k.sum()))
            bb = np.array([fit(X[k][i], V[k][i], log)[0] for i in ib])
            u = unit(b)
            cs = np.array([unit(x) @ u for x in bb])
            out.append(dict(name=("log" if log else "V") + (" all draws" if floor else " no floor"), B=int(k.sum()), beta=b[1:], icpt=b[0], se=bb.std(0, ddof=1)[1:],
                            r2=r2, u=u, cos=(float(np.mean(cs)), *np.quantile(cs, [0.05, 0.95]))))
    return out, sd


def u_weights(u, m):
    """Squared weight of u by group (bias, spread, tail, skew, rho; layout Z per group then rho) and the top zones."""
    Z = m["Z"]
    gw = {g: float((u[i * Z:(i + 1) * Z] ** 2).sum()) for i, g in enumerate(("bias", "spread", "tail", "skew"))}
    gw["rho"] = float(u[-1] ** 2)
    return gw


def choose_kappa(u, rng, n=100000, grid=np.round(np.arange(1.05, 1.55, 0.05), 2), ess_min=0.25, surrogate=None):
    """kappa of N(0, kappa^2 I): the largest grid value whose overall ESS/n (n draws) is at least ess_min. Rows: kappa, ESS/n,
    max weight share, surrogate tail-draw ratio q / p (surrogate: (slope along u, residual sd, level) of log(V - 31.9), the fitted V > level share)."""
    rows = []
    for k in grid:
        z, lq = oi.sample_inflated(rng, n, len(u), k)
        w = oi.norm_weights(oi.log_std_normal(z) - lq)
        tail = np.nan
        if surrogate is not None:
            s, rs, lv = surrogate
            import scipy.stats
            p = lambda kk: 1 - scipy.stats.norm.cdf((np.log(lv - 31.9) - 0) / np.hypot(s * kk, rs))  # noqa: E731
            tail = p(k) / p(1.0)
        rows.append((k, oi.ess_frac(w), float(w.max()), tail))
    rows = np.array(rows)
    ok = rows[:, 1] >= ess_min
    return float(rows[ok, 0].max()) if ok.any() else float(rows[0, 0]), rows


def toy_validation(u, rng, n=40000, c=0.7, level=36.0):
    """Weighted targets of toy V = 32 + exp(c u.z) (u.z ~ N(0, 1) under p) against the exact lognormal mean, variance, P(V > level),
    95% quantile, for both proposals. Returns list of (proposal, ess/n, est (4,), se (4,), exact (4,))."""
    import scipy.stats
    exact = np.array([32 + np.exp(c**2 / 2), (np.exp(c**2) - 1) * np.exp(c**2), 1 - scipy.stats.norm.cdf(np.log(level - 32) / c),
                      32 + np.exp(c * scipy.stats.norm.ppf(QLEV))])
    res = []
    for name, (z, lq) in (("mixture", oi.sample_mixture(rng, n, u, 1.0, 1.5)), ("inflated", oi.sample_inflated(rng, n, len(u), KAPPA_TOY))):
        logw = oi.log_std_normal(z) - lq
        v, se = 32 + np.exp(c * (z @ u)), np.zeros(n)
        est = oi.targets(v, se, oi.norm_weights(logw), level, QLEV)
        sdb = oi.boot_targets(v, se, logw, rng, 200, level, QLEV).std(0, ddof=1)
        res.append((name, oi.ess_frac(oi.norm_weights(logw)), est, sdb, exact))
    return res


KAPPA_TOY = 1.1


def run_method(pool, m, rc, ctx, z, mid, R, nb=200, on_part=None, label=None, shard_dir=None, resume=False):
    """V (n,) and its inner bootstrap se (n,) for latent draws z (n, D): zone_theta(latent=z) -> nested_inner (R samples per draw,
    draw i seed [SEED, 12, mid, i]); V = revenue_curve at c0, se from nb multinomial resamples of the R inner samples.
    V and se are reduced after each group of draws (the multinomial stream runs in draw order, so the values equal a single pass);
    on_part(V[:k], se[:k], P[:k], solves) is called after each group (partial saving), label prints one progress line per group.
    shard_dir, resume: per-group shards of nest.nested_inner; a resumed run replays the saved groups (V, se identical to an uninterrupted run)."""
    th = zth.zone_theta(np.random.default_rng([SEED, 10, mid]), m, rc, GROUPS, len(z), latent=z)
    P = theta_params(th, m)
    keep, one = [], np.ones(R)
    rng = np.random.default_rng([SEED, 13, mid])
    V, se = np.empty(len(z)), np.empty(len(z))
    state = dict(k=0, g=0)

    def reduce(got):
        for _, lmp_g, _, _ in keep[state["g"]:]:  # lmp_g (g, R) bus 1486, $/MWh
            for lmp in lmp_g:
                lmp = np.minimum(lmp, ctx.get("voll", np.inf))  # VOLL cap of the statistics (NY: bt.NY_VOLL)
                i = state["k"]
                cnt = rng.multinomial(R, np.full(R, 1 / R), size=nb).astype(float)
                V[i] = bt.revenue_curve(lmp, one, np.array([ctx["c0"]]))[0]
                se[i] = bt.revenue_curve(lmp, one, np.array([ctx["c0"]]), counts=cnt)[:, 0].std(ddof=1)
                state["k"] += 1
        state["g"] = len(keep)
        if on_part is not None:
            on_part(V[:state["k"]], se[:state["k"]], P[:state["k"]], got[2])

    _, _, solves = nest.nested_inner(pool, m, th, GROUPS, [SEED, 12, mid], R, ctx["thr"], m["loaded"], ctx["cols"], max(2 * ctx["workers"], 1), keep=keep,
                                   on_group=reduce, label=label, shard_dir=shard_dir, resume=resume)
    if state["k"] < len(z):  # groups replayed from shards never call on_group
        reduce((None, None, solves))
    keep.clear()
    return V, se, solves, P, int(th["rho_clip"].sum())


def boot_table(v, se, logw, rng, nboot):
    """(est (4,), se (4,)) of NAMES: E[V], sigma_dist = sqrt(max(sigma^2, 0)), P(V > LEVEL), QLEV quantile, with bootstrap se over draws."""
    f = lambda t: np.column_stack([t[:, 0], np.sqrt(np.maximum(t[:, 1], 0)), t[:, 2], t[:, 3]]) if t.ndim == 2 else np.array([t[0], np.sqrt(max(t[1], 0)), t[2], t[3]])  # noqa: E731
    est = f(oi.targets(v, se, oi.norm_weights(logw), LEVEL, QLEV))
    return est, f(oi.boot_targets(v, se, logw, rng, nboot, LEVEL, QLEV)).std(0, ddof=1)


def plain_capped(args):
    """Plain reference of main() with min(LMP, VOLL) in V (same seeds: z [SEED,11,0], theta [SEED,10,0], inner [SEED,12,0], bootstrap [SEED,13,0]; c0 of the
    stored runs); writes draws_plain_capped.parquet and plain_capped.md in outer_is/ (or outer_is_small/); draws.parquet is untouched."""
    out = ROOT / "results" / "ny_nested" / ("outer_is_small" if args.small else "outer_is")
    out.mkdir(parents=True, exist_ok=True)
    m, rc, spec, c, net = setup()
    D = zth.latent_dim(m, GROUPS)
    c0 = float(od.load_run("nested_all_T_corr3")[1])
    zp = np.random.default_rng([SEED, 11, 0]).standard_normal((args.nref, D))
    cols = np.array([int(np.flatnonzero(c.bus_ids == b)[0]) for b in spec["buses"]])
    mon, pilot = opool.start_solver(net, c.pd, m, "monitored", spec["seed"])
    pool = opool.make_pool(gc.pool_source("ny"), args.workers, pilot["lines"])
    ctx = dict(thr=np.array([40.0, 40.0]), cols=cols, workers=args.workers, c0=c0, voll=bt.NY_VOLL)
    t0 = time.perf_counter()
    try:
        def part(V, se, P, solves):
            pd.DataFrame(dict(draw=np.arange(len(V)), V=V, V_se=se)).to_parquet(out / "draws_plain_capped_partial.parquet", index=False)
            print(f"{len(V)} draws, {solves} solves, {time.perf_counter() - t0:.0f} s", flush=True)
        V, se, solves, P, nclip = run_method(pool, m, rc, ctx, zp, 0, args.R, on_part=part)
    finally:
        pool.terminate()
    pd.DataFrame(dict(draw=np.arange(len(V)), method="plain", logw=0.0, V=V, V_se=se, **{p_: P[:, j] for j, p_ in enumerate(od.PARAMS)})).to_parquet(
        out / "draws_plain_capped.parquet", index=False)
    est, sd = boot_table(V, se, np.zeros(len(V)), np.random.default_rng([SEED, 17]), args.nboot)
    L = [f"# Plain reference, capped at VOLL = {bt.NY_VOLL:g} $/MWh (statistics use min(LMP, VOLL); recomputed 2026-12-09)", "",
         f"{len(V)} plain draws, R = {args.R}, {solves} solves, {time.perf_counter() - t0:.0f} s, seeds as the plain run of outer_is.py (SEED {SEED}), c0 = {c0:.2f} $/MWh, bootstrap seed [{SEED}, 17].", "",
         "| " + " | ".join(NAMES) + " |", "|" + "---|" * 4, "| " + " | ".join(f"{e:.4g} +- {s:.2g}" for e, s in zip(est, sd)) + " |"]
    (out / "plain_capped.md").write_text("\n".join(L) + "\n")
    print("\n".join(L[-3:]))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--plain-capped", action="store_true", help="only the plain reference with the VOLL cap (writes plain_capped.md)")
    ap.add_argument("--small", action="store_true", help="40 / 20 / 20 draws at R = 50 (timing and memory), writes to outer_is_small")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--R", type=int, default=250)
    ap.add_argument("--nref", type=int, default=1000)
    ap.add_argument("--nmix", type=int, default=200)
    ap.add_argument("--ninf", type=int, default=200)
    ap.add_argument("--nboot", type=int, default=1000)
    ap.add_argument("--delta", type=float, default=1.0)
    ap.add_argument("--kappa-mix", type=float, default=1.5)
    ap.add_argument("--resume", action="store_true", help="step 4: reuse the methods finished (stages/) and the groups of draws done (shards/) by a killed run (same seed, sizes and proposals; the times of summary.md cover the part solved now)")
    args = ap.parse_args()
    if args.plain_capped:
        if args.small:
            args.nref, args.R, args.nboot = 40, 50, 200
        return plain_capped(args)
    if args.small:
        args.nref, args.nmix, args.ninf, args.R, args.nboot = 40, 20, 20, 50, 200
    t_all = time.perf_counter()
    out = ROOT / "results" / "ny_nested" / ("outer_is_small" if args.small else "outer_is")
    out.mkdir(parents=True, exist_ok=True)
    m, rc, spec, c, net = setup()
    D = zth.latent_dim(m, GROUPS)
    L = ["# Importance sampling of the outer draws (NY nested, battery payoff V at bus 1486)", "",
         f"V = R(c0), $/day per MWh (1 MWh, N = {bt.N_HOURS} hours, base {bt.BASE:g} $/MWh, c0 the theta0 best threshold). Latent dimension D = {D} "
         f"(11 zones x bias, spread, tail, skew, plus rho; nug uniform, left at its prior; NY has no rejection step, clip_shape is part of the map). "
         f"Seeds: SEED = {SEED} (see experiments/outer_is.py docstring).", ""]

    # step 1: direction
    runs, c0s = zip(*[od.load_run(t) for t in ("nested_all_T_corr3", "nested_all_T_corr3_s2")])
    assert np.isclose(c0s[0], c0s[1])
    c0 = float(c0s[0])
    # replication check: the default path of zone_theta on the original seed gives the stored parameters of run 1
    th_chk = zth.zone_theta(np.random.default_rng([spec["seed"], 11, nest.VARIANT_IDS.index("all")]), m, rc, GROUPS, len(runs[0]))
    dev = np.abs(theta_params(th_chk, m) - runs[0][od.PARAMS].to_numpy()).max()
    L += [f"Replication check: zone_theta default path (seed [{spec['seed']}, 11, 4]) vs the stored parameters of nested_all_T_corr3: max |difference| {dev:.2g}.", ""]
    A, r2lin = latent_gradient(m, rc)
    fits, sdp = direction_fits(list(runs), A, args.nboot)
    L += ["## Step 1: direction of high V", "",
          f"Pooled draws of nested_all_T_corr3 and nested_all_T_corr3_s2 ({sum(len(r) for r in runs)} draws; floor draws V < {FLOOR}: "
          f"{int(sum((r.V < FLOOR).sum() for r in runs))}). Coefficients per pooled sd of the parameter (total bias MW, mean log s, mean 1/nu, mean g, Fisher z of rho; "
          f"zone means of the changes from theta0); se bootstrap over draws ({args.nboot}). The log fits use log(V - {od.OFFSET}); the V fits are in $/day per MWh. "
          f"cos: cosine of the bootstrapped latent direction u with the point u (mean, 5-95%). Linear map z -> parameters, R^2 on 300 draws: "
          + ", ".join(f"{n} {r:.3f}" for n, r in zip(od.LABELS, r2lin)) + ".", "",
          "| fit | B | R^2 | " + " | ".join(od.LABELS) + " | cos |", "|---|---|---|" + "---|" * 5 + "---|"]
    for f in fits:
        L.append(f"| {f['name']} | {f['B']} | {f['r2']:.2f} | " + " | ".join(f"{b:.3f} +- {s:.3f}" for b, s in zip(f["beta"], f["se"]))
                 + f" | {f['cos'][0]:.2f} ({f['cos'][1]:.2f} to {f['cos'][2]:.2f}) |")
    u = fits[2]["u"]  # log fit without the floor draws
    cosm = np.array([[a["u"] @ b["u"] for b in fits] for a in fits])
    L += ["", "Cosine between the latent directions of the four fits (log all, V all, log no floor, V no floor): " + "; ".join(" ".join(f"{x:.2f}" for x in r) for r in cosm) + ".", "",
          "Proposal direction u = log fit without the floor draws, g = sum_j (beta_j / sd_j) dparam_j / dz, u = g / |g|. Squared weight of u by group: "
          + ", ".join(f"{g} {w:.2f}" for g, w in u_weights(u, m).items()) + ". Largest |u| components: "
          + ", ".join(f"{n} z{i % m['Z']} {u[i]:+.2f}" for i, n in [(j, ("bias", "spread", "tail", "skew")[j // m['Z']] if j < 4 * m["Z"] else "rho") for j in np.argsort(-np.abs(u))[:6]]) + ".", ""]
    print("\n".join(L[-12:]), flush=True)

    # step 2: proposals
    rng = np.random.default_rng([SEED, 15])
    nf = fits[2]
    Xs = None
    allv = pd.concat(runs, ignore_index=True)
    k_ = allv.V.to_numpy() >= FLOOR
    Xn = ((allv[od.PARAMS].to_numpy() - allv[od.PARAMS].mean().to_numpy()) / sdp)[k_]
    resid = np.log(allv.V.to_numpy()[k_] - od.OFFSET) - nf["icpt"] - Xn @ nf["beta"]
    slope = float(np.linalg.norm(A.T @ (nf["beta"] / sdp)))  # d log(V - offset) / d (u . z)
    kap, krows = choose_kappa(u, rng, surrogate=(slope, float(resid.std(ddof=6)), LEVEL))
    L += ["## Step 2: proposals", "",
          f"(a) mixture 0.5 N(0, I) + 0.5 N(delta u, I + (kappa^2 - 1) u u^T), delta = {args.delta:g}, kappa = {args.kappa_mix:g}. (b) N(0, kappa^2 I) in D = {D}: "
          f"E_q[w^2] = (kappa / sqrt(2 - 1 / kappa^2))^D, so ESS/n collapses quickly; kappa = largest of the grid with overall ESS/n >= 0.25 (100000 draws of z, no OPF). "
          f"Surrogate: log(V - {od.OFFSET}) = a + {slope:.3f} (u.z) + noise (sd {float(resid.std(ddof=6)):.3f}, floor draws excluded); its P(V > {LEVEL:g}) under q over p is the tail column.", "",
          "| kappa | ESS/n | max weight share | surrogate P(V>60) q / p |", "|---|---|---|---|"]
    L += [f"| {r[0]:.2f} | {r[1]:.3f} | {r[2]:.2g} | {r[3]:.2f} |" for r in krows] + ["", f"Chosen kappa = {kap:g}.", ""]
    zm, lqm = oi.sample_mixture(np.random.default_rng([SEED, 11, 1]), args.nmix, u, args.delta, args.kappa_mix)
    zi, lqi = oi.sample_inflated(np.random.default_rng([SEED, 11, 2]), args.ninf, D, kap)
    zp = np.random.default_rng([SEED, 11, 0]).standard_normal((args.nref, D))
    lw = {"plain": np.zeros(args.nref), "mixture": oi.log_std_normal(zm) - lqm, "inflated": oi.log_std_normal(zi) - lqi}
    zz = {"plain": zp, "mixture": zm, "inflated": zi}
    wn = {k: oi.norm_weights(v) for k, v in lw.items()}
    pre = {k: (oi.ess_frac(wn[k]), float(wn[k].max())) for k in METHODS}
    L += ["At the drawn z (before any OPF): " + "; ".join(f"{k} ESS/n {pre[k][0]:.3f}, max weight share {pre[k][1]:.3f}" for k in METHODS[1:]) + ". "
          f"The mixture's density at the plain draws: share of the {args.nref} plain draws with u.z > 1: {float((zp @ u > 1).mean()):.3f} vs mixture draws {float((zm @ u > 1).mean()):.3f}, "
          f"inflated {float((zi @ u > 1).mean()):.3f}.", ""]

    # step 3: toy
    global KAPPA_TOY
    KAPPA_TOY = kap
    L += ["## Step 3: toy validation (no OPF)", "",
          f"V = 32 + exp(0.7 u.z) with the real u and D = {D} (u.z ~ N(0,1) under p), 40000 draws per proposal, bootstrap se (200). Exact: lognormal mean, variance, "
          f"P(V > 36), 95% quantile; sigma_dist here is the variance (inner se = 0). The weights are self-normalized, so a rejection region (zero weight) is covered; "
          f"tests/test_outer_is.py checks a truncated nominal.", "",
          "| proposal | ESS/n | target | estimate | se | exact | z |", "|---|---|---|---|---|---|---|"]
    for name, ess, est, sdb, ex in toy_validation(u, np.random.default_rng([SEED, 16])):
        for j, nm in enumerate(["E[V]", "var(V)", "P(V>36)", "q95(V)"]):
            L.append(f"| {name} | {ess:.3f} | {nm} | {est[j]:.4g} | {sdb[j]:.2g} | {ex[j]:.4g} | {(est[j] - ex[j]) / sdb[j]:+.1f} |")
    L.append("")
    print("\n".join(L[-14:]), flush=True)

    # step 4: OPF runs
    cols = np.array([int(np.flatnonzero(c.bus_ids == b)[0]) for b in spec["buses"]])
    mon, pilot = opool.start_solver(net, c.pd, m, "monitored", spec["seed"])
    pool = opool.make_pool(gc.pool_source("ny"), args.workers, pilot["lines"])
    ctx = dict(thr=np.array([40.0, 40.0]), cols=cols, workers=args.workers, c0=c0)
    T, res, rows, solves = {}, {}, [], {}
    import hashlib
    stage_dir = out / "stages"  # one npz per finished method; groups of draws within a method are in out/shards/<method>
    gc.check_resume_meta(stage_dir, dict(seed=SEED, R=args.R, nref=args.nref, nmix=args.nmix, ninf=args.ninf, delta=args.delta, kappa_mix=args.kappa_mix,
                                         kappa=float(kap), c0=c0, small=args.small, z={k: hashlib.md5(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in zz.items()}),
                         args.resume)
    try:
        for mid, name in enumerate(METHODS):
            t0 = time.perf_counter()
            if args.resume and (stage_dir / f"{name}.npz").exists():
                with np.load(stage_dir / f"{name}.npz") as f_:
                    V, se, P, solves[name], nclip, T[name] = f_["V"], f_["se"], f_["P"], int(f_["solves"]), int(f_["nclip"]), float(f_["T"])
                print(f"{name}: {len(V)} draws loaded from stages/", flush=True)
            else:
                V, se, solves[name], P, nclip = run_method(pool, m, rc, ctx, zz[name], mid, args.R, label=name,
                                                           shard_dir=out / "shards" / name, resume=args.resume)
                T[name] = time.perf_counter() - t0
                np.savez(stage_dir / f"{name}.tmp.npz", V=V, se=se, P=P, solves=solves[name], nclip=nclip, T=T[name])
                (stage_dir / f"{name}.tmp.npz").replace(stage_dir / f"{name}.npz")
            res[name] = (V, se, nclip)
            rows.append(pd.DataFrame(dict(draw=np.arange(len(V)), method=name, logw=lw[name], logq=lw[name] * 0, V=V, V_se=se, u_proj=zz[name] @ u,
                                          **{p_: P[:, j] for j, p_ in enumerate(od.PARAMS)})))
            print(f"{name}: {len(V)} draws, {solves[name]} solves, {T[name]:.0f} s", flush=True)
    finally:
        pool.terminate()
    pd.concat(rows, ignore_index=True).to_parquet(out / "draws.parquet", index=False)
    shutil.rmtree(stage_dir, ignore_errors=True)  # complete: the stages and shards were for --resume
    shutil.rmtree(out / "shards", ignore_errors=True)

    # targets
    n2 = args.nmix  # equal budget: the first n2 plain draws
    rb = np.random.default_rng([SEED, 17])
    tab = {}
    V, se, _ = res["plain"]
    tab["plain (all)"] = boot_table(V, se, lw["plain"], rb, args.nboot)
    tab[f"plain (first {n2})"] = boot_table(V[:n2], se[:n2], lw["plain"][:n2], rb, args.nboot)
    tab["plain (rest)"] = boot_table(V[n2:], se[n2:], lw["plain"][n2:], rb, args.nboot)
    for k in METHODS[1:]:
        tab[k] = boot_table(res[k][0], res[k][1], lw[k], rb, args.nboot)
    ref, ref_se = tab["plain (all)"]
    rest, rest_se = tab["plain (rest)"]
    ex = np.array([[np.nan] * 4])
    L += ["## Step 4: OPF runs", "",
          f"R = {args.R} inner samples per draw, one OPF solve per sample; {args.nref} plain, {args.nmix} mixture, {args.ninf} inflated draws "
          f"(c0 = {c0:.2f} $/MWh). V in $/day per MWh; sigma_dist = sqrt(weighted var(V) - weighted mean of V_se^2) (V_se: bootstrap over the inner samples, 200). "
          f"se: weighted bootstrap over draws ({args.nboot}, self-normalized within each resample). z = (estimate - reference) / sqrt(se^2 + se_ref^2); the reference is "
          f"the {args.nref}-draw plain run; for plain (first {n2}), which is a subset of it, the reference is the other {args.nref - n2} plain draws, so z is independent.", "",
          "| method | draws | solves | " + " | ".join(NAMES) + " |", "|---|---|---|" + "---|" * 4]
    for k, (e, s) in tab.items():
        refk, refs = (rest, rest_se) if k == f"plain (first {n2})" else (ref, ref_se)
        zs = [f" (z {(e[j] - refk[j]) / np.hypot(s[j], refs[j]):+.1f})" if k in (f"plain (first {n2})", *METHODS[1:]) else "" for j in range(4)]
        nd = {"plain (all)": args.nref, f"plain (first {n2})": n2, "plain (rest)": args.nref - n2, "mixture": args.nmix, "inflated": args.ninf}[k]
        sv = {"plain (all)": solves["plain"], f"plain (first {n2})": n2 * args.R, "plain (rest)": (args.nref - n2) * args.R, "mixture": solves["mixture"], "inflated": solves["inflated"]}[k]
        L.append(f"| {k} | {nd} | {sv} | " + " | ".join(f"{e[j]:.4g} +- {s[j]:.2g}{zs[j]}" for j in range(4)) + " |")
    p200 = tab[f"plain (first {n2})"][1]
    L += ["", "Variance ratio (se of plain first %d / se)^2, equal solves: " % n2 + "; ".join(
        f"{k} " + ", ".join(f"{n} {(p200[j] / tab[k][1][j]) ** 2:.2f}" for j, n in enumerate(NAMES)) for k in METHODS[1:]) + ".", "",
          "| method | ESS/n | max weight share | rho draws clipped | V > 60 draws | wall s |", "|---|---|---|---|---|---|"]
    for k in METHODS:
        w = wn[k]
        L.append(f"| {k} | {oi.ess_frac(w):.3f} | {w.max():.3f} | {res[k][2]} | {int((res[k][0] > LEVEL).sum())} | {T[k]:.0f} |")
    L += ["", f"Total wall time {time.perf_counter() - t_all:.0f} s, {sum(solves.values())} OPF solves, workers {args.workers}."]
    (out / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L[-22:]))


if __name__ == "__main__":
    main()
