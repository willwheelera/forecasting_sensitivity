"""Offline stage of the outer design study: strata / density reweighting on s = u.z (the fitted high-V direction; s ~ N(0, 1) under
the parameter distribution), evaluated by resampling the 1000 plain draws of results/ny_nested/outer_is/draws.parquet (no new
solves). Variance gain = var(plain, n draws) / var(design, n draws) of E[V], sigma_dist (sd), P(V > 60); uncertainty = sd over 100
bootstrap datasets of the 1000 plain draws (500 resamples each). Toy check: V = 32 + exp(0.7 s) against direct simulation.
    uv run python experiments/outer_strata.py [--stage2 | --prod [--K 4 --n 3100 --R 100 --tag K4_R100] [--summarize-only]]
--prod --R-strata 100,100,100,300 --tag IS_R300top: inner importance sampling (shedding-aimed mixture, alpha = --is-alpha) with R_h per stratum; also saves n_exc, n_shed, ess_frac, V_h1, V_h2.
Stage 2 and --prod save the per-draw table (draw, stratum, u_proj, V, V_se, PARAMS) after every group of draws to <name>_partial.parquet
(write_atomic) and rename it to the final file at the end; --prod orders the draws so that any prefix is stratified in proportion to
the allocation, so a killed run's partial file still gives per-stratum estimates (aggregate_partial). --prod: K equal-probability
strata, Neyman allocation on the sd(V) of the 1000 plain draws, SEED_PROD below, writes strata_<tag>.md / .parquet.
Seeds: default_rng([SEED, 20]) offline, [SEED, 21] toy, SEED = 20263000. Writes results/ny_nested/outer_is/strata.md."""
import argparse
import pathlib

import numpy as np
import pandas as pd
from scipy import stats

from lmpsens import outer_strata as os_

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "results/ny_nested/outer_is"
SEED = 20263000
FLOOR = 32.01
N = 200
NAMES = ["E[V]", "sigma_dist", "P(V>60)"]
# cut points as N(0,1) quantile levels (the cut in s is stats.norm.ppf(level))
STRATA = {f"2 strata @{a}": [a] for a in (0.2, 0.3, 0.4, 0.5)}
STRATA.update({f"3 strata @{a},{b}": [a, b] for a, b in ((0.15, 0.4), (0.2, 0.5), (0.25, 0.5), (0.3, 0.6), (0.3, 0.7))})
REWT = {f"reweight t=Phi^-1({p}) a={a}": (stats.norm.ppf(p), a) for p in (0.3, 0.4, 0.5) for a in (0.3, 0.5)}


def strata_table(s, v, cuts):
    """DataFrame of W, plain count, floor share, sd of V, sd of 1(V>60) per stratum."""
    cuts = stats.norm.ppf(cuts)
    h = os_.strata_of(s, cuts)
    W = os_.stratum_probs(cuts)
    return pd.DataFrame({"W": W, "n": [(h == j).sum() for j in range(len(W))], "floor": [(v[h == j] < FLOOR).mean() for j in range(len(W))],
                         "S_V": [v[h == j].std(ddof=1) for j in range(len(W))], "S_ind": [(v[h == j] > 60).std(ddof=1) for j in range(len(W))]})


def make_designs(s, v, cuts, n=N):
    """(design_V, design_ind): functions (rng, nres) -> (idx, w) with Neyman allocation on sd(V) and on sd(1(V > 60))."""
    h = os_.strata_of(s, stats.norm.ppf(cuts))
    W = os_.stratum_probs(stats.norm.ppf(cuts))
    t = strata_table(s, v, cuts)
    out = []
    for col in ("S_V", "S_ind"):
        nh = os_.neyman(W, t[col].values, n)
        out.append(lambda rng, nres, nh=nh: os_.stratified_resample(h, W, nh, nres, rng))
    return out, [os_.neyman(W, t[c].values, n) for c in ("S_V", "S_ind")]


def gains(s, v, se, rng, nres):
    """{design name: (3,) variance ratios} of every design on the draws (s, v, se)."""
    res = {}
    for name, cuts in STRATA.items():
        (dV, dI), _ = make_designs(s, v, cuts)
        a = os_.var_ratio(v, se, dV, N, nres, rng)
        b = os_.var_ratio(v, se, dI, N, nres, rng)
        res[name] = np.array([a[0], a[1], b[2]])
    for name, (t, a) in REWT.items():
        r = os_.reweight_ratio(s, t, a)
        res[name] = os_.var_ratio(v, se, lambda rng, nres: os_.reweighted_resample(r, N, nres, rng), N, nres, rng)
    return res


def toy_direct(cuts, nh, n_or_rt, rng, nrep, kind):
    """Direct simulation of a design on the toy V = 32 + exp(0.7 s): returns (nrep, 3) of E[V], sd of V (se = 0), P(V > 36)."""
    if kind == "strat":
        cuts = stats.norm.ppf(cuts)
        c = np.concatenate([[-np.inf], cuts, [np.inf]])
        F = stats.norm.cdf(c)
        W = np.diff(F)
        s = np.concatenate([stats.norm.ppf(F[j] + (F[j + 1] - F[j]) * rng.random((nrep, k))) for j, k in enumerate(nh)], 1)
        w = np.concatenate([np.full((nrep, k), W[j] / k) for j, k in enumerate(nh)], 1)
    else:
        t, a = n_or_rt
        pl = a * stats.norm.cdf(t) / (a * stats.norm.cdf(t) + 1 - stats.norm.cdf(t))
        u = rng.random((nrep, N))
        low = rng.random((nrep, N)) < pl
        s = np.where(low, stats.norm.ppf(u * stats.norm.cdf(t)), stats.norm.ppf(stats.norm.cdf(t) + u * (1 - stats.norm.cdf(t))))
        w = np.where(low, 1 / a, 1.0)
        w = w / w.sum(1, keepdims=True)
    v = 32 + np.exp(0.7 * s)
    return os_.design_targets(v.ravel()[: v.size], np.zeros(v.size), np.arange(v.size).reshape(v.shape), w, level=36.0)


def toy_check(rng, nres=4000):
    """Variance gains of the toy computed by resampling 1000 plain toy draws vs direct simulation; rows (design, via resampling, direct)."""
    s = rng.standard_normal(1000)
    v = 32 + np.exp(0.7 * s)
    se = np.zeros(1000)
    rows = []
    sd = lambda t: np.column_stack([t[:, 0], np.sqrt(np.maximum(t[:, 1], 0)), t[:, 2]]).var(0)
    ref = sd(toy_direct([], [N], None, rng, nres, "strat"))  # plain: one stratum
    for name, cuts_q, kind in (("2 strata @0.3", [0.3], "strat"), ("3 strata @0.25,0.5", [0.25, 0.5], "strat")):
        cuts = stats.norm.ppf(cuts_q)
        W = os_.stratum_probs(cuts)
        big = rng.standard_normal(400000)
        vb = 32 + np.exp(0.7 * big)
        hb = os_.strata_of(big, cuts)
        nh = os_.neyman(W, np.array([vb[hb == j].std() for j in range(len(W))]), N)
        h = os_.strata_of(s, cuts)
        d = lambda r, k: os_.stratified_resample(h, W, nh, k, r)
        est = os_.var_ratio(v, se, d, N, nres, rng, level=36.0)
        direct = ref / sd(toy_direct(np.array(cuts_q), nh, None, rng, nres, "strat"))
        rows.append((name, est, direct))
    t, a = stats.norm.ppf(0.4), 0.3
    r = os_.reweight_ratio(s, t, a)
    est = os_.var_ratio(v, se, lambda r_, k: os_.reweighted_resample(r, N, k, r_), N, nres, rng, level=36.0)
    rows.append(("reweight t=Phi^-1(0.4) a=0.3", est, ref / sd(toy_direct(None, None, (t, a), rng, nres, "rew"))))
    return rows


STRAT_CUTS = [0.3, 0.6]  # quantile levels; set to the best offline design for sigma_dist
STRAT_SEED_ID = 3


def interleave_order(h):
    """Permutation (n,) of rows with stratum labels h (n,) such that every prefix has stratum counts close to proportional to the totals
    (sort by (rank within stratum + 1/2) / n_h)."""
    nh = np.bincount(h)
    rank = np.empty(len(h))
    for j in range(len(nh)):
        rank[h == j] = np.arange(nh[j])
    return np.argsort((rank + 0.5) / nh[h], kind="stable")


def stratified_z(rng, u, cuts, nh, interleave=False):
    """Latent draws z (sum nh, D) and stratum labels (sum nh,): s = u.z ~ N(0,1) restricted to stratum j (inverse CDF),
    z = s u + (x - (x.u) u) with x ~ N(0, I) for the orthogonal part. u (D,) unit. interleave: rows in interleave_order (the draws
    are exchangeable within a stratum, so only the order of the OPF run changes); default is stratum by stratum."""
    F = stats.norm.cdf(np.concatenate([[-np.inf], stats.norm.ppf(cuts), [np.inf]]))
    h = np.repeat(np.arange(len(nh)), nh)
    s = stats.norm.ppf(F[h] + (F[h + 1] - F[h]) * rng.random(len(h)))
    x = rng.standard_normal((len(h), len(u)))
    z = s[:, None] * u + x - np.outer(x @ u, u)
    if interleave:
        o = interleave_order(h)
        return z[o], h[o]
    return z, h


def aggregate_partial(df, W, rng, nboot=200, **kw):
    """(est (4,), se (4,)) of E[V], sigma_dist, P(V > 60), q95 from a (partial) per-draw table with columns stratum, V, V_se: weights
    W_h / n_h with n_h the rows present, so any prefix of an interleaved run (or the full table) is a valid stratified estimate."""
    return boot_stratified(df.V.to_numpy(), df.V_se.to_numpy(), df.stratum.to_numpy(), W, rng, nboot, **kw)


IS_ALPHA = 0.2  # inner IS: weight of p_theta in the shedding-aimed mixture, setting "b" of inner_is_target
IS_COLS = ["V", "V_se", "n_exc", "n_shed", "ess_frac", "V_h1", "V_h2"]


def half_masks(strat):
    """(h1, h2) bool (N,): alternate rows within each stratum label of strat (N,), so each half keeps the fixed-count design (half the
    rows of every stratum, one more in h1 for an odd count)."""
    rank = np.zeros(len(strat), int)
    for s_ in np.unique(strat):  # strata (3), not samples
        rank[strat == s_] = np.arange((strat == s_).sum())
    return rank % 2 == 0, rank % 2 == 1


def is_draw_stats(lam, w, strat, c0):
    """dict of IS_COLS (floats) for one draw from lam (N,) $/MWh, weights w (N,) = p_theta / Q and strat (N,): V (inner_is_sizing.is_estimates,
    unnormalised p and E), V_se (delta method), n_exc (lam > c0), n_shed (lam > 1000), ess_frac, and V_h1, V_h2 from the two halves
    (half_masks) of the inner samples, for the 1/R Richardson correction."""
    from experiments import inner_is_sizing as iz
    r = iz.is_estimates(lam[None], w[None], strat, c0)
    out = {k: float(r[k][0]) for k in ("V", "V_se", "n_exc", "n_shed", "ess_frac")}
    for k, mk in zip(("V_h1", "V_h2"), half_masks(strat)):
        out[k] = float(iz.is_estimates(lam[None, mk], w[None, mk], strat[mk], c0)["V"][0])
    return out


def run_is(pool, m, rc, ctx, z, mid, Rh, h, props, alpha, on_part=None):
    """Inner-IS counterpart of outer_is.run_method: draws z (n, D) with stratum labels h (n,) and inner sizes Rh (n_strata,), draw i from the
    shared mixture (inner_is_target.target_x, alpha) with rng [SEED, 14, mid, i]. Returns table (DataFrame of IS_COLS), P (n, 5), solves,
    nclip. on_part(table[:k], P[:k], solves) is called after each group of draws (2 x workers)."""
    from experiments import grid_cases as gc
    from experiments import inner_is_target as tg
    from experiments import outer_is as eo
    th = gc.zone_theta(np.random.default_rng([SEED, 10, mid]), m, rc, eo.GROUPS, len(z), latent=z)
    P = eo.theta_params(th, m)
    rows, solves, g = [], 0, max(2 * ctx["workers"], 1)
    for R_ in np.unique(Rh):  # halves must keep every mixture component at an even count (equal halves, unbiased)
        n0 = int(round(alpha * R_))
        ns = int(round(tg.FSHED * (R_ - n0)))
        assert all(c_ % 2 == 0 for c_ in (n0, ns, R_ - n0 - ns)), f"R = {R_}: mixture counts {n0}, {ns}, {R_ - n0 - ns} must all be even"
    for lo in range(0, len(z), g):
        xs, ws, ss = zip(*[tg.target_x(m, th, i, np.random.default_rng([SEED, 14, mid, i]), int(Rh[h[i]]), props, alpha) for i in range(lo, min(lo + g, len(z)))])
        lam = gc.solve_lam(pool, m, ctx["cols"], np.concatenate(xs))[0][:, 0]
        for l_, w_, s_ in zip(np.split(lam, np.cumsum([len(x) for x in xs])[:-1]), ws, ss):
            rows.append(is_draw_stats(l_, w_, s_, ctx["c0"]))
        solves += len(lam)
        if on_part is not None:
            on_part(pd.DataFrame(rows), P[:len(rows)], solves)
    return pd.DataFrame(rows), P, solves, int(th["rho_clip"].sum())


def run_strata(args, cuts, nh, R, seed_id, path, interleave=False, check_s=None, Rs=None):
    """OPF run of the stratified design (stratum sizes nh, quantile cuts, R inner samples per draw, seed id seed_id for
    [SEED, 10/11/12/13/14, seed_id] (14: inner IS draws, run_is)). After every group of draws the per-draw table (draw, stratum, u_proj, V, V_se, PARAMS) goes to
    path with suffix _partial.parquet via grid_cases.write_atomic and a progress line is printed; at the end the partial file is renamed to
    path. Rs (n_strata,): inner IS (args.is_alpha, run_is) with inner size Rs[h] per draw instead of R plain samples; the table then also has IS_COLS. check_s (1000,): stored u_proj of the plain draws that u must reproduce. Returns dict(table, solves, wall, u, c0, eo, h, z)."""
    import time
    from experiments import grid_cases as gc
    from experiments import outer_direction as od
    from experiments import outer_is as eo
    m, rc, spec, c, net = eo.setup()
    D = gc.latent_dim(m, eo.GROUPS)
    runs, c0s = zip(*[od.load_run(t) for t in ("nested_all_T_corr3", "nested_all_T_corr3_s2")])
    c0 = float(c0s[0])
    A, _ = eo.latent_gradient(m, rc)
    fits, _ = eo.direction_fits(list(runs), A, 20)
    u = fits[2]["u"]
    if check_s is not None:
        zp = np.random.default_rng([SEED, 11, 0]).standard_normal((len(check_s), D))
        assert np.abs(zp @ u - check_s).max() < 1e-6, "u does not reproduce the stored u_proj"
    z, h = stratified_z(np.random.default_rng([SEED, 11, seed_id]), u, cuts, nh, interleave)
    cols = np.array([int(np.flatnonzero(c.bus_ids == b)[0]) for b in spec["buses"]])
    mon, pilot = gc.start_solver(net, c.pd, m, "monitored", spec["seed"])
    pool = gc.make_pool("ny", args.workers, pilot["lines"])
    ctx = dict(thr=np.array([40.0, 40.0]), cols=cols, workers=args.workers, c0=c0)
    part = path.with_name(path.stem + "_partial.parquet")
    n, t1 = len(z), time.perf_counter()

    def on_part(V, SE, P, solves):
        k = len(V)
        gc.write_atomic(pd.DataFrame(dict(draw=np.arange(k), stratum=h[:k], u_proj=z[:k] @ u, V=V, V_se=SE, **{p_: P[:, j] for j, p_ in enumerate(od.PARAMS)})), part)
        el = time.perf_counter() - t1
        print(f"draws {k}/{n}, {solves} solves, {el:.0f} s, ETA {el * (n - k) / max(k, 1):.0f} s", flush=True)

    def on_part_is(tab, P, solves):
        k = len(tab)
        gc.write_atomic(pd.DataFrame(dict(draw=np.arange(k), stratum=h[:k], u_proj=z[:k] @ u, **{c_: tab[c_].to_numpy() for c_ in IS_COLS},
                                         **{p_: P[:, j] for j, p_ in enumerate(od.PARAMS)})), part)
        el = time.perf_counter() - t1
        print(f"draws {k}/{n}, {solves} solves, {el:.0f} s, ETA {el * (n - k) / max(k, 1):.0f} s", flush=True)
    try:
        if Rs is None:
            V, SE, solves, P, nclip = eo.run_method(pool, m, rc, ctx, z, seed_id, R, on_part=on_part)
        else:
            from experiments import inner_is_sizing as iz
            from experiments import inner_is_target as tg
            t_s = time.perf_counter()
            cols = np.array([int(np.flatnonzero(c.bus_ids == 1486)[0])])  # the battery bus only (the plain path's ctx cols hold two buses)
            ctx["cols"] = cols
            prop_a = gc.mix_bus_proposal(pool, m, mon.P, pilot["lines"], cols, np.array([c0]), iz.SEED, iz.ALPHA)
            scan0 = gc.cmax_scan(pool, m, mon.P, pilot["lines"], cols)
            p_shed = gc.mix_proposal(pool, m, mon.P, pilot["lines"], cols, np.array([tg.THR_SHED]), tg.SEED_T, iz.ALPHA, sc=gc.MIXB_SC, bus=0,
                                     scan_iters=gc.MIXB_ITERS, scan0=scan0)
            n_scan = prop_a["n_scan"] + prop_a["n_pilot"] + p_shed["n_scan"] + p_shed["n_pilot"]
            t_prop = time.perf_counter() - t_s
            print(f"proposals built in {t_prop:.0f} s ({n_scan} scan and pilot solves, listed separately from the draw solves)", flush=True)
            t1 = time.perf_counter()
            tab_is, P, solves, nclip = run_is(pool, m, rc, ctx, z, seed_id, Rs, h, [p_shed, prop_a["props"][0]], args.is_alpha, on_part=on_part_is)
            n_draw, solves = solves, solves + n_scan
            gc.write_atomic(pd.DataFrame(dict(draw=np.arange(n), stratum=h, u_proj=z @ u, **{c_: tab_is[c_].to_numpy() for c_ in IS_COLS},
                                             **{p_: P[:, j] for j, p_ in enumerate(od.PARAMS)})), part)
    finally:
        pool.terminate()
    wall = time.perf_counter() - t1
    part.replace(path)
    return dict(table=pd.read_parquet(path), solves=solves, wall=wall, u=u, c0=c0, eo=eo, h=h, z=z, nclip=nclip, split=None if Rs is None else (n_draw, n_scan, t_prop))


def boot_stratified(v, se, h, W, rng, nboot, level=60.0, q=0.95, return_boot=False):
    """(est (4,), se (4,)) of E[V], sigma_dist, P(V > level), q-quantile with weights W_h / n_h; bootstrap resamples within strata.
    return_boot=True: (est, se, boot (nboot, 4))."""
    from lmpsens import outer_is as oi
    nh = np.bincount(h)
    w = (W / nh)[h]
    f = lambda t: np.array([t[0], np.sqrt(max(t[1], 0)), t[2], t[3]])  # noqa: E731
    est = f(oi.targets(v, se, w, level, q))
    pools = [np.flatnonzero(h == j) for j in range(len(nh))]
    # w[i]: the resample is ordered by stratum, so the weights must follow the resampled rows (w alone mismatches an interleaved table)
    b = np.array([f(oi.targets(v[i], se[i], w[i], level, q)) for i in (np.concatenate([p[rng.integers(0, len(p), len(p))] for p in pools]) for _ in range(nboot))])
    return (est, b.std(0, ddof=1), b) if return_boot else (est, b.std(0, ddof=1))


def stage2(args):
    """Run the 3-strata Neyman design (200 draws, R = 250) and compare with the plain reference of outer_is (z, se, variance ratio)."""
    import time
    from experiments import outer_is as eo
    t0 = time.perf_counter()
    d = pd.read_parquet(OUT / "draws.parquet")
    p = d[d.method == "plain"]
    s, v, se = p.u_proj.values, p.V.values, p.V_se.values
    nh = make_designs(s, v, STRAT_CUTS)[1][0]
    W = os_.stratum_probs(stats.norm.ppf(STRAT_CUTS))
    R, n, nboot = (50, nh.sum() // 10, 200) if args.small else (250, nh.sum(), 1000)
    if args.small:
        nh = np.maximum(nh // 10, 2)
    r = run_strata(args, STRAT_CUTS, nh, R, STRAT_SEED_ID, OUT / ("strata_small_draws.parquet" if args.small else "strata_draws.parquet"), check_s=s)
    V, SE, h, solves, wall = r["table"].V.values, r["table"].V_se.values, r["table"].stratum.values, r["solves"], r["wall"]
    rb = np.random.default_rng([SEED, 22])
    est, sest = boot_stratified(V, SE, h, W, rb, nboot)
    ref, ref_se = eo.boot_table(v, se, np.zeros(len(v)), rb, nboot)
    p200 = eo.boot_table(v[:200], se[:200], np.zeros(200), rb, nboot)[1]
    zs = (est - ref) / np.hypot(sest, ref_se)
    L = ["", "## Stage 2: OPF run of the stratified design", "",
         f"3 strata, cuts at N(0,1) quantiles {STRAT_CUTS}, Neyman allocation on the offline sd(V): n_h = {list(map(int, nh))}, R = {R}. z = s u + orthogonal part, "
         f"s by inverse CDF within the stratum (seed [{SEED}, 11, {STRAT_SEED_ID}]); weights W_h / n_h, se: bootstrap within strata ({nboot}). Reference: 1000 plain draws "
         f"(from the summary of outer_is). Floor shares per stratum: " + ", ".join(f"{(V[h == j] < FLOOR).mean():.2f}" for j in range(len(nh))) + ".", "",
         "| method | draws | solves | " + " | ".join(eo.NAMES) + " |", "|---|---|---|---|---|---|---|",
         f"| plain (all) | {len(v)} | {len(v) * 250} | " + " | ".join(f"{ref[j]:.4g} +- {ref_se[j]:.2g}" for j in range(4)) + " |",
         f"| stratified | {len(V)} | {solves} | " + " | ".join(f"{est[j]:.4g} +- {sest[j]:.2g} (z {zs[j]:+.1f})" for j in range(4)) + " |", "",
         "Variance ratio (se of plain first 200 / se)^2: " + ", ".join(f"{n} {(p200[j] / sest[j]) ** 2:.2f}" for j, n in enumerate(eo.NAMES)) + ".", "",
         f"Wall time of the OPF run {wall:.0f} s, total {time.perf_counter() - t0:.0f} s, {solves} OPF solves, workers {args.workers}."]
    f = OUT / ("strata_small.md" if args.small else "strata.md")
    base = f.read_text() if f.exists() and not args.small else ""
    base = base.split("\n## Stage 2")[0].rstrip("\n") + "\n"
    f.write_text(base + "\n".join(L) + "\n")
    print("\n".join(L))


SEED_PROD = 41  # seed id of the production run: streams [SEED, 10 / 11 / 12 / 13, 41]


def stored_run(path):
    """run_strata-like dict from an existing production parquet (read only) and the run line of its .md (solves, wall, workers,
    rho clipped draws); c0 from outer_direction.load_run as in run_strata. No solves."""
    import re
    from experiments import outer_direction as od
    md = path.with_suffix(".md").read_text()
    m_ = re.search(r"OPF solves (\d+), wall time of the OPF run (\d+) s, workers (\d+), rho clipped draws (\d+)", md)
    return dict(table=pd.read_parquet(path), solves=int(m_[1]), wall=float(m_[2]), workers=int(m_[3]), nclip=int(m_[4]),
                c0=float(od.load_run("nested_all_T_corr3")[1]))


def prod(args):
    """Production stratified run: K equal-probability strata on s, Neyman allocation on the pilot sd(V) of the 1000 plain draws,
    args.n draws, args.R inner samples. Writes strata_<tag>.parquet and .md (E[V], sigma_dist, P(V > 60), q95 with bootstrap se
    within strata, n* with a 5-95% interval, comparison with the plain R = 250 reference)."""
    from experiments import battery_threshold as bt
    from experiments import outer_is as eo
    d = pd.read_parquet(OUT / "draws.parquet")
    p = d[d.method == "plain"]
    s, v, se = p.u_proj.values, p.V.values, p.V_se.values
    cuts = np.arange(1, args.K) / args.K
    nh = make_designs(s, v, cuts, n=args.n)[1][0]
    W = os_.stratum_probs(stats.norm.ppf(cuts))
    path = OUT / f"strata_{args.tag}.parquet"
    Rs = None if args.R_strata is None else np.array([int(x) for x in args.R_strata.split(",")])
    if Rs is not None:
        assert len(Rs) == args.K, "--R-strata needs one inner size per stratum"
    if args.summarize_only:
        r = stored_run(path)
    else:
        r = run_strata(args, cuts, nh, args.R, SEED_PROD, path, interleave=True, check_s=s, Rs=Rs)
    t = r["table"]
    nboot = 1000
    rb = np.random.default_rng([SEED, 23])
    est, sest, boot = aggregate_partial(t, W, rb, nboot, return_boot=True)
    ref, ref_se = eo.boot_table(v, se, np.zeros(len(v)), rb, nboot)
    zs = (est - ref) / np.hypot(sest, ref_se)
    # n* as battery_threshold.decision_stats: n0 x variance of V0 over theta0 resamples, over sigma_dist^2; interval from the sigma_dist bootstrap
    t0 = pd.read_parquet(ROOT / "results/ny_nested/nested_all_T_corr3/samples.parquet", columns=["lmp_1486"]).lmp_1486.to_numpy()
    r0 = np.random.default_rng([SEED, 24])
    V0 = np.array([bt.revenue_curve(x, np.ones(len(x)), np.array([r["c0"]]))[0] for x in (t0[r0.integers(0, len(t0), len(t0))] for _ in range(nboot // 5))])
    v1 = len(t0) * V0.var(ddof=1)
    nstar, ci = v1 / est[1] ** 2, np.quantile(v1 / np.maximum(boot[:, 1], 1e-9) ** 2, [0.05, 0.95])
    h = t.stratum.to_numpy()
    L = [f"# Production stratified run {args.tag} (NY nested, V at bus 1486, $/day per MWh)", "",
         f"K = {args.K} equal-probability strata on s = u.z (cuts at N(0,1) quantiles {cuts.tolist()}), Neyman allocation on the sd(V) of the 1000 plain draws: "
         f"n_h = {list(map(int, nh))} ({len(t)} draws), " + (f"R = {args.R} inner samples per draw" if Rs is None else
         f"inner importance sampling (setting b of inner_is_target: alpha p_theta + 0.7 (1 - alpha) G_shed + 0.3 (1 - alpha) G_c0, alpha = {args.is_alpha:g}, "
         f"weights from the full mixture) with R_h = {Rs.tolist()} inner samples per draw in stratum h, rng [SEED, 14, {SEED_PROD}, draw]; V_se is the delta-method se, "
         f"V_h1 / V_h2 in the parquet are V from the two halves of the inner samples") + f", draws ordered by interleave_order. Seeds: SEED = {SEED}, "
         f"streams [SEED, 10/11/12/13/14, {SEED_PROD}] (14 only with inner IS), bootstrap [SEED, 23], theta0 resamples [SEED, 24]. Floor shares per stratum: "
         + ", ".join(f"{(t.V[h == j] < FLOOR).mean():.2f}" for j in range(args.K)) + ".", "",
         "| method | draws | solves | " + " | ".join(eo.NAMES) + " |", "|---|---|---|---|---|---|---|",
         f"| plain reference (R = 250) | {len(v)} | {len(v) * 250} | "+ " | ".join(f"{ref[j]:.4g} +- {ref_se[j]:.2g}" for j in range(4)) + " |",
         f"| stratified {args.tag} | {len(t)} | {r['solves']} | " + " | ".join(f"{est[j]:.4g} +- {sest[j]:.2g} (z {zs[j]:+.1f})" for j in range(4)) + " |", "",
         "z = (stratified - plain) / sqrt(se^2 + se_ref^2). " + ("The reference has R = 250 and this run R = 100: the 1/R bias of V differs by about -0.1 in V "
         "(sigma_dist is net of inner noise)." if Rs is None else "The inner sizes differ from the reference's R = 250, so the 1/R bias of V differs by stratum (see V_h1, V_h2)."), "",
         f"n* = Var(one theta0 sample of the estimator input) / sigma_dist^2 = {v1:.4g} / {est[1] ** 2:.4g} = {nstar:.0f} (5-95% interval {ci[0]:.0f} to {ci[1]:.0f}, "
         f"from the sigma_dist bootstrap only; {nboot // 5} theta0 resamples, n0 = {len(t0)}, c0 = {r['c0']:.2f} $/MWh; same definition as battery_threshold.decision_stats).", "",
         f"OPF solves {r['solves']}, wall time of the OPF run {r['wall']:.0f} s, workers {r.get('workers', args.workers)}, rho clipped draws {r['nclip']}."
         + ("" if r.get("split") is None else f" Of the solves, {r['split'][0]} are draw solves (the wall time) and {r['split'][1]} scan and pilot solves for the proposals "
            f"(built in {r['split'][2]:.0f} s, not in the wall time).")]
    (OUT / f"strata_{args.tag}.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage2", action="store_true")
    ap.add_argument("--small", action="store_true", help="stage 2 at 20 draws x R = 50 (timing, memory), writes strata_small.md")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--prod", action="store_true", help="production stratified run (--K, --n, --R, --tag)")
    ap.add_argument("--K", type=int, default=4)
    ap.add_argument("--n", type=int, default=3100)
    ap.add_argument("--R", type=int, default=100)
    ap.add_argument("--tag", default="K4_R100")
    ap.add_argument("--R-strata", default=None, help="with --prod: comma-separated inner sizes per stratum, e.g. 100,100,100,300; switches the inner samples to importance sampling (--is-alpha)")
    ap.add_argument("--is-alpha", type=float, default=IS_ALPHA)
    ap.add_argument("--summarize-only", action="store_true", help="with --prod: rewrite strata_<tag>.md from the existing parquet (no solves)")
    args = ap.parse_args()
    if args.prod:
        prod(args)
        return
    if args.stage2:
        stage2(args)
        return
    d = pd.read_parquet(OUT / "draws.parquet")
    p = d[d.method == "plain"]
    s, v, se = p.u_proj.values, p.V.values, p.V_se.values
    rng = np.random.default_rng([SEED, 20])
    lines = ["# Strata and density reweighting on s = u.z (offline, no new solves)", "",
             f"1000 plain draws of outer_is (seed 20263000), s = u_proj (mean {s.mean():.2f}, sd {s.std():.2f}; N(0,1) under the parameter distribution). "
             f"Floor: V < {FLOOR} (share {np.mean(v < FLOOR):.3f}). V in $/day per MWh. Corr(s, V) = {np.corrcoef(s, v)[0, 1]:.2f}.", "",
             "## Strata (cuts at N(0,1) quantiles)", "", "| design | stratum | W | plain n | floor share | sd V | sd 1(V>60) | Neyman n_h (V; indicator) |", "|---|---|---|---|---|---|---|---|"]
    for name, cuts in STRATA.items():
        t = strata_table(s, v, cuts)
        _, nh = make_designs(s, v, cuts)
        for j, r in t.iterrows():
            lines.append(f"| {name} | {j} | {r.W:.2f} | {int(r.n)} | {r.floor:.2f} | {r.S_V:.1f} | {r.S_ind:.2f} | {nh[0][j]}; {nh[1][j]} |")
    pt = gains(s, v, se, rng, 3000)
    bs = [gains(s[i], v[i], se[i], rng, 500) for i in (rng.integers(0, len(s), len(s)) for _ in range(100))]
    lines += ["", f"## Variance gain at equal draws (n = {N}): var(plain) / var(design)", "",
              "Resampling the 1000 plain draws (3000 resamples); +- is the sd over 100 bootstrap datasets of the plain draws. Neyman is on sd(V) for E[V] and sigma_dist, on sd(1(V>60)) for P. sigma_dist as the sd of the estimate.", "",
              "| design | " + " | ".join(NAMES) + " |", "|---|---|---|---|"]
    for name in pt:
        sdv = np.array([b[name] for b in bs]).std(0)
        lines.append(f"| {name} | " + " | ".join(f"{pt[name][k]:.2f} +- {sdv[k]:.2f}" for k in range(3)) + " |")
    lines += ["", "## Toy check, V = 32 + exp(0.7 s), 1000 toy draws, level 36", "", "| design | resampling gain (E, sd, P) | direct simulation gain |", "|---|---|---|"]
    for name, est, direct in toy_check(np.random.default_rng([SEED, 21])):
        lines.append(f"| {name} | " + ", ".join(f"{x:.2f}" for x in est) + " | " + ", ".join(f"{x:.2f}" for x in direct) + " |")
    (OUT / "strata.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[-40:]))


if __name__ == "__main__":
    main()
