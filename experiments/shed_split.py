"""Split of load shedding into system-wide (total load exceeds total generator capacity: no dispatch avoids it) and local (capacity suffices, so
line limits force it), from the saved inner samples of a stratified inner-IS nested run (inner.parquet, samples.parquet), with no OPF solves for the split.
    uv run python -m experiments.shed_split --case ny|texas2k [--tag strata_A_ml_inner_tracker] [--fast-start-mw Q] [--nboot 1000] [--reuse]
The total load of every saved sample is regenerated from the recorded seeds (the run's setup is rebuilt without the theta0 solve loop: theta0 threshold
from samples.parquet, strata design, theta draws, inner samples by nested.inner_errors; the mix_bus proposal needs its scan + pilot OPF solves at theta0,
about 20k solves, on --workers processes, cached as setup_cache.pkl) and checked: shed >= max(0, total load - total capacity) on every sample.
Per sample: deficit D = max(0, load - capacity), system-wide flag D > 0, system part min(shed, D), local part shed - min(shed, D).
Statistics (columns of sample_stats) are averaged at theta0 (plain samples, se = sd / sqrt(n)) and over the parameter draws (stratified nested
aggregation as cap_sweep: nested.is_mean_var per draw, outer_strata.nested_strata_table, bootstrap within strata). Units: MW, $/MWh.
Writes results/shed_split/<case>[_<tag> if not the default]/{summary.md, shed_split.parquet, load_total.npz (cache of the regenerated total loads)}."""
import argparse

import numpy as np
import pandas as pd

from experiments import cap_sweep as cs
from experiments import grid_cases as gc
from experiments import nested as nst
from experiments import outer_strata as es
from lmpsens import copula as cop
from lmpsens import inner_is as iis
from lmpsens import opfpool as opool
from lmpsens import zone_theta as zth
from lmpsens.dcopf import capped_lmp

TAG = "strata_A_ml_inner_tracker"
ABSURD = 1.5  # a sample is absurd if total load > ABSURD x forecast total load
COMMON = ("--family skewt --nested-variants all --tail-mean --inner-is --is-target mix_bus --is-alpha 0.5 --R 600 --n 100000 --strata-K 4 "
          "--theta-law tracker --strata-from results/{case}_nested/mixbus_T_B2000_ml --strata-n 2000")
ARGV = {"ny": "--case ny --seed 20261900 --R-strata 1024,948,992,1456 --price-buses 1486,1493,651,818 " + COMMON.format(case="ny"),
        "texas2k": "--case texas2k --seed 20261950 --R-strata 52,52,112,520 --price-buses 7293,7049,7337,6320 " + COMMON.format(case="texas2k")}  # job_queue.md
NAMES = ["P(shed>0)", "P(D>0)", "P(lmp>=VOLL)", "P(lmp>=VOLL, D>0)", "P(shed>0, D=0)", "E[shed]", "E[shed system]", "E[shed local]",
         "P(absurd)", "E[lam]", "E[lam; absurd]", "E[shed; absurd]", "E[shed; not absurd]", "E[shed system; not absurd]", "E[shed local; not absurd]"]


def sample_stats(load, shed, lmp, cap, voll, load_fc, tol=opool.SHED_TOL, absurd=ABSURD):
    """(..., len(NAMES)) per-sample statistics from load (...,) total load MW, shed (...,) MW, lmp (...,) $/MWh at the studied bus, cap total
    generator capacity MW, voll $/MWh, load_fc forecast total load MW. D = max(0, load - cap); system shed min(shed, D), local shed - min(shed, D);
    lam = min(lmp, voll); absurd = load > absurd x load_fc; ';' columns are the statistic times the indicator."""
    D = np.maximum(load - cap, 0.0)
    sys_, a = np.minimum(shed, D), load > absurd * load_fc
    lam = np.minimum(lmp, voll)
    cols = [shed > tol, D > 0, lmp >= voll, (lmp >= voll) & (D > 0), (shed > tol) & (D == 0), shed, sys_, shed - sys_,
            a, lam, lam * a, shed * a, shed * ~a, sys_ * ~a, (shed - sys_) * ~a]
    return np.stack(cols, -1).astype(float)


def check_deficit(load, shed, cap):
    """Number of samples (int) violating shed >= max(0, load - cap) beyond a float32 storage tolerance, and the largest violation (MW)."""
    D = np.maximum(load - cap, 0.0)
    viol = D - shed - np.maximum(1e-3, 1e-6 * D)
    return int((viol > 0).sum()), float(max(viol.max(), 0.0))


def rebuild(case, argv, tag=TAG, fast_start=None, scarcity=None, workers=1, cache=None):
    """No-loop re-creation of nested_main's setup for the stratified inner-IS run: returns dict(c, net, m, ctx, Rd (B,) nominal R, hs (B,) strata,
    cols, thr (L,), spec). ctx is the nested.inner_errors context (seed_inner [seed, 32, 4], theta draws th); the proposal's scan / pilot solves
    run on `workers` processes (serially for 1), or, with cache (a Path), the proposal and the strata design (slow, fixed by the run's arguments) are read from / written to that pickle."""
    import pickle

    args = nst.parser().parse_args(argv.split())
    cop.set_quantile(args.quantile)
    spec = dict(gc.CASES[case], buses=tuple(int(b) for b in args.price_buses.split(",")))
    seed = args.seed
    c, net, zone_all = gc.load_network(case, scarcity, fast_start)
    m, rc, ks, dirs = nst.band_setup(case, args.family, c, zone_all)
    m["voll"] = net.voll
    cps = spec.get("corr_pairs", "") if args.corr_pairs is None else args.corr_pairs
    if cps and cps != "none":
        args.corr_r = nst.corr_pairs_setup(rc, spec, cps)
    cols = np.array([int(np.flatnonzero(c.bus_ids == b)[0]) for b in spec["buses"]])
    d = gc.ROOT / "results" / f"{case}_nested" / tag
    smp = pd.read_parquet(d / "samples.parquet", columns=[f"lmp_{b}" for b in spec["buses"]])
    thr = np.quantile(capped_lmp(smp.to_numpy(float), net.voll), 0.9, axis=0)  # as nested_main: 0.9 quantile of the capped price per test bus
    mon, pilot = opool.start_solver(net, c.pd, m, "monitored", seed)
    opool._W.update(net=net, face=None, pd=c.pd, mon=mon, init=None, faces=False)
    # the cache is reused only for the same run arguments and pilot set (a stale cache from other code or arguments once gave a wrong TX proposal)
    key = dict(case=case, argv=argv, tag=tag, fast_start=fast_start, scarcity=scarcity, lines=list(pilot["lines"] or []))
    kept = pickle.loads(cache.read_bytes()) if cache is not None and cache.exists() else {}
    if kept.get("key", key) != key:
        print(f"setup cache {cache} was made for other arguments: rebuilt", flush=True)
        kept = {}
    if "prop" in kept:
        prop = kept["prop"]
    else:
        pool = opool.make_pool(gc.pool_source(case, scarcity, fast_start), workers, pilot["lines"], False)
        try:
            prop = iis.mix_bus_proposal(pool, m, mon.P, pilot["lines"] or [], cols, thr, seed, args.is_alpha, args.nu_q,
                                        sc=args.mix_sc or iis.MIXB_SC, scan_iters=args.mix_scan_iters or iis.MIXB_ITERS)
        finally:
            if pool is not None:
                pool.terminate()
    names = [f"E[λ{b}]" for b in spec["buses"]]
    L = len(names)
    args.strata = sd = kept["sd"] if "sd" in kept else nst.strata_setup(args, m, rc, seed, names, L)
    if cache is not None and "sd" not in kept:
        cache.write_bytes(pickle.dumps(dict(prop=prop, sd=sd, key=key)))
    rc["law"] = zth.tracker_law(case, m["zones"])
    delta = pd.read_parquet(d / "delta.parquet", columns=["group"])
    groups, vi = nst.nested_groups("all", delta.group.unique()), nst.VARIANT_IDS.index("all")
    zs, hs = es.stratified_z(np.random.default_rng([seed, 31, vi]), sd["u"], sd["cuts"], sd["nh"], interleave=True)
    B = int(sd["nh"].sum())
    th = zth.zone_theta(np.random.default_rng([seed, 11, vi]), m, rc, groups, B, latent=zs)
    Rd = np.asarray(sd["Rh"])[hs]
    ist = dict(prop=prop, alpha=args.is_alpha, nu_q=args.nu_q, ref=None)
    ctx = dict(m=m, th=th, shapes=True, Lc=np.linalg.cholesky(m["R"]), seed_inner=[seed, 32, vi], R=Rd, ist=ist,
               quantile=None if cop.QUANTILE is None else cop.QUANTILE.name)
    return dict(c=c, net=net, m=m, ctx=ctx, Rd=Rd, hs=hs, cols=cols, thr=thr, spec=spec, seed=seed, n0=args.n, block=opool.BLOCK, lines=pilot["lines"], ist=ist, groups=groups)


def _load_task(task):
    """Worker of inner_total_load: (ctx pickle path, draw indices) -> list of _draw_sums of those draws."""
    import pickle
    path, idx = task
    if _CTX.get("path") != path:
        with open(path, "rb") as f:
            _CTX.update(path=path, ctx=pickle.load(f))
    return [_draw_sums(_CTX["ctx"], i) for i in idx]


def _draw_sums(ctx, i):
    """Draw i's (N_i,) total-load error sum (MW) and (N_i,) log weight log(p_thetab / q_b) of nested.inner_errors."""
    x, w, _ = nst.inner_errors(ctx, i)
    with np.errstate(divide="ignore"):
        return x.sum(1), np.log(w)


_CTX = {}


def inner_total_load(setup, nb=None, workers=1):
    """Total load (MW) and log weight of every inner sample over the first nb draws (default all): two (sum N_i,) arrays in sample order,
    forecast total + sum of the draw's errors and log(p_thetab / q_b) (nested.inner_errors, the run's own seeds). workers > 1: draws in
    interleaved chunks over a spawn pool (each process loads the pickled ctx once); the order and values are the serial ones."""
    tot, n = setup["c"].pd.sum(), len(setup["Rd"]) if nb is None else nb
    if workers <= 1:
        outs = [[_draw_sums(setup["ctx"], i) for i in range(n)]]
        return tot + np.concatenate([e for o in outs for e, _ in o]), np.concatenate([lw for o in outs for _, lw in o])
    import multiprocessing
    import pickle
    import tempfile

    with tempfile.NamedTemporaryFile(suffix=".pkl") as f:
        pickle.dump(setup["ctx"], f, protocol=pickle.HIGHEST_PROTOCOL)
        f.flush()
        chunks = np.array_split(np.arange(n), max(1, n // 20))
        with multiprocessing.get_context("spawn").Pool(workers) as pool:
            outs = pool.map(_load_task, [(f.name, ch) for ch in chunks], chunksize=1)
    return tot + np.concatenate([e for o in outs for e, _ in o]), np.concatenate([lw for o in outs for _, lw in o])


def check_logw(logw, saved, tol=1e-4):
    """Number of samples (int) whose regenerated log weight logw (n,) differs from the run's saved logw (n,) by more than tol (saved as float32,
    so 1e-4 is loose), and the largest difference. A match on every sample shows the regenerated proposal and samples are the run's own."""
    with np.errstate(invalid="ignore"):
        d = np.where(np.isneginf(logw) & np.isneginf(saved), 0.0, np.abs(logw - saved))
    d = np.where(np.isnan(d), np.inf, d)
    return int((d > tol).sum()), float(d.max(initial=0.0))


def theta0_total_load(setup):
    """(n,) total load MW of the theta0 plain samples: zth.sample blocks of one default_rng(seed) stream, as nested_main."""
    rng, m, n, blk = np.random.default_rng(setup["seed"]), setup["m"], setup["n0"], setup["block"]
    return np.concatenate([setup["c"].pd.sum() + zth.sample(rng, m, min(blk, n - lo))[0].sum(1) for lo in range(0, n, blk)])


def nested_means(run, shed, loads, cap, voll, load_fc, nboot, ref):
    """Stratified nested mean +- se (DataFrame name, mean, mean_se) of every sample_stats column. run: cap_sweep.load_run dict, shed (g, N) lists per group
    are built here from the inner.parquet shed column passed as `shed` (rows in the sorted (draw, sample) order of load_run), loads the same for the total
    loads, ref (Q,) centring constant (the theta0 means)."""
    parts = []
    for draws, lmp, W, strat in run["groups"]:
        R = run["meta"].set_index("draw").R.loc[draws].to_numpy()
        rows = shed["off"][draws][:, None] + np.arange(lmp.shape[1])
        F = sample_stats(loads[rows], shed["x"][rows], lmp, cap, voll, load_fc)
        qb, s2 = nst.is_mean_var(F, W, ref, R[:, None], strat)
        for j, q in enumerate(NAMES):
            parts.append(pd.DataFrame(dict(q=q, draw=draws, Qbar=qb[:, j], s2=s2[:, j], R=R)))
    per = pd.concat(parts).merge(run["meta"][["draw", "stratum"]], on="draw")
    t = es.nested_strata_table(per, run["W"], np.random.default_rng([run["seed"], 33]), nboot)
    return t.set_index("q").loc[NAMES][["mean", "mean_se"]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True, choices=list(ARGV))
    ap.add_argument("--tag", default=TAG, help="run directory results/<case>_nested/<tag> (with the _fs suffix); output to shed_split/<case>_<tag> unless default")
    ap.add_argument("--fast-start-mw", type=float, default=None, help="Q MW of the run's --fast-start-mw (the network must match the run)")
    ap.add_argument("--scarcity", default="", choices=("", "iso"), help="the run's --scarcity (reserve curve; the network must match the run)")
    ap.add_argument("--workers", type=int, default=1, help="processes for the proposal's scan and pilot solves (as the nested run's pool) and for regenerating the sample loads")
    ap.add_argument("--nboot", type=int, default=1000)
    ap.add_argument("--reuse", action="store_true", help="use the cached load_total.npz instead of regenerating")
    ap.add_argument("--nb", type=int, default=None, help="regenerate only the first nb draws and check them (smoke test; no output)")
    a = ap.parse_args()
    case = a.case
    tag = a.tag
    d = gc.ROOT / "results" / f"{case}_nested" / tag
    out = gc.ROOT / "results" / "shed_split" / (case if tag == TAG else f"{case}_{tag}")
    out.mkdir(parents=True, exist_ok=True)
    run = cs.load_run(case, tag)
    inner = pd.read_parquet(d / "inner.parquet", columns=["variant", "draw", "sample", "lmp", "shed_mw", "logw"])
    th0 = inner[inner.variant == "theta0"].sort_values("sample")
    inn = inner[inner.variant == "all"].sort_values(["draw", "sample"])
    net_c = gc.load_network(case, a.scarcity or None, a.fast_start_mw)
    c, net = net_c[0], net_c[1]
    cap, voll, load_fc = float(net.gen_pmax.sum()), float(net.voll), float(c.pd.sum())
    N = np.bincount(inn.draw.to_numpy())
    off = np.concatenate([[0], np.cumsum(N)])[:-1]
    if a.reuse:
        z = np.load(out / "load_total.npz")
        load0, loads = z["load0"], z["loads"]
        wtxt = ""
    else:
        setup = rebuild(case, ARGV[case], tag, a.fast_start_mw, a.scarcity or None, a.workers, out / "setup_cache.pkl")
        if a.nb:
            ls, lw = inner_total_load(setup, a.nb, a.workers)
            m = off[a.nb - 1] + N[a.nb - 1]
            assert len(ls) == m, "regenerated sample counts differ from inner.parquet"
            nv, mx = check_deficit(ls, inn.shed_mw.to_numpy(float)[:m], cap)
            nw, dw = check_logw(lw, inn.logw.to_numpy(float)[:m])
            print(f"smoke: {a.nb} draws, {m} samples, deficit violations {nv}, max {mx:.3g} MW; logw mismatches {nw}, max |diff| {dw:.3g}")
            return
        loads, lw = inner_total_load(setup, None, a.workers)
        assert len(loads) == len(inn), "regenerated sample counts differ from inner.parquet"
        nw, dw = check_logw(lw, inn.logw.to_numpy(float))
        # a mismatch means the regenerated proposal is not the run's (e.g. a stale setup cache), so the loads are not the solved ones
        assert nw == 0, f"regenerated log weights differ from inner.parquet on {nw} samples (max {dw:.3g}): wrong proposal or setup cache"
        wtxt = f"Regenerated inner log weights match the saved logw on all {len(inn)} samples (max |diff| {dw:.2g}). "
        load0 = theta0_total_load(setup)
        np.savez(out / "load_total.npz", load0=load0, loads=loads)
    assert len(loads) == len(inn) and len(load0) == len(th0)
    sh0, sh1 = th0.shed_mw.to_numpy(float), inn.shed_mw.to_numpy(float)
    chk = {"theta0": check_deficit(load0, sh0, cap), "inner": check_deficit(loads, sh1, cap)}
    F0 = sample_stats(load0, sh0, th0.lmp.to_numpy(float), cap, voll, load_fc)
    q0, q0se = F0.mean(0), F0.std(0, ddof=1) / np.sqrt(len(F0))
    nm = nested_means(run, dict(x=sh1, off=off), loads, cap, voll, load_fc, a.nboot, q0)
    df = pd.DataFrame(dict(stat=NAMES, theta0=q0, theta0_se=q0se, nested=nm["mean"].to_numpy(), nested_se=nm["mean_se"].to_numpy()))
    df.to_parquet(out / "shed_split.parquet", index=False)
    f = lambda v, s: f"{v:.4g} ± {s:.2g}"  # noqa: E731
    L = [f"# Shed split, {case} {tag}", "",
         f"System-wide (total load > total capacity {cap:.0f} MW; forecast total load {load_fc:.0f} MW) versus local shedding, from results/{case}_nested/{tag}/inner.parquet "
         f"(studied bus lmp, VOLL {voll:g} $/MWh); no solves for the split. Total loads regenerated from the recorded seeds (experiments/shed_split.py rebuild). {wtxt}"
         f"Check shed >= max(0, load - capacity): theta0 {len(th0)} samples, violations {chk['theta0'][0]} (max {chk['theta0'][1]:.3g} MW); inner {len(inn)} samples, "
         f"violations {chk['inner'][0]} (max {chk['inner'][1]:.3g} MW). theta0 = plain samples, se = sd / sqrt(n); nested = mean over the parameter draws "
         f"(stratified, W_h / n_h, nested.is_mean_var centred at theta0, bootstrap within strata {a.nboot}, seed [{run['seed']}, 33]), se from the bootstrap. "
         f"D = max(0, load - capacity), system shed min(shed, D), local shed - system. absurd = total load > {ABSURD} x forecast total. "
         "Shed in MW, E[lam] in $/MWh (min(lmp, VOLL)), P unitless; '; absurd' = statistic times 1{absurd}.", "",
         "| statistic | theta0 ± se | nested mean ± se |", "|---|---|---|"]
    L += [f"| {r.stat} | {f(r.theta0, r.theta0_se)} | {f(r.nested, r.nested_se)} |" for r in df.itertuples()]
    (out / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L[3:]))


if __name__ == "__main__":
    main()
