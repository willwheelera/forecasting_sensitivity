"""Production importance-sampling runs on the grid cases (zone and shed proposals) and the common-scan run."""
from lmpsens.dcopf import DualFace
from lmpsens.dcopf import capped_lmp
from pathlib import Path
import json
import numpy as np
import pandas as pd
import time
from experiments import grid_cases as gc
from experiments import nested as nest
from lmpsens import copula as cop
from lmpsens import inner_is as iis
from lmpsens import opfpool as opool


PLAIN_BATCH = 20_000  # plain MC rows per batch: (20000, ~1450) float arrays are ~230 MB each


def common_scan_main(case, n_per=iis.COND_M, out=None):
    """Rerun only the conditional common-mode scan at theta0 (skewt model, seed CASES[case]['seed'] + 5, grid COND_GRID, n_per
    z_perp draws per grid point) and save results/<case>_is_prod/common_scan.parquet (s, draw, shed bool, shed_mw MW) and
    common_scan.md (probit a, b with se, solve count). Production outputs are untouched. Returns hit (G, n_per), a, b."""
    spec = gc.CASES[case]
    out = Path(out) if out else gc.ROOT / "results" / f"{case}_is_prod"
    out.mkdir(parents=True, exist_ok=True)
    c, net, zone_all = gc.load_network(case)
    m = gc.build_model(case, "skewt", c, zone_all)
    t0 = time.perf_counter()
    hit, n, mw = iis.common_scan(net, c.pd, m["loaded"], m, iis.common_direction(m["sd"], m["R"]),
                             np.random.default_rng(spec["seed"] + 5), n_per=n_per, mw=True)
    t = time.perf_counter() - t0
    s = np.repeat(iis.COND_GRID, n_per)
    a, b, ok = iis.probit_fit(s, hit.ravel())
    sa, sb = iis.probit_se(s, hit.ravel(), a, b) if np.isfinite(a) else (np.nan, np.nan)
    pd.DataFrame(dict(s=s, draw=np.tile(np.arange(n_per), len(iis.COND_GRID)), shed=hit.ravel(), shed_mw=mw.ravel())
                 ).to_parquet(out / "common_scan.parquet")
    (out / "common_scan.md").write_text(
        f"Conditional common-mode scan, {case}, skewt model at theta0 (raw ISO forecast error), seed {spec['seed'] + 5}, "
        f"s on {iis.COND_GRID[0]:g}..{iis.COND_GRID[-1]:g} step {iis.COND_GRID[1] - iis.COND_GRID[0]:g}, {n_per} z_perp draws per s shared "
        f"across s, {n} OPF solves, {t:.0f} s. Shed event: > {opool.SHED_TOL:g} MW.\n\n"
        f"Probit ML fit P(shed | s) = Phi(a + b s): a = {a:.2f} +- {sa:.2f}, b = {b:.3f} +- {sb:.3f} (converged: {ok}).\n\n"
        f"P(shed | s): " + ", ".join(f"{g:g}: {h:.2f}" for g, h in zip(iis.COND_GRID, hit.mean(1))) + "\n")
    print(f"{case} n_per {n_per}: {n} solves, {t:.0f} s, a {a:.2f} +- {sa:.2f}, b {b:.3f} +- {sb:.3f}", flush=True)
    return hit, a, b


def shed_proposal(net, pd0, loaded, m, seed):
    """Forecast-based scan and common-mode placement of the shed proposal at theta0 (model m, scan seeds from `seed`): single-bus
    scan (set S, the S_MAX lowest thresholds), common shift, conditional common-mode scan (seed + 5) and probit fit, giving the
    q_c location and scale for sample_common_mix. Returns dict th, c_sys, n_scan, n_sys, va0, hit_c, pi_c, n_cond, pa, pb, p_ok,
    loc, sd_c, scale, t_scan, t_cond (s), fin, S."""
    import scipy.stats

    t0 = time.perf_counter()
    th, n_scan = iis.scan_thresholds(net, pd0, loaded, m["sd"])
    c_sys, n_sys = iis.scan_common(net, pd0, loaded, m["sd"])
    va0 = iis.common_direction(m["sd"], m["R"])
    t1 = time.perf_counter()
    hit_c, n_cond = iis.common_scan(net, pd0, loaded, m, va0, np.random.default_rng(seed + 5))
    pi_c = hit_c.mean(1)
    pa, pb, p_ok = iis.probit_fit(np.repeat(iis.COND_GRID, iis.COND_M), hit_c.ravel())
    if np.isfinite(pa) and not p_ok:
        print("WARNING: probit fit did not converge", flush=True)
    loc, sd_c = (iis.common_proposal(iis.FINE_GRID, scipy.stats.norm.cdf(pa + pb * iis.FINE_GRID), floor=0.05) if np.isfinite(pa)
                 else (np.nan, np.nan))
    scale = iis.SCALE_C * sd_c
    t_cond = time.perf_counter() - t1
    t_scan = time.perf_counter() - t0
    fin = np.flatnonzero(np.isfinite(th))
    S = fin[np.argsort(th[fin])][:iis.S_MAX]
    return dict(th=th, c_sys=c_sys, n_scan=n_scan, n_sys=n_sys, va0=va0, hit_c=hit_c, pi_c=pi_c, n_cond=n_cond, pa=pa, pb=pb,
                p_ok=p_ok, loc=loc, sd_c=sd_c, scale=scale, t_scan=t_scan, t_cond=t_cond, fin=fin, S=S)


def capped_price_cols(lam, bd, voll):
    """(n, 4) $/MWh: min(., voll) of lam (n,), bd['up'], bd['dn'] and the capped up - dn (is_main's price columns)."""
    u, d = capped_lmp(bd["up"], voll), capped_lmp(bd["dn"], voll)
    return np.c_[capped_lmp(lam, voll), u, d, u - d]


def zone_family_run(pool, rng, n, m, S, nu_q, D, v, loaded, col, block, bus, low_s, zopt, voll):
    """One family of is_main --proposal zone: zone_is from seed_weights(D, zopt['seed_weights']), then the estimates.
    v (k,): common direction (score s). Returns the res entry (est, se, lam, stage-2 est2 / se2, pilot hits, low-s share
    low / low_se of P(shed) with s < low_s (delta method), weight and bound diagnostics, hits_c = shed hits drawn from the
    common component, 0 if it is absent), the samples DataFrame (without run) and the weights dict for zone_summary.
    Price estimates use min(., voll) $/MWh (capped_lmp); the DataFrame keeps the raw solver LMP."""
    Z_ = iis.zone_is(pool, rng, n, m, S, nu_q, D, iis.seed_weights(D, zopt["seed_weights"]), v, loaded, col, block,
                 zopt["pilot_frac"], zopt["floor"])
    lmp, shed, bd, lw, comp, n1 = (Z_[k_] for k_ in ("lmp", "shed", "bd", "lw", "comp", "n1"))
    f = shed > opool.SHED_TOL
    e_, s_ = iis.is_est(np.exp(lw), np.c_[f, capped_price_cols(lmp[:, 0], bd, voll)])
    e2, s2 = iis.is_est(np.exp(Z_["lw2"]), f[n1:, None])
    h = np.exp(lw) * f
    lo_ = Z_["s"] < low_s
    share = (h * lo_).sum() / h.sum() if h.sum() > 0 else np.nan
    share_se = (h * (lo_ - share)).std(ddof=1) / np.sqrt(n) / e_[0] if h.sum() > 0 else np.nan
    names = ["prod"] + list(D["names"])
    K = len(names)
    hc = np.bincount(comp[f], minlength=K + 1)  # comp: 0 prod, 1 + j direction j, K nominal
    i_c = names.index("common") if "common" in names else None
    r = dict(est=e_[0], se=s_[0], lam=e_[1], lam_se=s_[1], solves=n, t_sample=Z_["t_sample"], **opool.solve_times(Z_["st"], n),
             t_face=bd["t_face"], t_wall=Z_["t_wall"], hits_c=int(hc[i_c]) if i_c is not None else 0, **iis.weight_diag(lw, f),
             **nest.bound_stats(bd, e_[2:], s_[2:], lmp[:, 0]), est2=e2[0], se2=s2[0], n1=n1, pilot_hits=int(f[:n1].sum()),
             low=share, low_se=share_se)
    z = dict(names=names, loc=np.r_[np.nan, D["loc"]], scale=np.r_[np.nan, D["scale"]], mass=np.r_[np.nan, D["mass"]],
             omega1=Z_["omega1"], omega2=Z_["omega2"], omega_bar=Z_["omega_bar"], hits=hc[:K], hits_nom=int(hc[K]))
    df = pd.DataFrame(dict(sample=np.arange(n), stage=Z_["stage"], comp=comp, s=Z_["s"], log_w=lw, log_w2=np.r_[np.full(n1, np.nan), Z_["lw2"]], shed_mw=shed,
                           **{f"lmp_{bus}": lmp[:, 0], f"lmp_up_{bus}": bd["up"], f"lmp_dn_{bus}": bd["dn"]},
                           **{f"logq_{nm}": Z_["L"][:, j] for j, nm in enumerate(names)}))
    return r, df, z


PILOT_HITS_MIN = 20  # fewer shed hits in the pilot: the weight update is noisy, flagged in the summary


def zone_summary(zs, zw, res, low_s, n_prod_scan, n_zone, t_zone, n, seed, seed_weights, pilot_frac, floor):
    """summary.md lines of is_main --proposal zone: zone scans, the mixture and its weights, and per family the combined
    and stage-2 estimates (warning if the pilot has < PILOT_HITS_MIN hits or they differ by > 2 se), the low-s share and
    the total solve count."""
    L = ["", f"## Zone mixture (seeds: IS t {seed + 7}, IS skewt {seed + 8}; zone scans default_rng([{seed + 6}, j]))", "",
         f"Proposal q = {iis.DELTA_D:g} p + {1 - iis.DELTA_D:g} sum_j omega_j q_j, j over prod (as above), the common direction, and one "
         f"zone-total direction per zone v_j = sd 1_zone / sqrt(.. R ..): s_j = z v_j replaced by loc_j + scale_j t_{iis.NU_C:g}, "
         f"z - E[z | s_j] kept. Zone loc / scale: forecast-based scan along v_j (s on {iis.ZONE_GRID[0]:g}..{iis.ZONE_GRID[-1]:g} step "
         f"{iis.ZONE_GRID[1] - iis.ZONE_GRID[0]:g}, {iis.ZONE_M} z_perp draws), probit fit, mode and {iis.SCALE_C:g} sd of phi(s) Phi(a + b s); "
         f"zones with no hit dropped. Zone scans: {n_zone} solves, {t_zone:.0f} s.",
         f"Weights: seed '{seed_weights}'; pilot of {pilot_frac:g} n draws; "
         f"omega2 proportional to the pilot's weighted shed mass attributed by responsibility, floor "
         f"{floor:g}. Estimator: all n samples weighted by the balance heuristic, "
         "P = (1/n) sum f p / q(omega_bar), omega_bar = (n1 omega1 + n2 omega2) / n; stage-2 only: (1/n2) sum f p / q(omega2). "
         "se: the iid formula over all n terms. It is valid conditional on the pilot weights (omega2 fixed) and conservative "
         "for the deterministic mixture (stratified by stage, whose variance is at most the iid one). omega2 is adaptive "
         "(it depends on the pilot draws); the stage-2 estimate, unbiased given omega2, checks the resulting bias.",
         "", "| zone | scan hits | loc | scale | probit a, b |", "|---|---|---|---|---|"]
    L += [f"| {r.zone} | {r.hits} | {r.loc:.3g} | {r.scale:.3g} | {r.pa:.3g}, {r.pb:.3g} |" for r in zs.itertuples()]
    for fam, z in zw.items():
        r = res[f"IS {fam}"]
        warn = ([f"WARNING: the pilot has only {r['pilot_hits']} shed hits (< {PILOT_HITS_MIN}); omega2 is noisy."]
                if r["pilot_hits"] < PILOT_HITS_MIN else [])
        warn += ([f"WARNING: combined and stage-2 estimates differ by {abs(r['est'] - r['est2']) / r['se']:.2g} se (> 2): "
                  "possible adaptive bias."] if abs(r["est"] - r["est2"]) > 2 * r["se"] else [])
        L += ["", *warn, f"IS {fam}: P(shed) {nest.fmt(r['est'], r['se'])} (stage 2 only: {nest.fmt(r['est2'], r['se2'])}); pilot shed hits "
              f"{r['pilot_hits']} of {r['n1']}; share of P(shed) with "
              f"common score s < {low_s:g}: {nest.fmt(r['low'], r['low_se'])}; shed samples from nominal p: {z['hits_nom']}. "
              f"Total solves {n + n_prod_scan + n_zone} = {n} sampling ({r['n1']} pilot) + {n_prod_scan} prod scans "
              f"+ {n_zone} zone scans.", "", "| component | loc | scale | omega1 | omega2 | omega_bar | shed hits |",
              "|---|---|---|---|---|---|---|"]
        L += [f"| {nm} | {lo:.3g} | {sc:.3g} | {o1:.3f} | {o2:.3f} | {ob:.3f} | {h} |" for nm, lo, sc, o1, o2, ob, h in
              zip(z["names"], z["loc"], z["scale"], z["omega1"], z["omega2"], z["omega_bar"], z["hits"])]
    return L


def is_main(args):
    """Shedding IS for args.case: forecast-based scan for the set S and the thresholds, then theta0 IS (args.families,
    default t and skewt, n each) against plain skewt MC (args.n_plain, in batches of PLAIN_BATCH; 0 skips it). The common
    component is placed by a conditional scan (common_scan: P(shed | s) on a grid from z_perp draws of the forecast
    error model only, no IS or plain samples).
    args.proposal "zone" (default): zone_family_run, the pilot-weighted mixture of prod, common and per-zone directions
    (zone_scans, seeds SEED + 6 / + 7 / + 8). Writes results/<case>_is_zone[/<tag>]/: summary.md (with the zone_summary
    section), scan.parquet (bus, threshold_sd), zone_scan.parquet, samples.parquet (run, sample, stage, comp, s, log_w,
    shed_mw, lmp_<bus>, lmp_up_<bus>, lmp_dn_<bus> $/MWh at the first case bus, logq_<component>).
    While running: samples_partial.parquet and estimates_partial.csv after each finished IS family, plain_partial.parquet
    (plain rows so far) about 20 times in the plain stage; removed once samples.parquet is written.
    args.proposal "prod": the production prod + common-mode mixture (sample_common_mix, seeds SEED + 1 / + 2), written to
    results/<case>_is_prod[/<tag>]/ with the same files minus the zone ones. After regenerating
    results/<case>_is_prod/summary.md, rerun `uv run python experiments/is_ratio.py --case <case>`: it appends the IS
    variance-ratio section, which is_main does not write (is_ratio.py reads the _is_prod directory only)."""
    case = args.case
    if args.n < 2 or args.n_plain == 1 or args.n_plain < 0:  # standard errors (ddof = 1), weights and bound maxima need samples
        raise ValueError(f"is_main needs n >= 2 and n_plain >= 2 (or 0: no plain run), got {args.n}, {args.n_plain}")
    spec = gc.CASES[case]
    seed = spec["seed"]
    proposal = getattr(args, "proposal", "zone")
    zopt = dict(seed_weights=getattr(args, "seed_weights", "equal"), pilot_frac=getattr(args, "pilot_frac", iis.PILOT_FRAC),
                floor=getattr(args, "floor", iis.W_FLOOR))
    families = tuple(getattr(args, "families", None) or ("t", "skewt"))
    base = f"{case}_is_zone" if proposal == "zone" else f"{case}_is_prod"
    scarcity, fast_start = getattr(args, "scarcity", "") or None, getattr(args, "fast_start_mw", None) or None
    args.tag = gc.tagged(args.tag, scarcity, fast_start)  # price-model suffix of the output subdirectory
    out = (Path(args.out) if getattr(args, "out", None) else
           gc.ROOT / "results" / base / args.tag if args.tag else gc.ROOT / "results" / base)
    out.mkdir(parents=True, exist_ok=True)
    c, net, zone_all = gc.load_network(case, scarcity, fast_start)
    models = {f: gc.build_model(case, f, c, zone_all) for f in ("t", "skewt")}
    m0 = models["skewt"]
    loaded = m0["loaded"]
    bus = spec["buses"][0]
    col = np.array([int(np.flatnonzero(c.bus_ids == bus)[0])])
    workers = getattr(args, "workers", 1)
    P = shed_proposal(net, c.pd, loaded, m0, seed)
    th, c_sys, n_scan, n_sys, va0, hit_c, pi_c, n_cond = (P[k_] for k_ in ("th", "c_sys", "n_scan", "n_sys", "va0", "hit_c", "pi_c", "n_cond"))
    pa, pb, p_ok, loc, sd_c, scale, t_scan, t_cond, fin, S = (P[k_] for k_ in ("pa", "pb", "p_ok", "loc", "sd_c", "scale", "t_scan", "t_cond", "fin", "S"))
    pd.DataFrame(dict(bus=m0["bus_ids"], threshold_sd=th)).to_parquet(out / "scan.parquet", index=False)
    print(f"scan: {n_scan + n_sys} solves, {t_scan:.0f} s; {len(fin)} buses shed below {iis.SCAN_MAX:g} sd; "
          f"common shift {c_sys:.3g} sd; conditional scan {n_cond} solves, loc {loc:.3g} scale {scale:.3g}", flush=True)
    zs, n_zone, t_zone = None, 0, 0.0
    if proposal == "zone":
        t0 = time.perf_counter()
        zs = iis.zone_scans(net, c.pd, loaded, m0, seed)
        t_zone, n_zone = time.perf_counter() - t0, int(zs["solves"].sum())
        zs.to_parquet(out / "zone_scan.parquet", index=False)
        print(f"zone scans: {n_zone} solves, {t_zone:.0f} s; " + ", ".join(
            f"{r.zone} {r.loc:.2f}" for r in zs.itertuples()), flush=True)
    res, samp, cm = {}, [], {}
    solver = getattr(args, "solver", "monitored")
    mon, pilot = opool.start_solver(net, c.pd, m0, solver, seed)  # pilot from the nominal (skewt) model
    faces = getattr(args, "faces", False)  # face LPs only as a check: the capped price min(LMP, VOLL) is unique where shed > 0
    pool = opool.make_pool(gc.pool_source(case, scarcity, fast_start), workers, pilot["lines"], faces)  # after the scan, so worker start-up doesn't count in the scan time
    if pool is None:
        opool._W.update(net=net, face=DualFace(net) if faces else None, pd=c.pd, mon=mon, init=None, faces=faces)
    try:
        alpha = iis.ALPHA_C if np.isfinite(loc) else 0.0
        block = getattr(args, "block", None) or opool.BLOCK
        assert block % opool.IS_CHUNK == 0 and block % opool.PLAIN_CHUNK == 0, "--block must be a multiple of IS_CHUNK and PLAIN_CHUNK"
        zw = {}
        for fam in families:
            fi = ("t", "skewt").index(fam)
            m = models[fam]
            rng = np.random.default_rng(seed + (7 if proposal == "zone" else 1) + fi)
            t0 = time.perf_counter()
            va = iis.common_direction(m["sd"], m["R"])
            cm[fam] = dict(s_thr=iis.common_threshold(m, c_sys, va[0]), alpha=alpha)
            if proposal == "zone":
                res[f"IS {fam}"], df, zw[fam] = zone_family_run(pool, rng, args.n, m, S, args.nu_q, iis.mix_directions(m, P, zs), va[0],
                                                                loaded, col, block, bus, spec["low_s"], zopt, net.voll)
                res[f"IS {fam}"]["seed"] = seed + 7 + fi
                samp.append(df.assign(run=f"IS {fam}"))
                opool.save_is_partial(out, samp, res)
                print(f"IS {fam}: {args.n} solves, P(shed) {res[f'IS {fam}']['est']:.4g} +- {res[f'IS {fam}']['se']:.2g}, "
                      f"ESS frac {res[f'IS {fam}']['ess_frac']:.3f}, omega2 " + " ".join(f"{o:.3f}" for o in zw[fam]["omega2"]), flush=True)
                continue
            lw_b, comp_b, s_b = [], [], []
            ts = 0.0

            def is_blocks():  # one block at a time; only log w, comp, s are kept besides the solves' outputs
                nonlocal ts
                gen = iis.sample_common_mix_blocks(rng, args.n, m, S, args.nu_q, loc, scale, alpha, va, block=block)
                while True:
                    t2 = time.perf_counter()
                    try:
                        x, lw_, zp_, comp_ = next(gen)
                    except StopIteration:
                        return
                    lw_b.append(lw_), comp_b.append(comp_), s_b.append(zp_ @ va[0])
                    ts += time.perf_counter() - t2
                    yield x
            t0 = time.perf_counter()
            lmp, shed, st, bd = opool.solve_blocks(pool, is_blocks(), loaded, col, col[0], opool.IS_CHUNK, on_block=opool.block_progress(f"IS {fam}", args.n))
            t_wall = time.perf_counter() - t0
            lw, comp, s_is = np.concatenate(lw_b), np.concatenate(comp_b), np.concatenate(s_b)
            f = shed > opool.SHED_TOL
            e_, s_ = iis.is_est(np.exp(lw), np.c_[f, capped_price_cols(lmp[:, 0], bd, net.voll)])
            res[f"IS {fam}"] = dict(est=e_[0], se=s_[0], lam=e_[1], lam_se=s_[1], solves=args.n, seed=seed + 1 + fi, t_sample=ts,
                                    **opool.solve_times(st, args.n), t_face=bd["t_face"], t_wall=t_wall, hits_c=int(f[comp == 1].sum()), **iis.weight_diag(lw, f),
                                    **nest.bound_stats(bd, e_[2:], s_[2:], lmp[:, 0]))
            samp.append(pd.DataFrame(dict(run=f"IS {fam}", sample=np.arange(args.n), comp=comp, s=s_is, log_w=lw,
                                          shed_mw=shed, **{f"lmp_{bus}": lmp[:, 0], f"lmp_up_{bus}": bd["up"],
                                                           f"lmp_dn_{bus}": bd["dn"]})))
            print(f"IS {fam}: {args.n} solves, ESS frac {res[f'IS {fam}']['ess_frac']:.3f}", flush=True)
            opool.save_is_partial(out, samp, res)
        # batched: rows of one standard_normal((n, k)) stream in order, so draws match an unbatched run
        rng = np.random.default_rng(seed + 4)
        if args.n_plain > 0:
            tab0 = cop.shape_table(m0["nu"], m0["g"])
            s_p, t_samp = [], []

            def plain_blocks():  # one PLAIN_BATCH (or block) at a time; solve_blocks queues only that block's chunks
                for lo in range(0, args.n_plain, min(PLAIN_BATCH, block)):
                    t2 = time.perf_counter()
                    xb = cop.copula_sample(rng.standard_normal((min(PLAIN_BATCH, block, args.n_plain - lo), len(m0["sd"]))), m0["b"],
                                          1.0, m0["sd"], m0["R"], tab0, *cop.marg(m0))[0]
                    s_p.append(iis.x_to_s(m0, xb, va0[0]))
                    t_samp.append(time.perf_counter() - t2)
                    yield xb

            t0 = time.perf_counter()
            def save_plain(outs):  # plain rows so far, same columns as the 'plain skewt' rows of samples.parquet
                lm, sh, _, b_ = opool.cat_solves(outs)
                opool.write_atomic(pd.DataFrame(dict(run="plain skewt", sample=np.arange(len(sh)), comp=-1, s=np.concatenate(s_p)[:len(sh)],
                                               log_w=0.0, shed_mw=sh, **{f"lmp_{bus}": lm[:, 0], f"lmp_up_{bus}": b_["up"],
                                                                         f"lmp_dn_{bus}": b_["dn"]})), out / "plain_partial.parquet")

            lmp, shed, st, bd = opool.solve_blocks(pool, plain_blocks(), loaded, col, col[0], opool.PLAIN_CHUNK,
                                             on_block=opool.block_progress("plain skewt", args.n_plain, save=save_plain))
            t_wall = time.perf_counter() - t0
            Pc = capped_price_cols(lmp[:, 0], bd, net.voll)  # (n, 4) $/MWh, capped lambda, up, dn, up - dn
            lam, B = Pc[:, 0], Pc[:, 1:]
            f = shed > opool.SHED_TOL
            p = f.mean()
            res["plain skewt"] = dict(est=p, se=np.sqrt(p * (1 - p) / args.n_plain), lam=lam.mean(),
                                      lam_se=lam.std(ddof=1) / np.sqrt(args.n_plain), solves=args.n_plain, seed=seed + 4,
                                      t_sample=sum(t_samp), **opool.solve_times(st, args.n_plain), t_face=bd["t_face"], t_wall=t_wall, hits=int(f.sum()),
                                      **nest.bound_stats(bd, B.mean(0), B.std(0, ddof=1) / np.sqrt(args.n_plain), lmp[:, 0]))
            samp.append(pd.DataFrame(dict(run="plain skewt", sample=np.arange(args.n_plain), comp=-1, s=np.concatenate(s_p),
                                          log_w=0.0, shed_mw=shed, **{f"lmp_{bus}": lmp[:, 0], f"lmp_up_{bus}": bd["up"],
                                                                      f"lmp_dn_{bus}": bd["dn"]})))
    finally:
        if pool is not None:
            pool.terminate()
    pd.concat(samp, ignore_index=True).to_parquet(out / "samples.parquet", index=False)
    if zw:  # exact mixture weights (the summary prints 3 decimals): log_w2 of the samples is log p / q(omega2), stage 2 only
        (out / "meta.json").write_text(json.dumps({f"IS {fam}": {k_: np.asarray(z[k_]).tolist() for k_ in ("names", "omega1", "omega2", "omega_bar")}
                                                   for fam, z in zw.items()}, indent=1))
    for f_ in ("samples_partial.parquet", "estimates_partial.csv", "plain_partial.parquet"):
        (out / f_).unlink(missing_ok=True)
    L = [f"# Shedding importance sampling, {case} ({spec['dataset']} fits, raw ISO forecast errors)", "",
         f"Scan (forecast-based; forecast error model draws only, no IS or plain samples): single-bus x_j = c sd_j from the forecast, bisection to "
         f"{iis.SCAN_MAX:g}/2^{iis.SCAN_ITERS} sd: {n_scan} solves; {len(fin)} of {len(th)} loaded buses shed below "
         f"{iis.SCAN_MAX:g} sd. Common shift x = c sd at all buses: shedding from c = {c_sys:.3g} sd ({n_sys} solves). "
         f"Conditional common-mode scan (seed {seed + 5}): s on {iis.COND_GRID[0]:g}..{iis.COND_GRID[-1]:g} step "
         f"{iis.COND_GRID[1] - iis.COND_GRID[0]:g}, {iis.COND_M} z_perp draws from p (skewt) shared across s, {n_cond} solves; "
         f"P(shed | s) = " + ", ".join(f"{g:g}: {p_:.2f}" for g, p_ in zip(iis.COND_GRID, pi_c)) + ". "
         f"Probit ML fit to the {n_cond} outcomes: P(shed | s) = Phi({pa:.3g} + {pb:.3g} s)"
         + ("" if p_ok or not np.isfinite(pa) else " (WARNING: the probit fit did not converge)") + ". Ideal s-marginal "
         f"phi(s) Phi(a + b s) on {iis.FINE_GRID[0]:g}..{iis.FINE_GRID[-1]:g} step 0.01: mode {loc:.3g}, sd {sd_c:.3g} "
         f"(floor 0.05). Scan time {t_scan:.0f} s "
         f"(conditional {t_cond:.0f} s). Scan solves total {n_scan + n_sys + n_cond}.",
         f"IS set S (lowest thresholds, at most {iis.S_MAX}): " + (", ".join(f"{b} ({t:.2f} sd)" for b, t in
                                                                zip(m0['bus_ids'][S], th[S])) or "empty (plain MC)"),
         f"Proposal: mixture {iis.DELTA_D:g} p + {1 - iis.DELTA_D:g} ((1 - alpha) q_prod + alpha q_c) (defensive nominal p: "
         f"w <= {1 / iis.DELTA_D:g}). q_prod: 1/nu = max(1/nu_i, 1/{args.nu_q:g}) at S. "
         f"q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) "
         f"replaced by loc + scale t_{iis.NU_C:g} with loc {loc:.3g} = mode, scale {scale:.3g} = {iis.SCALE_C:g} sd "
         f"(both families), z - E[z | s] kept, so the shift pattern is E[z | s] = R v s. For reference, s at the "
         f"deterministic common shift (z_perp = 0): " + ", ".join(f"{f_} {c_['s_thr']:.3g} (alpha {c_['alpha']:g})"
                                                                 for f_, c_ in cm.items())
         + f". alpha = {iis.ALPHA_C:g} when the conditional scan has a hit, else 0 (q_prod alone). log w uses the full "
         f"mixture density. Event: total shed > {opool.SHED_TOL:g} MW. One OPF per sample (sampling solves below; LP solves "
         "in the timing table). " + opool.solver_text(solver, dict(lines=max(r_["lines"] for r_ in res.values()),
                                                             lp=sum(r_["lp"] for r_ in res.values()),
                                                             resolves=sum(r_["resolves"] for r_ in res.values()),
                                                             basis=sum(r_["basis"] for r_ in res.values())), pilot),
         "", f"| run | P(shed) ± se | E[λ{bus}] ± se ($/MWh) | sampling solves | seed | ESS frac | hits (common comp.) | "
         "event ESS | max w | top-1 share |", "|---|---|---|---|---|---|---|---|---|---|"]
    for k_, r in res.items():
        L.append(f"| {k_} | {nest.fmt(r['est'], r['se'])} | {nest.fmt(r['lam'], r['lam_se'])} | {r['solves']} | {r['seed']} | "
                 f"{r.get('ess_frac', 1.0):.3g} | {r['hits']}" + (f" ({r['hits_c']})" if "hits_c" in r else "")
                 + f" | {r.get('event_ess', r['hits']):.3g} | {r.get('max_w', 1.0):.3g} | "
                 f"{r.get('top1', 1 / max(r['hits'], 1)):.3g} |")
    L += ["", nest.cap_text(net.voll, faces, f"lmp_{bus}, lmp_up_{bus}, lmp_dn_{bus} in samples.parquet")]
    L += nest.bound_table(res, bus) if faces else nest.face_off_text()
    if proposal == "zone":
        L += zone_summary(zs, zw, res, spec["low_s"], n_scan + n_sys + n_cond, n_zone, t_zone, args.n, seed, **zopt)
    par = workers > 1
    L += ["", f"Timing ({workers} worker process{'es' if par else ''}; chunks of {opool.IS_CHUNK} IS / {opool.PLAIN_CHUNK} plain "
          "samples, each chunk starting from a cold Gurobi basis and timed as one batch). "
          "Sampling: IS draws all its samples before the solves; plain draws them one batch of "
          f"{PLAIN_BATCH} at a time in the pool's feeder thread while the workers solve, so its solve-phase wall time "
          "includes whatever sampling the solves did not hide. "
          + ("OPF and face LP times are measured inside the workers while all of them run: they are wall-clock "
             "in parallel, inflated by contention, not the serial cost, and summed over workers." if par else "Serial, one process."), "",
          "| run | sampling (s) | solve phase wall (s) | samples / s (solve phase) | OPF time per sample (ms"
          + (", in parallel" if par else "") + ") | slowest chunk (s) | LP solves | re-solves | lines monitored "
          "(max) | face LP time" + (", summed over workers" if par else "") + " (s) |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for k_, r in res.items():
        L.append(f"| {k_} | {r['t_sample']:.1f} | {r['t_wall']:.1f} | {r['solves'] / r['t_wall']:.3g} | "
                 f"{r['ms']:.3g} | {r['t_chunk_max']:.3g} | {r['lp']} | {r['resolves']} | {r['lines']} | {r['t_face']:.1f} |")
    L += ["", "OPF time per sample excludes the warm-start Network.solve calls of the dual-face LPs (monitored path): " + "; ".join(
              f"{k_} {r['ms_warm']:.3g} ms incl. {r['basis']} such solves" for k_, r in res.items()) + ".",
          "Reproducibility: with more than one worker the monitored line set (hence the Gurobi dual vertex at degenerate, shedding samples) depends on "
          "which chunks a worker gets, so E[λ Gurobi] is not exactly reproducible; the statistics built from λ_up and λ_dn are, to solver tolerance."]
    (out / "summary.md").write_text("\n".join(L) + "\n")
    return dict(th=th, S=S, c_sys=c_sys, cm=cm, loc=loc, scale=scale, probit=(pa, pb, p_ok), pi_c=pi_c, n_cond=n_cond, n_scan=n_scan + n_sys, t_scan=t_scan, res=res)


def parser():
    """Command-line parser for the ny / texas2k importance-sampling production run (is_main)."""
    import argparse
    import os
    from lmpsens.quantile import NAMES as QUANTILE_NAMES
    ap = argparse.ArgumentParser(description="Importance-sampling production run for the grid cases (ny, texas2k).")
    ap.add_argument("--case", choices=("ny", "texas2k"), required=True,
                    help="network, dataset fits and bus correlation (experiments/grid_cases)")
    ap.add_argument("--n", type=int, default=100_000, help="IS samples per theta0 run")
    ap.add_argument("--n-plain", type=int, default=1_000_000, help="plain-MC samples")
    ap.add_argument("--nu-q", type=float, default=4.0, help="proposal tail index at S")
    ap.add_argument("--quantile", choices=QUANTILE_NAMES, default=cop.QUANTILE_DEFAULT,
                    help="method for the Jones-Faddy quantiles T_i(z) (lmpsens.quantile)")
    ap.add_argument("--tag", default="", help="write to results/<case>_is_prod/<tag>/")
    gc.add_price_model_args(ap)
    ap.add_argument("--faces", action="store_true", help="also solve the dual-face LPs (lambda_up / lambda_dn) at shedding samples, as a check; statistics use min(LMP, VOLL) either way")
    ap.add_argument("--block", type=int, default=None, help="samples drawn and solved at a time (default grid_cases.BLOCK)")
    ap.add_argument("--workers", type=int, default=min(12, os.cpu_count() - 4),
                    help="processes for the IS and plain-MC OPF solves (the scan stays serial)")
    ap.add_argument("--solver", choices=("monitored", "direct"), default="monitored",
                    help="OPF for the samples, lmpsens.monitored.MonitoredOPF (constraint generation) "
                    "or one direct Network.solve each")
    ap.add_argument("--proposal", choices=("zone", "prod"), default="zone",
                    help="shed proposal; zone = pilot-weighted mixture with per-zone directions "
                    "(results/<case>_is_zone), prod = the production prod + common mixture (results/<case>_is_prod)")
    ap.add_argument("--families", nargs="+", choices=("t", "skewt"), default=None, help="IS families (default both)")
    ap.add_argument("--pilot-frac", type=float, default=iis.PILOT_FRAC, help="zone: pilot share of --n")
    ap.add_argument("--floor", type=float, default=iis.W_FLOOR, help="zone: floor on the pilot-updated component weights")
    ap.add_argument("--seed-weights", choices=("equal", "scan"), default="equal", help="zone: pilot weights")
    return ap


def main(argv=None):
    """Parse arguments, set the quantile method and run is_main."""
    args = parser().parse_args(argv)
    if args.scarcity and args.faces:
        parser().error("--faces is not supported with --scarcity (the dual-face LPs assume the plain model)")
    cop.set_quantile(args.quantile)
    return is_main(args)


if __name__ == "__main__":
    main()
