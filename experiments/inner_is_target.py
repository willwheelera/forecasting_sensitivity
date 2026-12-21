"""Inner IS retargeted toward shedding, NY battery payoff V (bus 1486): does it lower the IS variance of V_d in the high-V draws?

Settings at R = 100 inner solves per replicate, REPS = 50 replicates per (draw, setting):
  a       the inner_is_sizing design: mix_bus_proposal for lambda_1486 > c0, alpha 0.5 (replicates reused from inner_is_sizing.parquet, same seeds);
  b_<al>  shared deterministic mixture Q = a0 p_theta + a1 G_shed + a2 G_c0 with fixed counts n0 = round(al R), n_shed = round(FSHED (R - n0)),
          n_c0 = R - n0 - n_shed (a = counts / R). G_shed: mix_proposal components for lambda_1486 > 1000 $/MWh (scan on the shared cmax solves
          of the c0 proposal + 4 bisection steps, pilot of MIX_PILOT draws, omega from the pilot); G_c0: the components of a. Weights
          w = p_theta / Q over the full mixture (gc.shared_sample_z / shared_log_w), so w <= 1 / a0. FSHED = 0.7 (the suggested split).
Estimates as inner_is_sizing.is_estimates (unnormalised p, E -> V; delta-method se from the stratified variance). Reference V_ref, its se and
the plain sd at R from inner_is_sizing_meta.parquet (1000 stored + 20000 new plain samples per draw).
Pools: the scans and pilots run in one pool, which is then terminated; replicate solves use a fresh pool per draw (a pool solves ~10x slower
after the scan's extreme points).
Serial timing (one process): NT samples of draw TIME_DRAW per setting, draw generation + OPF.
    uv run python experiments/inner_is_target.py [--draws 139 93 51] [--alphas 0.5 0.3 0.2] [--workers 4]
Seeds: SEED_T = 20263100. Shedding pilot rng [SEED_T, 17, 0] (mix_proposal); c0 proposal as inner_is_sizing (SEED = 20263000);
replicate r of draw d, setting b_<al>: default_rng([SEED_T, 70, round(100 al), d, r]); timing [SEED_T, 72, setting index].
Writes results/ny_nested/outer_is/inner_is_target.{md,parquet} (per-replicate rows, saved after each (draw, setting); reruns skip saved ones).
"""
import argparse
import os
import time

import numpy as np
import pandas as pd

from experiments import grid_cases as gc
from experiments import inner_is_sizing as iz
from experiments import outer_is as eo
from experiments import outer_sizing as osz
from lmpsens import copula as cop
from lmpsens import inner_is as iis
from lmpsens import opfpool as opool

SEED_T = 20263100
FSHED, THR_SHED, TIME_DRAW = 0.7, 1000.0, 93
OUT = osz.OUT


def target_x(m, th, d, rng, R, props, alpha):
    """x (R, k) MW, w (R,), strat (R,) of one replicate of design b on draw d: fixed counts n0, n_shed, n_c0 from p_theta, G_shed, G_c0
    (props = [shed proposal, c0 proposal], each placed on the draw by mix_place); w = p_theta / Q, Q the count-weighted full mixture."""
    mi, mod, tab = iz.draw_model(m, th, d)
    n0 = int(round(alpha * R))
    ns = int(round(FSHED * (R - n0)))
    places = [(p_["U"],) + iis.mix_place(p_, mi, mod) for p_ in props]
    z, strat, lw = iis.shared_sample_z(rng, n0, [ns, R - n0 - ns], np.linalg.cholesky(mi["R"]), places, [p_["omega"] for p_ in props],
                                      props[0]["nu"])
    return iis.x_from_z(z, mod[0], mod[1], mi["sd"], tab, *cop.marg(mi)), np.exp(lw), strat


def setting_x(m, th, d, rng, R, kind, alpha, prop_a, props_b):
    """One replicate (x, w, strat) of setting kind 'a' (iz.is_x) or 'b' (target_x)."""
    return iz.is_x(m, th, d, rng, R, prop_a) if kind == "a" else target_x(m, th, d, rng, R, props_b, alpha)


def table(df, meta, c0):
    """Per (draw, setting) summary (DataFrame) from the replicate rows df and the reference meta (indexed by draw)."""
    rows = []
    for (d, s), g in df.groupby(["draw", "setting"], sort=False):
        mt, n = meta.loc[d], len(g)
        Vi, sd = g.V.mean(), g.V.std(ddof=1)
        sd_a = df[(df.draw == d) & (df.setting == "a")].V.std(ddof=1)
        rows.append(dict(draw=d, setting=s, V_ref=mt.V_ref, V_ref_se=mt.V_ref_se, V_IS=Vi, V_IS_se=sd / np.sqrt(n),
                         z=(Vi - mt.V_ref) / np.hypot(sd / np.sqrt(n), mt.V_ref_se), sd_IS=sd, ratio_plain=mt.sd_plain**2 / sd**2,
                         ratio_a=sd_a**2 / sd**2, ratio_se_rel=np.sqrt(2 / (n - 1)), ess=g.ess_frac.mean(), max_w=g.max_w.max(),
                         shed_per100=100 * (g.n_shed / g.N).mean(), modest_per100=100 * ((g.n_exc - g.n_shed) / g.N).mean()))
    return pd.DataFrame(rows)


def main():
    t_all = time.perf_counter()
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--draws", type=int, nargs="+", default=[139, 93, 51])
    ap.add_argument("--alphas", type=float, nargs="+", default=[0.5, 0.3, 0.2])
    ap.add_argument("--R", type=int, default=100)
    ap.add_argument("--reps", type=int, default=50)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--tag", default="inner_is_target")
    args = ap.parse_args()
    lmp, c0, _ = osz.load_inner()
    meta = pd.read_parquet(OUT / "inner_is_sizing_meta.parquet").set_index("draw")
    old_a = pd.read_parquet(OUT / "inner_is_sizing.parquet")
    m, rc, spec, c, net = eo.setup()
    th, _ = iz.thetas(m, rc)
    cols = np.array([int(np.flatnonzero(c.bus_ids == 1486)[0])])
    mon, pilot = opool.start_solver(net, c.pd, m, "monitored", spec["seed"])
    settings = [("a", iz.ALPHA)] + [("b", a) for a in args.alphas]
    name = lambda k, a: "a" if k == "a" else f"b_{a:g}"  # noqa: E731
    path = OUT / f"{args.tag}.parquet"
    rows = [pd.read_parquet(path)] if path.exists() else []
    done = set() if not rows else set(zip(rows[0].draw, rows[0].setting))

    pool = opool.make_pool(gc.pool_source("ny"), args.workers, pilot["lines"])
    try:
        t0 = time.perf_counter()
        prop_a = iis.mix_bus_proposal(pool, m, mon.P, pilot["lines"], cols, np.array([c0]), iz.SEED, iz.ALPHA)
        t1 = time.perf_counter()
        scan0 = iis.cmax_scan(pool, m, mon.P, pilot["lines"], cols)  # deterministic: the same cmax solves as inside prop_a (not counted again)
        p_shed = iis.mix_proposal(pool, m, mon.P, pilot["lines"], cols, np.array([THR_SHED]), SEED_T, iz.ALPHA, sc=iis.MIXB_SC, bus=0,
                                 scan_iters=iis.MIXB_ITERS, scan0=scan0)
        t2 = time.perf_counter()
    finally:
        pool.terminate()
    props_b = [p_shed, prop_a["props"][0]]
    n_extra = p_shed["n_scan"] + p_shed["n_pilot"]
    print(f"c0 proposal: {prop_a['n_scan']} + {prop_a['n_pilot']} solves ({t1 - t0:.0f} s), K = {len(prop_a['props'][0]['names'])}; shed proposal: "
          f"scan {p_shed['n_scan']} + pilot {p_shed['n_pilot']} solves ({t2 - t1:.0f} s), {p_shed['pilot_hits']} pilot hits, K = {len(p_shed['names'])}",
          flush=True)

    todo = [(d, k, a) for d in args.draws for k, a in settings if (d, name(k, a)) not in done]
    t0 = time.perf_counter()
    for j, d in enumerate(args.draws):
        mine = [t for t in todo if t[0] == d]
        if not mine:
            continue
        tp = time.perf_counter()
        pool = opool.make_pool(gc.pool_source("ny"), args.workers, pilot["lines"])  # fresh per draw: solving extreme points slows the workers down
        tp = time.perf_counter() - tp
        try:
            for d_, k, a in mine:
                ts = time.perf_counter()
                if k == "a" and d in set(old_a.draw):  # same proposal and seeds as inner_is_sizing: reuse
                    r = old_a[old_a.draw == d].copy()
                else:
                    sid = int(round(100 * a))
                    seeds = ([iz.SEED, 60, d, r_] if k == "a" else [SEED_T, 70, sid, d, r_] for r_ in range(args.reps))
                    xs, ws, ss = zip(*[setting_x(m, th, d, np.random.default_rng(s_), args.R, k, a, prop_a, props_b) for s_ in seeds])
                    lam = iis.solve_lam(pool, m, cols, np.concatenate(xs))[0][:, 0].reshape(args.reps, len(xs[0]))
                    r = pd.DataFrame(dict(draw=d, rep=np.arange(args.reps), R=args.R, N=len(xs[0]), **iz.is_estimates(lam, np.array(ws), ss[0], c0)))
                r["setting"] = name(k, a)
                rows.append(r)
                opool.write_atomic(pd.concat(rows, ignore_index=True), path)
                i = todo.index((d_, k, a)) + 1
                el = time.perf_counter() - t0
                print(f"{i}/{len(todo)} draw {d} {name(k, a)}: V {r.V.mean():.1f} sd {r.V.std(ddof=1):.2f} (V_ref {meta.loc[d].V_ref:.1f}); "
                      f"{time.perf_counter() - ts:.0f} s (pool start {tp:.0f} s); {el:.0f} s, ETA {el / i * (len(todo) - i):.0f} s", flush=True)
        finally:
            pool.terminate()

    opool._pool_init(gc.pool_source("ny"), None, pilot["lines"])
    tm = {}
    for i, (k, a) in enumerate(settings):
        rng = np.random.default_rng([SEED_T, 72, i])
        ts = time.perf_counter()
        x = np.concatenate([setting_x(m, th, TIME_DRAW, rng, args.R, k, a, prop_a, props_b)[0] for _ in range(iz.NT // args.R)])
        tg = time.perf_counter()
        iis.solve_lam(None, m, cols, x)
        tm[name(k, a)] = 1e3 * (tg - ts) / len(x), 1e3 * (time.perf_counter() - tg) / len(x)

    df = pd.concat(rows, ignore_index=True)
    df = df[df.draw.isin(args.draws) & df.setting.isin([name(k, a) for k, a in settings])]
    tab = table(df, meta, c0)
    tab["ms_per_sample"] = tab.setting.map(lambda s: sum(tm[s]))
    tab["ratio_a_time"] = tab.ratio_a * tab.setting.map(lambda s: sum(tm["a"]) / sum(tm[s]))
    L = ["# Inner IS retargeted toward shedding, NY battery payoff V (bus 1486)", "",
         f"c0 = {c0:.2f} $/MWh; V in $/day per MWh; R = {args.R} solves per replicate, {args.reps} replicates per (draw, setting). "
         f"a: lambda > c0 mixture, alpha {iz.ALPHA:g} (inner_is_sizing). b_<alpha>: full deterministic mixture alpha p_theta + {FSHED:g} (1 - alpha) "
         f"G_shed + {1 - FSHED:g} (1 - alpha) G_c0, fixed counts; G_shed placed for lambda > {THR_SHED:g} $/MWh. Weights w = p_theta / Q over the full mixture.",
         f"Shedding proposal: scan {p_shed['n_scan']} + pilot {p_shed['n_pilot']} extra solves ({p_shed['pilot_hits']} pilot hits, K = {len(p_shed['names'])}), "
         f"{n_extra / iz.B_PROD:.2f} solves per draw amortised over {iz.B_PROD} draws "
         f"(on top of a's {prop_a['n_scan']} + {prop_a['n_pilot']}).",
         "Scans and pilots in one pool (terminated after); replicate solves in a fresh pool per draw.",
         "V_ref, V_ref_se and the plain sd at R from inner_is_sizing_meta (21000 plain samples). ratio_plain = sd_plain^2 / sd_IS^2, ratio_a = sd_a^2 / "
         "sd_IS^2 at equal solves (relative se of each ratio ~ ratio_se_rel); ratio_a_time = ratio_a times the serial cost ratio. shed / modest per 100: "
         "raw counts of lambda > 1000 and c0 < lambda <= 1000 per 100 samples.", "",
         tab.to_markdown(index=False, floatfmt=".3g"), "",
         f"Serial ms per sample (draw {TIME_DRAW}, {iz.NT} samples, generation + OPF): "
         + "; ".join(f"{s} {g:.2f} + {o:.2f}" for s, (g, o) in tm.items()) + ".",
         f"Total wall time {time.perf_counter() - t_all:.0f} s; OMP_NUM_THREADS={os.environ.get('OMP_NUM_THREADS')}."]
    (OUT / f"{args.tag}.md").write_text("\n".join(L) + "\n")
    print("\n".join(L[-4:]))


if __name__ == "__main__":
    main()
