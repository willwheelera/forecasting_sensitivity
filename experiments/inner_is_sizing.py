"""Sizing of importance-sampled inner draws for the NY battery payoff V_d (bus 1486, c0 the theta0 best threshold) in the high-V draws.
V = q T + (1 - q) b, p = P(lambda > c0), E = E[lambda 1{lambda > c0}], T = E / p, q = 1 - (1 - p)^4, b = 32 ($/day per MWh;
battery_threshold.revenue_from_sums). Test draws: NDRAW draws of the top half of the direction score (inner_se_check.direction_score) of the
200 pooled draws of nested_all_T_corr3 and _s2, chosen at evenly spaced ranks of their R = 1000 plain exceedance rate p (p > 0 only).
Theta of the draws: zone_theta on the original seeds [run seed, 11, 4] (checked against the stored parameters), and the plain samples are
reproduced for the first NCHK samples of one draw (rng [run seed, 12, 4, local draw]) as a check that the IS targets the same distribution.
IS: the shared-design mixture of grid_cases.mix_bus_proposal for the single bus 1486 and event lambda > c0 (scan + pilot at theta0, shared
by every draw), mix_bus_is_draw on the draw: n0 = ALPHA R from p_theta, R - n0 from the mixture, w = p_theta / Q (deterministic mixture,
E[mean(w f)] = E_p[f]). Estimates per replicate: p = mean(w 1{lambda > c0}), E = mean(w lambda 1{lambda > c0}) (unnormalised, the default),
V = revenue_from_sums(p, E); also V_sn with p, E divided by mean(w) (self-normalised). Delta-method se of V from the stratified variance
(grid_cases.strat_mean_var). REPS independent replicates per draw give the IS variance of V directly.
Plain reference: the draw's 1000 stored samples plus --ref-n new plain samples (n_ref in total), because the stored 1000 can miss
shedding (lambda > 1000 $/MWh) at rates ~1e-3. V_ref from the n_ref samples, se by bootstrap (1000 resamples of n_ref); V_1000 from the
stored 1000 only. Plain variance at R: NB resamples of R of the n_ref samples (with replacement).
Timing (serial, one process, no pool): draw generation + OPF solves (solve_lam, no dual-face LPs) of NT plain and NT IS samples at one draw.
    uv run python experiments/inner_is_sizing.py [--reps 50] [--R 100] [--ndraw 8] [--workers 4]
Seeds: SEED = 20263000; IS replicate r of draw d: default_rng([SEED, 60, d, r]); mixture pilot [SEED, 17, 0] (mix_proposal); plain
resamples [SEED, 61, d]; extra plain reference samples (--ref-n, added to the stored 1000) [SEED, 64, d]; timing [SEED, 62] (plain) and [SEED, 63] (IS). Writes results/ny_nested/outer_is/inner_is_sizing.{md,parquet} and inner_is_sizing_meta.parquet (per-draw plain reference),
both saved after every draw; --resume skips draws already saved."""
import argparse
import os
import time

import numpy as np
import pandas as pd

from experiments import battery_threshold as bt
from experiments import grid_cases as gc
from experiments import inner_se_check as ic
from experiments import outer_direction as od
from experiments import outer_is as eo
from experiments import outer_sizing as osz
from experiments import nested as nest
from lmpsens import copula as cop
from lmpsens import inner_is as iis
from lmpsens import nested as lnest
from lmpsens import opfpool as opool
from lmpsens import zone_theta as zth

SEED = 20263000
RUN_SEEDS = (20261900, 20261901)  # nested_all_T_corr3, _s2 (variant 'all', id 4)
ALPHA, NB, NCHK, NT, B_PROD = 0.5, 4000, 40, 1000, 3100
SIGMA_DIST = 18.65  # $/day per MWh, production sigma_dist (strata_K4_R100)
OUT = osz.OUT


def pick_draws(lmp, c0, score, n):
    """(n,) draw indices: top half of score with p > 0, at evenly spaced ranks of p = mean(lmp > c0) (lmp (B, 1000))."""
    p = (lmp > c0).mean(1)
    cand = np.flatnonzero((score >= np.median(score)) & (p > 0))
    cand = cand[np.argsort(p[cand])]
    return cand[np.round(np.linspace(0, len(cand) - 1, n)).astype(int)]


def thetas(m, rc):
    """th dict of the 200 pooled draws (run 1 then run 2, as outer_sizing.load_inner) and max |params - stored|."""
    ths = [zth.zone_theta(np.random.default_rng([s, 11, nest.VARIANT_IDS.index("all")]), m, rc, eo.GROUPS, 100) for s in RUN_SEEDS]
    th = {k: np.concatenate([t[k] for t in ths]) for k in ths[0]}
    stored = pd.concat([od.load_run(t)[0].sort_values("draw") for t in osz.TAGS])[od.PARAMS].to_numpy()
    return th, float(np.abs(eo.theta_params(th, m) - stored).max())


def draw_model(m, th, d):
    """(mi, mod, tab) of draw d as in nested_inner."""
    mi = zth.theta_corr(m, th, d)
    mod = zth.theta_model(mi, th, d)
    return mi, mod, cop.shape_table(mod[2], mod[3])


def plain_x(m, th, d, rng, n):
    """(n, k) MW plain errors of draw d (the nested_inner plain branch, copula family)."""
    mi, mod, tab = draw_model(m, th, d)
    return zth.draw_errors(rng, mi, mod[0], mod[1], tab, np.linalg.cholesky(m["R"]), n)


def is_x(m, th, d, rng, R, prop):
    """x (N, k) MW, w (N,), strat (N,) of one IS replicate of draw d (mix_bus_is_draw through inner_is_draw)."""
    mi, mod, tab = draw_model(m, th, d)
    return iis.inner_is_draw(rng, m, mod, tab, np.linalg.cholesky(m["R"]), R, prop, ALPHA, 4.0, mi)


def is_estimates(lam, W, strat, c0):
    """Per replicate from lam, W (reps, N) ($/MWh, weights): p, E (unnormalised), V, V_sn (self-normalised), V_se (delta method, stratified),
    ess_frac, n_exc, n_shed (lam > 1000), max_w; dict of (reps,) arrays."""
    ex = lam > c0
    f1, f2 = W * ex, W * lam * ex
    p, E, wb = f1.mean(1), f2.mean(1), W.mean(1)
    V = bt.revenue_from_sums(p, E, bt.N_HOURS, bt.BASE)
    N_, ps = bt.N_HOURS, np.maximum(p, 1e-300)  # V = q E / p + (1 - q) b: dV/dE = q / p, dV/dp = q'(p) (E / p - b) - q E / p^2
    q = 1 - (1 - p) ** N_
    gE, gP = q / ps, N_ * (1 - p) ** (N_ - 1) * (E / ps - bt.BASE) - q * E / ps**2
    u = gP[:, None] * f1 + gE[:, None] * f2
    vse = np.sqrt(lnest.strat_mean_var(u[..., None], strat)[..., 0])
    return dict(p=p, E=E, V=V, V_sn=bt.revenue_from_sums(p / wb, E / wb, bt.N_HOURS, bt.BASE), V_se=np.where(p > 0, vse, 0.0),
                ess_frac=W.sum(1) ** 2 / (W**2).sum(1) / W.shape[1], n_exc=ex.sum(1), n_shed=(lam > 1000).sum(1), pshed=(W * (lam > 1000)).mean(1), max_w=W.max(1))


def plain_boot(lam, c0, R, rng, nb=NB):
    """(nb,) V of nb resamples of R of the samples lam (n,) with replacement."""
    s = lam[rng.integers(0, len(lam), (nb, R))]
    ex = s > c0
    return bt.revenue_from_sums(ex.mean(1), (s * ex).mean(1), bt.N_HOURS, bt.BASE)


def serial_timing(m, th, d, prop, R, cols, lines):
    """ms per sample (draw generation, OPF) for NT plain and NT IS samples of draw d, in this process (no pool)."""
    opool._pool_init(gc.pool_source("ny"), None, lines)
    out = {}
    for kind, s in (("plain", 62), ("IS", 63)):
        rng = np.random.default_rng([SEED, s])
        t0 = time.perf_counter()
        x = plain_x(m, th, d, rng, NT) if kind == "plain" else np.concatenate([is_x(m, th, d, rng, R, prop)[0] for _ in range(NT // R)])
        t1 = time.perf_counter()
        iis.solve_lam(None, m, cols, x)
        t2 = time.perf_counter()
        out[kind] = (1e3 * (t1 - t0) / len(x), 1e3 * (t2 - t1) / len(x))
    return out


def summary(df, meta):
    """Per-draw table (DataFrame) from the per-replicate table df and meta (per-draw dict rows)."""
    rows = []
    for d, g in df.groupby("draw", sort=False):
        mt, n = meta[d], len(g)
        Vi, sd = g.V.mean(), g.V.std(ddof=1)
        rows.append(dict(draw=d, n_ref=mt["n_ref"], p_ref=mt["p_ref"], pshed_ref=mt["pshed_ref"], pshed_IS=g.pshed.mean(), V_1000=mt["V_1000"], V_ref=mt["V_ref"], V_ref_se=mt["V_ref_se"], V_IS=Vi, V_IS_se=sd / np.sqrt(n),
                         z=(Vi - mt["V_ref"]) / np.hypot(sd / np.sqrt(n), mt["V_ref_se"]), sd_plain=mt["sd_plain"], sd_IS=sd,
                         ratio=mt["sd_plain"] ** 2 / sd**2, ratio_se=mt["sd_plain"] ** 2 / sd**2 * np.sqrt(2 / (n - 1)),
                         sd_delta=np.sqrt((g.V_se**2).mean()), V_sn=g.V_sn.mean(), sd_sn=g.V_sn.std(ddof=1), ess=g.ess_frac.mean(),
                         floor_IS=(g.p == 0).mean(), floor_plain=mt["floor_plain"], shed_reps=(g.n_shed > 0).mean(),
                         q10_IS=g.V.quantile(0.1), q50_IS=g.V.median(), q90_IS=g.V.quantile(0.9),
                         q10_pl=mt["q10_pl"], q50_pl=mt["q50_pl"], q90_pl=mt["q90_pl"]))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--R", type=int, default=100)
    ap.add_argument("--reps", type=int, default=50)
    ap.add_argument("--ndraw", type=int, default=8)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--tag", default="inner_is_sizing")
    ap.add_argument("--resume", action="store_true", help="keep the draws already in <tag>.parquet (IS) and <tag>_meta.parquet (reference)")
    ap.add_argument("--ref-n", type=int, default=20000, help="new plain samples per draw added to the stored 1000 for the reference and the plain variance")
    args = ap.parse_args()
    t_all = time.perf_counter()
    lmp, c0, _ = osz.load_inner()
    score, _ = ic.direction_score([od.load_run(t)[0].sort_values("draw") for t in osz.TAGS])
    draws = pick_draws(lmp, c0, score, args.ndraw)
    m, rc, spec, c, net = eo.setup()
    th, dev = thetas(m, rc)
    cols = np.array([int(np.flatnonzero(c.bus_ids == 1486)[0])])
    mon, pilot = opool.start_solver(net, c.pd, m, "monitored", spec["seed"])
    pool = opool.make_pool(gc.pool_source("ny"), args.workers, pilot["lines"])
    print(f"draws {draws.tolist()}, theta check max |diff| {dev:.2g}", flush=True)
    try:
        d0 = int(draws[0])
        x = plain_x(m, th, d0, np.random.default_rng([RUN_SEEDS[d0 // 100], 12, nest.VARIANT_IDS.index("all"), d0 % 100]), 1000)[:NCHK]
        chk = float(np.abs(iis.solve_lam(pool, m, cols, x)[0][:, 0] - lmp[d0, :NCHK]).max())
        print(f"plain reproduction, draw {d0}, first {NCHK} samples: max |lmp - stored| {chk:.3g} $/MWh", flush=True)
        def proposal():
            pr = iis.mix_bus_proposal(pool, m, mon.P, pilot["lines"], cols, np.array([c0]), SEED, ALPHA)
            print(f"proposal: scan {pr['n_scan']} solves ({pr['t_scan']:.0f} s), pilot {pr['n_pilot']} ({pr['t_pilot']:.0f} s, "
                  f"{pr['props'][0]['pilot_hits']} hits), K = {len(pr['props'][0]['names'])}", flush=True)
            return pr

        prop = None
        old = pd.read_parquet(OUT / f"{args.tag}.parquet") if args.resume and (OUT / f"{args.tag}.parquet").exists() else None
        mold = pd.read_parquet(OUT / f"{args.tag}_meta.parquet") if args.resume and (OUT / f"{args.tag}_meta.parquet").exists() else None
        rows = [] if old is None else [old[old.draw.isin(draws)]]
        meta = {} if mold is None else {int(r.draw): r._asdict() for r in mold[mold.draw.isin(draws)].itertuples(index=False)}
        done = set() if old is None else set(old.draw.tolist())
        todo = sorted([d for d in draws.tolist() if d not in done or d not in meta], key=lambda d: d not in done)  # reference-only draws first: the pool solves ~10x slower after the mixture scan
        print(f"resume: IS done {sorted(done)}, reference done {sorted(meta)}; to do {todo}", flush=True)
        t0 = time.perf_counter()
        for j, d in enumerate(todo):
            ts = [time.perf_counter()]
            if d not in done:
                prop = proposal() if prop is None else prop
                xs, ws, ss = zip(*[is_x(m, th, d, np.random.default_rng([SEED, 60, d, r]), args.R, prop) for r in range(args.reps)])
                N = len(xs[0])
                ts.append(time.perf_counter())
                lam = iis.solve_lam(pool, m, cols, np.concatenate(xs))[0][:, 0].reshape(args.reps, N)
                est = is_estimates(lam, np.array(ws), ss[0], c0)
                rows.append(pd.DataFrame(dict(draw=d, rep=np.arange(args.reps), R=args.R, N=N, **est)))
                opool.write_atomic(pd.concat(rows, ignore_index=True), OUT / f"{args.tag}.parquet")
            ts.append(time.perf_counter())
            if d not in meta:
                lr = lmp[d]
                if args.ref_n > 0:  # extra plain samples: the stored 1000 can miss shedding at rate ~1e-3
                    xr = plain_x(m, th, d, np.random.default_rng([SEED, 64, d]), args.ref_n)
                    ts.append(time.perf_counter())
                    lr = np.concatenate([lr, iis.solve_lam(pool, m, cols, xr)[0][:, 0]])
                    del xr
                vb = plain_boot(lr, c0, args.R, np.random.default_rng([SEED, 61, d]))
                vr = plain_boot(lr, c0, len(lr), np.random.default_rng([SEED, 61, d, 1]), nb=1000)
                q = np.quantile(vb, [0.1, 0.5, 0.9])
                meta[d] = dict(draw=d, n_ref=len(lr), p_ref=(lr > c0).mean(), pshed_ref=(lr > 1000).mean(),
                               V_1000=float(bt.revenue_curve(lmp[d], np.ones(1000), np.array([c0]))[0]),
                               V_ref=float(bt.revenue_curve(lr, np.ones(len(lr)), np.array([c0]))[0]), V_ref_se=vr.std(ddof=1),
                               sd_plain=vb.std(ddof=1), floor_plain=(vb <= bt.BASE + 1e-9).mean(), q10_pl=q[0], q50_pl=q[1], q90_pl=q[2])
                opool.write_atomic(pd.DataFrame(list(meta.values())), OUT / f"{args.tag}_meta.parquet")
            ts.append(time.perf_counter())
            el = time.perf_counter() - t0
            print(f"{j + 1}/{len(todo)} (#{d}): V_ref {meta[d]['V_ref']:.1f} +- {meta[d]['V_ref_se']:.2f}, plain sd {meta[d]['sd_plain']:.1f}; "
                  f"stage times {np.round(np.diff(ts), 1).tolist()} s; {el:.0f} s, ETA {el / (j + 1) * (len(todo) - j - 1):.0f} s", flush=True)
        prop = proposal() if prop is None else prop
        pr0 = prop["props"][0]
    finally:
        if pool is not None:
            pool.terminate()
    df = pd.concat(rows, ignore_index=True)
    tm = serial_timing(m, th, int(draws[len(draws) // 2]), prop, args.R, cols, pilot["lines"])
    tab = summary(df, meta)
    n_one = prop["n_scan"] + prop["n_pilot"]
    amort = args.R / (args.R + n_one / B_PROD)
    t_pl, t_is = sum(tm["plain"]), sum(tm["IS"])
    med = float(tab.ratio.median())
    sd_med = float(np.median(tab.sd_IS))
    R_need = lambda f: int(np.ceil(args.R * (sd_med / (f * SIGMA_DIST)) ** 2))  # noqa: E731
    L = ["# Inner importance sampling sizing, NY battery payoff V (bus 1486)", "",
         f"c0 = {c0:.2f} $/MWh; V in $/day per MWh. Test draws (pooled index; 0-99 nested_all_T_corr3, 100-199 _s2): {draws.tolist()}, top half of the "
         f"direction score, evenly spaced in p_ref. Theta check: max |params - stored| {dev:.2g}; plain reproduction (draw {d0}, first {NCHK} samples): "
         f"max |lmp - stored| {chk:.3g} $/MWh.",
         f"IS: shared-design mixture (mix_bus_proposal, bus 1486, event lambda > c0, alpha {ALPHA:g}, symmetric t4 components), N = {df.N.iloc[0]} solves "
         f"per replicate (R = {args.R}), {args.reps} replicates per draw. One-off scan {prop['n_scan']} + pilot {prop['n_pilot']} solves "
         f"({prop['t_scan'] + prop['t_pilot']:.0f} s with {args.workers} workers), K = {len(pr0['names'])} components; amortised over {B_PROD} draws: "
         f"{n_one / B_PROD:.2f} solves per draw (factor {amort:.4f} on the variance ratio). Estimates unnormalised (mean(w f)); V_sn self-normalised.",
         f"Plain reference: the 1000 stored plus {args.ref_n} new plain samples per draw (n_ref, seed [SEED, 64, d]); V_ref from them, se by bootstrap; "
         f"V_1000 from the stored 1000 only. Plain sd at R: {NB} resamples of R from the n_ref samples. pshed = P(lambda > 1000 $/MWh), plain and IS. "
         f"z = (V_IS - V_ref) / sqrt(se_IS^2 + se_ref^2). ratio = sd_plain^2 / sd_IS^2 at equal solves (se from the chi-square of the IS variance). "
         f"sd_delta: rms of the per-replicate delta-method se. floor: share of replicates / resamples with no exceedance (V = 32).", "",
         tab.drop(columns=["q10_pl", "q50_pl", "q90_pl", "q10_IS", "q50_IS", "q90_IS"]).to_markdown(index=False, floatfmt=".3g"), "",
         "Quantiles of V_d at R over replicates (IS) and resamples (plain):", "",
         tab[["draw", "p_ref", "V_ref", "q10_IS", "q50_IS", "q90_IS", "q10_pl", "q50_pl", "q90_pl"]].to_markdown(index=False, floatfmt=".3g"), "",
         f"Median variance ratio (equal solves) {med:.3g}; with the scan amortised {med * amort:.3g}. Median sd_IS at R = {args.R}: {sd_med:.3g}.",
         f"Serial timing (one process, draw {int(draws[len(draws) // 2])}, {NT} samples each; ms per sample, draw generation + OPF): plain "
         f"{tm['plain'][0]:.2f} + {tm['plain'][1]:.2f}, IS {tm['IS'][0]:.2f} + {tm['IS'][1]:.2f}; equal-time median ratio {med * amort * t_pl / t_is:.3g}.",
         f"R with IS so the median inner sd is 0.25 / 0.1 sigma_dist (= {SIGMA_DIST}): {R_need(0.25)} / {R_need(0.1)}.",
         f"Total wall time {time.perf_counter() - t_all:.0f} s; OMP_NUM_THREADS={os.environ.get('OMP_NUM_THREADS')}."]
    (OUT / f"{args.tag}.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
