"""Nested Monte Carlo entry point for all cases (--case ny, texas2k, case118): bands, inner runs, strata and summaries."""
from experiments import buscorr as bcx
from lmpsens import importance as li
from lmpsens.dcopf import DualFace
from lmpsens.dcopf import capped_lmp
from lmpsens.monitored import MonitoredOPF
from pathlib import Path
import numpy as np
import os
import pandas as pd
import json
import pickle
import shutil
import time
from experiments import grid_cases as gc
from experiments import is_prod as isp
from lmpsens import copula as cop
from lmpsens.quantile import NAMES as QUANTILE_NAMES
from lmpsens import estimators as lest
from lmpsens import inner_is as iis
from lmpsens import nested as lnest
from lmpsens import opfpool as opool
import lmpsens.outer_strata
from lmpsens import zone_theta as zth


FD_H0, FD_TOL, FD_FLOOR = 1.0, 0.01, 1e-3  # lmp_up/dn finite differences: MW, $/MWh, MW


# tangent step of the nug direction (refits at nug0 -/+ NUG_H); nug0 and the range ends per case: nug_cfg
NUG_H = bcx.ADOPT_NUG_H


def curve_dir(m, cp1, cp0, den):
    """Direction (dls (k,), dmu (k,) MW, dR (k, k)) from the bus parameters at cp0 to those at cp1 per unit curve
    parameter: (log sd, mean, R)(cp1) - (cp0), divided by den; mean = mu + fit_mean sd, fit_mean at each cp (it scales with
    bias_scale, zone_theta.bus_params; mu alone for moment-matched marginals)."""
    p1, p0 = (zth.bus_params(m["km"], m["load"], m["zone"], m["Z"], cp, m["sd_frac"], m["b_zone"], m.get("fit_mean_zone"))
              for cp in (cp1, cp0))
    loc1, loc0 = (p.get("fit_mean", 0.0) for p in (p1, p0))
    dmean = p1["mu"] + loc1 * p1["sd"] - p0["mu"] - loc0 * p0["sd"]
    return dict(dls=np.log(p1["sd"] / p0["sd"]) / den, dmu=dmean / den, dR=(p1["R"] - p0["R"]) / den)


def nug_dirs(m):
    """Directions along the equal-fit curve theta(nug) (refits of corr_params): nug, the tangent per unit nug from
    the nug0 -/+ NUG_H refits; nug_up / nug_dn, the secants theta(band[1]) - theta0 and theta(band[0]) -
    theta0 (per unit secant)."""
    cp = lambda v: gc.corr_params(m["case"], m["zones"], v)  # noqa: E731
    nug0, band = gc.nug_cfg(m["case"])
    c0 = cp(nug0)
    return {"nug": curve_dir(m, cp(nug0 + NUG_H), cp(nug0 - NUG_H), 2 * NUG_H),
            "nug_up": curve_dir(m, cp(band[1]), c0, 1.0), "nug_dn": curve_dir(m, cp(band[0]), c0, 1.0)}


def dir_score(parts, sd, d, Rinv):
    """(n,) score along the bus-parameter direction d (dls (k,) dlog sd, dmu (k,) MW, dR (k, k)) from per-bus parts
    (bias, spread, Rz (n, k)), sd (k,) MW, R^-1 (k, k): spread @ dls + bias @ (dmu / sd) + 1/2 Rz dR Rz^T
    - 1/2 tr(R^-1 dR) (spread at fixed mean, bias per unit mean / sd; the normal scores z are fixed by the
    marginals)."""
    Rz = parts["Rz"]
    return (parts["spread"] @ d["dls"] + parts["bias"] @ (d["dmu"] / sd)
            + 0.5 * np.einsum("nk,nk->n", Rz @ d["dR"], Rz) - 0.5 * np.sum(Rinv * d["dR"]))


def onehot(zone, Z):
    """(k, Z) bus-to-zone indicator."""
    return (np.asarray(zone)[:, None] == np.arange(Z)).astype(float)


def group_scores(m, parts, dirs):
    """dict group -> (n, P) scores: bias per zone (b_z, bus scores times c_z summed), spread / tail / skew per zone
    (bus scores summed), and one scalar score (n, 1) per direction in dirs (dir_score: rho in the logit-beta shift, nug tangent,
    nug_up / nug_dn secants)."""
    H = onehot(m["zone"], m["Z"])
    out = {"bias": (parts["bias"] @ H) * m["bias_scale"], "spread": parts["spread"] @ H}
    for g in ("tail", "skew"):
        if g in parts and (g == "tail" or m["family"] == "skewt"):
            out[g] = parts[g] @ H
    Rinv = m["Rinv"] if "Rinv" in m else np.linalg.inv(m["R"])
    for g, d in dirs.items():
        out[g] = dir_score(parts, m["sd"], d, Rinv)[:, None]
    return out


def bands(S, m, rc, fc, batch=4000, **kw):
    """cn.band per group on stored scores S (dict group -> (n, P)): bias Cov Delta_b^2 C, zone groups equicorrelated
    (Delta, r), scalar groups with the steps rc['step']: rho dt (linear) plus rho_up / rho_dn on the same
    scores with the exact (secant) steps to +Delta_z / -Delta_z; nug, nug_up, nug_dn. Returns dict group -> interval.
    kw go to cn.band (e.g. return_infl=True, return_cov=True for the gradient vectors and Sigma)."""
    n = len(fc)
    out = {}
    for g, Sg in S.items():
        sc = lambda lo, hi, Sg=Sg: Sg[lo:hi]
        if g == "bias":
            out[g] = lest.band_cov(sc, n, fc, rc["delta"]["bias"] ** 2 * rc["C"], batch, **kw)
        elif g in rc["step"]:
            for g_ in ((g, f"{g}_up", f"{g}_dn") if g == "rho" else (g,)):
                out[g_] = lest.band(sc, n, fc, np.array([abs(rc["step"][g_])]), 0.0, batch, **kw)
        else:
            out[g] = lest.band(sc, n, fc, np.full(Sg.shape[1], rc["delta"][g]), rc["r"][g], batch, **kw)
    return out


def nug_arms(m, rc):
    """The two models of the paired (common random numbers) nug slope: nug0 -/+ h on the equal-fit curve (cp_at_nug of
    nug_grid, theta_corr), h = Delta_nug = (hi - lo) / sqrt(12) clipped so both arms stay in the range. Returns h, (m_dn,
    m_up)."""
    nug0, (lo, hi) = gc.nug_cfg(m["case"])
    h = min(rc["delta"]["nug"], hi - nug0, nug0 - lo)
    nug = np.array([nug0 - h, nug0 + h])
    ell, share = zth.cp_at_nug(gc.nug_grid(m["case"]), nug, m["zones"])
    th = dict(nug=nug, ell=ell, share=share)
    return h, tuple(zth.theta_corr(m, th, j) for j in range(2))


def arm_errors(w, m, tab=None):
    """Errors (n, k) MW of model m from standard normals w (n, k), as `sample` (b = model b, s = 1): the same w through
    every arm gives common random numbers. tab: cn.shape_table(m nu, g), computed if None (copula families)."""
    if m["family"] == "gauss":
        return m["mu"] + (w @ np.linalg.cholesky(m["R"]).T) * m["sd"]
    tab = cop.shape_table(m["nu"], m["g"]) if tab is None else tab
    return cop.copula_sample(w, m["b"], 1.0, m["sd"], m["R"], tab, *cop.marg(m))[0]


def with_tail(F, thr, L):
    """Statistic means (Q + L,) and centred per-sample influences (n, Q + L) of F (n, Q) (columns L:2L the P, last L the
    excess (lambda - c)+), with the tail means T = c + E / P appended: influence (e - E - (T - c)(p - P)) / P (delta method
    of the ratio; NaN where P = 0)."""
    Fm = F.mean(0)
    E, P = Fm[-L:], Fm[L:2 * L]
    with np.errstate(divide="ignore", invalid="ignore"):
        T = thr + E / P
        psi = (F[:, -L:] - E - (T - thr) * (F[:, L:2 * L] - P)) / P
    return np.concatenate([Fm, T]), np.concatenate([F - Fm, psi], 1)


def crn_band(Fd, Fu, h, delta, thr=None, L=None):
    """Interval row of a scalar parameter from paired samples: Fd, Fu (n, Q) statistics at theta0 -/+ h on common random
    numbers; with thr, L the tail means appended (with_tail). Signed slope times step g = (Qbar_u - Qbar_d) / (2h) delta
    (central secant), se from the paired differences of the influences; B2 = g^2 - se^2 (unbiased), se_B2 =
    sqrt(4 max(B2, 0) se^2 + 2 se^4), B = sqrt(max(B2, 0)), se_B = se_B2 / (2B). Returns dict as cn.band (B, se_B, B2,
    se_B2, noise, G, se_G) of (Q,) arrays."""
    n = len(Fd)
    if thr is None:
        (md, Id), (mu_, Iu) = ((F.mean(0), F - F.mean(0)) for F in (Fd, Fu))
    else:
        (md, Id), (mu_, Iu) = (with_tail(F, thr, L) for F in (Fd, Fu))
    c = delta / (2 * h)
    g = (mu_ - md) * c
    se = (Iu - Id).std(0, ddof=1) / np.sqrt(n) * abs(c)
    B2 = g**2 - se**2
    se_B2 = np.sqrt(4 * np.maximum(B2, 0) * se**2 + 2 * se**4)
    B = np.sqrt(np.maximum(B2, 0.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        se_B = np.where(B > 0, se_B2 / (2 * B), np.nan)
    return dict(B=B, se_B=se_B, B2=B2, se_B2=se_B2, noise=se**2, G=g, se_G=se)


def cost_slope(net, load, i, c0, sgn, h0=FD_H0, tol=FD_TOL, floor=FD_FLOOR):
    """One-sided derivative of the optimal cost C at nodal load `load` (N,) MW along sgn * e_i, shed bounds fixed at
    max(load, 0), $/MWh:
    (C(d + sgn h e_i) - C(d)) / (sgn h), with c0 = C(d). Halve h from h0 until the slopes at h and h/2 agree within tol
    (they are then exact: C is piecewise linear); stop before h/2 < floor. Returns (slope at the last h, agreed, solves).
    sgn = +1 gives the right derivative (max over optimal duals), -1 the left (min). A cross-check of DualFace in tests;
    on large cases the cost noise at small h makes it unreliable."""
    e, cap = load.copy(), np.maximum(load, 0.0)

    # shed bounds stay at the sample's load: the extra MW (a battery) is not sheddable, and this is the derivative
    # the balance-row dual measures, so lambda_dn <= Gurobi lambda <= lambda_up
    def slope(h):
        e[i] = load[i] + sgn * h
        return (net.solve(e, shed_cap=cap).cost - c0) / (sgn * h)

    h, a, k = h0, slope(h0), 1
    while True:
        b, k = slope(h / 2), k + 1
        if abs(a - b) <= tol:
            return b, True, k
        h, a = h / 2, b
        if h / 2 < floor:
            return b, False, k


def fmt(v, s=None, d=3):
    return f"{v:.{d}g}" if s is None or not np.isfinite(s) else f"{v:.{d}g} ± {s:.2g}"


def fmt_band(r):
    """Interval cell: B ± se and B² ± se; when B² < 0 (noise exceeds the signal) B² ± se and the bound
    B < sqrt(max(B² + 2 se_B², 0))."""
    if r.B2 > 0:
        return f"{fmt(r.B, r.se_B)} (B² {fmt(r.B2, r.se_B2)})"
    return f"B² {fmt(r.B2, r.se_B2)}, B < {np.sqrt(max(r.B2 + 2 * r.se_B2, 0.0)):.3g}"


NESTED_GROUPS = ("bias", "spread", "tail", "skew", "rho", "nug")  # groups with a nested (theta draw) run


VARIANT_IDS = ("bias", "spread", "tail", "skew", "all", "rho", "nug")  # a variant's seed index is its position here (not in --nested-variants); 'all' stays at 4


def nested_groups(variant, available):
    """Groups perturbed by a nested variant name: 'all' = every group of NESTED_GROUPS in `available` (the family's
    delta-interval groups, delta.group: no tail for gauss, no skew for gauss / t), else the one group (which must be available)."""
    assert variant in VARIANT_IDS, f"nested variant {variant!r} not in {VARIANT_IDS}"
    ok = tuple(g for g in NESTED_GROUPS if g in set(available))
    assert variant == "all" or variant in ok, f"variant {variant!r} has no delta interval for this family (groups {ok})"
    return ok if variant == "all" else (variant,)


def recap_nested(nested, ns, thr, voll):
    """Nested table with the statistics recomputed on the capped prices min(lmp, voll) from the saved raw samples, no solves.
    nested: nested.parquet (rows ordered quantity-major, then draw; quantities in the order of capped_statistics(excess=True)
    columns, then the T rows), ns: nested_samples.parquet (lmp0.., lmp_up, lmp_dn, shed_mw per (draw, sample)), thr (L,) $/MWh,
    voll $/MWh (inf = raw prices: reproduces nested). Qbar, s2 (and k, sk2 of the T rows) replaced; returns a copy."""
    L = len(thr)
    ns = ns.sort_values(["draw", "sample"])
    B, Rn = ns.draw.nunique(), ns["sample"].nunique()
    lmp = ns[[f"lmp{j}" for j in range(L)]].to_numpy().reshape(B, Rn, L)
    F = lnest.capped_statistics(lmp.reshape(B * Rn, L), ns.shed_mw.to_numpy(), ns.lmp_up.to_numpy().astype(float),
                          ns.lmp_dn.to_numpy().astype(float), thr, voll, excess=True).reshape(B, Rn, -1)  # (B, R, Q)
    Qb, S2 = F.mean(1), F.var(1, ddof=1)
    T, s2T = lnest.tail_mean_draws(Qb[:, -L:], Qb[:, L:2 * L], lnest.exceeder_variance(F, L), Rn, thr)
    k, sk2 = np.rint(Rn * Qb[:, L:2 * L]), lnest.exceeder_variance(F, L)
    Qall, Sall = np.column_stack([Qb, T]), np.column_stack([S2, s2T])
    out = nested.copy()
    names = list(dict.fromkeys(nested.q))
    assert len(names) == Qall.shape[1], (len(names), Qall.shape)
    for j, q in enumerate(names):
        m = (out.q == q).to_numpy()
        o = np.argsort(out.loc[m, "draw"].to_numpy(), kind="stable")
        idx = np.flatnonzero(m)[o]
        out.iloc[idx, out.columns.get_loc("Qbar")] = Qall[:, j]
        out.iloc[idx, out.columns.get_loc("s2")] = Sall[:, j]
        if q.startswith("T(") and "k" in out:
            out.iloc[idx, out.columns.get_loc("k")] = k[:, j - Qb.shape[1]]
            out.iloc[idx, out.columns.get_loc("sk2")] = sk2[:, j - Qb.shape[1]]
    return out


def inner_errors(ctx, i):
    """Inner samples of theta draw i (rng [*seed_inner, i]) from ctx = dict(m, th, shapes, Lc, seed_inner, R, ist, quantile) of nested_inner:
    draw_errors from p_thetab, or with ist inner_is_draw. ctx["R"] is an int or a per-draw (B,) array. Returns x (R or N, k) MW, w (N,) and comp (N,) (None without ist)."""
    m, th, ist = ctx["m"], ctx["th"], ctx["ist"]
    if ctx["quantile"] is not None and (cop.QUANTILE is None or cop.QUANTILE.name != ctx["quantile"]):
        cop.set_quantile(ctx["quantile"])  # a spawned worker starts with the default method; use the caller's
    mi = zth.theta_corr(m, th, i)  # per-draw sd, R, bias scale when rho / nug are drawn
    mod = zth.theta_model(mi, th, i)
    if m["family"] == "gauss":
        tab = None
    elif ctx["shapes"]:
        tab = cop.shape_table(mod[2], mod[3])
    else:  # theta0's shapes for every draw: built once per process and kept in ctx
        if ctx.get("tab0") is None:
            ctx["tab0"] = cop.shape_table(m["nu"], m["g"])
        tab = ctx["tab0"]
    rng_i = np.random.default_rng([*ctx["seed_inner"], i])
    R_i = int(ctx["R"]) if np.ndim(ctx["R"]) == 0 else int(ctx["R"][i])  # per-draw R (stratified outer draws: R by stratum)
    if ist is None:
        Li = ctx["Lc"] if mi is m or tab is not None else np.linalg.cholesky(mi["R"])
        return zth.draw_errors(rng_i, mi, mod[0], mod[1], tab, Li, R_i), None, None
    return iis.inner_is_draw(rng_i, m, mod, tab, ctx["Lc"], R_i, ist["prop"], ist["alpha"], ist.get("nu_q", 4.0), mi)


def _inner_chunk(task):
    """Worker task of nested_inner: (ctx, i, loaded, cols, target) -> _solve_chunk's (lmp, shed, st, lb) on draw i's inner_errors, then
    w, comp, t_draw (s, making the samples), t_task (s, the whole task). ctx is the dict itself, or the path of its pickle (pool tasks: it
    holds k x k matrices, tens of MB on texas2k, so each process loads it once and keeps it in _W rather than receiving it per task)."""
    ctx, i, loaded, cols, target = task
    t0 = time.perf_counter()
    if isinstance(ctx, str):
        if opool._W.get("ctx_path") != ctx:
            with open(ctx, "rb") as f:
                opool._W["ctx"], opool._W["ctx_path"] = pickle.load(f), ctx
        ctx = opool._W["ctx"]
    x, w, comp = inner_errors(ctx, i)
    t1 = time.perf_counter()
    out = opool._solve_chunk((x, loaded, cols, target))
    return out + (w, comp, t1 - t0, time.perf_counter() - t0)


def nested_inner(pool, m, th, groups, seed_inner, R, thr, loaded, cols, group_size, cov=False, ist=None, keep=None, samples=None,
                 on_group=None, label=None, counts=None, jk=10, shard_dir=None, resume=False):
    """Solve R errors at each of the draws of th (one worker chunk per draw, group_size draws in flight), reduce each to
    statistic means and variances. Returns Qbar (B, Q), s2 (B, Q) (variance of the R samples, ddof 1), n_solves;
    only the per-draw reductions are kept. Draw i uses np.random.default_rng([*seed_inner, i]). cov=True also returns the
    exceeders' variance sk2 (B, L) (exceeder_variance, NaN if fewer than 2 exceeders) as a fourth value.
    ist = dict(prop=shed_proposal dict, alpha=defensive weight of p_thetab, nu_q=proposal tail index at S (default 4), ref=(Q,) constant to centre the statistics at, default 0; nested_main
    passes the theta0 means Q0): inner samples from q_b = alpha p_thetab +
    (1 - alpha) g_shed (inner_is_draw), statistics weighted by w = p_thetab / q_b (unbiased: Qbar = mean(w F), s2 = var(w F, ddof 1),
    so s2 / R is its variance, F centred at ref: Qbar = ref + mean(w (F - ref))); the fourth value is then a dict with T, s2T, k (B, L) (li.weighted_tail_mean, raw exceeder count
    k) and per draw ess_frac, max_w, frac (B, 4) (share of samples from p_thetab, g's prod, common, nominal parts; mix_bus: (B, 1 + n buses), share
    of the base and of each bus's group, N = n0 + sum n_j samples per draw, the solves counted are B N).
    samples: a list to which (draw indices (g,), lmp (g, R, L) $/MWh, up, dn (g, R) $/MWh at the first bus, shed (g, R) MW is appended per group
    and log w (g, R) with ist (None without); no effect on the draws or statistics.
    keep: a list to which (draw indices (g,), lmp first bus (g, R) $/MWh, shed (g, R) MW, log w (g, R); zeros without ist) is appended per group.
    on_group: called after each group of draws with the outputs so far (the same tuple as the return value, over the first hi draws), so a
    caller can save partial results; label: if given, one progress line per group (draws done, solves, OPF / face time, elapsed, ETA).
    shard_dir: if given, each finished group of draws is saved there (one pickle of its reductions and kept samples, written atomically; with keep, also
    the tidy inner table of the group as parquet) and resume=True reloads the groups already saved instead of solving them, so a killed run continues
    and gives exactly the results of an uninterrupted one (draw i depends only on its seeds); a meta.json guards seeds, B, R and group_size.
    Statistics use the capped price min(lmp, m["voll"]) (capped_statistics; raw if m has no "voll"); samples and keep hold the raw solver LMP."""
    Bn, Lc = len(th["b_zone"]), np.linalg.cholesky(m["R"])
    shapes = bool({"tail", "skew"} & set(groups)) and m["family"] != "gauss"
    # the draws' inner samples are made in the workers (inner_errors, seeds [*seed_inner, i] as before), not here while they idle
    ctx = dict(m=m, th=th, shapes=shapes, Lc=Lc, seed_inner=list(seed_inner), R=R, ist=ist, quantile=None if cop.QUANTILE is None else cop.QUANTILE.name)
    if pool is not None:  # pool tasks carry only the path: each worker loads ctx once (_inner_chunk)
        import tempfile
        import uuid

        # a unique name per call: workers key their cached ctx on the path, so a reused name must never mean a stale ctx
        fd, ctx_path = tempfile.mkstemp(suffix=".pkl", prefix=f"nested_inner_ctx_{uuid.uuid4().hex}_")
        with os.fdopen(fd, "wb") as f:
            pickle.dump(ctx, f, protocol=pickle.HIGHEST_PROTOCOL)
        ctx = ctx_path
    try:
        return _nested_groups(pool, ctx, Bn, R, thr, loaded, cols, group_size, cov, ist, keep, samples, on_group, label,
                              m.get("voll", np.inf), counts, jk, shard_dir, resume,
                              dict(seed=list(seed_inner), B=Bn, R=int(np.sum(R)), group_size=group_size))  # explicit raw prices when m has no voll
    finally:
        if pool is not None:
            os.remove(ctx_path)


def is_mean_var(F, W, ref, R, strat=None):
    """Inner IS estimate of the mean of each statistic for g draws: F (g, N, Q) statistics, W (g, N) weights p_theta / Q, ref (Q,) or 0 the constant to
    centre at (E_q[w] = 1, so centring keeps Qbar unbiased and removes the weights' spread from near-constant statistics), R nominal inner size,
    strat (N,) fixed-count stratum labels or None. Qbar = ref + mean(w (F - ref)) (g, Q); s2 (g, Q) with s2 / R = variance of Qbar
    (sample variance of w (F - ref) if strat is None, else R times the stratified variance strat_mean_var)."""
    Fw = (F - ref) * W[..., None]
    return Fw.mean(1) + ref, (Fw.var(1, ddof=1) if strat is None else R * lnest.strat_mean_var(Fw, strat))


def _nested_groups(pool, ctx, Bn, R, thr, loaded, cols, group_size, cov, ist, keep, samples, on_group, label, voll, counts=None, jk=10,
                   shard_dir=None, resume=False, meta=None):
    """nested_inner's loop over groups of draws, with ctx its dict or the path of its pickle (see _inner_chunk). counts: dict
    updated in place with the solver counters lp and direct (MonitoredOPF samples solved directly on the full network).
    R: int, or a per-draw (Bn,) array (stratified outer draws); a group's draws are then reduced in subgroups of equal sample
    count and the outputs put back in draw order. shard_dir, resume, meta: see nested_inner (meta = dict checked against shard_dir/meta.json)."""
    Qb, S2, SEP, solves, EX, IDX = [], [], [], 0, [], []
    n_replayed = 0
    if shard_dir is not None:
        shard_dir = Path(shard_dir)
        shard_dir.mkdir(parents=True, exist_ok=True)
        mp = shard_dir / "meta.json"
        if resume and mp.exists():
            assert json.loads(mp.read_text()) == meta, f"--resume: {mp} differs from this run (seed, B, R or group size)"
        else:  # a fresh run drops the shards of an earlier one
            for f_ in shard_dir.iterdir():
                f_.unlink()
            mp.write_text(json.dumps(meta))
        resume = resume and any(shard_dir.glob("g*.pkl"))
    L = len(thr)
    Rv = np.broadcast_to(np.asarray(R), (Bn,))
    t_start, t_opf, t_face, n_gated, t_draw, t_task = time.perf_counter(), 0.0, 0.0, 0, 0.0, 0.0

    def result():
        o_ = np.argsort(np.concatenate(IDX), kind="stable")
        out = np.concatenate(Qb)[o_], np.concatenate(S2)[o_], solves
        if ist is not None:
            return out + ({k_: np.concatenate([e[k_] for e in EX])[o_] for k_ in EX[0]},)
        return out + (np.concatenate(SEP)[o_],) if cov else out

    def _reduce(idx, outs, R):
        """Reduce one subgroup: draws idx (g,), their _inner_chunk outputs, nominal R (S2 and s2T are stored as R var)."""
        nonlocal solves, t_opf, t_face, n_gated
        ws, comps = [o[4] for o in outs], [o[5] for o in outs]
        Rn = len(outs[0][1])  # samples per draw: R, or N = n0 + sum n_j with the shared design (mix_bus)
        strat = comps[0] if ist is not None and ist["prop"].get("kind") == "mix_bus" else None  # fixed counts: same strata for every draw
        lmp, shed, st, lb = opool.merge_solves([o[:4] for o in outs], cols)
        if counts is not None:
            for k_ in ("lp", "direct", *opool.SCARCE_KEYS):
                if k_ in st or k_ in ("lp", "direct"):
                    counts[k_] = counts.get(k_, 0) + int(st.get(k_, 0))
        F = lnest.capped_statistics(lmp, shed, lb["up"], lb["dn"], thr, voll, excess=True).reshape(len(outs), Rn, -1)
        if samples is not None:
            g_ = len(outs)
            samples.append((idx, lmp.reshape(g_, Rn, -1), lb["up"].reshape(g_, Rn), lb["dn"].reshape(g_, Rn), shed.reshape(g_, Rn),
                            np.log(np.array(ws)) if ist is not None else None))
        if keep is not None:
            keep.append((idx, lmp[:, 0].reshape(len(outs), Rn), shed.reshape(len(outs), Rn),
                         (np.log(np.array(ws)) if ist is not None else np.zeros((len(outs), Rn))),
                         *((lb["rprice"].reshape(len(outs), Rn),) if "rprice" in lb else ())))
        if ist is not None:
            W = np.array(ws)  # (g, N)
            if strat is None:
                tm = li.weighted_tail_mean(W.T[..., None], np.moveaxis(F[..., :L], 1, 0), thr)  # (R, g, .) in, (g, L) out; lmp = first L columns of F
            else:  # stratified delta-method variance (unbiased under fixed counts), stored as R var(T) so that s2 / R stays var(T_b)
                tm = lnest.strat_tail_mean(W, F[..., :L], thr, strat)
                tm = (tm[0], R * tm[1], tm[2])
            exc = F[..., :L] > thr  # (g, N, L)
            with np.errstate(divide="ignore", invalid="ignore"):  # Kish effective count of the exceeders: (sum w 1)^2 / sum w^2 1
                k_eff = np.where(tm[2] > 0, (W[..., None] * exc).sum(1) ** 2 / (W[..., None] ** 2 * exc).sum(1), 0.0)
            m2T = (W[..., None] * exc * (F[..., :L] - tm[0][:, None, :]) ** 2).mean(1)  # (g, L) mean(w 1{lam > c} (lam - T)^2), >= 0 per sample (plain_variance_table: / P^2)
            p_zero = (W[..., None] * exc).sum(1) == 0  # (g, L): weighted P_b = 0, T_b = nan (counted, not dropped silently)
            nf = 4 if strat is None else int(strat.max()) + 1  # mix_bus: shares of the base and each bus's group (m + 1 strata)
            gS = lnest.group_tail_sums(W, F[..., :L], thr, np.zeros(Rn, int) if strat is None else strat, jk)  # (g, jk, L) each: sum w 1, sum w lam 1, exceeder count
            EX.append(dict(n=np.full(len(outs), Rn), T=tm[0], m2T=m2T, s2T=tm[1], k=tm[2], gP=gS[0], gL=gS[1], gN=gS[2], k_eff=k_eff, p_zero=p_zero, ess_frac=W.sum(1) ** 2 / (W**2).sum(1) / Rn, max_w=W.max(1), m2=(W[..., None] * F**2).mean(1),  # m2 (g, Q): mean(w F^2) with the weights of Qbar, before centring, for plain_variance_table
                           frac=np.stack([np.bincount(c_, minlength=nf)[:nf] / Rn for c_ in comps])))
            qb_, s2_ = is_mean_var(F, W, ist.get("ref", 0.0), R, strat)
        else:
            qb_, s2_ = F.mean(1), F.var(1, ddof=1)
        Qb.append(qb_)
        S2.append(s2_)
        if cov:
            SEP.append(lnest.exceeder_variance(F if ist is None else (F - ist.get("ref", 0.0)) * W[..., None], L))
        solves += len(outs) * Rn
        t_opf, t_face, n_gated = t_opf + float(np.sum(st["t"])), t_face + lb["t_face"] + st["t_warm"], n_gated + int(lb["gated"].sum())
        IDX.append(idx)

    for lo in range(0, Bn, group_size):
        sh = None if shard_dir is None else shard_dir / f"g{lo:08d}.pkl"
        if resume and sh.exists():  # replay the saved group: its pieces in the order _reduce appended them
            with open(sh, "rb") as f_:
                d_ = pickle.load(f_)
            for lst, key in ((Qb, "Qb"), (S2, "S2"), (SEP, "SEP"), (EX, "EX"), (IDX, "IDX"), (keep, "keep"), (samples, "samples")):
                if lst is not None:
                    lst.extend(d_[key])
            solves += d_["solves"]
            n_replayed += d_["n"]
            for k_, v_ in d_["counts"].items():
                assert counts is not None
                counts[k_] = counts.get(k_, 0) + v_
            continue
        n_before = [len(x) for x in (Qb, S2, SEP, EX, IDX)] + [len(keep or ()), len(samples or ())]
        solves0, counts0 = solves, dict(counts or {})
        tasks = ((ctx, i, loaded, cols, cols[0]) for i in range(lo, min(lo + group_size, Bn)))
        outs_all = list(pool.imap(_inner_chunk, tasks) if pool is not None else map(_inner_chunk, tasks))
        t_draw, t_task = t_draw + sum(o[6] for o in outs_all), t_task + sum(o[7] for o in outs_all)
        n_all = np.array([len(o[1]) for o in outs_all])
        for n_ in dict.fromkeys(n_all.tolist()):  # subgroups of equal sample count, in first-seen order (one subgroup when R is scalar)
            sel = np.flatnonzero(n_all == n_)
            idx, outs = lo + sel, [outs_all[j] for j in sel]
            R = int(Rv[idx[0]])
            assert (Rv[idx] == R).all(), "draws with equal sample count must share R"
            _reduce(idx, outs, R)
        if sh is not None:
            d_ = dict(zip(("Qb", "S2", "SEP", "EX", "IDX"), (x[n_:] for x, n_ in zip((Qb, S2, SEP, EX, IDX), n_before))),
                      keep=(keep or [])[n_before[5]:], samples=(samples or [])[n_before[6]:], solves=solves - solves0, n=len(outs_all),
                      counts={k_: v_ - counts0.get(k_, 0) for k_, v_ in (counts or {}).items()})
            sh.with_suffix(".tmp").write_bytes(pickle.dumps(d_, protocol=pickle.HIGHEST_PROTOCOL))
            sh.with_suffix(".tmp").replace(sh)
            if keep is not None:
                opool.write_atomic(pd.DataFrame(lmpsens.outer_strata.inner_long_table(keep[n_before[5]:])), shard_dir / f"inner_{lo:08d}.parquet")
        if on_group is not None:
            on_group(result())
        if label is not None:
            hi, el = lo + len(outs_all), time.perf_counter() - t_start
            print(f"{label}: draws {hi}/{Bn}, {solves} solves, {el:.0f} s, ETA {el * (Bn - hi) / max(hi - n_replayed, 1):.0f} s; OPF {t_opf:.0f} s, "
                  f"{n_gated} gated, face LPs + warm starts {t_face:.0f} s, inner draws {t_draw:.0f} s, worker tasks {t_task:.0f} s (summed over workers)",
                  flush=True)
    return result()


def theta_matches(a, b, tol=1e-3):
    """True if theta replay `a` (n, P) equals plain-run theta `b` (n, P) to within tol x each column's sd across draws.

    Summer runs differ by about 1e-4 sd from an older script version; a refit differs by far more.
    """
    return bool(np.all(np.abs(a - b) <= tol * b.std(0, ddof=1)))


def strata_basis(plain_dir, m, rc, seed, e_rows, var="all"):
    """Strata basis from a finished plain run (plain_dir: its directory, same case, seed and variant): its per-draw table per,
    latent draws z (B0, D) by plain_latent (checked against the run's per-draw params), and the combined direction u (D,)
    (outer_strata.combined_direction on rows_u = e_rows (the E[λ] rows) + P(shed) + tail means T, with outer_is.latent_gradient).
    Returns dict(per, z, u, beta, B0, rows_u, rows_n = e_rows + P(shed))."""
    from experiments import outer_direction as od
    from experiments import outer_is as eo
    from experiments import outer_strata as es
    vi, groups = VARIANT_IDS.index(var), nested_groups(var, ["bias", "spread", "tail", "skew", "rho", "nug"])
    rc = dict(rc, law=None)  # the plain run was drawn under the yearly law; strata are on the latent z, whatever the law
    ref = pd.read_parquet(Path(plain_dir) / "nested.parquet")
    per = ref[ref.variant == var]
    B0 = int(per.draw.nunique())
    z, th = zth.plain_latent([seed, 11, vi], m, rc, groups, B0, return_theta=True)  # th: the plain zone_theta call
    P0 = per[per.q == e_rows[0]].sort_values("draw")[od.PARAMS].to_numpy()
    assert theta_matches(eo.theta_params(th, m), P0), "strata_from: its draws are not zone_theta([seed, 11, v]) of this case and seed"
    A = eo.latent_gradient(m, rc)[0]
    rows_u = list(e_rows) + ["P(shed)"] + [q for q in per.q.unique() if q.startswith("T(")]
    u, beta = es.combined_direction(per, A, rows_u)
    return dict(per=per, z=z, u=u, beta=beta, B0=B0, rows_u=rows_u, rows_n=list(e_rows) + ["P(shed)"])


def strata_setup(args, m, rc, seed, names, L, var="all"):
    """Stratified design of a nested run from a finished plain run (args.strata_from): strata_basis (u on E[λ], P(shed) and
    tail means T), args.strata_K equal-probability strata on s = u.z and a cost-aware Neyman allocation of args.strata_n draws on
    E[λ] and P(shed) (outer_strata.strata_design, floor min(50, n / 2K) per stratum) with inner sizes args.R_strata.
    Returns dict(u, cuts, W, nh, Rh, S, beta, B0, rows_u, rows_n)."""
    from experiments import outer_strata as es
    b = strata_basis(args.strata_from, m, rc, seed, names[:L], var)
    Rh = np.array([int(x) for x in args.R_strata.split(",")])
    assert len(Rh) == args.strata_K, "--R-strata needs one inner size per stratum"
    cuts, W, nh, S = es.strata_design(b["per"], b["z"], b["u"], args.strata_K, args.strata_n, Rh, b["rows_n"],
                                      floor=min(50, args.strata_n // (2 * args.strata_K)))
    return dict(u=b["u"], cuts=cuts, W=W, nh=nh, Rh=Rh, S=S, beta=b["beta"], B0=b["B0"], rows_u=b["rows_u"], rows_n=b["rows_n"])


def load_sizing(d):
    """The stratum sizing that experiments/size_strata.py wrote into plain run directory d (strata_sizing.json): dict with
    K, n, Rh (K,), nh (K,) and the rule's predicted se."""
    import json
    return json.loads((Path(d) / "strata_sizing.json").read_text())


def apply_sizing(args):
    """--R-strata-from: set args.R_strata, strata_n and strata_K from load_sizing(args.R_strata_from), and args.strata_from to
    that directory if not given."""
    sz = load_sizing(args.R_strata_from)
    if sz.get("stop") and args.resume:  # backup resume of a strata step that never ran: size_strata STOPped, sizes are decided by hand
        print(f"sizing has a STOP ({sz['stop']}); nothing to resume, exiting without solves", flush=True)
        raise SystemExit(0)
    args.R_strata, args.strata_n, args.strata_K = ",".join(str(r) for r in sz["Rh"]), int(sz["n"]), int(sz["K"])
    args.strata_from = args.strata_from or args.R_strata_from
    return args


def nested_runs(args, pool, m, rc, delta, names, thr, loaded, cols, seed, variants, ist=None):
    """Nested runs of nested_main: for each variant, B draws (zone_theta, seed [seed, 11, v]) with R samples each (draw i
    seed [seed, 12, v, i]); returns {variant: (stats DataFrame, per-draw long DataFrame, solves)}. ist (nested_inner): importance-sampled
    inner draws; the per-draw table then has ess_frac, max_w, frac_p, frac_prod, frac_common, frac_nominal (mix_bus: frac_p, frac_bus{j} per test bus, and n_inner = N samples per
    draw), and (with tail_mean) the T rows' k is the raw exceeder count, sk2 NaN."""
    res = {}
    if getattr(args, "strata_from", None) and getattr(args, "strata", None) is None:
        assert list(variants) == ["all"], "stratified outer draws: variant all only"
        args.strata = strata_setup(args, m, rc, seed, names, len(thr))
        if getattr(args, "R_strata_from", None):  # the allocation must be the one size_strata predicted the se of
            assert args.strata["nh"].tolist() == load_sizing(args.R_strata_from)["nh"], "--R-strata-from: n_h differs from its sizing"
        args.B = int(args.strata["nh"].sum())
        if ist is not None and ist["prop"].get("kind") == "mix_bus":  # samples per draw of stratum h, N_h = n0 + sum n_j (for the summary text)
            args.strata["Nh"] = np.array([(lambda c_: c_[0] + c_[1].sum())(iis.mix_bus_counts(int(r_), ist["alpha"], len(ist["prop"]["props"]), ist["prop"].get("fracs")))
                                          for r_ in args.strata["Rh"]])
        print(f"strata: n_h {args.strata['nh'].tolist()}, R_h {args.strata['Rh'].tolist()}, B {args.B}", flush=True)
    for var in variants:
        groups, vi = nested_groups(var, delta.group.unique()), VARIANT_IDS.index(var)
        sd_ = getattr(args, "strata", None)
        if sd_ is None:
            th, Rd, hs, sp, seed_in = zth.zone_theta(np.random.default_rng([seed, 11, vi]), m, rc, groups, args.B), args.R, None, None, [seed, 12, vi]
        else:  # stratified outer draws on s = u.z (outer_strata.stratified_z, interleaved so any prefix is a valid estimate), R by stratum
            from experiments import outer_strata as es
            zs_, hs = es.stratified_z(np.random.default_rng([seed, 31, vi]), sd_["u"], sd_["cuts"], sd_["nh"], interleave=True)
            th, Rd, sp, seed_in = zth.zone_theta(np.random.default_rng([seed, 11, vi]), m, rc, groups, args.B, latent=zs_), np.asarray(sd_["Rh"])[hs], zs_ @ sd_["u"], [seed, 32, vi]
        if "rho_clip" in th and th["rho_clip"].any():  # tail dz beyond the bound of zbar(t): recorded in summary.md
            ic = np.flatnonzero(th["rho_clip"])
            args.rho_clip = dict(getattr(args, "rho_clip", {}), **{var: [(int(i), float(th["dz"][i]), float(th["nug"][i])) for i in ic]})
            print(f"{var}: rho draws clipped at the zbar bound: {args.rho_clip[var]}", flush=True)
        tm = getattr(args, "tail_mean", False)
        keep = [] if getattr(args, "save_inner", False) else None
        smp = [] if getattr(args, "save_nested_samples", False) else None
        z = m["zone"]
        first = np.array([np.flatnonzero(z == k_)[0] for k_ in range(m["Z"])])
        dmu = (th["b_zone"] - m["b_zone"]) @ (m["bias_scale"] * np.bincount(z, m["sd"], minlength=m["Z"]))

        def per_table(got):  # per-draw long table over the draws in got (all B, or the first nb of a partial run)
            Qb, S2, solves = got[:3]
            nb = len(Qb)

            def frame(qn, Q, S, sep=None, m2=None):
                k = len(qn)
                d = dict(variant=var, draw=np.repeat(np.arange(nb), k), q=np.tile(qn, nb),
                         Qbar=Q.ravel(), s2=S.ravel(), R=np.repeat(np.broadcast_to(Rd, (args.B,))[:nb], k),
                         dbias_total_mw=np.repeat(dmu[:nb], k),
                         dbias_zmean=np.repeat((th["b_zone"][:nb] - m["b_zone"]).mean(1), k),
                         dlog_s_zmean=np.repeat(th["log_s"][:nb].mean(1), k),
                         dinv_nu_zmean=np.repeat((th["inv_nu"][:nb] - 1 / m["nu"][first]).mean(1), k),
                         dg_zmean=np.repeat((th["g"][:nb] - m["g"][first]).mean(1), k),
                         dzbar_rho=np.repeat(th.get("dz", np.zeros(args.B))[:nb], k), t_rho=np.repeat(th.get("t", np.zeros(args.B))[:nb], k),
                         nug=np.repeat(th.get("nug", np.full(args.B, m["nug"]))[:nb], k))
                if tm:
                    d["k"] = np.full(Q.size, np.nan) if sep is None else np.rint(np.broadcast_to(Rd, (args.B,))[:nb, None] * sep[0]).ravel()
                    d["sk2"] = np.full(Q.size, np.nan) if sep is None else sep[1].ravel()
                if ist is not None:
                    ex = got[3]
                    fr = ex["frac"]
                    fnames = (["frac_p"] + [f"frac_bus{j}" for j in range(fr.shape[1] - 1)] if ist["prop"].get("kind") == "mix_bus"
                              else ["frac_p", "frac_prod", "frac_common", "frac_nominal"])
                    for nm, col in [("ess_frac", ex["ess_frac"]), ("max_w", ex["max_w"])] + list(zip(fnames, fr.T)):
                        d[nm] = np.repeat(col, k)
                    if ist["prop"].get("kind") == "mix_bus":  # samples solved per draw (N = n0 + sum n_j); R stays the nominal R of s2 / R
                        d["n_inner"] = np.repeat(ex["n"], k)
                if ist is not None:  # weighted second moment mean(w F^2) of each statistic (T rows: mean(w 1{lam > c} (lam - T)^2), for plain_variance_table)
                    d["m2"] = np.full(Q.size, np.nan) if m2 is None else m2.ravel()
                if hs is not None:
                    d["stratum"], d["u_proj"] = np.repeat(hs[:nb], k), np.repeat(sp[:nb], k)
                return pd.DataFrame(d)
            per = frame(names, Qb, S2, m2=got[3]["m2"] if ist is not None else None)
            if tm:  # T rows: Qbar = T_b, s2 = per-sample ratio variance (s2 / R = variance of T_b), k = exceeders per draw, sk2 = their variance (NaN if k < 2)
                L = len(thr)
                if ist is None:
                    T, s2T = lnest.tail_mean_draws(Qb[:, -L:], Qb[:, L:2 * L], got[3], np.broadcast_to(Rd, (args.B,))[:len(Qb), None], thr)
                    per = pd.concat([per, frame(tail_names(names, L), T, s2T, (Qb[:, L:2 * L], got[3]))], ignore_index=True)
                else:  # ratio estimate and delta-method variance with the weights (li.weighted_tail_mean); k raw exceeder counts
                    ex = got[3]
                    sep = (ex["k"] / np.broadcast_to(Rd, (args.B,))[:len(ex["k"]), None], np.full(ex["k"].shape, np.nan))
                    fT = frame(tail_names(names, L), ex["T"], ex["s2T"], sep, m2=ex["m2T"].ravel()).assign(k_eff=ex["k_eff"].ravel(), p_zero=ex["p_zero"].ravel(),
                                                                                  **{f"g{p}{i}": ex[f"g{p}"][:, i].ravel() for p in "PLN" for i in range(ex["gP"].shape[1])})
                    per = pd.concat([per, fT], ignore_index=True)
            return per

        got = nested_inner(pool, m, th, groups, seed_in, Rd, thr, loaded, cols,
                           max(2 * getattr(args, "workers", 1), 1), cov=tm and ist is None, ist=ist, keep=keep, samples=smp,
                           label=f"nested {var}", on_group=save_partial(args, [r[1] for r in res.values()], per_table),
                           counts=args.__dict__.setdefault("nested_counts", {}), jk=getattr(args, "jk_groups", 10),
                           shard_dir=None if getattr(args, "partial_path", None) is None else args.partial_path.parent / "nested_shards" / var,
                           resume=getattr(args, "resume", False))
        if smp is not None:  # tidy table, one row per nested sample; lmp<j> = j-th test bus ($/MWh), up / dn at the first bus
            Lb, Rn = smp[0][1].shape[2], smp[0][1].shape[1]
            d_ = np.concatenate([k_[0] for k_ in smp])
            cols_ = {f"lmp{j}": np.concatenate([k_[1][..., j] for k_ in smp]).ravel() for j in range(Lb)}  # float64: prices sit on atoms, so a float32 rounding can flip 1{lmp > c}
            args.sample_rows = getattr(args, "sample_rows", []) + [pd.DataFrame(dict(
                variant=pd.Categorical([var] * (len(d_) * Rn)), draw=np.repeat(d_, Rn).astype(np.int16),
                sample=np.tile(np.arange(Rn), len(d_)).astype(np.int32), **cols_,
                lmp_up=np.concatenate([k_[2] for k_ in smp]).ravel().astype(np.float32),
                lmp_dn=np.concatenate([k_[3] for k_ in smp]).ravel().astype(np.float32),
                shed_mw=np.concatenate([k_[4] for k_ in smp]).ravel().astype(np.float32),
                **({"logw": np.concatenate([k_[5] for k_ in smp]).ravel()} if ist is not None else {})))]  # logw = log (p_thetab / q_b)
        if keep is not None:  # long table: one row per inner sample (draw, sample), first bus only
            args.inner_rows = getattr(args, "inner_rows", []) + [pd.DataFrame(dict(variant=var, **lmpsens.outer_strata.inner_long_table(keep)))]  # n per draw may differ (R_h by stratum)
        Qb, S2, solves = got[:3]
        cross = None
        if rc.get("corr_pairs"):  # linear B of the groups drawn jointly with the draws' correlations (0 solves)
            from experiments import cross_group_effect
            try:
                cross = cross_group_effect.cross_b2(m["case"], names, args.corr_r, groups, tag=args.tag or "")
            except (FileNotFoundError, cross_group_effect.CacheMismatch) as e:  # the cache is built from this run's samples afterwards
                print(f"no correlated linear B (delta_B_corr) yet: {e}; run cross_group_effect.py, then resummarize_nested",
                      flush=True)
        w_ = None if hs is None else (sd_["W"] / np.bincount(hs, minlength=len(sd_["W"])))[hs]
        st = lnest.nested_stats(Qb, S2, Rd, delta, names, groups, cross, w=w_)
        per = per_table(got)
        res[var] = (st, per, solves)
        if ist is not None and ist["prop"].get("kind") == "mix_bus":
            args.n_inner = solves // args.B
        print(f"nested {var}: B {args.B} x " + (f"N {solves // args.B} (= n0 + sum n_j, R = {args.R} nominal)" if ist is not None and ist["prop"].get("kind") == "mix_bus"
              else f"R {args.R}") + f" = {solves} solves", flush=True)
    return res


def to_f32(df):
    """Float32 copy of the per-draw table for writing (accumulation is float64): every float64 column except Qbar and s2, which feed the
    variance subtraction Var(Qbar) - mean(s2) / R and stay float64. Integer ids, seeds and counts are untouched."""
    c = [k for k, t in df.dtypes.items() if t == np.float64 and k not in ("Qbar", "s2", "m2")]
    return df.astype({k: np.float32 for k in c})


def save_partial(args, done, per_table):
    """on_group callback of nested_inner: if args.partial_path is set, write the per-draw tables of the finished variants
    (done) plus the draws finished so far of the current one to it (same schema as nested.parquet), via a temporary file
    and a rename so that a kill mid-write leaves the previous version. Draw i of a variant depends only on its seeds
    ([seed, 11, v] for theta, [seed, 12, v, i] inside), so the partial rows equal the first rows of a full run."""
    path = getattr(args, "partial_path", None)
    if path is None:
        return None

    def save(got):
        opool.write_atomic(to_f32(pd.concat(done + [per_table(got)], ignore_index=True)), path)
    return save


def tail_names(names, L):
    """T statistic names 'T(λ<bus>><c>)' from the P names (columns L:2L) of `names`."""
    return ["T" + n[1:] for n in names[L:2 * L]]


def tail_text(res, tail0):
    """summary.md lines for the T = E[lambda | lambda > c] rows of nested.parquet (tail_mean runs): per variant and bus,
    T0 from the theta0 run, the between-draw sd net of inner noise (cn.nested_variance over the draws with P_b > 0), 5 / 95%
    quantiles and mean of T_b, and the number of draws with P_b = 0 (dropped, T NaN). $/MWh."""
    L = ["", "## Tail mean T = E[λ | λ > c] (nested)", "",
         "T_b = c + Ebar_b / Pbar_b per draw (Ebar: mean of (λ - c)+, Pbar: mean of 1{λ > c}, c the theta0 0.9-quantile "
         "threshold). With k = R Pbar_b exceeders, T_b - c is the mean of their k excesses, exactly unbiased given k > 0 (no "
         "ratio bias); its inner variance is s_k² / k, s_k² the sample variance of λ among the exceeders (stored s2_b = R s_k² / k, "
         "variance of T_b = s2_b / R). With --inner-is T_b is a ratio of weighted means with an O(1/R) bias; the 'corrected' columns use the k-group "
         "jackknife T_jk = k T_b - (k - 1) mean_i T_(-i) (T_(-i): T_b without inner-sample group i, groups = sample rank within its stratum mod k, k = --jk-groups, 10 by default; the sums "
         "are saved in nested.parquet as gP, gL, gN), with inner-noise variance v_jk = (k - 1) / k sum_i (T_(-i) - mean T_(-))^2 in place of s2_b / R. A draw with no exceeder in the whole sample or in some leave-one-out subset has T_jk NaN and is dropped. Draws with k = 1 use the pooled s_k² of the draws with k >= 2; draws with k = 0 have "
         "T NaN and are dropped, which conditions the statistics on k > 0. Both counts are in the table. Units $/MWh.", ""]
    for var, (st, per, solves) in res.items():
        L += [f"### variant {var}", "", "| statistic | T0 | nested sd ± se | q05 | q95 | mean | inner sd (sd/√R) | draws with k = 1 | draws with k = 0 |"
              + (" corrected mean ± se | corrected nested sd ± se |" if ("gP0" in per or "T_h1" in per) else ""),
              "|---|---|---|---|---|---|---|---|---|" + ("---|---|" if ("gP0" in per or "T_h1" in per) else "")]
        for q, d in per[per.q.str.startswith("T(")].groupby("q", sort=False):
            ok = d.Qbar.notna().to_numpy()
            v, se, sig, se_sig = lnest.nested_variance(d.Qbar.to_numpy()[ok, None], d.s2.to_numpy()[ok, None], int(d.R.iloc[0]))
            q05, q95 = np.quantile(d.Qbar[ok], [0.05, 0.95])
            corr = ""
            if lnest.tail_corrected(d) is not None:
                Tc, vc = lnest.tail_corrected(d)
                okc = ok & np.isfinite(Tc)
                _, _, sigc, se_sigc = lnest.nested_variance(Tc[okc, None], vc[okc, None], 1)
                corr = f" {fmt(Tc[okc].mean(), Tc[okc].std(ddof=1) / np.sqrt(okc.sum()))} | {fmt(sigc[0], se_sigc[0])} |"
            L.append(f"| {q} | {fmt(tail0[q])} | {fmt(sig[0], se_sig[0])} | {fmt(q05)} | {fmt(q95)} | {fmt(d.Qbar[ok].mean())} | "
                     f"{fmt(np.sqrt(d.s2[ok].mean() / d.R.iloc[0]))} | {int((d.k == 1).sum())} | {int((~ok).sum())} of {len(ok)} |" + corr)
        L.append("")
    return L


def inner_is_text(res, ist, args):
    """summary.md lines on the importance-sampled inner draws (--inner-is): the proposal, and per variant the mean / min ESS fraction,
    max weight, component shares over the outer draws and, with tail_mean, the min / median over draws of the effective exceeder count."""
    P, a = ist["prop"], ist["alpha"]
    L = ["", "## Inner importance sampling", ""]
    common = (f"Weights w = p_thetab / q_b <= {1 / a:g} with p_thetab the draw's own density (its own R when rho / nug are drawn, "
              f"-log|R| / 2 included); Qbar_b = Q0 + mean(w (F - Q0)), s2_b = var(w (F - Q0)) (unbiased since E_q w = 1; centring at the theta0 means Q0 removes the weights' spread from near-constant statistics such as E[lambda]); "
              "T_b = c + E_b / P_b, E_b = mean(w (lambda - c)+), P_b = mean(w 1{lambda > c}); s2 its linearized ratio variance per sample, var(w [(lambda - c)+ - (T_b - c) 1{lambda > c}], ddof 1) / P_b^2 "
              "(li.weighted_tail_mean; variance of T_b = s2 / R); k the raw exceeder count, sk2 NaN, no draw dropped. "
              "ESS fraction = (sum w)^2 / (R sum w^2) over the R samples of a draw; effective exceeder count = (sum w 1{lambda > c})^2 / sum w^2 1{lambda > c}.")
    if P.get("kind") == "tail":
        L.append(f"Inner samples (R = {args.R} per outer draw) from q_b = alpha p_thetab + (1 - alpha) g_c, alpha = {a:g}, g_c = 1-D tilt of theta0 in the whitened "
                 f"normal-score space (tail_proposal): {len(P['loc'])} direction(s) u (mean of the whitened scores of the {P['n_exc'].tolist()} theta0 errors (of {args.n or args.B * args.R}, kept in memory from the theta0 run) "
                 f"with LMP > c, union over the test buses; one tilt per bus, equal mixture, if the cosine with the union direction is below 0.8, or one per k-means cluster if --tail-clusters K; cosines {np.round(P['cos'], 3).tolist()}), "
                 f"s = u.w ~ t_{P['nu']:g} with location {np.round(P['loc'], 3).tolist()}, scale {np.round(P['scale'], 3).tolist()} (fitted sd x 1.2), orthogonal part N(0, I); "
                 f"applied to the draw's own p_thetab (own whitening, shapes, bias, scale; no chain through theta0): log g_b / p_thetab = log t - log phi exactly. No extra solves for the proposal. " + common)
    elif P.get("kind") == "mix_bus":
        n0, ns = iis.mix_bus_counts(args.R, a, len(P["props"]), P.get("fracs"))
        per_bus = "; ".join(f"test bus {j}: K {len(p_['names'])}, scan {p_['n_scan']}, pilot {p_['n_pilot']} ({p_['pilot_hits']} hits)"
                            for j, p_ in enumerate(P["props"]))
        if getattr(args, "strata", None) is not None:  # R is nominal per stratum: n0 and n_j per R_h
            cnt = [iis.mix_bus_counts(int(r_), a, len(P["props"]), P.get("fracs")) for r_ in args.strata["Rh"]]
            dsg = (f"n0 = {[int(c_[0]) for c_ in cnt]} from p_thetab (round(alpha R_h), alpha = {a:g}, R_h = {np.asarray(args.strata['Rh']).tolist()} by stratum) shared by every test bus, "
                   f"and n_j = {[c_[1].tolist() for c_ in cnt]} from bus j's own")
        else:
            dsg = f"n0 = {n0} from p_thetab (round(alpha R), alpha = {a:g}, R = {args.R}) shared by every test bus, and n_j = {ns.tolist()} from bus j's own"
        L.append(f"Inner samples per outer draw from the shared design (mix_bus_is_draw): {dsg} mixture G_jb = sum_k omega_jk g_jkb (mix_proposal(bus=j), event lambda_j > c_j only, "
                 f"symmetric t_{P['props'][0]['nu']:g} components at scale {P['sc']:g} sd_b(y), {P['scan_iters']} bisection steps; g_jkb as for mix), fixed counts per draw, no draw dropped. "
                 f"Every bus uses all N = {n0 + ns.sum() if getattr(args, 'strata', None) is None else [int(c_[0] + c_[1].sum()) for c_ in cnt]} samples (N_h by stratum for the stratified design) with the deterministic-mixture weights w = p_thetab / Q_b, Q_b = (n0 p_thetab + sum_j n_j G_jb) / N, so w <= N / n0 = {(n0 + ns.sum()) / n0:g}. "
                 f"Inner noise by the stratified formula (strata: the p_thetab samples and each bus's group): var(mean) = sum_s (n_s / N)^2 s_s^2 / n_s, "
                 f"stored as s2_b = R var(mean) so that s2 / R is the variance of Qbar_b; T_b = c + E_b / P_b with the same weights, its variance the stratified variance of "
                 f"w [(lambda - c)+ - (T_b - c) 1{{lambda > c}}] / P_b (strat_tail_mean). Qbar_b = Q0 + mean(w (F - Q0)). "
                 f"Scan and pilot per bus (theta0, not in the per-draw solves below; total {P['n_scan']} scan + {P['n_pilot']} pilot solves, {P['t_scan'] + P['t_pilot']:.0f} s; "
                 f"the cmax solve of every direction is shared by the buses and counted once in the total, not in the per-bus scan counts): {per_bus}. "
                 f"Shares in the table below: 'p_thetab' = base, then each test bus's group. ESS fraction over the N samples.")
    elif P.get("kind") == "mix":
        top =", ".join(f"{P['names'][j]} {P['omega'][j]:.3f}" for j in np.argsort(-P["omega"])[:8])
        L.append(f"Inner samples (R = {args.R} per outer draw) from q_b = alpha p_thetab + (1 - alpha) sum_k omega_k g_kb, alpha = {a:g} (mix_proposal): g_kb replaces "
                 f"y = u_k.z (z the draw's latent normal scores, N(0, R_b)) by loc_kb + {P['sc']:g} sd_b(y) t_{P['nu']:g} and keeps z given y, so g_kb / p_thetab = t / N(y; 0, u'R_b u) exactly. "
                 f"Candidate directions ({P['n_cand']}): every single bus, the total (prop. sd), each zone (indicator), both signs of each line monitored at the start (prop. -/+ sd_i PTDF). "
                 f"Theta0 scan: bisection along the conditional-mean path z = R u y / (u'R u), y up to {iis.MIX_CMAX:g} sd, for the first y with LMP > c at a test bus, {P['n_scan']} solves ({P['t_scan']:.0f} s); "
                 f"kept: the {iis.MIX_NBUS} single buses with the lowest thresholds and every other direction with a finite threshold, {len(P['names'])} components. "
                 f"Per draw loc_kb = u_k . z_b(x*_k), the draw's normal scores of the theta0 MW scan point. omega from one theta0 pilot of {P['n_pilot']} solves ({P['pilot_hits']} hits, {P['t_pilot']:.0f} s; "
                 f"responsibility-attributed weighted hits, floor {iis.MIX_FLOOR:g} / K), the same for every draw; top omega: {top}. Scan and pilot solves are not in the per-draw solves below. " + common)
    else:
        L.append(f"Inner samples (R = {args.R} per outer draw) from q_b = alpha p_thetab + (1 - alpha) g_shed, alpha = {a:g}, g_shed the theta0 "
                 f"shed proposal of is_main (shed_proposal: set S of {len(P['S'])} buses, q_prod 1/nu = max(1/nu_i, 1/{ist['nu_q']:g}) at S, common-mode q_c at loc {P['loc']:.3g}, scale "
                 f"{P['scale']:.3g}; g_shed = {iis.DELTA_D:g} p + {1 - iis.DELTA_D:g} ((1 - {iis.ALPHA_C:g}) q_prod + {iis.ALPHA_C:g} q_c)). " + common
                 + f" The scan is one-off: {P['n_scan'] + P['n_sys'] + P['n_cond']} solves ({P['t_scan']:.0f} s), not in the per-draw solves below.")
    fcols = ["frac_p"] + ([f"frac_bus{j}" for j in range(len(P["props"]))] if P.get("kind") == "mix_bus" else ["frac_prod", "frac_common", "frac_nominal"])
    fhead = ["share p_thetab"] + ([f"share bus {j} group" for j in range(len(P["props"]))] if P.get("kind") == "mix_bus" else ["share g prod", "share g common", "share g nominal"])
    L += ["", "| variant | ESS frac mean (min) | max w (max over draws) | " + " | ".join(fhead) + " | effective exceeders min / median per bus |",
          "|" + "---|" * (len(fcols) + 4)]
    for var, (st, per, solves) in res.items():
        d = per[per.q == per.q.iloc[0]]
        ke = per[per.q.str.startswith("T(")] if "k_eff" in per else None
        kes = "; ".join(f"{q[2:]}: {g_.k_eff.min():.3g} / {g_.k_eff.median():.3g} (P_b = 0 in {int(g_.p_zero.sum())} draws)" for q, g_ in ke.groupby("q", sort=False)) if ke is not None and len(ke) else "n/a"
        L.append(f"| {var} | {d.ess_frac.mean():.3g} ({d.ess_frac.min():.3g}) | {d.max_w.max():.3g} | " + " | ".join(f"{d[c_].mean():.3g}" for c_ in fcols) + f" | {kes} |")
    return L + [""]


def nested_text(res, args, seed, Q0, se_Q, names):
    """summary.md lines for the nested runs: per variant and statistic the nested sd and 5-95% range beside the linear B
    and Q0 -/+ 1.645 B (the linear 5-95% range)."""
    nn = getattr(args, "n_inner", None)  # mix_bus: N = n0 + sum n_j samples per draw
    if getattr(args, "strata", None) is not None:
        ptxt = f"samples per draw N = n0 + sum n_j of the shared design with nominal R_h = {np.asarray(args.strata['Rh']).tolist()} by stratum"
        if args.strata.get("Nh") is not None:  # N varies by stratum: state the actual counts, not a fixed N
            Nh, nh = np.asarray(args.strata["Nh"]), np.asarray(args.strata["nh"])
            ptxt += (f" (N_h = {Nh.tolist()} for n_h = {nh.tolist()} draws; the per-draw N is not fixed: mean {(nh * Nh).sum() / nh.sum():.0f}, range {Nh.min()}-{Nh.max()}; "
                     f"{int((nh * Nh).sum())} inner solves per variant)")
    else:
        ptxt = f"N = {nn} samples (n0 + sum n_j of the shared design; R = {args.R} is nominal; {args.B * nn} solves per variant)" if nn else f"R = {args.R} samples"
    law = (getattr(args, "rc_law", None) or {})
    L = ["", "## Nested runs (true theta draws)", "",
         *([f"Outer law: tracker (--theta-law tracker; results/tracker_range/): bias centre theta0_b, bias range per zone Delta' (tracker error, sd units) = "
            f"{', '.join(f'{z} {d:.3f}' for z, d in zip(law['zones'], law['bias_delta']))} (replaces the scalar yearly Delta_b); log s, 1/nu, g centred at theta0 + "
            f"(tracked fit - raw fit): " + "; ".join(f"{k_} {np.round(v, 3).tolist()}" for k_, v in law['shift'].items()) + "; correlation, the other Deltas and L "
            "stay at their yearly values. The local B table above (delta.parquet) is at the yearly Deltas.", ""] if law else
          ["Outer law: yearly (the Deltas of the table above).", ""]),
         f"B = {args.B} parameter draws x {ptxt}, one OPF solve per sample; theta0 run: Q0 above. Draws: "
         f"zone_theta, bias b_z = theta0 + Delta_b L e (Cov Delta_b^2 C, C measured zone correlation), spread / tail / skew "
         f"per zone with the delta interval's (Delta, r), shapes clipped as case118_nested.clip_shape; rho: zone-mean Fisher z "
         f"change dz ~ N(0, Δz_mean²) mapped to the common logit-beta shift t with zbar(t) - zbar(0) = dz on the draw's own model (at its nug; zbar(t) is bounded, by zbar(beta = 1) above and 0 below, and a dz beyond the bound gets t = ±30, "
         f"beta at 1 or 0, recorded below); nug "
         f"uniform on the equal-fit range with ell and beta interpolated between equal-fit refits (nug_grid.parquet), then beta "
         f"shifted by t; each draw rebuilds the bus sd, correlation and bias scale (Network unchanged). 'all' = bias + spread + "
         f"tail + skew + rho + nug (the groups the family has). Seeds (np.random.default_rng): theta draws [{seed}, 11, v] "
         f"(rho and nug drawn after the other groups, so their draws equal those of a run without rho and nug), "
         f"errors of draw i [{seed}, 12, v, i], v the variant's index in VARIANT_IDS "
         f"{VARIANT_IDS} (run: {args.nested_variants}). "
         + (f"Same-zone errors drawn jointly (--corr-pairs {args.corr_pairs}) with r = "
            f"{ {k_: round(v_, 3) for k_, v_ in args.corr_r.items()} } (cross-tracking corr.parquet, primary, target ii), marginals "
            "unchanged, other pairs independent. Draws changed relative to independent runs: only variants containing at least two paired groups are drawn jointly "
            "(variant all: 1/nu changes; log s only if bias|log_s were correlated, not supported; bias and log s draws are identical, skew unchanged); "
            "single-group variants are unchanged. Correlated pairs are the default on both grids "
            "(--corr-pairs none gives independent draws). "
            if getattr(args, "corr_r", None) is not None else "Groups drawn independently (--corr-pairs none or the case default). ") + f"Spread at fixed b (s multiplies the deviation). The P thresholds are the theta0 "
         "0.9 quantiles, fixed across draws. Statistics are the same as the delta table.",
         "Nested sd = sqrt(max(Var_b(Qbar_b) - mean(s2_b) / R, 0)) (cn.nested_variance, se from the per-draw terms; T rows use v_jk of the jackknife in place of s2_b / R); nested 5-95%: quantiles q05, q95 of the per-draw mean Qbar_b over the B draws (they include the inner noise, "
         "sd about the inner sd column). Linear B = sqrt(sum of the groups' signed B²) of the same groups from the table above "
         "(rho and nug enter with no cross terms; nug from the paired-sample slope, row nug, when the run has it); ± se: the "
         "groups' se(B²) in quadrature over 2B (cross terms' se not included)"
         + ("; with the pairs drawn jointly, B = sqrt(B² (independent) + cross terms), the quadratic form g^T D C D g with the "
            "draws' r (cross_group_effect.cross_b2, debiased like B²; λ_up, λ_dn use the E[λ] gradient, as their B equals it; "
            "falls back to B (independent) where the cross term is n/a, e.g. λ_up−λ_dn)" if any("delta_B_corr" in r_[0] for r_ in res.values()) else "")
         + ". Linear 5-95%: Q0 ± 1.645 B (normal). mean - Q0 is the shift of the draw mean from the "
         "theta0 value (se about sd(Qbar_b) / sqrt(B); a nonlinear response shows as q05 / q95 asymmetric about "
         "Q0 or a shifted mean). Units: E[λ] $/MWh, P unitless."
         + (" The nug draws are uniform on [{1[0]:g}, {1[1]:g}], not centred on nug0 = {0:g} (midpoint {2:g}), so mean - Q0 of "
            "variants with nug includes the shift of the mean nug, which the linear B (a sd about Q0) does not."
            .format(*gc.nug_cfg(args.case), sum(gc.nug_cfg(args.case)[1]) / 2) if any("nug" in v_ for v_ in res) or "all" in res else "")
         + "".join(f" Variant {v_}: {len(c_)} of {args.B} rho draws beyond the zbar bound, clipped to beta = 1 or 0 (draw, dz, nug: "
                   + ", ".join(f"({i_}, {dz_:.4f}, {nu_:.3f})" for i_, dz_, nu_ in c_) + "); their realised dz is the bound, not the draw."
                   for v_, c_ in getattr(args, "rho_clip", {}).items()), ""]
    for var, (st, per, solves) in res.items():
        if "delta_B_corr" in st:
            ok = st.delta_B_corr > 0
            Bl, Bse = st.delta_B_corr.where(ok, st.delta_B), st.delta_B_corr_se.where(ok, st.delta_B_se)
        else:
            Bl, Bse = st.delta_B, st.delta_B_se
        strat = getattr(args, "strata", None) is not None
        L += [f"### variant {var} ({solves} solves)", "",
              *(["Stratified outer draws: the nested sd here is given without se (the unstratified se is not defined); the se of sigma_dist and the weighted mean are in the 'Stratified outer draws' table below.", ""] if strat else []),
              "| statistic | Q0 ± se | " + ("nested sd" if strat else "nested sd ± se") + " | linear B ± se | nested 5-95% | linear 5-95% (Q0 ± 1.645 B) | mean - Q0 | inner sd (sd/√R) |",
              "|---|---|---|---|---|---|---|---|"]
        for j, (r, B, Bs) in enumerate(zip(st.itertuples(), Bl, Bse)):
            lin = f"{fmt(Q0[j] - 1.645 * B)} – {fmt(Q0[j] + 1.645 * B)}" if B > 0 else "n/a"
            sd_txt = fmt(r.nested_sd) if strat else fmt(r.nested_sd, r.nested_se)  # strata: the unstratified se is nan; see the stratified table
            L.append(f"| {r.q} | {fmt(Q0[j], se_Q[j])} | {sd_txt} | {fmt(B, Bs) if B > 0 else 'nan'} | "
                     f"{fmt(r.q05)} – {fmt(r.q95)} | {lin} | {fmt(r.mean - Q0[j])} | {fmt(r.inner_sd)} |")
        L.append("")
    return L


def band_setup(case, family, c, zone_all):
    """Model and reference changes of a delta-interval run: (m, rc with C and the scalar steps, ks the rho step, dirs the
    rho / nug score directions), as nested_main."""
    m = gc.build_model(case, family, c, zone_all)
    rc = gc.reference_changes(gc.CASES[case]["dataset"], case)
    P = m["Z"] * (m["Z"] - 1) // 2
    ks = zth.beta_step(m, rc["delta"]["rho"] * np.sqrt(rc["r"]["rho"] + (1 - rc["r"]["rho"]) / P))
    ks.update(P=P, dz_pair=rc["delta"]["rho"], r_pair=rc["r"]["rho"], dz_mean=ks["dt"] * ks["slope"])
    rc["C"] = gc.zone_corr(case, m["zones"])
    rc["rho_sd"] = ks["dz_mean"]  # sd of the zone-mean Fisher z change of the nested rho draws
    rc["step"] = {"rho": ks["dt"], "rho_up": ks["t_up"], "rho_dn": ks["t_dn"],
                  "nug": rc["delta"]["nug"], "nug_up": 1.0, "nug_dn": 1.0}
    dirs = {"rho": zth.beta_derivs(m), **nug_dirs(m)}  # rho: d / d(common logit beta shift)
    return m, rc, ks, dirs


def corr_pairs_setup(rc, spec, cps):
    """Same-zone correlated parameter groups for cps ('log_s:inv_nu,bias:inv_nu', non-empty): sets rc["corr_pairs"]
    {(group, group): r} from the measured r of results/<iso>_cross_tracking/corr.parquet (cross_group_effect.measured_r)
    and returns {'a|b': r}."""
    from experiments import cross_group_effect
    mr = cross_group_effect.measured_r(spec["dataset"])
    gname = dict(log_s="spread", inv_nu="tail", bias="bias")
    rc["corr_pairs"], corr_r = {}, {}
    for pr in cps.split(","):
        a_, b_ = pr.split(":")
        assert pr in ("log_s:inv_nu", "bias:inv_nu"), "--corr-pairs: log_s:inv_nu and bias:inv_nu are supported"
        rc["corr_pairs"][(gname[a_], gname[b_])] = corr_r[f"{a_}|{b_}"] = mr[f"{a_}|{b_}"][0]
    return corr_r


def nested_main(args):
    """Delta-method interval run (theta0, n = args.n or B R samples, one solve each) for args.case; writes
    results/<case>_nested[/<tag>]/: summary.md, samples.parquet (sample, lmp_<bus>..., shed_mw), delta.parquet, and with args.nested_variants nested.parquet
    (variant, draw, q, Qbar, s2, R, theta summaries; one row per draw and statistic). samples.parquet and delta.parquet
    are written before the nested stage, and nested_partial.parquet (the nested.parquet rows of the draws done so far)
    after each group of draws; it is removed once nested.parquet is written."""
    case, family = args.case, args.family
    spec = gc.CASES[case]
    if getattr(args, "price_buses", None):  # test buses other than the case default (e.g. the four TX buses for mix_bus)
        spec = dict(spec, buses=tuple(int(b) for b in args.price_buses.split(",")))
    seed = spec["seed"] if args.seed is None else args.seed
    scarcity = getattr(args, "scarcity", "") or None
    fast_start = getattr(args, "fast_start_mw", None) or None
    args.tag = gc.tagged(args.tag, scarcity, fast_start)  # distinct output directory: <tag>_scarcity_<name>_fs<Q MW>
    out = gc.ROOT / "results" / f"{case}_nested" / args.tag if args.tag else gc.ROOT / "results" / f"{case}_nested"
    out.mkdir(parents=True, exist_ok=True)
    n = args.n or args.B * args.R
    T = {}
    t0 = time.perf_counter()
    c, net, zone_all = gc.load_network(case, scarcity, fast_start)
    m, rc, ks, dirs = band_setup(case, family, c, zone_all)
    m["voll"] = net.voll  # statistics use min(LMP, VOLL) $/MWh (capped_statistics), also in the nested stage
    faces = getattr(args, "faces", False)  # face LPs only as a check (--faces): the capped price is unique where shed > 0
    cps = getattr(args, "corr_pairs", None)
    if cps is None:  # per-case default (CASES[..]["corr_pairs"]: correlated on both grids)
        cps = spec.get("corr_pairs", "")
    args.corr_pairs = cps = "" if cps == "none" else cps
    if cps:
        args.corr_r = corr_pairs_setup(rc, spec, cps)
        print(f"corr pairs r = {args.corr_r}", flush=True)
    T["setup"] = time.perf_counter() - t0
    cols = np.array([int(np.flatnonzero(c.bus_ids == b)[0]) for b in spec["buses"]])

    T["sample"] = 0.0
    workers = getattr(args, "workers", 1)
    solver = getattr(args, "solver", "monitored")
    mon, pilot = opool.start_solver(net, c.pd, m, solver, seed)
    T["pilot"] = pilot["t"]
    t0 = time.perf_counter()
    pool = opool.make_pool(gc.pool_source(case, scarcity, fast_start), workers, pilot["lines"], faces)  # returns once every worker is built: start-up not in solve time
    if pool is None:
        opool._W.update(net=net, face=DualFace(net) if faces else None, pd=c.pd, mon=mon, init=None, faces=faces)
    block = getattr(args, "block", None) or opool.BLOCK
    assert block % opool.PLAIN_CHUNK == 0, "--block must be a multiple of PLAIN_CHUNK (else chunk boundaries, and so degenerate duals, change)"
    rng, S_blocks = np.random.default_rng(seed), []
    is_tgt = None  # inner IS target: 'shed' (shed_proposal) or 'tail' (t fitted to the theta0 x with lambda > c at any test bus)
    if getattr(args, "inner_is", False):
        is_tgt = getattr(args, "is_target", None) or ("tail" if getattr(args, "tail_mean", False) else "shed")
        assert is_tgt not in ("tail", "mix", "mix_bus") or getattr(args, "tail_mean", False), f"--is-target {is_tgt} needs --tail-mean"
    xkeep = np.empty((n, len(m["sd"])), np.float32) if is_tgt == "tail" and getattr(args, "nested_variants", "") else None  # theta0 errors, MW, kept in memory for the fit

    def blocks():  # rows of one standard_normal((n, k)) stream in order, so draws match an unchunked run; only the
        for lo in range(0, n, block):  # per-group scores (n, P) are kept, not the (n, k) errors and score parts
            t2 = time.perf_counter()
            x, parts = zth.sample(rng, m, min(block, n - lo))
            S_blocks.append(group_scores(m, parts, dirs))
            T["sample"] += time.perf_counter() - t2
            if xkeep is not None:
                xkeep[lo:lo + len(x)] = x
            yield x
    variants = [v for v in (getattr(args, "nested_variants", "") or "").split(",") if v]
    ist = None
    try:
        lmp, shed, st, lb = opool.solve_blocks(pool, blocks(), m["loaded"], cols, cols[0], opool.PLAIN_CHUNK)
        if getattr(args, "theta0_only", False):  # only the plain theta0 samples (lmp, shed, reserve price), e.g. for experiments/ny_scarcity_check.py
            pd.DataFrame({"sample": np.arange(n), "lmp": lmp[:, 0], "shed_mw": np.asarray(shed),
                          **({"reserve_price": lb["rprice"]} if "rprice" in lb else {})}).to_parquet(out / "samples.parquet", index=False)
            raise SystemExit(0)
        n_p = getattr(args, "nug_pairs", None)
        n_p = n // 20 if n_p is None else n_p
        arms, nugp = None, None
        if n_p:  # paired nug slope: the same normals (seed [seed, 13]) through the nug0 -/+ h models
            t2 = time.perf_counter()
            h_nug, mods = nug_arms(m, rc)
            tab = None if m["family"] == "gauss" else cop.shape_table(m["nu"], m["g"])
            arms = []
            for ma in mods:
                rng_p = np.random.default_rng([seed, 13])
                arm_blocks = (arm_errors(rng_p.standard_normal((min(block, n_p - lo), len(m["sd"]))), ma, tab)
                              for lo in range(0, n_p, block))
                arms.append(opool.solve_blocks(pool, arm_blocks, m["loaded"], cols, cols[0], opool.PLAIN_CHUNK))
            T["nug_pairs"] = time.perf_counter() - t2
            nugp = dict(n=n_p, h=h_nug, nugs=(mods[0]["nug"], mods[1]["nug"]), solves=2 * n_p, t=T["nug_pairs"])
            print(f"nug pairs: 2 x {n_p} solves at nug {mods[0]['nug']:.4g} / {mods[1]['nug']:.4g}, {T['nug_pairs']:.0f} s", flush=True)
        if not variants and pool is not None:  # keep the workers' memory out of the band computation
            pool.terminate()
            pool = None
        S = {g: np.concatenate([b_[g] for b_ in S_blocks]) for g in S_blocks[0]}
        del S_blocks
        sts = opool.solve_times(st, n)
        T["solve"], T["face"], T["solves"] = sts["t_solve"], lb["t_face"], n  # OPF time only; face LPs apart
        T["solve_loop"] = time.perf_counter() - t0
        print(f"{case} {family} ({solver}): {n} samples, {sts['lp']} LP solves, {T['solve']:.0f} s ({sts['ms']:.2f} ms "
              f"per sample, {sts['ms_warm']:.2f} incl. {sts['basis']} warm-start solves); {int(lb['gated'].sum())} gated, {lb['solves']} face LPs, {T['face']:.0f} s", flush=True)

        base = net.solve(c.pd)
        lam = capped_lmp(lmp, net.voll)  # (n, L) $/MWh, the price of every statistic; lmp stays the raw solver LMP
        thr = np.quantile(lam, 0.9, axis=0)  # unrounded: LMPs sit on atoms, a rounded threshold can fall below one
        if (thr >= net.voll).any():
            import warnings

            warnings.warn(f"0.9 quantile of the capped price is {thr.max():.6g} >= VOLL {net.voll:g} $/MWh: P(lambda > thr) is "
                          "identically 0 and the tail mean T is NaN")
        names = ([f"E[λ{b}]" for b in spec["buses"]] + [f"P(λ{b}>{t:.2f})" for b, t in zip(spec["buses"], thr)]
                 + ["P(shed)"]
                 + [f"E[λ_up {spec['buses'][0]}]", f"E[λ_dn {spec['buses'][0]}]", f"E[λ_up−λ_dn {spec['buses'][0]}]"]
                 + [f"E[(λ{b}−{t:.2f})+]" for b, t in zip(spec["buses"], thr)])  # tail-mean numerators, last
        F = lnest.capped_statistics(lmp, shed, lb["up"], lb["dn"], thr, net.voll, excess=True)
        Q0, se_Q = F.mean(0), F.std(0, ddof=1) / np.sqrt(n)
        fc = (F - Q0) * n / (n - 1)
        iu = 2 * len(spec["buses"]) + 1  # the three statistics after lmp, P, shed: up, dn, up - dn
        lb_res = {"theta0": dict(lam=Q0[0], lam_se=se_Q[0], **bound_stats(lb, Q0[iu:iu + 3], se_Q[iu:iu + 3], lmp[:, 0]))}
        Lb = len(spec["buses"])
        tail = getattr(args, "tail_mean", False)
        if tail:  # T = c + E / P rows: the ratio's influence as the centred statistic (delta method)
            Q0d, Id = with_tail(F, thr, Lb)
            fcd, names_d, se_Qd = Id * n / (n - 1), names + tail_names(names, Lb), Id.std(0, ddof=1) / np.sqrt(n)
        else:
            Q0d, fcd, names_d, se_Qd = Q0, fc, names, se_Q
        t0 = time.perf_counter()
        bd = bands(S, m, rc, fcd, args.batch)
        T["band"] = time.perf_counter() - t0
        tmax = {g: float(np.max(np.abs(Sg.mean(0) / (Sg.std(0, ddof=1) / np.sqrt(n))))) for g, Sg in S.items()}
        # delta column: rho rows the logit-beta shift; nug rows the nug change (secant scores are per unit secant, step 1)
        dstep = {"rho": ks["dt"], "rho_up": ks["t_up"], "rho_dn": ks["t_dn"], "nug": rc["delta"]["nug"],
                 "nug_up": gc.nug_cfg(m["case"])[1][1] - gc.nug_cfg(m["case"])[0], "nug_dn": gc.nug_cfg(m["case"])[1][0] - gc.nug_cfg(m["case"])[0]}
        if arms is not None:  # row nug: the paired slope; the score estimate kept as nug_score
            Fa = [lnest.capped_statistics(a[0], a[1], a[3]["up"], a[3]["dn"], thr, net.voll, excess=True) for a in arms]
            bd["nug_score"] = bd["nug"]
            bd["nug"] = crn_band(*Fa, h_nug, rc["delta"]["nug"], *((thr, Lb) if tail else ()))
            dstep["nug_score"] = dstep["nug"]
        # r: what bands uses (0 for the scalar step rows, nan for bias, whose covariance is Delta_b^2 C)
        rows = [dict(q=q, group=g, r=0.0 if g in rc["step"] else rc["r"].get(g, 0.0), delta=dstep.get(g, rc["delta"].get(g)), B=b_["B"][qi],
                     se_B=b_["se_B"][qi], B2=b_["B2"][qi], se_B2=b_["se_B2"][qi], noise=b_["noise"][qi], G=b_["G"][qi],
                     se_G=b_["se_G"][qi], Q0=Q0d[qi], se_Q=se_Qd[qi]) for qi, q in enumerate(names_d) for g, b_ in bd.items()]
        delta = pd.DataFrame(rows)
        delta.to_parquet(out / "delta.parquet", index=False)
        b0 = spec["buses"][0]  # theta0 samples saved now, so a run killed in the nested stage keeps them
        pd.DataFrame({"sample": np.arange(n), **{f"lmp_{b}": lmp[:, j] for j, b in enumerate(spec["buses"])},
                      f"lmp_up_{b0}": lb["up"].astype(np.float32), f"lmp_dn_{b0}": lb["dn"].astype(np.float32),
                      "shed_mw": np.asarray(shed).astype(np.float32)}).to_parquet(out / "samples.parquet", index=False)  # bus prices stay float64 (atoms: float32 can flip 1{lmp > c})
        nested = {}
        if variants:
            t0 = time.perf_counter()
            if getattr(args, "inner_is", False):
                assert m["family"] != "gauss", "--inner-is needs a copula family (skewt or t)"
                if is_tgt == "tail":  # no extra solves: the fit reuses the theta0 run
                    prop = iis.tail_proposal(xkeep, lam > thr, m, getattr(args, "nu_q", 4.0), clusters=getattr(args, "tail_clusters", 0), seed=seed + 7)
                    xkeep = None
                    print(f"inner IS: tail tilt t_{prop['nu']:g}, {len(prop['loc'])} direction(s), from {prop['n_exc'].tolist()} of {n} theta0 exceeders, cos {np.round(prop['cos'], 3).tolist()}, alpha {args.is_alpha:g}", flush=True)
                elif is_tgt == "mix":  # scan + pilot at theta0 (solves counted apart from the sampling solves)
                    import lmpsens.monitored as lmon

                    prop = iis.mix_proposal(pool, m, mon.P if mon is not None else lmon.ptdf(net), pilot["lines"] or [], cols, thr, seed, args.is_alpha,
                                        getattr(args, "nu_q", 4.0))
                    T["scan"] = prop["t_scan"] + prop["t_pilot"]
                    print(f"inner IS: mixture, scan {prop['n_scan']} solves ({prop['t_scan']:.0f} s), {len(prop['names'])} of {prop['n_cand']} "
                          f"directions kept, pilot {prop['n_pilot']} solves ({prop['pilot_hits']} hits, {prop['t_pilot']:.0f} s), top omega "
                          + ", ".join(f"{prop['names'][j]} {prop['omega'][j]:.3f}" for j in np.argsort(-prop['omega'])[:5]) + f", alpha {args.is_alpha:g}", flush=True)
                elif is_tgt == "mix_bus":  # one scan + pilot per test bus at theta0 (solves counted apart from the sampling solves)
                    import lmpsens.monitored as lmon

                    fr = getattr(args, "is_bus_frac", None)
                    prop = iis.mix_bus_proposal(pool, m, mon.P if mon is not None else lmon.ptdf(net), pilot["lines"] or [], cols, thr, seed, args.is_alpha,
                                            getattr(args, "nu_q", 4.0), sc=getattr(args, "mix_sc", None) or iis.MIXB_SC,
                                            scan_iters=getattr(args, "mix_scan_iters", None) or iis.MIXB_ITERS,
                                            fracs=None if not fr else [float(f_) for f_ in str(fr).split(",")])
                    T["scan"] = prop["t_scan"] + prop["t_pilot"]
                    n0_, ns_ = iis.mix_bus_counts(args.R, args.is_alpha, len(cols), prop["fracs"])
                    print(f"inner IS: per-bus mixtures, shared base n0 {n0_}, n_j {ns_.tolist()}; scan {prop['n_scan']} solves ({prop['t_scan']:.0f} s), "
                          f"pilot {prop['n_pilot']} solves ({prop['t_pilot']:.0f} s), K per bus {[len(p_['names']) for p_ in prop['props']]}", flush=True)
                else:
                    prop = isp.shed_proposal(net, c.pd, m["loaded"], m, seed)
                    T["scan"] = prop["t_scan"]
                    print(f"inner IS: scan {prop['n_scan'] + prop['n_sys'] + prop['n_cond']} solves, {prop['t_scan']:.0f} s, loc {prop['loc']:.3g} "
                          f"scale {prop['scale']:.3g}, alpha {args.is_alpha:g}", flush=True)
                ist = dict(prop=prop, alpha=args.is_alpha, nu_q=getattr(args, "nu_q", 4.0), ref=Q0)
            args.partial_path = out / "nested_partial.parquet"  # per-draw rows so far, rewritten after each group of draws
            if getattr(args, "theta_law", "yearly") == "tracker":
                rc["law"] = zth.tracker_law(case, m["zones"], season=gc.SEASONS[gc.SEASON]["track"])  # the run's season (grid_cases.set_season; summer default)
                args.rc_law = dict(rc["law"], zones=list(m["zones"]))
            nested = nested_runs(args, pool, m, rc, delta, names, thr, m["loaded"], cols, seed, variants, ist=ist)
            T["nested"] = time.perf_counter() - t0
            T["nested_solves"] = sum(r[2] for r in nested.values())
            T["nested_counts"] = dict(args.nested_counts)
            to_f32(pd.concat([r[1] for r in nested.values()], ignore_index=True)).to_parquet(out / "nested.parquet", index=False)
            args.partial_path.unlink(missing_ok=True)
            shutil.rmtree(out / "nested_shards", ignore_errors=True)  # the run is complete; its per-group shards were for --resume
            if getattr(args, "save_nested_samples", False):
                pd.concat(args.sample_rows, ignore_index=True).to_parquet(out / "nested_samples.parquet", index=False)
            if getattr(args, "save_inner", False):  # theta0 plain samples are draw -1 with logw 0
                th0 = pd.DataFrame(dict(variant="theta0", draw=-1, sample=np.arange(n), lmp=lmp[:, 0], shed_mw=shed, logw=0.0, **({"reserve_price": lb["rprice"]} if "rprice" in lb else {})))
                pd.concat([th0] + args.inner_rows, ignore_index=True).to_parquet(out / "inner.parquet", index=False)
    finally:
        if pool is not None:
            pool.terminate()
    tail0 = None
    if getattr(args, "tail_mean", False):  # T at theta0: c + E / P
        with np.errstate(divide="ignore", invalid="ignore"):
            tail0 = dict(zip(tail_names(names, Lb), np.where(Q0[Lb:2 * Lb] > 0, thr + Q0[-Lb:] / Q0[Lb:2 * Lb], np.nan)))
    info = dict(buses=tuple(spec["buses"]), inner_is=ist, tail0=tail0, n=n, seed=seed, base_lmp=base.lmp[cols], base_shed=base.shed.sum(), med=np.median(lam, 0),
                ks=ks, tmax=tmax, T=T, ms=sts["ms"], names=names, bounds=lb_res, nested=nested, Q0=Q0, se_Q=se_Q, workers=workers, solver=solver,
                st=sts, pilot=pilot, nug_pairs=nugp, voll=net.voll, faces=faces)
    write_nested_summary(out, args, m, rc, delta, info)
    return m, rc, delta, info


def write_nested_summary(out, args, m, rc, delta, info):
    """summary.md of nested_main."""
    ks, T = info["ks"], info["T"]
    w = info.get("workers", 1)
    T = {k_: v for k_, v in T.items() if k_ != "solve_loop"}
    L = [f"# LMP sensitivity interval, {m['case']} ({gc.CASES[m['case']]['dataset']} fits, raw ISO forecast errors)", "",
         f"Family {m['family']}; theta0 run: n = {info['n']} samples ({info['ms']:.2f} ms OPF time per sample, {info["st"]['ms_warm']:.2f} ms incl. the {info["st"]['basis']} warm-start Network.solve calls of the dual-face LPs; plus {info['bounds']['theta0']['face_solves']} dual-face LP "
         f"solves for lambda_up / lambda_dn, {info['bounds']['theta0']['n_face_fail']} failed samples), seed {info['seed']} (np.random.default_rng); Hutchinson "
         f"probes seed 0. Quantile method {args.quantile}.",
         opool.solver_text(info.get("solver", "direct"), info["st"], info["pilot"]),
         *([f"NY winter commitment: one merit-order set (online Pmax >= {gc.mp.ny_reserve_ratio():.3f} x load) at the evening-peak hour {gc.ny_peak_commitment_hour()}, used for the snapshot and every hour."]
           if m["case"] == "ny" and gc.SEASON != "summer" else []),
         f"Base model: {len(m['sd'])} loaded buses, {m['Z']} zones; {gc.SEASON} x 16-19 cell b and sd fraction per zone; "
         f"fractional-nugget bus correlation {m['cp']['variant']} (ell {m['cp']['ell']:.1f} km, {gc.share_text(m['cp']['share'])}, "
         f"nug {m['nug']:.2f} (a choice), refitted at fixed nug, results/{m['case']}_buscorr_frac{gc.CORR_SUFFIX}/adopted.parquet). "
         f"Errors: actual - raw ISO forecast (MW).",
         f"Forecast (zero error) LMP at test buses: "
         + ", ".join(f"{b} {v:.2f} $/MWh" for b, v in zip(info['buses'], info['base_lmp']))
         + f"; shed {info['base_shed']:.3g} MW.",
         "Sample median LMP: " + ", ".join(f"{b} {v:.2f} $/MWh" for b, v in zip(info['buses'], info['med']))
         + ".", "",
         "Reference changes (results/" + gc.CASES[m['case']]['dataset'] + "_param_table/uncertainty.parquet; bias "
         "from tracking.parquet; C from results/" + m['case'] + "_buscorr_frac/pairs.parquet, observed; nug a "
         "choice):", "",
         "| group | parameter | Delta | r | source |", "|---|---|---|---|---|"]
    par = {"bias": "b_z per zone (zone sd units), spread over buses as θ0, Cov Δ²C (C measured zone corr.)",
           "spread": "log s per zone", "rho": "common shift of logit beta at fixed ell, nug, from Fisher z",
           "nug": "nug along the equal-fit curve (ell, beta, s refitted)", "tail": "1/ν per zone",
           "skew": "g per zone"}
    for g in par:
        if g not in rc["delta"] or g not in set(delta.group):
            continue
        d_ = f"{rc['delta'][g]:.4g}" + (f" per pair; mean {ks['dz_mean']:.4g} (dt = {ks['dt']:.3f} linear, "
                                        f"{ks['t_up']:.3f} / {ks['t_dn']:.3f} exact)" if g == "rho" else "")
        r_ = "scalar" if g in ("rho", "nug") else ("C" if g == "bias" else f"{rc['r'][g]:.3g}")
        L.append(f"| {g} | {par[g]} | {d_} | {r_} | {rc['source'][g]} |")
    if np.ndim(m["cp"]["share"]) == 2:
        L += ["", "Variant higham: t is a common shift of arctanh B_AB of the Higham-projected zone factor B (dB/dt = 1 - B^2; PSD "
              "is not enforced at the shifted B), not of logit beta; nug range from buscorr --higham (higham_range.parquet)."]
    L += ["", f"rho via a common shift t of logit beta (ell, nug fixed): mean zone-pair Fisher z {ks['z0']:.4f} at "
          f"theta0, slope {ks['slope']:.3g} per unit t (analytic). Target: the sd of the mean over P = {ks['P']} "
          f"pairs, Δz_mean = Δz sqrt(r + (1 - r) / P) = {ks['dz_pair']:.4g} × sqrt({ks['r_pair']:.3g} + "
          f"{1 - ks['r_pair']:.3g} / {ks['P']}) = {ks['dz_mean']:.4g}; linear dt = {ks['dt']:.3f}; "
          f"exact shifts for +Δz_mean / -Δz_mean: t = {ks['t_up']:.3f} / "
          f"{ks['t_dn']:.3f} (largest reachable change {ks['zmax_up']:+.4f} as beta -> 1, {ks['zmax_dn']:+.4f} as "
          "beta -> 0); columns rho_up / rho_dn are the interval with these exact (secant) steps in place of the linear "
          "one, on the same scores.",
          (f"nug along the equal-fit curve (zone fit chi2 flat in nug): column nug is the paired-sample secant slope (h is about one uniform sd, so a wide secant, not a tangent), "
           f"(Qbar(nug0 + h) - Qbar(nug0 - h)) / (2h) times the step {rc['delta']['nug']:.4g}, on {info['nug_pairs']['n']} common normals "
           f"(seed [{info['seed']}, 13]) through the models at nug {info['nug_pairs']['nugs'][0]:.4g} / {info['nug_pairs']['nugs'][1]:.4g} "
           f"(h = {info['nug_pairs']['h']:.4g}, ell and beta interpolated in nug_grid.parquet); {info['nug_pairs']['solves']} extra OPF solves "
           f"({info['nug_pairs']['t']:.0f} s wall clock), se from the paired differences, B² = slope² - se² (debiased). Column nug_score is the "
           "score (likelihood-ratio) estimate on the theta0 samples, kept for comparison; it has no common random numbers and is noise "
           "dominated in this many dimensions. " if info.get("nug_pairs") else "")
          + f"The nug score estimate (column nug_score with paired samples, else nug) is the tangent score (central "
          f"difference of the {gc.nug_cfg(m['case'])[0] - NUG_H:g} / {gc.nug_cfg(m['case'])[0] + NUG_H:g} refits) with step {rc['delta']['nug']:.4g}, the sd (hi - lo) / sqrt(12) of nug uniform on [{gc.nug_cfg(m['case'])[1][0]:g}, {gc.nug_cfg(m['case'])[1][1]:g}]; columns "
          f"nug_up / nug_dn are the directional scores along the secants to the nug = {gc.nug_cfg(m['case'])[1][1]:g} / "
          f"{gc.nug_cfg(m['case'])[1][0]:g} refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).",
          "E[score] check, max |t| over parameters: " + ", ".join(f"{g} {v:.2f}" for g, v in info["tmax"].items()), "",
          "| statistic | Q0 ± se | " + " | ".join(f"B {g} ± se" for g in delta.group.unique()) + " |",
          "|---|---|" + "---|" * delta.group.nunique()]
    for q in info["names"]:
        d = delta[delta.q == q]
        L.append(f"| {q} | {fmt(d.Q0.iloc[0], d.se_Q.iloc[0])} | "
                 + " | ".join(fmt_band(r) for r in d.itertuples()) + " |")
    L += ["", cap_text(info.get("voll"), info.get("faces", True), "lmp_<bus>, lmp_up_<bus0>, lmp_dn_<bus0> in samples.parquet; "
                       "lmp0, lmp1, ..., lmp_up, lmp_dn in nested_samples.parquet")]
    L += ["", "Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter "
          "changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.",
          "", "Timing (s): " + ", ".join(f"{k_} {v:.1f}" for k_, v in T.items() if isinstance(v, float)),
         *([f"Nested stage: {T['nested_counts'].get('lp', 0)} LP solves, of which {T['nested_counts'].get('direct', 0)} samples with more than "
            f"{MonitoredOPF.K_DEFAULT} violated lines were solved directly on the full network (MonitoredOPF fallback; 0 with solver direct)."
            + (f" Scarcity pricing, unweighted inner samples: reserve price > 0 in {T['nested_counts']['n_res']}, reserve shortfall in "
               f"{T['nested_counts']['n_short']}, line overload in {T['nested_counts']['n_line']}." if "n_res" in T["nested_counts"] else "")]
           if "nested_counts" in T else []),
         f"Workers: {w}. 'solve' is the OPF time of each chunk of {opool.PLAIN_CHUNK} samples (timed as a batch, face LPs "
         "apart), summed over chunks" + (" (CPU-summed over workers, not wall-clock)" if w > 1 else "")
         + f"; 'pilot' the monitored-set seeding; wall-clock solve loop {info['T']['solve_loop']:.1f} s (incl. "
         "worker start-up, face LPs and block sampling). " + ("Each worker chunk starts from a cold basis." if w > 1 else
            f"The serial path resets to a cold basis every {opool.PLAIN_CHUNK} samples.")]
    L += ["", "Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at "
          "degenerate, shedding samples) depends on which chunks a worker gets, so the raw solver LMP saved in the sample files is not exactly "
          "reproducible there (the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]); the capped price min(λ, VOLL) "
          "used by every statistic is the same for every optimal dual at a shedding bus."]
    L += bound_table(info["bounds"], info["buses"][0]) if info.get("faces", True) else face_off_text()
    if info.get("nested"):
        L += nested_text(info["nested"], args, info["seed"], info["Q0"], info["se_Q"], info["names"])
        if info.get("inner_is"):
            L += inner_is_text(info["nested"], info["inner_is"], args)
        if getattr(args, "strata", None) is not None:  # the unweighted T table of tail_text does not apply to stratified draws
            L += strata_text(info["nested"], args, info["seed"])
        elif getattr(args, "tail_mean", False):
            L += tail_text(info["nested"], info["tail0"])
    (out / "summary.md").write_text("\n".join(L) + "\n")


def plain_variance_table(per):
    """(B, Q') per-draw variance of ONE plain sample at theta_b of each statistic, from per (columns q, draw, Qbar, m2 = mean(w F^2) with the
    weights of Qbar): E[lambda_b] and E[(lambda_b - c)+]: m2 - Qbar^2; P(lambda_b > c): Qbar (1 - Qbar); T = c + E / P: the variance of the
    influence term 1{lam > c} (lam - T) / P of the ratio, E[1{lam > c} (lam - T)^2] / P^2 = m2_T / P^2, with m2_T = mean(w 1{lam > c} (lam - T)^2)
    stored on the T row (>= 0 per sample; NaN where P = 0). Per files without m2_T (NaN on the T row) the older subtraction
    (m2_exc - E^2 / P) / P^2 is used, which can be negative. Units $^2/MWh^2 (P unitless). Columns: the E[lambda_b], P(lambda_b > c),
    E[(lambda_b - c)+] and T(lambda_b > c) names of per."""
    import re
    Q, M2 = (per.pivot(index="draw", columns="q", values=c) for c in ("Qbar", "m2"))
    out = {}
    for q in Q.columns:
        b = re.match(r"(?:E\[|P\(|T\()λ(\d+)", q) or re.match(r"E\[\(λ(\d+)−", q)
        if b is None:
            continue  # shed, up and dn rows: no second moment used here
        if q.startswith("E["):
            out[q] = M2[q] - Q[q] ** 2
        elif q.startswith("P("):
            out[q] = Q[q] * (1 - Q[q])
        else:  # T row: its P and excess rows share bus and threshold
            ex = next(c for c in Q.columns if c.startswith(f"E[(λ{b.group(1)}−") and c.endswith(q.split(">")[1][:-1] + ")+]"))
            P, E = Q["P" + q[1:]], Q[ex]
            with np.errstate(divide="ignore", invalid="ignore"):
                old = (M2[ex] - E**2 / P) / P**2
                out[q] = np.where(P > 0, np.where(M2[q].notna(), M2[q] / P**2, old), np.nan)
    return pd.DataFrame(out, index=Q.index)


def expected_plain_variance(per, W):
    """Series over statistic names: E_theta[sigma^2(theta)], the mean over draws of plain_variance_table with the stratum weights W_h / n_h of
    the mean Qbar (W (K,) stratum probabilities; per has column stratum). Draws with an undefined variance (T with P = 0) are dropped and the
    weights renormalised."""
    V = plain_variance_table(per)
    h = per.drop_duplicates("draw").sort_values("draw").stratum.to_numpy()
    w = (W / np.bincount(h, minlength=len(W)))[h]
    ok = V.notna().to_numpy()
    return pd.Series((np.where(ok, V.to_numpy(), 0.0) * w[:, None]).sum(0) / (ok * w[:, None]).sum(0), index=V.columns)


def recap_delta(args):
    """Local interval table at a cap, from a finished run's theta0 samples (args.recap = run dir name, args.cap $/MWh, default VOLL): the score estimates
    (bias, spread, tail, skew, rho, nug_score) need no solves, since the scores are regenerated from the seed (same zth.sample stream as nested_main) and
    the saved raw LMPs are capped here. Writes delta_cap<c>.parquet beside delta.parquet (cap = VOLL reproduces its score rows). The paired nug row needs
    2 n/20 solves (args.recap_nug): the arms are solved, saved as nug_arms.parquet, and capped like the rest; without it the row nug is the score row."""
    case, family = args.case, args.family
    spec = gc.CASES[case]
    d = gc.ROOT / "results" / f"{case}_nested" / args.recap
    smp = pd.read_parquet(d / "samples.parquet")
    buses = [int(cn_[4:]) for cn_ in smp.columns if cn_.startswith("lmp_") and cn_[4:].isdigit()]
    spec = dict(spec, buses=tuple(buses))
    seed = spec["seed"] if args.seed is None else args.seed
    scarcity = getattr(args, "scarcity", "") or None
    fast_start = getattr(args, "fast_start_mw", None) or None
    c, net, zone_all = gc.load_network(case, scarcity, fast_start)
    cap = args.cap or net.voll
    m, rc, ks, dirs = band_setup(case, family, c, zone_all)
    cps = args.corr_pairs if args.corr_pairs is not None else spec.get("corr_pairs", "")
    if cps and cps != "none":
        corr_pairs_setup(rc, spec, cps)
    n = len(smp)
    rng, S_blocks = np.random.default_rng(seed), []
    block = args.block or opool.BLOCK
    for lo in range(0, n, block):
        _, parts = zth.sample(rng, m, min(block, n - lo))
        S_blocks.append(group_scores(m, parts, dirs))
    S = {g: np.concatenate([b_[g] for b_ in S_blocks]) for g in S_blocks[0]}
    del S_blocks
    b0 = buses[0]
    lmp = smp[[f"lmp_{b}" for b in buses]].to_numpy()
    shed, up, dn = smp.shed_mw.to_numpy().astype(float), smp[f"lmp_up_{b0}"].to_numpy(), smp[f"lmp_dn_{b0}"].to_numpy()
    lam = capped_lmp(lmp, cap)
    thr = np.quantile(lam, 0.9, axis=0)
    Lb = len(buses)
    names = ([f"E[λ{b}]" for b in buses] + [f"P(λ{b}>{t:.2f})" for b, t in zip(buses, thr)] + ["P(shed)"]
             + [f"E[λ_up {b0}]", f"E[λ_dn {b0}]", f"E[λ_up−λ_dn {b0}]"] + [f"E[(λ{b}−{t:.2f})+]" for b, t in zip(buses, thr)])
    up_, dn_ = capped_lmp(up, cap), capped_lmp(dn, cap)
    F = lnest.capped_statistics(lmp, shed, up_, dn_, thr, cap, excess=True)
    Q0d, Id = with_tail(F, thr, Lb)
    fcd, names_d, se_Qd = Id * n / (n - 1), names + tail_names(names, Lb), Id.std(0, ddof=1) / np.sqrt(n)
    bd = bands(S, m, rc, fcd, args.batch)
    dstep = {"rho": ks["dt"], "rho_up": ks["t_up"], "rho_dn": ks["t_dn"], "nug": rc["delta"]["nug"],
             "nug_up": gc.nug_cfg(case)[1][1] - gc.nug_cfg(case)[0], "nug_dn": gc.nug_cfg(case)[1][0] - gc.nug_cfg(case)[0]}
    if getattr(args, "recap_nug", False):
        n_p = args.nug_pairs if args.nug_pairs is not None else n // 20
        f_arms = d / "nug_arms.parquet"
        if f_arms.exists():
            ar = pd.read_parquet(f_arms)
            arms = [(g_[[f"lmp_{b}" for b in buses]].to_numpy(), g_.shed_mw.to_numpy(), g_.up.to_numpy(), g_.dn.to_numpy()) for _, g_ in ar.groupby("arm")]
        else:
            cols = np.array([int(np.flatnonzero(c.bus_ids == b)[0]) for b in buses])
            mon, pilot = opool.start_solver(net, c.pd, m, getattr(args, "solver", "monitored"), seed)
            opool._W.update(net=net, face=None, pd=c.pd, mon=mon, init=None, faces=False)
            h_nug, mods = nug_arms(m, rc)
            tab = None if m["family"] == "gauss" else cop.shape_table(m["nu"], m["g"])
            arms, rows_ = [], []
            for a_, ma in enumerate(mods):
                rng_p = np.random.default_rng([seed, 13])
                blks = (arm_errors(rng_p.standard_normal((min(block, n_p - lo), len(m["sd"]))), ma, tab) for lo in range(0, n_p, block))
                lm, sh, _st, lb_ = opool.solve_blocks(None, blks, m["loaded"], cols, cols[0], opool.PLAIN_CHUNK)
                arms.append((lm, sh, lb_["up"], lb_["dn"]))
                rows_.append(pd.DataFrame({"arm": a_, "sample": np.arange(len(sh)), **{f"lmp_{b}": lm[:, j] for j, b in enumerate(buses)}, "shed_mw": sh, "up": lb_["up"], "dn": lb_["dn"]}))
            pd.concat(rows_).to_parquet(f_arms, index=False)
        h_nug = nug_arms(m, rc)[0]
        Fa = [lnest.capped_statistics(a[0], a[1], capped_lmp(a[2], cap), capped_lmp(a[3], cap), thr, cap, excess=True) for a in arms]
        bd["nug_score"] = bd["nug"]
        bd["nug"] = crn_band(*Fa, h_nug, rc["delta"]["nug"], thr, Lb)
        dstep["nug_score"] = dstep["nug"]
    rows = [dict(q=q, group=g, r=0.0 if g in rc["step"] else rc["r"].get(g, 0.0), delta=dstep.get(g, rc["delta"].get(g)), B=b_["B"][qi],
                 se_B=b_["se_B"][qi], B2=b_["B2"][qi], se_B2=b_["se_B2"][qi], noise=b_["noise"][qi], G=b_["G"][qi],
                 se_G=b_["se_G"][qi], Q0=Q0d[qi], se_Q=se_Qd[qi]) for qi, q in enumerate(names_d) for g, b_ in bd.items()]
    out = d / f"delta_cap{cap:g}.parquet"
    pd.DataFrame(rows).to_parquet(out, index=False)
    print("wrote", out)


def error_table_rows(per, delta, W, n0, solves, rng, nboot=1000, groups=None):
    """Section 6 table, one row per statistic (no OPF solves). per: per-draw table of a stratified nested run (columns q, draw, Qbar, s2,
    R, stratum, ...), delta: its delta.parquet (Q0, se_Q at theta0 from n0 plain samples; B2 per group), W (K,) stratum probabilities,
    solves: total OPF solves of the nested run. Columns: Q0, Q0_se; nested_mean, nested_mean_se (outer_strata.nested_strata_table, a
    statistical error that goes to 0 with solves); fixed_se = se_Q sqrt(n0 / solves) (the se of the theta0 estimator at the nested run's solves,
    per-solve variance n0 se_Q^2 of the plain theta0 sample); nested_sd, nested_sd_se (parameter-uncertainty floor, inner noise removed);
    B, B_se (linear sensitivity from the delta table, lnest.nested_stats; not an sd). T rows as in nested_strata_table."""
    from experiments import outer_strata as es
    tab = es.nested_strata_table(per, W, rng, nboot).set_index("q")
    names = list(tab.index)
    d0 = delta[delta.group == delta.group.iloc[0]].set_index("q").loc[names]
    groups = groups or nested_groups("all", delta.group.unique())
    pv = lambda c: per.pivot(index="draw", columns="q", values=c)[names]  # noqa: E731
    dr = per[per.q == names[0]].sort_values("draw")
    w = (W / np.bincount(dr.stratum.to_numpy(), minlength=len(W)))[dr.stratum.to_numpy()]
    st = lnest.nested_stats(pv("Qbar").to_numpy(), pv("s2").to_numpy(), dr.R.to_numpy(), delta, names, groups, w=w).set_index("q")
    return pd.DataFrame(dict(
        q=names, Q0=d0.Q0.to_numpy(), Q0_se=d0.se_Q.to_numpy(), nested_mean=tab["mean"].to_numpy(), nested_mean_se=tab.mean_se.to_numpy(),
        fixed_se=d0.se_Q.to_numpy() * np.sqrt(n0 / solves), nested_sd=tab.sigma_dist.to_numpy(), nested_sd_se=tab.sigma_dist_se.to_numpy(),
        sigma2_plain=(expected_plain_variance(per, W).reindex(names).to_numpy() if "m2" in per and per.m2.notna().any() else np.full(len(names), np.nan)),
        B=st.delta_B.loc[names].to_numpy(), B_se=st.delta_B_se.loc[names].to_numpy(), draws=tab.draws.to_numpy(), n0=n0, solves=solves))


def error_table(case, run, nboot=1000):
    """Read results/<case>_nested/<run>/ (nested.parquet, delta.parquet, samples.parquet, summary.md) and write error_table.md and
    error_table.parquet there. Equal-probability strata (W = 1/K), bootstrap seed [seed, 33] as strata_text (seed from summary.md), so
    the mean and nested sd match its table. Solves = sum of n_inner over the draws; n0 = rows of samples.parquet. Returns the DataFrame."""
    import re
    d = gc.ROOT / "results" / f"{case}_nested" / run
    per = pd.read_parquet(d / "nested.parquet")
    delta = pd.read_parquet(d / "delta.parquet")
    seed = int(re.search(r"seed (\d+) \(np.random.default_rng\)", (d / "summary.md").read_text()).group(1))
    n0 = len(pd.read_parquet(d / "samples.parquet", columns=["sample"]))
    first = per[per.q == per.q.iloc[0]]
    solves = int(first.n_inner.sum())
    K = per.stratum.nunique()
    df = error_table_rows(per, delta, np.full(K, 1 / K), n0, solves, np.random.default_rng([seed, 33]), nboot)
    df.to_parquet(d / "error_table.parquet")
    L = [f"# Error table, {case} {run}", "",
         f"Stratified nested run: {first.draw.nunique()} theta draws in {K} equal-probability strata, inner importance sampling, {solves} OPF solves in total; "
         f"theta0 run: {n0} plain samples (seed {seed}). Units: $/MWh for E[λ], E[(λ-c)+], T and the nested sd / B of those; P unitless.", "",
         "- Q0: statistic at the fitted theta0, ± se of the plain theta0 run.",
         "- Nested mean: the theta-averaged statistic ± bootstrap se within strata (outer_strata.nested_strata_table); a statistical error that goes to 0 as solves grow.",
         f"- Fixed-theta0 se at equal solves: the se of the theta0 estimator with the nested run's {solves} solves, se(Q0) sqrt({n0} / {solves}); the per-solve variance is "
         f"{n0} se(Q0)^2 from the plain theta0 sample, so columns 2 and 3 compare at equal solves.",
         "- Nested sd: the floor from distribution (parameter) uncertainty, inner noise removed (outer_is.sigma_dist2), ± bootstrap se.",
         "- Local B: linear sensitivity sqrt(sum of the groups' signed B²) from the delta table, ± se; a sensitivity to the parameter intervals, not an sd, and no ratio to the nested sd is formed. "
         "Its delta table was built with the thresholds / gradient of the plain run (notes/topic_queue.md items 11 and 15), so B can mismatch the stratified run's thresholds.", "",
         "| statistic | Q0 ± se | nested mean ± se | fixed-θ0 se at equal solves | nested sd ± se | local B ± se |", "|---|---|---|---|---|---|"]
    for r in df.itertuples():
        L.append(f"| {r.q} | {fmt(r.Q0, r.Q0_se)} | {fmt(r.nested_mean, r.nested_mean_se)} | {r.fixed_se:.2g} | {fmt(r.nested_sd, r.nested_sd_se)} | {fmt(r.B, r.B_se)} |")
    (d / "error_table.md").write_text("\n".join(L) + "\n")
    return df


def strata_text(res, args, seed, nboot=1000):
    """Summary section of a stratified nested run: the design (strata_setup) and per statistic the stratified mean, sigma_dist and
    95% quantile with bootstrap se within strata (outer_strata.nested_strata_table, seed [seed, 33]; T rows half-sample corrected)."""
    from experiments import outer_strata as es
    sd_ = args.strata
    per = pd.concat([r[1] for r in res.values()], ignore_index=True)
    tab = es.nested_strata_table(per, sd_["W"], np.random.default_rng([seed, 33]), nboot)
    D = len(sd_["u"])
    Zg = (D - 1) // 4  # per-group blocks of the latent: bias, spread, tail, skew (Z each), then rho
    gw = {g: float((sd_["u"][i * Zg:(i + 1) * Zg] ** 2).sum()) for i, g in enumerate(("bias", "spread", "tail", "skew"))} | {"rho": float(sd_["u"][-1] ** 2)}
    h = per.drop_duplicates("draw").stratum.to_numpy()
    solves = sum(r[2] for r in res.values())
    L = ["", "## Stratified outer draws", "",
         f"Design from the plain run {args.strata_from} ({sd_['B0']} draws, latent draws rebuilt by plain_latent and checked against its params): "
         f"u = combined direction (outer_strata.combined_direction: OLS of the mean of the standardized {', '.join(sd_['rows_u'])} on the five params, "
         f"mapped to the latent by outer_is.latent_gradient); squared weights of u by group " + ", ".join(f"{g} {w:.3f}" for g, w in gw.items()) + ". "
         f"{len(sd_['W'])} equal-probability strata on s = u.z (cuts at N(0,1) quantiles {np.round(sd_['cuts'], 4).tolist()}), z drawn by outer_strata.stratified_z "
         f"(seed [{seed}, 31, v], interleaved), inner seeds [{seed}, 32, v, i]. Allocation: Neyman with cost R_h (n_h proportional to W_h S_h / sqrt(R_h), S_h the mean over "
         f"{', '.join(sd_['rows_n'])} of the normalized within-stratum sd in the plain run, floor min(50, n / 2K)): n_h = {np.bincount(h).tolist()}, R_h = {sd_['Rh'].tolist()} "
         f"nominal ({solves} solves). Weights W_h / n_h; se by bootstrap within strata ({nboot}, seed [{seed}, 33]); sigma_dist net of inner noise (se_b^2 = s2_b / R_b). "
         "T rows use the k-group jackknife T_jk (groups of inner samples, see the tail text) with inner-noise variance v_jk, draws with T_jk undefined dropped. Units: $/MWh for E[λ], quantiles and T; P unitless.", "",
         "| statistic | draws | mean ± se | sigma_dist ± se | 95% quantile ± se |", "|---|---|---|---|---|"]
    for r in tab.itertuples():
        L.append(f"| {r.q} | {r.draws} | {fmt(r.mean, r.mean_se)} | {fmt(r.sigma_dist, r.sigma_dist_se)} | {fmt(r.quantile, r.quantile_se)} |")
    return L


def bound_stats(bd, est, se, lam):
    """Summary entries for solve_samples' up/dn dict bd: est, se (3,) of E[lambda_up], E[lambda_dn], E[up - dn];
    lam (n,) the Gurobi LMP, for the violation max(dn - lam, lam - up, 0)."""
    return dict(up=est[0], up_se=se[0], dn=est[1], dn_se=se[1], gap=est[2], gap_se=se[2],
                gap_max=float((bd["up"] - bd["dn"]).max(initial=0.0)), frac_face=bd["gated"].mean(),
                n_face=int(bd["gated"].sum()), face_solves=bd["solves"], n_face_fail=int((~bd["ok"]).sum()),
                n_dstar_fail=int(bd["dfail"].sum()),
                viol=float(np.nanmax(np.r_[0.0, bd["dn"] - lam, lam - bd["up"]])))


def cap_text(voll, faces, cols):
    """Summary paragraph on the capped price (voll $/MWh; None: raw prices) and the face LPs (faces bool); cols names the raw
    price columns of the sample files."""
    if voll is None:
        return "Prices: the raw solver LMP (no cap)."
    return (f"Prices: every statistic (E[λ], P(λ > c), E[(λ − c)+], T, and E[λ_up], E[λ_dn]) uses the capped price min(λ, VOLL), "
            f"VOLL = {voll:g} $/MWh (lmpsens.dcopf.capped_lmp): at a bus with shed > 0 every optimal dual has λ >= VOLL, "
            "so the capped price is unique and equals min(λ_dn, VOLL) = VOLL; thresholds c < VOLL give the same P(λ > c) as the raw LMP. "
            f"The sample files keep the raw solver LMP ({cols}); cap them with np.minimum(., VOLL) to reproduce the statistics. "
            + ("Dual-face LPs on (--faces), as a check." if faces else
               "Dual-face LPs off (the default; --faces turns them on): λ_up = λ_dn = the solver LMP and 0 face LP solves."))


def face_off_text():
    """Markdown lines in place of bound_table when the dual-face LPs are off."""
    return ["", "Upper and lower LMP: dual-face LPs off, so the E[λ_up], E[λ_dn] rows repeat E[λ] and E[λ_up − λ_dn] is 0 (run with "
            "--faces for lambda_up / lambda_dn over the optimal dual face)."]


def bound_table(res, bus):
    """Markdown lines: the upper / lower LMP at the target bus for each run in res (entries from bound_stats)."""
    L = ["", f"Upper and lower LMP at bus {bus} ($/MWh). Where shed > {opool.SHED_TOL:g} MW (the gate; spill alone does not gate) the dual can be non-unique: "
         "lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, "
         "shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate "
         "model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not "
         "sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are "
         "extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) "
         "use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.", "",
         "E[λ_up], E[λ_dn], E[λ] and the differences are of the capped values min(., VOLL); the violation uses the raw values.", "",
         "| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | "
         "frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for k_, r in res.items():
        L.append(f"| {k_} | {fmt(r['up'], r['up_se'])} | {fmt(r['dn'], r['dn_se'])} | {fmt(r['lam'], r['lam_se'])} | "
                 f"{fmt(r['gap'], r['gap_se'])} | {r['gap_max']:.4g} | {r['frac_face']:.3g} | {r['n_face']} | "
                 f"{r['face_solves']} | {r['n_face_fail']} | {r['n_dstar_fail']} | {r['viol']:.3g} |")
    return L


def resummarize_nested(case, tag):
    """Rewrite the 'Nested runs' section of results/<case>_nested/<tag>/summary.md from the saved delta.parquet and
    nested.parquet (no OPF solves): recomputes nested_stats (with the correlated linear B of cross_group_effect.cross_b2
    if the case draws groups jointly) and nested_text. Only the plain-statistic tables are rebuilt (T rows and the sections
    after the nested one are kept). Seed, B, R, variants and the solve counts are read back from the old text and tables."""
    import re
    from types import SimpleNamespace
    from experiments import cross_group_effect
    d = gc.ROOT / "results" / f"{case}_nested" / tag
    old = (d / "summary.md").read_text()
    delta, nest = pd.read_parquet(d / "delta.parquet"), pd.read_parquet(d / "nested.parquet")
    names = [q for q in dict.fromkeys(delta.q) if not q.startswith("T(")]  # plain statistics; T rows (tail_names) are kept
    b0 = delta[delta.group == delta.group.iloc[0]].set_index("q").loc[names]
    Q0, se_Q = b0.Q0.to_numpy(), b0.se_Q.to_numpy()
    cps = gc.CASES[case].get("corr_pairs", "")
    nn = re.search(r"x N = (\d+) samples \(n0", old)  # mix_bus inner design: N per draw, as nested_main's args.n_inner
    Rh = nest.drop_duplicates("draw").groupby("stratum").R.first().to_numpy() if "stratum" in nest else None
    args = SimpleNamespace(case=case, B=nest.draw.nunique(), R=int(nest.R.iloc[0]), corr_pairs=cps,
                           strata=None if Rh is None else {"Rh": Rh, "nh": np.bincount(nest.drop_duplicates("draw").stratum.to_numpy()),
                                                           "Nh": strata_Nh(old)},
                           n_inner=int(nn.group(1)) if nn else None,
                           rho_clip={v_: [(int(a_), float(b_), float(c_)) for a_, b_, c_ in re.findall(r"\((\d+), ([-\d.]+), ([-\d.]+)\)", t_)]
                                     for v_, t_ in re.findall(r" Variant (\S+): \d+ of \d+ rho draws beyond the zbar bound, "
                                                              r"clipped to beta = 1 or 0 \(draw, dz, nug: (.*?)\); their", old)},
                           nested_variants=re.search(r"\(run: ([^)]*)\)", old).group(1),
                           corr_r=cross_group_effect.draw_r(case) if cps else None)
    seed = int(re.search(r"seed (\d+) \(np.random.default_rng\)", old).group(1))
    res = {}
    for var, nv in nest[nest.q.isin(names)].groupby("variant", sort=False):
        groups = nested_groups(var, delta.group.unique())
        Qb = nv.pivot(index="draw", columns="q", values="Qbar")[names].to_numpy()
        S2 = nv.pivot(index="draw", columns="q", values="s2")[names].to_numpy()
        try:
            cross = cross_group_effect.cross_b2(case, names, args.corr_r, groups, tag=tag) if cps else None
        except (FileNotFoundError, cross_group_effect.CacheMismatch):  # e.g. strata runs: cache of the plain run; independent B, as nested_main
            cross = None
        solves = int(re.search(rf"### variant {var} \((\d+) solves\)", old).group(1))
        if Rh is None:
            res[var] = (lnest.nested_stats(Qb, S2, args.R, delta, names, groups, cross), None, solves)
        else:  # stratified draws: per-draw R and weights W_h / n_h (equal-probability strata), as nested_main
            dr = nv[nv.q == names[0]].sort_values("draw")
            hs = dr.stratum.to_numpy()
            w = (np.full(len(Rh), 1 / len(Rh)) / np.bincount(hs, minlength=len(Rh)))[hs]
            res[var] = (lnest.nested_stats(Qb, S2, dr.R.to_numpy(), delta, names, groups, cross, w=w), None, solves)
    new = "\n".join(nested_text(res, args, seed, Q0, se_Q, names))
    i = old.index("\n## Nested runs (true theta draws)")
    j = old.find("\n## ", i + 5)
    rest = old[j:] if j >= 0 else "\n"
    if Rh is not None:
        rest = strata_inner_text(rest, Rh)
    (d / "summary.md").write_text(old[:i] + new + rest)


def strata_Nh(txt):
    """N_h (K,) read back from the 'all N = [...] samples' sentence of a stratified summary's inner-IS section (None if absent)."""
    import re
    m = re.search(r"all N = \[([\d, ]+)\] samples", txt)
    return None if m is None else np.array([int(x) for x in m.group(1).split(",")])


def strata_inner_text(txt, Rh):
    """Replace the nominal-R sentences of the 'Inner importance sampling' section of a stratified run (written with the single
    nominal R) by the per-stratum n0, n_j and N_h of inner_is_text, for R_h (K,) by stratum; alpha and the bus count are read
    back from the text."""
    import re
    if "R_h = " in txt.split("## Stratified outer draws")[0]:  # already written per stratum
        return txt
    a = float(re.search(r"alpha = ([\d.]+)", txt).group(1))
    nb = len(re.search(r"n_j = \[([^\]]*)\] from bus", txt).group(1).split(","))
    cnt = [iis.mix_bus_counts(int(r_), a, nb) for r_ in Rh]
    old_d = re.search(r"n0 = \d+ from p_thetab \(round\(alpha R\), alpha = [\d.]+, R = \d+\) shared by every test bus, and n_j = \[[^\]]*\] from", txt).group(0)
    new_d = (f"n0 = {[int(c_[0]) for c_ in cnt]} from p_thetab (round(alpha R_h), alpha = {a:g}, R_h = {np.asarray(Rh).tolist()} by stratum) shared by every test bus, "
             f"and n_j = {[c_[1].tolist() for c_ in cnt]} from")
    txt = txt.replace(old_d, new_d)
    return re.sub(r"all N = \d+ samples", f"all N = {[int(c_[0] + c_[1].sum()) for c_ in cnt]} samples (N_h by stratum for the stratified design)", txt)


def parser():
    """Command-line parser of the nested runs (all cases)."""
    import argparse

    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--B", type=int, default=100, help="theta draws (nested)")
    ap.add_argument("--R", type=int, default=1000, help="samples per theta draw (nested)")
    ap.add_argument("--jk-groups", type=int, default=10, help="nested --inner-is tail means: k groups (sample rank within stratum mod k) of the k-group jackknife of T")
    ap.add_argument("--n", type=int, default=None, help="samples of the delta run (default B R)")
    ap.add_argument("--variants", default="all,bias,spread,rho", help="nested runs: groups perturbed")
    ap.add_argument("--nested-variants", default="", help="ny, texas2k: nested (theta draw) runs, comma list of "
                    "bias, spread, tail, skew, all (B draws x R samples each; default none: delta interval only)")
    ap.add_argument("--toy-draws", type=int, default=4000)
    ap.add_argument("--batch", type=int, default=4000)
    ap.add_argument("--bias-model", choices=("equi", "tracked"), default="tracked",
                    help="tracked (default, as the NY/Texas grid cases): Cov(b) = Delta_b^2 C; equi: one-year change")
    ap.add_argument("--theta-law", choices=("yearly", "tracker"), default="yearly",
                    help="ny, texas2k nested: outer parameter law. yearly (default): theta0 +- the yearly Deltas. tracker: per-zone bias range Delta' "
                         "of the tracker, shape centres shifted by tracked - raw fit (lmpsens.zone_theta.tracker_law, results/tracker_range/)")
    ap.add_argument("--tag", default="", help="write to results/case118_nested/<tag>/")
    ap.add_argument("--scarcity", default="", choices=("", "iso"),
                    help="ny, texas2k: ISO-style scarcity pricing (grid_cases.SCARCITY: reserve shortage curve and line-limit penalty; "
                         "prices statistics still capped at VOLL); output goes to <tag>_scarcity_<name>. Default none: the plain model")
    ap.add_argument("--fast-start-mw", type=float, default=None, help="quick-start capacity Q (MW): the next offline gas units in merit order up to Q join the Network with Pmin 0 and a flat average cost (mp.texas2k_operating_point, mp.ny_case); output tag suffix _fs<Q>")
    ap.add_argument("--faces", action="store_true", help="ny, texas2k: also solve the dual-face LPs (lambda_up / lambda_dn) at shedding samples, as a check; statistics use min(LMP, VOLL) either way")
    ap.add_argument("--stats", choices=("full", "short"), default="full")
    ap.add_argument("--delta-b", type=float, default=None,
                    help="tracked bias Delta_b, units of the hour's sd (default: 'b, zones pooled' of nyiso_param_table/tracking.parquet)")
    ap.add_argument("--tracked-rest", action=argparse.BooleanOptionalAction, default=True,
                    help="spread and rho as tracking errors (default; --no-tracked-rest: one-year changes)")
    ap.add_argument("--day-spread", action="store_true",
                    help="with tracked-rest: spread from the whole-day ewma 60 row (delta.parquet), not the single-hour row of the grid cases")
    ap.add_argument("--rho-transfer", choices=("same", "scaled"), default="scaled",
                    help="Delta_z on bus pairs: same as zone pairs, or times a_i a_j (main run)")
    ap.add_argument("--check-draws", type=int, default=2000, help="theta draws for the total-load log-sd check")
    ap.add_argument("--seed", type=int, default=None, help="base seed (default 20261140); all seeds derive from it")
    ap.add_argument("--lookup", choices=("walk", "cache"), default="walk",
                    help="region look-up: walk from the forecast (default) or stored regions tested by count")
    ap.add_argument("--workers", type=int, default=1, help="ny, texas2k: processes for the OPF solves")
    ap.add_argument("--block", type=int, default=None, help="ny, texas2k: samples drawn, solved and reduced at a time (default grid_cases.BLOCK)")
    ap.add_argument("--tail-mean", action="store_true",
                    help="ny, texas2k: also save T = E[lambda | lambda > c] rows (and the inner cov of excess and P) in nested.parquet")
    ap.add_argument("--nug-pairs", type=int, default=None,
                    help="ny, texas2k: paired samples (common random numbers) for the nug slope at nug0 -/+ h, 2 solves each "
                         "(default n // 20; 0: the score estimate only)")
    ap.add_argument("--save-nested-samples", action="store_true",
                    help="ny, texas2k: also write nested_samples.parquet (variant, draw, sample, lmp0, lmp1 float64 $/MWh at the test buses, lmp_up, lmp_dn at "
                         "bus 0, shed_mw), one row per nested sample; no change to the draws or nested.parquet")
    ap.add_argument("--theta0-only", action="store_true", help="ny, texas2k: stop after the plain theta0 samples; write samples.parquet (sample, lmp, shed_mw, reserve_price) only")
    ap.add_argument("--save-inner", action="store_true",
                    help="ny, texas2k: write inner.parquet (variant, draw, sample, lmp, shed_mw, logw = log p_theta/q) of the first bus; theta0 samples are draw -1, logw 0")
    ap.add_argument("--inner-is", action="store_true",
                    help="ny, texas2k nested: importance-sampled inner draws, q_b = alpha p_thetab + (1 - alpha) g_shed (shed proposal at theta0)")
    ap.add_argument("--nu-q", type=float, default=4.0, help="--inner-is: proposal tail index at S (as case118_is_prod --nu-q)")
    ap.add_argument("--is-target", choices=("shed", "tail", "mix", "mix_bus"), default=None,
                    help="--inner-is: proposal g: 'shed' (shed_proposal at theta0) or 'tail' (multivariate t, --nu-q d.o.f., fitted to the theta0 errors with "
                         "lambda > c at any test bus; needs --tail-mean, no extra solves). Default tail with --tail-mean, else shed")
    ap.add_argument("--price-buses", default=None, help="ny, texas2k nested: comma list of test (price) buses, e.g. 7293,7049,7337,6320 (default grid_cases.CASES[case]['buses'])")
    ap.add_argument("--mix-sc", type=float, default=None, help="--is-target mix_bus: component scale in sd of y (default grid_cases.MIXB_SC = 1)")
    ap.add_argument("--mix-scan-iters", type=int, default=None, help="--is-target mix_bus: bisection steps per scan direction (default grid_cases.MIXB_ITERS = 4)")
    ap.add_argument("--is-bus-frac", default=None, help="--is-target mix_bus: comma fractions of the component budget per test bus, e.g. 0.7,0.3 (default equal: "
                                                        "n_j = R - round(alpha R) each, n0 = round(alpha R) shared)")
    ap.add_argument("--tail-clusters", type=int, default=0, help="--is-target tail: K > 1 gives a mixture of K tilts, one per k-means cluster of the whitened theta0 exceeders (seeded by --seed)")
    ap.add_argument("--is-alpha", type=float, default=0.5, help="--inner-is: weight alpha of p_thetab in q_b (w <= 1 / alpha)")
    ap.add_argument("--strata-from", default=None, help="grid cases, variant all: stratified outer draws designed from this finished plain run "
                    "(directory with nested.parquet, same case and seed; grid_cases.strata_setup); --B is then the allocation's total")
    ap.add_argument("--strata-n", type=int, default=2000, help="--strata-from: outer draws to allocate")
    ap.add_argument("--strata-K", type=int, default=4, help="--strata-from: number of equal-probability strata on s = u.z")
    ap.add_argument("--R-strata", default=None, help="--strata-from: inner sizes R_h per stratum, comma separated (nominal R of each draw)")
    ap.add_argument("--R-strata-from", default=None, help="plain run directory with the strata_sizing.json of experiments/size_strata.py: "
                    "sets --R-strata, --strata-n and --strata-K from it (and --strata-from to it if not given)")
    ap.add_argument("--call-size", type=int, default=10_000,
                    help="nested: samples of consecutive theta draws gathered into one look-up call (at least this many)")
    ap.add_argument("--family", choices=("gauss", "t", "skewt"), default="gauss",
                    help="marginals: Gaussian, or Student-t / Jones-Faddy skew-t joined by a Gaussian copula")
    ap.add_argument("--delta-tail", type=float, default=None, help="Delta of 1/nu (default: shape_tracking_row('tail'))")
    ap.add_argument("--delta-skew", type=float, default=None, help="Delta of g (default: shape_tracking_row('skew'))")
    ap.add_argument("--r-tail", type=float, default=None, help="between-bus correlation of 1/nu changes (default: tracked rbar)")
    ap.add_argument("--r-skew", type=float, default=None, help="between-bus correlation of g changes (default: tracked rbar)")
    ap.add_argument("--delta-s", type=float, default=None, help="spread Delta (log s), overrides the tracked value")
    ap.add_argument("--r-s", type=float, default=None, help="between-bus correlation of spread changes (override)")
    ap.add_argument("--buses", default=None, help="'bus:c,...': E[lambda_bus] and P(lambda_bus > c), $/MWh; or 'all'")
    ap.add_argument("--thresholds", default="", help="with --buses all: 'bus:c,...' fixed thresholds ($/MWh), or "
                    "an earlier run's thresholds.parquet")
    ap.add_argument("--quantile", choices=QUANTILE_NAMES, default=cop.QUANTILE_DEFAULT,
                    help="copula families: method for T_i(z) = F_i^-1(Phi(z)) (lmpsens.quantile)")
    ap.add_argument("--case", choices=("case118", "ny", "texas2k"), default="case118",
                    help="network, dataset fits and bus correlation (ny, texas2k: experiments/grid_cases)")
    ap.add_argument("--corr-pairs", default=None, help="ny, texas2k nested: comma list of 'log_s:inv_nu', 'bias:inv_nu': draws the same-zone errors "
                    "jointly with the measured cross-tracking r (default: per case, CASES['corr_pairs']: ny both pairs, texas2k none; 'none' = independent groups)")
    ap.add_argument("--recap", metavar="RUN", default=None, help="no solves (except with --recap-nug): write delta_cap<c>.parquet of results/<case>_nested/RUN (nested.recap_delta); needs the run's --seed, --family, --scarcity, --fast-start-mw")
    ap.add_argument("--cap", type=float, default=None, help="with --recap: cap, $/MWh (default VOLL)")
    ap.add_argument("--recap-nug", action="store_true", help="with --recap: solve the 2 n/20 paired nug arms (saved as nug_arms.parquet) for the row nug")
    ap.add_argument("--error-table", metavar="RUN", default=None, help="no solves: write results/<case>_nested/RUN/error_table.md and .parquet (nested.error_table) and exit")
    ap.add_argument("--season", default="summer", choices=tuple(gc.SEASONS), help="ny, texas2k: error-model cell, zone fits and tracker shifts of the season (grid_cases.set_season); "
                    "non-summer: the tag gets the suffix _<season>, and the other seasonal inputs (thresholds, theta0) must come from that season's runs")
    ap.add_argument("--resume", action="store_true", help="ny, texas2k nested: continue a killed run from its per-group shards (results/<case>_nested/<tag>/nested_shards/), same results as an uninterrupted run")
    ap.add_argument("--solver", choices=("monitored", "direct"), default="monitored",
                    help="ny, texas2k: OPF for the samples, lmpsens.monitored.MonitoredOPF (constraint generation) "
                    "or one direct Network.solve each")
    return ap


def main(argv=None):
    """Parse, check, and run: --case case118 in experiments.case118_nested.main, ny and texas2k in nested_main."""
    ap = parser()
    args = ap.parse_args(argv)
    if getattr(args, "faces", False) and getattr(args, "scarcity", None):
        ap.error("--faces is not supported with --scarcity (the dual-face LPs assume the plain model)")
    if args.recap:
        cop.set_quantile(args.quantile)
        return recap_delta(args)
    if args.error_table:
        return error_table(args.case, args.error_table)
    if not args.tracked_rest and (args.day_spread or args.delta_s is not None or args.r_s is not None):
        ap.error("--day-spread, --delta-s and --r-s need tracked-rest (they override the tracked spread)")
    if args.case == "case118" and args.workers > 1:
        ap.error("--workers > 1 is only used for ny and texas2k; case118 runs serially")
    if args.case == "case118":
        from experiments import case118_nested as cn  # local: case118_nested imports this module

        return cn.main(args)
    if args.R_strata_from:
        if args.R_strata:
            ap.error("--R-strata-from sets --R-strata; give one of them")
        apply_sizing(args)
    cop.set_quantile(args.quantile)
    gc.set_season(args.season)
    if args.season != "summer":
        args.tag = f"{args.tag}_{args.season}" if args.tag else args.season
    return nested_main(args)


if __name__ == "__main__":
    main()
