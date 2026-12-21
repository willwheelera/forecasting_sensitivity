"""Importance sampling of load-shedding prices (VOLL 1000 $/MWh), with the proposal built from a network scan.

Target p_theta: the Student-t / skew-t Gaussian-copula error model of experiments/case118_nested (k = 99 loaded buses).
Event: some bus's LMP >= VOLL - 1 $/MWh; per-bus rates likewise. Errors in MW, prices in $/MWh.

1. Scan (no samples). From the forecast, push each loaded bus j's load up along +e_j to 30 sd_j. Each region's polytope
   A xi <= b gives the exit point along the ray exactly; one OPF solve per new region entered. The first region with a
   bus at VOLL gives bus j's threshold (MW) and the facet a xi <= beta of the last non-shedding region that the ray
   leaves through. Because VOLL is above every offer, the set of loads served without shedding is (where shedding and
   unservability coincide) a convex polytope, so each such facet bounds the whole no-shedding set: a xi > beta implies
   shedding. Distinct facets are the shedding modes; a mode's buses are those carrying >= 5% of var(a x) (independent
   approximation). For each shedding region the scan entered, the nearest point in the Gaussian metric
   Sigma = diag(sd) R diag(sd) (a QP, a ranking approximation) is also recorded.
2. Proposal (scan only). Defensive mixture q = (1 - alpha) p + alpha sum_m pi_m q_m; q_m = p with 1/nu_i + c at the
   buses of mode m (same g; clipped as in draw_theta). pi_m proportional to P_m^gamma, P_m the target's probability of
   the mode in closed form per theta draw: single-bus modes the exact marginal tail beyond the MW threshold;
   multi-bus modes the larger of the one-big-jump sum over the carriers and the Gaussian tail of a x
   (an approximation; it only sets pi). alpha, c, gamma chosen on exact single-bus tails (no OPF), every setting's
   variance estimated from one sample of the heaviest setting h, reweighted.
   Weight w = p/q <= 1/(1 - alpha), with the heavier draws and the normal scores from the JF quantile grid
   (sample_mixture(weights='grid'), lmpsens.importance.mixture_log_weight_latent; 1e-7 from exact) in every run since
   2026-11-17. Earlier runs: --weights table (theta0, known, settings study) --nested-weights exact --quantile grid-v1.
Region look-up: case118_sampling.Walk (from the forecast; --lookup cache for the count-ordered Cache), in calls of
--call-size samples (nested: consecutive theta draws gathered into one call).
3. Runs: theta0 t / skew-t; known case (t, spreads s = 1.5) against the plain MC of results/case118_is_prod; nested
   B x R with the allbus 'all' theta draws. Each run's cache starts from the scan's regions.

Writes results/case118_is/: summary.md, scan.parquet (per bus), modes.parquet, scan_regions.parquet (QP distances),
region_cache.npz (scan regions: A, b relative to the forecast pd0, and pd0), regions.parquet (every region: LMPs,
basis, runs), design.parquet, samples.parquet, estimates.parquet, nested_draws.parquet, solves.parquet,
solve_log.parquet (per OPF solve during sampling: run, sample index).

Run:  uv run python experiments/case118_is.py [--scan-only] [--B 1000] [--R 1000]
      settings study only: ... --design-only FILE.parquet [--n-design N] [--grid-alpha 0.8 0.9 0.95 ...]
      weight paths: [--weights {grid,table,exact}] [--nested-weights {grid,exact}] (default grid for both)
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")  # serial timing, before numpy loads

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

from experiments import case118_nested as cn
from experiments.case118_is_prod import ALLBUS, VOLL, exact_tail, f3, family_model, pm, plain_nested, sdiv
from lmpsens.inner_is import is_est, weight_diag
from experiments.case118_sampling import TOL, Cache, Walk, solve_log
from lmpsens.distributions import _jf_ab, _jf_from_score, jf_moments
from lmpsens.importance import (component_cells, latent_p_scores, mixture_log_weight_latent,
                                mixture_log_weight_reweight, mixture_log_weight_sets)
from lmpsens import copula as cop

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "case118_is"
PROD = ROOT / "results" / "case118_is_prod"
SEED = 20261600  # theta0 t/skewt SEED + 1/2; known IS SEED + 3; nested inner t/skewt SEED + 10/11;
#                  design study SEED + 1000 + 100 D_H (bootstrap SEED + 1050 + 100 D_H)
MAX_SD = 30.0
STEP = 1e-4  # MW past an exit point, to land in the next region
SHARE = 0.05  # a bus carries a mode if it holds >= 5% of var(a x) (independent approximation)
EXPECT = (112, 90, 34, 78, 74, 15, 4, 18, 19, 77, 32, 76)  # buses seen at VOLL in sampling (checked, not used)


# ---- scan -------------------------------------------------------------------------------------------------------

def voll_buses(table, r, bus_ids):
    return tuple(int(b) for b in bus_ids[np.asarray(table.lmp[r]) >= VOLL - 1])


def find_region(table, ids, x, exclude):
    """First known region (in ids) other than `exclude` that holds x (k,), or None."""
    for r in ids:
        if r != exclude and (table.A[r] @ x <= table.b[r] + TOL).all():
            return r
    return None


def scan(table, D, t_max, bus_ids_all, ids):
    """Rays xi = t D[:, j] from the forecast (t from 0 to t_max[j]; D[j, j] = 1, so t is bus j's load increase in
    MW). Exit points come from the region polytopes; one OPF solve per region not yet known. Per ray: the first
    shedding point (t, region, buses at VOLL), the facet of the last non-shedding region the ray leaves through, and
    every bus at VOLL in any region crossed up to t_max. `ids` (known region ids) grows in place.
    Returns rows, solve count, solve time."""
    k, nd = D.shape
    rows, n_solve, t_solve = [], 0, 0.0
    for j in range(nd):
        d = D[:, j]
        r, t, crossed, reach = 0, 0.0, 1, set()
        row = dict(ray=j, thr_mw=np.nan, shed_region=-1, voll_at="", facet_a=None, facet_b=np.nan)
        while True:
            A, b = table.A[r], table.b[r]
            ad = A @ d
            pos = ad > 1e-12
            dt = ((b - (A @ d) * t)[pos] / ad[pos]) if pos.any() else np.array([np.inf])
            i = int(np.argmin(dt))
            t_exit = t + max(dt[i], 0.0)
            if t_exit > t_max[j]:
                break
            x = (t_exit + STEP) * d
            r_new = find_region(table, ids, x, r)
            if r_new is None:
                r_new, dts = table.add(x)
                n_solve += 1
                t_solve += dts
                if r_new not in ids:
                    ids.append(r_new)
            crossed += 1
            vb = voll_buses(table, r_new, bus_ids_all)
            reach.update(vb)
            if vb and row["shed_region"] < 0:
                ri = np.flatnonzero(pos)[i]
                row.update(thr_mw=t_exit, shed_region=r_new, voll_at=",".join(map(str, vb)), facet_a=A[ri].copy(),
                           facet_b=float(b[ri]))
            r, t = r_new, t_exit + STEP
        row.update(regions_crossed=crossed, reach=",".join(map(str, sorted(reach))))
        rows.append(row)
    return rows, n_solve, t_solve


def nearest_point(AL, b):
    """argmin |w| s.t. AL w <= b (Gurobi QP), w whitened; w = 0 if feasible."""
    import gurobipy as gp
    from lmpsens.dcopf import _gurobi_env
    if (b >= -TOL).all():
        return np.zeros(AL.shape[1])
    m = gp.Model(env=_gurobi_env())
    w = m.addMVar(AL.shape[1], lb=-np.inf)
    m.addConstr(AL @ w <= b)
    m.setObjective(w @ w, gp.GRB.MINIMIZE)
    m.optimize()
    if m.Status != gp.GRB.OPTIMAL:
        raise RuntimeError(f"QP status {m.Status}")
    return np.asarray(w.X)


def carriers(v_sd, frac=SHARE):
    """Indices whose squared entries hold >= frac of the total, largest first."""
    sh = v_sd**2 / (v_sd**2).sum()
    o = np.argsort(-sh)
    return o[sh[o] >= frac]


def build_modes(rows, sd, Sigma):
    """Distinct exit facets (a x <= beta, normalised) -> modes: a (k,), beta (MW-scaled), buses (indices), Gaussian
    distance beta / sqrt(a' Sigma a), the rays that found it."""
    modes = []
    for rw in rows:
        if rw["facet_a"] is None:
            continue
        a, beta = rw["facet_a"], rw["facet_b"]
        nrm = np.linalg.norm(a)
        a, beta = a / nrm, beta / nrm
        for md in modes:
            if np.abs(md["a"] - a).max() < 1e-7 and abs(md["beta"] - beta) < 1e-5 * max(1, abs(beta)):
                md["rays"].append(f"{rw['family']}:{rw['bus']}")
                break
        else:
            cb = carriers(a * sd)
            modes.append(dict(a=a, beta=beta, buses=cb, rays=[f"{rw['family']}:{rw['bus']}"],
                              gdist=beta / np.sqrt(a @ Sigma @ a)))
    return modes


# ---- proposal ---------------------------------------------------------------------------------------------------

def mode_probs(modes, b, s, sd, R, nu, g):
    """Closed-form approximate target probability of each mode a x > beta at theta (b, s (k,), R, nu, g (k,)): the
    larger of the one-big-jump sum sum_i P(x_i > (beta - sum_{l != i} a_l mu_l) / a_i) over the carriers (exact
    marginal tails; exact for a facet on one bus) and the Gaussian tail of a x (mean a mu, sd from s, sd, R)."""
    import scipy.stats
    mu = b * sd
    out = np.empty(len(modes))
    for mi, md in enumerate(modes):
        a, beta = md["a"], md["beta"]
        am = a @ mu
        jump = 0.0
        for i in md["buses"]:
            if a[i] > 0:
                t_i = (beta - am + a[i] * mu[i]) / a[i]
                jump += float(exact_tail(t_i / sd[i], b[i], s[i], nu[i], g[i]))
        ss = s * sd * a
        out[mi] = max(jump, float(scipy.stats.norm.sf((beta - am) / np.sqrt(ss @ R @ ss))))
    return out


def heavy_shape(nu, g, c):
    """1/nu + c, same g, clipped (1/nu_L, 1/nu_R in [0.002, 0.45])."""
    u, gq, _ = cop.clip_shape(1 / np.asarray(nu, float) + c, np.asarray(g, float).copy())
    return 1 / u, gq


def mixture_pi(P, gamma):
    w = np.where(P > 0, P, 0.0) ** gamma
    return w / w.sum()


WEIGHTS = ("grid", "table", "exact")  # sample_mixture's paths for the heavier draws and the weights; see there


def sample_mixture(rng, n, b, s, sd, R, nu, g, comps, pi, alpha, c, table=None, weights="grid", latent=False):
    """n samples from the defensive mixture at theta. Returns x (n, k) MW, log w (n,), component (n,) (0 = p,
    m + 1 = q_m). The target's cells come from `table` (default cn.shape_table(nu, g)); `weights` selects how the
    heavier components' cells and the weights' normal scores are computed, from the same random numbers:
      'grid' (default since 2026-11-17 for every run; needs the 'grid' quantile method): heavier cells from the grid,
             one evaluator of q's shapes for all of them, weights from the latent scores
             (lmpsens.importance.mixture_log_weight_latent);
      'table' (fixed theta only; the theta0 / known runs before 2026-11-17): heavier cells from per-component quantile
             evaluators (cn.shape_table), weight scores from cached per-shape tables (lmpsens.importance.ScoreTable);
      'exact' (the nested runs before 2026-11-17): heavier cells by the exact inverse, weight scores by the
             incomplete beta (mixture_log_weight_sets).
    latent=True also returns the standardised errors E (n, k) and the latent normal scores z (n, k) used to draw them
    (z equals the normal score under p except in a heavier component's cells), for reweighting."""
    if weights not in WEIGHTS:
        raise ValueError(f"weights must be one of {WEIGHTS}, not {weights!r}")
    k = len(sd)
    b, s = np.broadcast_to(b, k), np.broadcast_to(s, k)
    comp = rng.choice(len(comps) + 1, n, p=np.r_[1 - alpha, alpha * pi])
    z = rng.standard_normal((n, k)) @ np.linalg.cholesky(R).T
    tab = table if table is not None else cop.shape_table(nu, g)
    T = tab.T(z)
    a, bb, _, _ = _jf_ab(nu, g)
    m, st, _, _ = jf_moments(a, bb)
    E = (T - m) / st
    nu_q, g_q = heavy_shape(nu, g, c)
    aq, bq, _, _ = _jf_ab(nu_q, g_q)
    mq, sq, _, _ = jf_moments(aq, bq)
    if weights == "grid":
        if not hasattr(tab, "T_at"):
            raise ValueError("weights='grid' needs the 'grid' quantile method (lmpsens.quantile.JFGrid)")
        U, H = component_cells(comp, comps)
        ev_q = tab.grid.for_shapes(nu_q[U], g_q[U])  # same grid as the target draw
        i, j = np.nonzero(H)
        E[i, U[j]] = (ev_q.T_at(z[i, U[j]], j) - mq[U[j]]) / sq[U[j]]
        lw = mixture_log_weight_latent(E, z, comp, np.linalg.inv(R), comps, tab.take(U), ev_q, alpha, pi)
        if latent:
            return b * sd + s * sd * E, lw, comp, E, z
        return b * sd + s * sd * E, lw, comp
    table_scores = weights == "table"
    for mi, cols in enumerate(comps):
        i = np.flatnonzero(comp == mi + 1)
        if len(i):
            zc = z[np.ix_(i, cols)]
            Tq = (cop.shape_table(nu_q[cols], g_q[cols]).T(zc) if table_scores
                  else _jf_from_score(zc, aq[cols], bq[cols]))
            E[np.ix_(i, cols)] = (Tq - mq[cols]) / sq[cols]
    lw = mixture_log_weight_sets(E, z, np.linalg.inv(R), comps, (nu, g), (nu_q, g_q), alpha, pi, table_scores)
    if latent:
        return b * sd + s * sd * E, lw, comp, E, z
    return b * sd + s * sd * E, lw, comp


# ---- main -------------------------------------------------------------------------------------------------------

def run_scan(table, m, inp, case):
    """Two ray families from the forecast, to MAX_SD sd_j at bus j: the bus axes +e_j, and the Gaussian conditional
    means Sigma e_j / Sigma_jj (the most likely direction to a large x_j under the base correlation). Modes from the
    exit facets of both; QP nearest points of every shedding region entered."""
    sd, R = m["sd"], m["R"]
    k = len(sd)
    Sigma = np.outer(sd, sd) * R
    ids, t0 = [0], time.perf_counter()
    rows_e, n1, ts1 = scan(table, np.eye(k), MAX_SD * sd, case.bus_ids, ids)
    rows_c, n2, ts2 = scan(table, Sigma / np.diag(Sigma), MAX_SD * sd, case.bus_ids, ids)
    t_scan = time.perf_counter() - t0
    for fam, rr in (("axis", rows_e), ("cond", rows_c)):
        for rw in rr:
            rw.update(family=fam, bus=int(inp["bus_ids"][rw["ray"]]), sd_mw=sd[rw["ray"]],
                      thr_sd=rw["thr_mw"] / sd[rw["ray"]])
    modes = build_modes(rows_e + rows_c, sd, Sigma)
    Lc = np.linalg.cholesky(Sigma)
    t0 = time.perf_counter()
    qrows = []
    for r in ids:
        vb = voll_buses(table, r, case.bus_ids)
        if not vb:
            continue
        w = nearest_point(table.A[r] @ Lc, table.b[r])
        xs = Lc @ w
        cb = carriers(xs / sd)
        qrows.append(dict(region=r, voll_at=",".join(map(str, vb)), dist=float(np.linalg.norm(w)),
                          carriers=",".join(str(int(inp["bus_ids"][i])) for i in cb),
                          carrier_sd=",".join(f"{xs[i] / sd[i]:.1f}" for i in cb), shed_mw=table.info[r]["shed_mw"]))
    t_qp = time.perf_counter() - t0
    return rows_e + rows_c, ids, modes, pd.DataFrame(qrows), dict(
        solves=n1 + n2, solves_axis=n1, solves_cond=n2, t_solve=ts1 + ts2, t_scan=t_scan, t_qp=t_qp,
        regions=len(ids), qps=len(qrows))


def components(modes):
    """Group facets by their carrier set: one mixture component per distinct set. Returns comps (list of int arrays)
    and members (facet indices per component)."""
    groups = {}
    for fi, md in enumerate(modes):
        groups.setdefault(tuple(sorted(int(v) for v in md["buses"])), []).append(fi)
    return [np.array(k_) for k_ in groups], list(groups.values())


def comp_probs(modes, members, b, s, sd, R, nu, g):
    """Per component: the largest closed-form mode probability among its facets."""
    P = mode_probs(modes, b, s, sd, R, nu, g)
    return np.array([P[mb].max() for mb in members])


# Settings study. A setting is (alpha, c, gamma); h is the setting the samples are drawn from. D_H is h's index in
# the seed formula, clear of the d = 0..8 of the earlier one-run-per-setting studies.
# Earlier h: D_H = 20 (0.95, 0.27, 0.5), D_H = 21 (0.95, 0.27, 0). Now h = (0.95, c_cap, 1): the heaviest c the
# shape clip allows, so every c on the grid is reached by reweighting towards lighter tails.
D_H = 22
H_ALPHA, H_GAMMA = 0.95, 1.0
GRID_ALPHA, GRID_C, GRID_GAMMA = (0.8, 0.9, 0.95), (0.12, 0.16, 0.20, 0.24, 0.27, 0.30), (0.5, 1.0)
# Production setting (alpha, c, gamma), fixed 2026-11-16 from the settings study (1M samples from h, seed D_H;
# design_reweighted_g1.parquet and, with --grid-alpha 0.8 0.9 0.95 0.97 0.98 0.99, design_reweighted_g1_alpha.parquet;
# report: experiments/case118_is_design_report.py). c = 0.27 is the best c at every alpha; gain grows only as alpha
# (0.95 -> 0.99: +4%), so alpha stays at 0.95 to keep the weight bound for events the scan missed at 1/(1-alpha) = 20.
PROD_SETTING = (0.95, 0.27, 1.0)


def c_cap(nu, g):
    """Largest c with 1/nu_i + c unclipped at every bus: min_i (0.45 - |g_i|/2 - 1/nu_i) (clip_shape's upper bound on
    1/nu, which keeps 1/nu_L, 1/nu_R <= 0.45)."""
    u, _, _ = cop.clip_shape(np.full(np.shape(nu), 10.0), np.asarray(g, float))
    return float((u - 1 / np.asarray(nu, float)).min())


def settings_grid(cap, alphas=GRID_ALPHA):
    """h and the grid: alpha in `alphas` (default GRID_ALPHA) x c in GRID_C + (cap,) x gamma in GRID_GAMMA."""
    return (H_ALPHA, cap, H_GAMMA), [(a_, c_, gm) for a_ in alphas for c_ in GRID_C + (cap,) for gm in GRID_GAMMA]


def setting_values(E, z, comp, F, lw_h, Rinv, nu, g, comps, settings, weights="grid", table=None):
    """Second-moment terms of each setting's IS estimator, from samples of h.

    E, z (r, k), comp (r,): standardised errors, latent scores and components of r samples from h
    (sample_mixture(latent=True)); F (r, m) bool events; lw_h (r,) log p/h; settings: S tuples (alpha, c, pi (M,))
    defining q_s. Returns V (S, r, m), V = (p/h)(p/q_s) f, so that E_h[V_s] = E_p[(p/q_s) f] = E_{q_s}[((p/q_s) f)^2],
    the per-sample second moment of setting s's estimator; and lw (S, r), log (p/h)(p/q_s). Only rows with some event
    contribute, so pass only those.
    weights 'grid' (default; table = p's grid evaluator over all k columns, default cn.shape_table(nu, g)): p's scores
    at the components' columns once from the latent scores (lmpsens.importance.latent_p_scores), each q_s's by
    inverting the grid (mixture_log_weight_reweight). 'table' / 'exact': mixture_log_weight_sets with per-shape score
    tables / the incomplete beta (the settings studies before 2026-11-17 used 'table')."""
    V = np.zeros((len(settings),) + F.shape)
    LW = np.full((len(settings), len(F)), -np.inf)
    if len(F) == 0:
        return V, LW
    if weights == "grid":
        tab = table if table is not None else cop.shape_table(nu, g)
        U, H = component_cells(comp, comps)
        zp, lp = latent_p_scores(E, z, U, H, tab.take(U))
    for i, (alpha, c, pi) in enumerate(settings):
        nu_q, g_q = heavy_shape(nu, g, c)
        if weights == "grid":
            lr = mixture_log_weight_reweight(E, z, U, zp, lp, Rinv, comps, tab.grid.for_shapes(nu_q[U], g_q[U]),
                                             alpha, pi)
        else:
            lr = mixture_log_weight_sets(E, z, Rinv, comps, (nu, g), (nu_q, g_q), alpha, pi, weights == "table")
        LW[i] = lw_h + lr
        V[i] = np.exp(LW[i])[:, None] * F
    return V, LW


def bootstrap_counts(n, r, boot, rng):
    """(boot, r) counts of r given rows in `boot` bootstrap resamples of all n rows: the first r entries of
    Multinomial(n, (1/n, ..., 1/n, 1 - r/n)), exactly the joint law of those rows' counts. Enough whenever all other
    rows contribute zero to the statistic."""
    return rng.multinomial(n, np.r_[np.full(r, 1 / n), 1 - r / n], size=boot)[:, :-1].astype(float)


def design_study(m, comps, members, modes, axis, n, boot=200, chunk=100_000, h=None, settings=None, d_h=D_H,
                 alphas=GRID_ALPHA, weights="grid"):
    """No OPF, theta0 (t). One run of n samples from h (seed SEED + 1000 + 100 d_h, chunks of `chunk`), events f: each
    single-bus tail P(x_j > thr_j) beyond its axis-scan threshold (MW) and their union 'any' (exact = sum; overlaps
    negligible). Per event, h's own estimate mean((p/h) f) with se from all n samples and z against the exact value.
    Per setting s and event: Var_s = mean(v_s) - P^2 with v_s = (p/h)(p/q_s) f (setting_values) and
    gain_s = P (1 - P) / Var_s (plain MC variance per sample over IS variance per sample, P exact). Bootstrap (seed
    SEED + 1050 + 100 d_h, `boot` resamples of all n rows, shared by all settings) gives se of each gain and of its
    ratio to the best setting's gain for the same event. Extra event 'worst bus': min over the buses with hits under
    h of gain_s,j (in a resample, a bus with no hits has zero variance and does not set the minimum). max_w: largest
    (p/h)(p/q_s) among the samples where 'any' occurs; w_bound = 1 / ((1 - alpha_h)(1 - alpha_s)) bounds it. var_rse: se of mean(v_s) from all n samples over Var_s, the relative se of the variance
    itself (linear in the samples, so it scales as 1/sqrt(n)). `weights`: the sample_mixture / setting_values path
    (h's draws and weights, and the reweighting to every setting). Returns one row per (setting, event)."""
    sd, R, nu, g = m["sd"], m["R"], m["nu"], m["g"]
    k = len(sd)
    h0, s0 = settings_grid(c_cap(nu, g), alphas)
    h, settings = h if h is not None else h0, settings if settings is not None else s0
    cols = np.array([a_["ray"] for a_ in axis])
    thr = np.array([a_["thr_mw"] for a_ in axis]) / sd[cols]
    exact = exact_tail(thr, 0.0, 1.0, nu[cols], g[cols])
    ex = np.r_[exact, exact.sum()]
    names = [str(a_["bus"]) for a_ in axis] + ["any"]
    tab = cop.shape_table(nu, g)
    P = comp_probs(modes, members, np.zeros(k), np.ones(k), sd, R, nu, g)
    seed, seed_b = SEED + 1000 + 100 * d_h, SEED + 1050 + 100 * d_h
    rng = np.random.default_rng(seed)
    t0 = time.perf_counter()
    keep, lw_all = [], []
    for lo in range(0, n, chunk):
        x, lw, comp, E, z = sample_mixture(rng, min(chunk, n - lo), 0.0, 1.0, sd, R, nu, g, comps,
                                           mixture_pi(P, h[2]), h[0], h[1], tab, weights=weights, latent=True)
        f = x[:, cols] / sd[cols] > thr
        F = np.column_stack([f, f.any(1)])
        i = np.flatnonzero(F[:, -1])
        keep.append((E[i], z[i], comp[i], F[i], lw[i]))
        lw_all.append(lw)
    E, z, comp, F, lw = (np.concatenate([kk[j] for kk in keep]) for j in range(5))
    lw_all = np.concatenate(lw_all)
    t_sample = time.perf_counter() - t0
    t0 = time.perf_counter()
    Wf = np.exp(lw)[:, None] * F  # (p/h) f on the event rows; zero elsewhere
    est = Wf.sum(0) / n
    se = np.sqrt(((Wf**2).sum(0) / n - est**2) / (n - 1))
    V, LW = setting_values(E, z, comp, F, lw, np.linalg.inv(R), nu, g, comps,
                           [(a_, c_, mixture_pi(P, gm)) for a_, c_, gm in settings], weights, tab)
    C = bootstrap_counts(n, len(F), boot, np.random.default_rng(seed_b))
    with np.errstate(divide="ignore", invalid="ignore"):
        m2 = V.sum(1) / n
        var = m2 - ex**2  # (S, m)
        var_rse = np.sqrt(((V**2).sum(1) / n - m2**2) / (n - 1)) / var  # se of mean(v_s) over Var_s, all n samples
        gain = np.where(var > 0, ex * (1 - ex) / var, np.nan)
        var_b = np.einsum("br,srm->bsm", C, V) / n - ex**2
        gain_b = np.where(var_b > 0, ex * (1 - ex) / var_b, np.nan)  # (boot, S, m); no hits in a resample: nan
        hb = np.flatnonzero(F[:, :-1].any(0))  # buses with hits under h
        worst = gain[:, hb].min(1) if len(hb) else np.full(len(settings), np.nan)
        worst_b = (np.where(var_b > 0, ex * (1 - ex) / var_b, np.inf)[:, :, hb].min(2) if len(hb)
                   else np.full(gain_b.shape[:2], np.nan))
        worst_b[~np.isfinite(worst_b)] = np.nan
        gain, gain_b = np.column_stack([gain, worst]), np.concatenate([gain_b, worst_b[:, :, None]], axis=2)
        fin = np.isfinite(gain)
        best = np.array([int(np.nanargmax(gain[:, j])) if fin[:, j].any() else 0 for j in range(gain.shape[1])])
        cols_m = np.arange(gain.shape[1])
        ratio, ratio_b = gain / gain[best, cols_m], gain_b / gain_b[:, best, cols_m][:, None, :]
    names = names + ["worst bus"]
    nan1 = np.array([np.nan])
    est, se, ex = np.r_[est, nan1], np.r_[se, nan1], np.r_[ex, nan1]
    var_rse = np.column_stack([var_rse, np.full(len(settings), np.nan)])
    hits = np.r_[F.sum(0), len(hb)]  # 'worst bus' row: number of buses entering the minimum
    t_rw = time.perf_counter() - t0

    def bse(a):  # bootstrap sd over the finite resamples
        ok = np.isfinite(a)
        return np.array([[a[ok[:, i, j], i, j].std(ddof=1) if ok[:, i, j].sum() > 1 else np.nan
                          for j in range(a.shape[2])] for i in range(a.shape[1])])

    gain_se, ratio_se = bse(gain_b), bse(ratio_b)
    w_h = np.exp(lw_all)
    h_info = dict(n=n, seed=seed, seed_boot=seed_b, boot=boot, d_h=d_h, weights=weights, h_alpha=h[0], h_c=h[1],
                  h_gamma=h[2],
                  h_ess_frac=w_h.sum() ** 2 / (n * (w_h**2).sum()), h_max_w=w_h.max(), seconds_sample=t_sample,
                  seconds_reweight=t_rw)
    rows = []
    for i, (alpha, c, gamma) in enumerate(settings):
        for j, nm in enumerate(names):
            rows.append(dict(setting=i, alpha=alpha, c=c, gamma=gamma, event=nm, exact=ex[j], h_hits=int(hits[j]),
                             h_est=est[j], h_se=se[j], h_z=(est[j] - ex[j]) / se[j] if se[j] > 0 else np.nan,
                             var_rse=var_rse[i, j], gain=gain[i, j], gain_se=gain_se[i, j], ratio_best=ratio[i, j],
                             ratio_best_se=ratio_se[i, j], best=i == best[j],
                             max_w=np.exp(LW[i].max()) if len(F) else np.nan, w_bound=1 / ((1 - h[0]) * (1 - alpha)),
                             **h_info))
    print(f"settings study: {n:,} samples from h in {t_sample:.1f} s, {len(F)} event rows, {len(settings)} settings "
          f"reweighted in {t_rw:.1f} s", flush=True)
    return pd.DataFrame(rows)


def pick(design):
    """The setting with the largest 'any' gain."""
    a = design[(design.event == "any") & np.isfinite(design.gain)]
    return a.sort_values("gain").iloc[-1]


def choose_design(m, comps, members, modes, axis, n, boot=200, alphas=GRID_ALPHA, weights="grid"):
    """Settings table (design_study over settings_grid(c_cap, alphas) from one sample of h) and the chosen row."""
    design = design_study(m, comps, members, modes, axis, n, boot, alphas=alphas, weights=weights)
    return design, pick(design)


def seeded_cache(table, scan_ids, kind="walk"):
    """A run's region look-up. 'walk' (case118_sampling.Walk): the scan's regions are in the table already, so a
    solve that lands in one stores nothing new. 'cache' (Cache): the scan's regions are searched first."""
    if kind == "walk":
        return Walk(table)
    cache = Cache(table)
    cache.ids, cache.counts = list(scan_ids), [0] * len(scan_ids)
    return cache


def classify_calls(cache, x, offset, size):
    """(n,) region ids of errors x (n, k), in look-up calls of `size` samples."""
    return np.concatenate([cache.assign(x[lo:lo + size], offset + lo, {}) for lo in range(0, len(x), size)])


def facet_hit(x, FA, Fb):
    """(n,) some scan facet violated, a x > beta (=> shedding if the no-shedding set is the convex polytope)."""
    return (x @ FA.T > Fb).any(1)


def plain_solves():
    """Plain-MC reference per run: (samples, OPF solves) dicts keyed by run name, read from the source runs' summary.md
    (the counts are not saved elsewhere): θ0 and nested from results/case118_nested/<allbus tag>/ ("Delta run n samples
    (k OPF solves); nested B × R (k OPF solves)"), known IS from the 'known plain' row of results/case118_is_prod."""
    import re
    n, k = {}, {}
    for fam, (tag, _) in ALLBUS.items():
        txt = (ROOT / "results" / "case118_nested" / tag / "summary.md").read_text()
        m = re.search(r"Delta run ([\d,]+) samples \((\d+) OPF solves\); nested (\d+) × ([\d,]+) \((\d+) OPF solves\)", txt)
        if m is None:
            raise ValueError(f"no delta/nested solve line in results/case118_nested/{tag}/summary.md")
        n[f"theta0 {fam}"], k[f"theta0 {fam}"] = int(m[1].replace(",", "")), int(m[2])
        n[f"nested {fam}"], k[f"nested {fam}"] = int(m[3]) * int(m[4].replace(",", "")), int(m[5])
    m = re.search(r"^\| known plain \| ([\d,]+) \| \d+ \| (\d+) \|", (PROD / "summary.md").read_text(), re.M)
    if m is None:
        raise ValueError("no 'known plain' row in results/case118_is_prod/summary.md")
    n["known IS"], k["known IS"] = int(m[1].replace(",", "")), int(m[2])
    return n, k


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--scan-only", action="store_true")
    ap.add_argument("--n", type=int, default=100_000, help="IS samples per theta0 / known run")
    ap.add_argument("--B", type=int, default=1000, help="theta draws, nested")
    ap.add_argument("--R", type=int, default=1000, help="IS samples per draw, nested")
    ap.add_argument("--n-design", type=int, default=1_000_000, help="pooled IS samples per design, no-OPF study")
    ap.add_argument("--boot", type=int, default=200, help="bootstrap resamples for the design gains' se")
    ap.add_argument("--grid-alpha", type=float, nargs="+", default=list(GRID_ALPHA),
                    help="alphas scored in the settings study (h and its samples unchanged)")
    ap.add_argument("--design-only", default=None, metavar="FILE",
                    help="scan, then the settings study only: write OUT/FILE (parquet) and stop; no other outputs")
    ap.add_argument("--s-known", type=float, default=1.5)
    ap.add_argument("--lookup", choices=("walk", "cache"), default="walk",
                    help="region look-up: walk from the forecast (default) or stored regions tested by count")
    ap.add_argument("--call-size", type=int, default=10_000,
                    help="samples per look-up call; nested: consecutive theta draws gathered until a call holds this many")
    ap.add_argument("--out", default=None, help="output directory (default results/case118_is)")
    ap.add_argument("--quantile", choices=cn.QUANTILE_NAMES, default=cop.QUANTILE_DEFAULT,
                    help="method for the Jones-Faddy quantiles T_i(z) (lmpsens.quantile)")
    ap.add_argument("--weights", choices=WEIGHTS, default="grid",
                    help="theta0, known and settings-study runs: heavier draws and weight scores from the quantile grid "
                         "(default since 2026-11-17), per-shape score tables ('table', earlier runs) or exact")
    ap.add_argument("--nested-weights", choices=("grid", "exact"), default="grid",
                    help="nested runs: quantile grid (default since 2026-11-17) or exact (incomplete beta, earlier "
                         "runs). Earlier runs: --weights table --nested-weights exact --quantile grid-v1")
    args = ap.parse_args()
    cop.set_quantile(args.quantile)
    if "grid" in (args.weights, args.nested_weights) and not args.quantile.startswith("grid"):
        ap.error("--weights / --nested-weights grid need a grid quantile method (--quantile grid or grid-v1)")
    global OUT
    if args.out:
        OUT = Path(args.out)
    OUT.mkdir(parents=True, exist_ok=True)
    case, table, _, loaded = cn.setup()
    bus_all = case.bus_ids.astype(int)
    models = {f: family_model(f) for f in ("t", "skewt")}
    inp, m_t = models["t"][0], models["t"][1]
    ids_l = inp["bus_ids"].astype(int)
    k = len(ids_l)

    # ---- 1. scan
    rows, scan_ids, modes, qp, sinfo = run_scan(table, m_t, inp, case)
    comps, members = components(modes)
    axis = [r_ for r_ in rows if r_["family"] == "axis" and r_["shed_region"] >= 0]
    if args.design_only:
        t0 = time.perf_counter()
        design, best = choose_design(m_t, comps, members, modes, axis, args.n_design, args.boot, args.grid_alpha,
                                     args.weights)
        design.to_parquet(OUT / args.design_only, index=False)
        print(f"settings study {time.perf_counter() - t0:.1f} s ({sinfo['solves']} scan solves); best 'any': "
              f"({best.alpha:g}, {best.c:.3f}, {best.gamma:g}) gain {best.gain:.3g} ± {best.gain_se:.2g}", flush=True)
        return
    scan_df = pd.DataFrame([{k_: v for k_, v in r_.items() if k_ != "facet_a"} for r_ in rows])
    scan_df.to_parquet(OUT / "scan.parquet", index=False)
    qp.to_parquet(OUT / "scan_regions.parquet", index=False)
    FA = np.array([md["a"] for md in modes])
    Fb = np.array([md["beta"] for md in modes])
    comp_of = {fi: ci for ci, mb in enumerate(members) for fi in mb}
    pd.DataFrame([dict(facet=fi, component=comp_of[fi], carriers=",".join(str(ids_l[i]) for i in md["buses"]),
                       rays=",".join(md["rays"]),
                       gauss_dist=md["gdist"], beta=md["beta"], nnz=int((np.abs(md["a"]) > 1e-9).sum()))
                  for fi, md in enumerate(modes)]).to_parquet(OUT / "modes.parquet", index=False)
    # reusable cache: scan regions in xi coordinates relative to pd0 (absolute form: G d <= h with
    # A = G P, b = h - G pd0; for a new forecast pd1 on the same loaded buses, b1 = b - A (pd1 - pd0)[loaded])
    keep = [r for r in scan_ids]
    np.savez_compressed(OUT / "region_cache.npz", pd0=case.pd, loaded=loaded, region=np.array(keep),
                        offsets=np.cumsum([0] + [len(table.b[r]) for r in keep]),
                        A=np.vstack([table.A[r] for r in keep]), b=np.concatenate([table.b[r] for r in keep]),
                        lmp=np.array([table.lmp[r] for r in keep]), bus_ids=bus_all)
    print(f"scan: {sinfo['solves']} solves, {len(modes)} facets, {len(comps)} components", flush=True)
    if args.scan_only:
        return

    # ---- 2. proposal choice (no OPF)
    t0 = time.perf_counter()
    design, best = choose_design(m_t, comps, members, modes, axis, args.n_design, args.boot, args.grid_alpha,
                                 args.weights)
    ALPHA, C, GAMMA = PROD_SETTING
    design.to_parquet(OUT / "design.parquet", index=False)
    T_design = time.perf_counter() - t0
    print(f"production alpha {ALPHA} c {C} gamma {GAMMA}; settings study best 'any' ({best.alpha:g}, {best.c:.3f}, "
          f"{best.gamma:g})", flush=True)

    # ---- 3. runs
    info, samp, exact_rows, nest_rows, logs = {}, [], [], [], []
    cols_ax = np.array([a_["ray"] for a_ in axis])
    thr_ax = np.array([a_["thr_mw"] for a_ in axis])

    chunk = args.call_size if args.lookup == "walk" else 20000

    def draw_samples(rng, b, s, R, nu, g, n, weights, table_p=None):
        P = comp_probs(modes, members, np.broadcast_to(b, k), np.broadcast_to(s, k), m_t["sd"], R, nu, g)
        pi = mixture_pi(P, GAMMA)
        ts = time.perf_counter()
        x, lw, comp = sample_mixture(rng, n, b, s, m_t["sd"], R, nu, g, comps, pi, ALPHA, C, table_p, weights)
        return x, lw, comp, time.perf_counter() - ts

    def frame(name, draw, x, lw, comp, reg):
        return pd.DataFrame({"run": name, "draw": draw, "sample": np.arange(len(x)), "log_w": lw, "component": comp,
                             "region": reg, "facet_hit": facet_hit(x, FA, Fb)})

    def run(name, rng, b, s, R, nu, g, n, seed, table_p=None, draw=0, cache=None, offset=0):
        x, lw, comp, t_s = draw_samples(rng, b, s, R, nu, g, n, args.weights, table_p)
        reg = classify_calls(cache, x, offset, chunk)
        return x, lw, frame(name, draw, x, lw, comp, reg), t_s

    for fi, fam in enumerate(("t", "skewt")):
        m = models[fam][1]
        cache = seeded_cache(table, scan_ids, args.lookup)
        t0 = time.perf_counter()
        x, lw, df, t_s = run(f"theta0 {fam}", np.random.default_rng(SEED + 1 + fi), 0.0, 1.0, m["R"], m["nu"],
                             m["g"], args.n, SEED + 1 + fi, cache=cache)
        w = np.exp(lw)
        sd = m["sd"]
        evs = [(f"x112 > {c_:g} sd", S112 := int(np.flatnonzero(ids_l == 112)[0]), c_ * sd[S112]) for c_ in (6.0, 9.5)]
        evs += [(f"x{ids_l[j]} > {t_ / sd[j]:.2f} sd (scan threshold)", j, t_) for j, t_ in zip(cols_ax, thr_ax)]
        for nm, j, t_ in evs:
            f = x[:, j] > t_
            e_, s_ = is_est(w, f[:, None])
            ex = float(exact_tail(t_ / sd[j], 0.0, 1.0, m["nu"][j], m["g"][j]))
            exact_rows.append(dict(run=f"theta0 {fam}", event=nm, exact=ex, est=e_[0], se=s_[0], hits=int(f.sum())))
        fx = (x[:, cols_ax] > thr_ax).any(1)
        e_, s_ = is_est(w, fx[:, None])
        exact_rows.append(dict(run=f"theta0 {fam}", event="any scan threshold (exact = sum)",
                               exact=float(exact_tail(thr_ax / sd[cols_ax], 0.0, 1.0, m["nu"][cols_ax],
                                                      m["g"][cols_ax]).sum()), est=e_[0], se=s_[0], hits=int(fx.sum())))
        samp.append(df)
        info[f"theta0 {fam}"] = dict(n=args.n, seed=SEED + 1 + fi, weights=args.weights, solves=len(cache.t_solve),
                                     t_solve=float(np.sum(cache.t_solve)), t_lookup=cache.t_lookup, t_sample=t_s,
                                     t_total=time.perf_counter() - t0)
        logs.append(solve_log(cache, f"theta0 {fam}"))
        print(f"theta0 {fam}: {len(cache.t_solve)} new solves", flush=True)
        del x

    m = models["t"][1]
    cache = seeded_cache(table, scan_ids, args.lookup)
    t0 = time.perf_counter()
    x, lw, df, t_s = run("known IS", np.random.default_rng(SEED + 3), 0.0, args.s_known, m["R"], m["nu"], m["g"],
                         args.n, SEED + 3, cache=cache)
    w = np.exp(lw)
    j = int(np.flatnonzero(ids_l == 112)[0])
    for c_ in (6.0, 9.5):
        f = x[:, j] / m["sd"][j] > c_
        e_, s_ = is_est(w, f[:, None])
        exact_rows.append(dict(run=f"known IS (s = {args.s_known:g})", event=f"x112 > {c_:g} sd",
                               exact=float(exact_tail(c_, 0.0, args.s_known, m["nu"][j], m["g"][j])), est=e_[0],
                               se=s_[0], hits=int(f.sum())))
    samp.append(df)
    info["known IS"] = dict(n=args.n, seed=SEED + 3, weights=args.weights, solves=len(cache.t_solve),
                            t_solve=float(np.sum(cache.t_solve)),
                            t_lookup=cache.t_lookup, t_sample=t_s, t_total=time.perf_counter() - t0)
    logs.append(solve_log(cache, "known IS"))
    print(f"known IS: {len(cache.t_solve)} new solves", flush=True)
    del x

    for fi, fam in enumerate(("t", "skewt")):
        _, m, rc, groups = models[fam]
        tag, base_seed = ALLBUS[fam]
        cn.load_run_rc(ROOT / "results" / "case118_nested" / tag, fam)
        t0 = time.perf_counter()
        draws, rej = cn.draw_theta(np.random.default_rng(base_seed + 100), m, rc, groups, args.B, {})
        saved = pd.read_parquet(ROOT / "results" / "case118_nested" / tag / "draws.parquet")
        saved = saved[saved.variant == "all"].sort_values("draw").head(args.B)
        repro = max(np.abs(saved.b_mean.to_numpy() - [d_[0].mean() for d_ in draws]).max(),
                    np.abs(saved.s_mean.to_numpy() - [d_[1].mean() for d_ in draws]).max(),
                    np.abs(saved.inv_nu_mean.to_numpy() - [np.mean(1 / d_[3]) for d_ in draws]).max())
        assert repro < 1e-9, f"{fam}: theta redraw does not reproduce {tag}/draws.parquet (max diff {repro:.3g})"
        rng_x = np.random.default_rng(SEED + 10 + fi)
        cache = seeded_cache(table, scan_ids, args.lookup)
        t_s_tot, sd = 0.0, m["sd"]
        j = int(np.flatnonzero(ids_l == 112)[0])
        thr112 = float(axis[[a_["bus"] for a_ in axis].index(112)]["thr_mw"])
        pending = []  # (draw index, theta draw, x, log w, component) until a look-up call holds >= call_size

        def flush():
            reg_all = cache.assign(np.vstack([p_[2] for p_ in pending]), pending[0][0] * args.R, {})
            for pi_, (bi, (b, s, Rb, nu_d, g_d), x, lw, comp) in enumerate(pending):
                reg = reg_all[pi_ * args.R:(pi_ + 1) * args.R]
                w = np.exp(lw)
                f = x[:, j] > thr112
                nest_rows.append(dict(family=fam, draw=bi, est112=(w * f).mean(), hits112=int(f.sum()),
                                      exact112=float(exact_tail(thr112 / sd[j], b[j], s[j], nu_d[j], g_d[j])),
                                      **weight_diag(lw)))
                samp.append(frame(f"nested {fam}", bi, x, lw, comp, reg))
            pending.clear()

        for bi, (b, s, Rb, nu_d, g_d) in enumerate(draws):
            x, lw, comp, t_s = draw_samples(rng_x, b, s, Rb, nu_d, g_d, args.R, args.nested_weights)
            t_s_tot += t_s
            pending.append((bi, (b, s, Rb, nu_d, g_d), x, lw, comp))
            if len(pending) * args.R >= args.call_size or bi == len(draws) - 1:
                flush()
        info[f"nested {fam}"] = dict(n=args.B * args.R, seed=SEED + 10 + fi, seed_theta=base_seed + 100,
                                     solves=len(cache.t_solve), t_solve=float(np.sum(cache.t_solve)),
                                     t_lookup=cache.t_lookup, t_sample=t_s_tot, t_total=time.perf_counter() - t0,
                                     repro=repro, rejected=rej, weights=args.nested_weights)
        logs.append(solve_log(cache, f"nested {fam}"))
        print(f"nested {fam}: {len(cache.t_solve)} new solves, {time.perf_counter() - t0:.0f} s, repro {repro:.1g}",
              flush=True)

    # ---- shedding flags, region table
    lmp = np.array(table.lmp)
    H = lmp >= VOLL - 1
    S_all = pd.concat(samp, ignore_index=True)
    Hs = H[S_all.region.to_numpy()]
    S_all["shed"] = Hs.any(1)
    labels = np.array([",".join(str(b_) for b_ in bus_all[h]) for h in H])
    S_all["shed_buses"] = np.where(S_all.shed, labels[S_all.region.to_numpy()], "")
    S_all["in_scan"] = np.isin(S_all.region.to_numpy(), scan_ids)
    S_all.to_parquet(OUT / "samples.parquet", index=False)
    pd.concat(logs, ignore_index=True).to_parquet(OUT / "solve_log.parquet", index=False)
    runs_of = S_all.groupby("region").run.unique()
    pd.DataFrame(lmp, columns=[f"lmp_{b_}" for b_ in bus_all]).assign(
        region=np.arange(len(lmp)), scan=np.isin(np.arange(len(lmp)), scan_ids),
        shed_mw=[i_["shed_mw"] for i_ in table.info], basis=[" ".join(map(str, i_["basis"])) for i_ in table.info],
        nonpos=[" ".join(map(str, i_["nonpos"])) for i_ in table.info],
        runs=[";".join(runs_of.get(r_, [])) for r_ in range(len(lmp))]).to_parquet(OUT / "regions.parquet", index=False)
    shed_seen = sorted({int(b_) for lab in S_all.shed_buses.unique() if lab for b_ in lab.split(",")})
    names = ["any"] + [str(b_) for b_ in shed_seen]
    colb = {int(b_): i for i, b_ in enumerate(bus_all)}

    def F_of(mask):
        Hh = Hs[mask]
        return np.column_stack([Hh.any(1), Hh[:, [colb[b_] for b_ in shed_seen]]])

    est_rows, diag_rows, results = [], [], {}
    for run_ in ("theta0 t", "theta0 skewt", "known IS"):
        mask = (S_all.run == run_).to_numpy()
        w = np.exp(S_all.log_w.to_numpy()[mask])
        F = F_of(mask)
        e_, s_ = is_est(w, F)
        ev_ess = [(w * F[:, q]).sum() ** 2 / ((w * F[:, q]) ** 2).sum() if F[:, q].any() else 0 for q in range(F.shape[1])]
        results[run_] = (e_, s_, F.sum(0), np.array(ev_ess))
        diag_rows.append(dict(run=run_, **weight_diag(S_all.log_w.to_numpy()[mask], F[:, 0])))
        for qi, nm in enumerate(names):
            est_rows.append(dict(run=run_, event=nm, est=e_[qi], se=s_[qi], n=int(mask.sum()), hits=int(F[:, qi].sum()),
                                 event_ess=ev_ess[qi]))
    # plain known case from results/case118_is_prod (same seed and settings; proposal-independent)
    ps = pd.read_parquet(PROD / "samples.parquet", columns=["run", "region", "shed", "shed_buses"])
    ps = ps[ps.run == "known plain"]
    Np = len(ps)
    pk = {"any": ps.shed.sum()}
    for b_ in shed_seen:
        pk[str(b_)] = ps.shed_buses.str.split(",").apply(lambda l_, bb=str(b_): bb in l_).sum()
    results["known plain"] = (np.array([pk[nm] / Np for nm in names]),
                              np.array([np.sqrt(pk[nm] / Np * (1 - pk[nm] / Np) / Np) for nm in names]),
                              np.array([pk[nm] for nm in names]), None)
    plain_cmp = {}
    for fam in ("t", "skewt"):
        run_ = f"nested {fam}"
        mask = (S_all.run == run_).to_numpy()
        w = np.exp(S_all.log_w.to_numpy()[mask])
        F = F_of(mask)
        per = (w[:, None] * F).reshape(args.B, args.R, -1).mean(1)
        e_, s_ = per.mean(0), per.std(0, ddof=1) / np.sqrt(args.B)
        h_ = w[:, None] * F
        within = h_.reshape(args.B, args.R, -1).var(1, ddof=1).mean(0) / args.R
        ev_ess = [(w * F[:, q]).sum() ** 2 / ((w * F[:, q]) ** 2).sum() if F[:, q].any() else 0 for q in range(F.shape[1])]
        results[run_] = (e_, s_, F.sum(0), np.array(ev_ess))
        diag_rows.append(dict(run=run_, **weight_diag(S_all.log_w.to_numpy()[mask], F[:, 0])))
        anyc, per_bus, Rp, bl = plain_nested(ALLBUS[fam][0], args.B, fam)
        pcol = {int(b_): i for i, b_ in enumerate(bl)}
        cnt = np.column_stack([anyc, per_bus[:, [pcol[b_] for b_ in shed_seen]]])[:args.B]
        pe = cnt.sum(0) / (args.B * Rp)
        pse = (cnt / Rp).std(0, ddof=1) / np.sqrt(args.B)
        plain_cmp[fam] = dict(est=pe, se=pse, count=cnt.sum(0), n=args.B * Rp, per_draw_is=per[:, 0],
                              per_draw_plain=cnt[:, 0] / Rp, within=within, between=per.var(0, ddof=1))
        for qi, nm in enumerate(names):
            est_rows.append(dict(run=run_, event=nm, est=e_[qi], se=s_[qi], n=args.B * args.R, hits=int(F[:, qi].sum()),
                                 event_ess=ev_ess[qi], plain_est=pe[qi], plain_se=pse[qi], plain_count=int(cnt[:, qi].sum())))
    est_df = pd.DataFrame(est_rows)
    est_df.to_parquet(OUT / "estimates.parquet", index=False)
    nd = pd.DataFrame(nest_rows)
    nd.to_parquet(OUT / "nested_draws.parquet", index=False)
    # solves
    sol_rows = [dict(run="scan", samples=0, new_solves=sinfo["solves"], regions_sampled=np.nan, in_scan=np.nan,
                     frac_samples_in_scan=np.nan, plain_solves=np.nan)]
    plain_n, plain_ref = plain_solves()
    for run_, d_ in info.items():
        g_ = S_all[S_all.run == run_]
        ur = np.unique(g_.region)
        sol_rows.append(dict(run=run_, samples=d_["n"], new_solves=d_["solves"], regions_sampled=len(ur),
                             in_scan=int(np.isin(ur, scan_ids).sum()), frac_samples_in_scan=g_.in_scan.mean(),
                             plain_solves=plain_ref[run_], plain_samples=plain_n[run_]))
    sol = pd.DataFrame(sol_rows)
    sol.to_parquet(OUT / "solves.parquet", index=False)
    # facet diagnostic: shedding vs a violated scan facet
    ct = pd.crosstab(S_all.run, [S_all.shed, S_all.facet_hit])
    write_summary(args, sinfo, scan_df, modes, comps, members, qp, ids_l, design, (ALPHA, C, GAMMA), exact_rows,
                  results, names, info, plain_cmp, nd, diag_rows, sol, ct, T_design, len(lmp), Np)


TRUST_HITS, TRUST_ESS = 10, 5.0  # a rate is 'trusted' with >= 10 shedding samples and event ESS >= 5


def write_summary(args, sinfo, scan_df, modes, comps, members, qp, ids_l, design, chosen, exact_rows, results, names,
                  info, plain_cmp, nd, diag_rows, sol, ct, T_design, n_regions, Np):
    ALPHA, C, GAMMA = chosen
    k = len(ids_l)
    L = ["# Importance sampling of load-shedding prices with a scan-built proposal, 118-bus copula study\n",
         "Case and error model as in experiments/case118_nested (PGLib IEEE 118-bus, linear costs, VOLL and spill 1000 "
         "$/MWh, k = 99 uncertain loaded buses, Gaussian copula with Jones-Faddy marginals; Student-t ν = 7.708, g = 0; "
         f"skew-t ν = 7.708, g = 0.0095). Event: some bus's LMP ≥ {VOLL - 1:.0f} $/MWh (load shedding); per-bus rates "
         "likewise. Errors and thresholds in MW (or in units of the bus's base sd), prices in $/MWh. The proposal uses "
         "only the network and the forecast (the scan below); no sampled shedding events enter it.\n",
         f"Seeds (np.random.default_rng): base {SEED}; θ0 t / skew-t {SEED + 1} / {SEED + 2}; known case IS "
         f"{SEED + 3} (plain MC: results/case118_is_prod, seed 20261504); nested inner samples t / skew-t "
         f"{SEED + 10} / {SEED + 11}, θ draws {ALLBUS['t'][1] + 100} / {ALLBUS['skewt'][1] + 100} (the allbus runs' "
         f"own); settings study {SEED + 1000 + 100 * D_H} (bootstrap {SEED + 1050 + 100 * D_H}). The scan is "
         "deterministic.\n"]

    # 1. scan
    ax = scan_df[scan_df.family == "axis"].set_index("bus")
    cd = scan_df[scan_df.family == "cond"].set_index("bus")
    L += ["## 1. Network scan (no samples)\n",
          f"Rays from the forecast to {MAX_SD:g} sd_j at each of the 99 loaded buses j: the axis +e_j and the Gaussian "
          "conditional mean Σe_j/Σ_jj (Σ = diag(sd) R diag(sd)). Exit points from the region polytopes; one OPF "
          f"solve per region entered. **{sinfo['solves']} OPF solves** ({sinfo['solves_axis']} axis, "
          f"{sinfo['solves_cond']} conditional-mean), {sinfo['regions']} regions, {sinfo['t_scan']:.1f} s; "
          f"plus {sinfo['qps']} QPs (nearest point of each shedding region entered, {sinfo['t_qp']:.1f} s, no OPF).\n",
          "Rays that reach a shedding region (threshold = load increase at bus j where shedding starts):\n",
          "| bus | axis threshold (sd) | axis: VOLL at | cond. threshold (sd) | cond.: VOLL at (all regions crossed) |",
          "|---|---|---|---|---|"]
    for b_ in sorted(set(ax.index[ax.shed_region >= 0]) | set(cd.index[cd.reach != ""])):
        a_, c_ = ax.loc[b_], cd.loc[b_]
        L.append(f"| {b_} | {f3(a_.thr_sd)} | {a_.reach or '-'} | {f3(c_.thr_sd)} | {c_.reach or '-'} |")
    reach = {int(v) for r_ in scan_df.reach if r_ for v in r_.split(",")}
    carried = {int(ids_l[i]) for md in modes for i in md["buses"]}
    L += ["", "Buses seen at VOLL in the earlier sampling, and whether the scan finds them on its own:\n",
          "| bus | at VOLL in a scanned region | carrier of a scan mode |", "|---|---|---|"]
    for b_ in EXPECT:
        L.append(f"| {b_} | {'yes' if b_ in reach else 'no'} | {'yes' if b_ in carried else 'no'} |")
    L += ["", f"Buses at VOLL in some scanned region: {', '.join(map(str, sorted(reach)))}.\n",
          "Modes. Each exit facet a·x ≤ β (of the last non-shedding region on a ray) bounds the no-shedding set if that "
          "set is convex, so a·x > β implies shedding (checked against the samples in section 6). Facets are grouped "
          "by their carrier buses (≥ 5% of var(a·x), independent approximation); one mixture component per group. "
          "P(θ0) is the closed-form mode probability under the t target (exact marginal tail for a facet on one bus; "
          "otherwise the larger of the one-big-jump sum over the carriers and the Gaussian tail of a·x); π(θ0) the "
          "component weight (γ as chosen in section 2).\n",
          "| component | carriers | facets | min Gaussian distance (sd) | P(θ0), t | π(θ0), t |", "|---|---|---|---|---|---|"]
    from experiments.case118_is_prod import family_model as _fm
    m0 = _fm("t")[1]
    P0 = comp_probs(modes, members, np.zeros(k), np.ones(k), m0["sd"], m0["R"], m0["nu"], m0["g"])
    pi0 = mixture_pi(P0, GAMMA)
    for ci in np.argsort(-pi0):
        L.append(f"| {ci} | {', '.join(str(ids_l[i]) for i in comps[ci])} | {len(members[ci])} | "
                 f"{min(modes[f_]['gdist'] for f_ in members[ci]):.2f} | {P0[ci]:.3g} | {pi0[ci]:.3g} |")
    L += ["", "Nearest point (QP, Gaussian metric) of each shedding region the scan entered, the 15 nearest; carriers "
          "= buses with ≥ 5% of |x*/sd|²:\n", "| region | VOLL at | distance (sd) | carriers (x*/sd) |", "|---|---|---|---|"]
    for _, r_ in qp.sort_values("dist").head(15).iterrows():
        L.append(f"| {r_.region} | {r_.voll_at} | {r_.dist:.2f} | {r_.carriers} ({r_.carrier_sd}) |")

    # 2. design
    h0 = design.iloc[0]
    hrow = design[(design.setting == 0)].set_index("event")
    L += ["", "## 2. Proposal choice (no OPF)\n",
          f"Defensive mixture, component m makes its carriers heavier: 1/ν_q = 1/ν + c (same g, clipped); "
          f"π_m ∝ P_m^γ from the closed-form mode probabilities. A setting is (α, c, γ). One run of n = {args.n_design:,} "
          f"samples at θ0 (t) from the heaviest setting h = (α {h0.h_alpha:g}, c {h0.h_c:g}, γ {h0.h_gamma:g}), "
          f"{h0.seconds_sample:.0f} s; every setting s is evaluated from these samples by reweighting "
          f"({h0.seconds_reweight:.1f} s). Events f: each bus's single-bus tail beyond its axis-scan threshold (exact "
          "from the marginal CDF), and their union 'any' (exact P = sum). Var_s = mean over the samples of "
          "(p/h)(p/q_s) f, minus P²; gain = P(1−P) / Var_s (plain MC variance per sample over IS variance per sample). "
          f"± bootstrap se ({args.boot} resamples of all n samples, shared by the settings, so the ratio to the best "
          "setting has its own se). max w: largest (p/h)(p/q_s) among the samples where 'any' occurs. Chosen: the "
          "largest 'any' gain.\n",
          "h's own estimate mean((p/h) f) against the exact value (the study's only check of an estimate):\n",
          "| event | hits under h | estimate / exact | z |", "|---|---|---|---|"]
    for ev in ["any"] + [e_ for e_ in hrow.index if e_ not in ("any", "worst bus") and hrow.loc[e_, "h_hits"] > 0]:
        r_ = hrow.loc[ev]
        L.append(f"| {ev} | {r_.h_hits} | {r_.h_est / r_.exact:.2f} ± {r_.h_se / r_.exact:.2f} | {f3(r_.h_z)} |")
    L += ["", "worst bus: the minimum over the buses with hits under h of the setting's per-bus gain.\n",
          "| α | c | γ | 'any' gain | ratio to best | bus 112 gain | worst-bus gain | max w |",
          "|---|---|---|---|---|---|---|---|"]
    for _, g_ in design.groupby("setting"):
        a_ = g_[g_.event == "any"].iloc[0]
        b112 = g_[g_.event == "112"].iloc[0]
        wb = g_[g_.event == "worst bus"].iloc[0]
        L.append(f"| {a_.alpha:g} | {a_.c:g} | {a_.gamma:g} | {f3(a_.gain)} ± {f3(a_.gain_se)} | "
                 f"{f3(a_.ratio_best)} ± {f3(a_.ratio_best_se)} | {f3(b112.gain)} ± {f3(b112.gain_se)} | "
                 f"{f3(wb.gain)} ± {f3(wb.gain_se)} | {f3(a_.max_w)} |")
    bst = pick(design)
    L += ["", f"**Production (fixed, PROD_SETTING): α = {ALPHA:g}, c = {C:g}, γ = {GAMMA:g}** (weights ≤ "
          f"{1 / (1 - ALPHA):.3g}); this run's settings-study best 'any': α = {bst.alpha:g}, c = {bst.c:.3f}, "
          f"γ = {bst.gamma:g}. Per-bus rows: "
          f"design.parquet. Settings study {T_design:.0f} s.\n"]

    # 3. validation
    L += ["## 3. Validation against exact values\n",
          "Single-bus tails from the same weighted samples as the shedding runs, against the exact marginal tail.\n",
          "| run | event | exact | estimate ± se | z | hits | gain |", "|---|---|---|---|---|---|---|"]
    for r_ in exact_rows:
        L.append(f"| {r_['run']} | {r_['event']} | {r_['exact']:.4g} | {pm(r_['est'], r_['se'])} | "
                 f"{f3(sdiv(r_['est'] - r_['exact'], r_['se']))} | {r_['hits']} | "
                 f"{f3(sdiv(r_['exact'] * (1 - r_['exact']), info[r_['run'].split(' (')[0]]['n'] * r_['se'] ** 2))} |")
    for fam in ("t", "skewt"):
        g_ = nd[nd.family == fam]
        est, se = g_.est112.mean(), g_.est112.std(ddof=1) / np.sqrt(len(g_))
        ex = g_.exact112.mean()
        L.append(f"| nested {fam} (B = {len(g_)}) | x112 > scan threshold, mean over draws | {ex:.4g} | {pm(est, se)} | "
                 f"{f3(sdiv(est - ex, se))} | {int(g_.hits112.sum())} | - |")
    e_i, s_i, h_i, ess_i = results["known IS"]
    e_p, s_p, h_p, _ = results["known plain"]
    L += ["", f"Known OPF case (t, θ0, every spread s = {args.s_known:g}): IS n = {args.n:,} against plain MC n = "
          f"{Np:,} (results/case118_is_prod). gain = p̂(1−p̂)/(n_IS se_IS²), p̂ the plain estimate.\n",
          "| event | IS ± se (hits) | plain ± se (count) | z | gain |", "|---|---|---|---|---|"]
    for qi, nm in enumerate(names):
        if e_p[qi] == 0 and e_i[qi] == 0:
            continue
        L.append(f"| {'any bus' if nm == 'any' else 'bus ' + nm} | {pm(e_i[qi], s_i[qi])} ({int(h_i[qi])}) | "
                 f"{pm(e_p[qi], s_p[qi])} ({int(h_p[qi])}) | "
                 f"{f3(sdiv(e_i[qi] - e_p[qi], np.sqrt(s_i[qi] ** 2 + s_p[qi] ** 2)))} | "
                 f"{f3(sdiv(e_p[qi] * (1 - e_p[qi]), args.n * s_i[qi] ** 2))} |")

    # 4. theta0
    L += ["", "## 4. Shedding at θ0\n",
          f"n = {args.n:,} IS samples each. Plain MC at θ0 (allbus delta runs, 100,000 samples): t 0 events, skew-t 1 "
          f"(bus 112). gain = p̂(1−p̂)/(n se²), p̂ the IS estimate. ✓ = trusted (≥ {TRUST_HITS} shedding samples and "
          f"event ESS ≥ {TRUST_ESS:g}).\n",
          "| event | t: IS ± se | hits / event ESS | gain | skew-t: IS ± se | hits / event ESS | gain |",
          "|---|---|---|---|---|---|---|"]
    for qi, nm in enumerate(names):
        cells = []
        for run_ in ("theta0 t", "theta0 skewt"):
            e_, s_, h_, ess_ = results[run_]
            ok = " ✓" if h_[qi] >= TRUST_HITS and ess_[qi] >= TRUST_ESS else ""
            cells += [pm(e_[qi], s_[qi]) + ok, f"{int(h_[qi])} / {ess_[qi]:.1f}",
                      f3(sdiv(e_[qi] * (1 - e_[qi]), args.n * s_[qi] ** 2))]
        L.append(f"| {'any bus' if nm == 'any' else 'bus ' + nm} | " + " | ".join(cells) + " |")

    # 5. nested
    L += ["", f"## 5. Nested (B = {args.B} θ draws × R = {args.R})\n",
          "Same θ draws as the allbus 'all' runs (per-draw means of b, s, 1/ν reproduce their draws.parquet to " +
          ", ".join(f"{fam} {info[f'nested {fam}']['repro']:.1g}" for fam in ("t", "skewt")) + "). Per draw: π from "
          "that draw's b, s, ν, g (closed form), 1/ν_q = 1/ν_draw + c. Estimate = mean of the per-draw IS estimates, "
          "se from their spread (draws as clusters); plain MC: the allbus runs on the same draws, draw-cluster se. "
          "gain = (n_plain se_plain²)/(n_IS se_IS²).\n",
          "| model | event | IS ± se | hits / event ESS | plain ± se (count) | z | gain |", "|---|---|---|---|---|---|---|"]
    for fam in ("t", "skewt"):
        e_, s_, h_, ess_ = results[f"nested {fam}"]
        pc = plain_cmp[fam]
        for qi, nm in enumerate(names):
            if e_[qi] == 0 and pc["count"][qi] == 0:
                continue
            ok = " ✓" if h_[qi] >= TRUST_HITS and ess_[qi] >= TRUST_ESS else ""
            L.append(f"| {fam} | {'any bus' if nm == 'any' else 'bus ' + nm} | {pm(e_[qi], s_[qi])}{ok} | "
                     f"{int(h_[qi])} / {ess_[qi]:.1f} | {pm(pc['est'][qi], pc['se'][qi])} ({int(pc['count'][qi])}) | "
                     f"{f3(sdiv(e_[qi] - pc['est'][qi], np.sqrt(s_[qi] ** 2 + pc['se'][qi] ** 2)))} | "
                     f"{f3(sdiv(pc['n'] * pc['se'][qi] ** 2, args.B * args.R * s_[qi] ** 2))} |")
    for fam in ("t", "skewt"):
        pc = plain_cmp[fam]
        top = np.sort(pc["per_draw_is"])[::-1]
        L.append(f"\n{fam}, any bus: variance of the per-draw estimates {pc['between'][0]:.3g}, of which within-draw "
                 f"IS noise (mean s²/R) {pc['within'][0]:.3g}; draws with a nonzero IS estimate "
                 f"{int((pc['per_draw_is'] > 0).sum())} of {args.B} (plain MC: {int((pc['per_draw_plain'] > 0).sum())}); "
                 f"share of the mean in the largest 1 / 10 draws {top[:1].sum() / top.sum():.2f} / "
                 f"{top[:10].sum() / top.sum():.2f}; correlation of per-draw IS and plain estimates "
                 f"{np.corrcoef(pc['per_draw_is'], pc['per_draw_plain'])[0, 1]:.2f}.")

    # 6. weights and facets
    L += ["", "## 6. Weight diagnostics and facet check\n",
          "ESS frac = (Σw)²/(n Σw²); event ESS over the shedding samples; top-1 / top-5 = share of Σ w·1{shed} in the "
          "largest 1 / 5 event weights. Nested rows pool all draws.\n",
          "| run | n | mean w ± se | ESS frac | max w | shedding samples | event ESS | top-1 | top-5 |",
          "|---|---|---|---|---|---|---|---|---|"]
    for d_ in diag_rows:
        L.append(f"| {d_['run']} | {d_['n']:,} | {d_['mean_w']:.4f} ± {d_['se_mean_w']:.4f} | {d_['ess_frac']:.3f} | "
                 f"{d_['max_w']:.3g} | {d_['hits']} | {d_['event_ess']:.1f} | {f3(d_['top1'])} | {f3(d_['top5'])} |")
    L += ["", "Samples by (shedding, some scan facet violated). Convexity predicts no (no shed, facet) samples; "
          "(shed, no facet) samples are shedding modes the scan's facets miss.\n",
          "| run | no shed, no facet | no shed, facet | shed, no facet | shed, facet |", "|---|---|---|---|---|"]
    for run_, r_ in ct.iterrows():
        g = lambda a_, b_: int(r_.get((a_, b_), 0))
        L.append(f"| {run_} | {g(False, False):,} | {g(False, True)} | {g(True, False)} | {g(True, True)} |")

    # 7. solves
    L += ["", "## 7. OPF solves\n",
          (f"Region look-up: walk from the forecast (case118_sampling.Walk); the scan's {sinfo['regions']} regions are in the "
           "region table from the start. new solves = OPF solves during sampling (walk: a neighbour not yet seen across "
           "an exit row, or a fallback at the sample; a solve can land in a stored region). "
           if args.lookup == "walk" else
           f"Every run's region cache starts from the scan's {sinfo['regions']} regions. new solves = cache misses during "
           "sampling (one OPF each). ")
          + f"Samples per look-up call: {args.call_size:,} (nested: consecutive θ draws gathered into one call). "
          "Regions sampled = distinct regions holding samples, of which found by the scan. "
          "Plain MC reference (no scan, last column): θ0 and nested from results/case118_nested/<allbus run>, known case "
          "from results/case118_is_prod (plain_solves()).\n",
          "| run | samples | scan solves | new solves | regions sampled | of which from scan | samples in scan regions | plain MC: samples / solves |",
          "|---|---|---|---|---|---|---|---|"]
    for _, r_ in sol.iterrows():
        if r_.run == "scan":
            continue
        L.append(f"| {r_.run} | {int(r_.samples):,} | {sinfo['solves']} | {int(r_.new_solves)} | {int(r_.regions_sampled)} | "
                 f"{int(r_.in_scan)} | {r_.frac_samples_in_scan:.1%} | {int(r_.plain_samples):,} / {int(r_.plain_solves):,} |")
    wdesc = {"grid": "quantile grid (sample_mixture(weights='grid'))", "table": "per-shape score tables (--weights table)",
             "exact": "exact incomplete beta"}
    L += ["", f"Timing (serial, one thread). Quantile method '{cop.QUANTILE.name}'. Heavier draws and weights: θ0 and "
          f"known runs and the settings study {wdesc[args.weights]}; nested runs {wdesc[args.nested_weights]}.\n",
          "| run | sampling + weights | look-up | solve time | total |",
          "|---|---|---|---|---|"]
    for run_, d_ in info.items():
        L.append(f"| {run_} | {d_['t_sample']:.1f} s | {d_['t_lookup']:.1f} s | {d_['t_solve']:.1f} s | {d_['t_total']:.1f} s |")
    L += ["", "## Files\n",
          "`scan.parquet`: per ray (family axis / cond, bus, threshold MW and sd, first shedding region, VOLL buses, all "
          "VOLL buses reached). `modes.parquet`: per facet (component, carriers, rays, Gaussian distance, β). "
          "`scan_regions.parquet`: QP nearest points. `region_cache.npz`: the scan's regions as A ξ ≤ b in errors ξ "
          "(MW) relative to the forecast pd0 (stacked rows, `offsets`), with pd0, loaded, lmp, bus_ids; for another "
          "forecast pd1 on the same loaded buses b1 = b − A (pd1 − pd0)[loaded]. `regions.parquet`: every region "
          f"({n_regions}): LMP at all 118 buses, scan flag, shed MW, LP basis and nonpositive-load buses (the key), runs. "
          "`solve_log.parquet`: one row per OPF solve during sampling (scan solves not included): run, solve (order within "
          "the run), sample (run-level index of the sample being looked up, draw R + position for nested runs; -1 = the "
          "walk's forecast solve), t_solve (s). Within a look-up call solves follow the walk's order, not the "
          "sample order, so for cumulative solves against samples count the solves with sample <= i. "
          "`design.parquet`, `estimates.parquet`, `nested_draws.parquet`, `solves.parquet`, `samples.parquet` (run, "
          "draw, sample, log_w, component, region, facet_hit, shed, shed_buses, in_scan).\n"]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
