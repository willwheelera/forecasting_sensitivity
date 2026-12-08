"""Importance sampling of load-shedding prices (VOLL 1000 $/MWh) in the 118-bus copula study.

Target p_theta: the Student-t / skew-t Gaussian-copula error model of experiments/case118_nested (k = 99 loaded buses,
x_i = b_i sd_i + s_i sd_i (T_i(z_i) - m_i) / st_i, z ~ N(0, R), T_i Jones-Faddy with shapes nu_i, g_i). Proposal
q_theta: the same model except at a set S of buses, whose tail index is made heavier, 1/nu = max(1/nu_i, 1/nu_q),
same g ('prod'); or, for comparison, the defensive mixture (1 - alpha) p + alpha sum_j pi_j q_j with q_j heavier at
bus j only ('mix'). Weight w = p_theta(x) / q_theta(x), the exact joint-density ratio including the copula term
(lmpsens.importance). Event: some bus's LMP >= VOLL - 1 $/MWh; per-bus rates likewise. Prices come from the region
cache of experiments/case118_sampling (one OPF solve per cache miss); errors in MW, prices in $/MWh.

Parts (seeds in summary.md):
  design  no OPF: replicated IS estimates of the single-bus tail events P(x_j > c_j sd_j) (c_j the single-bus shedding
          thresholds) at theta0 (t) for several proposals, against the exact marginal tails;
  theta0  t and skew-t at theta0, n IS samples each: shedding rates, and P(x_112 > c sd) against the exact tail;
  known   theta0 t with every spread s = 1.5: IS (n) against plain MC (n_plain) where plain MC sees shedding often;
  nested  the allbus 'all' variant (same theta draws as results/case118_nested/allbus_*_B1000, first B of them),
          R IS samples per draw; estimate = mean over draws of the within-draw IS estimates, se from the per-draw
          estimates (draws as clusters); P(x_112 > 9.5 sd) against its exact per-draw mean.

Writes results/case118_is_prod/: summary.md, samples.parquet (run, draw, sample, log_w, region, shed, shed_buses),
regions.parquet (region -> LMP at all 118 buses, shed MW, runs that reached it), design.parquet, estimates.parquet.

Run:  uv run python experiments/case118_is_prod.py [--n 100000] [--B 100] [--R 1000] [--nu-q 4]
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")  # serial timing, before numpy loads

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

from experiments import case118_nested as cn
from experiments.case118_sampling import Cache
from lmpsens.distributions import _jf_ab, _jf_from_score, _jf_tails, jf_moments
from lmpsens.importance import copula_log_ratio, jf_parts, mixture_log_weight

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "case118_is_prod"
SEED = 20261500  # theta0 t/skewt SEED + 1/2; known IS / plain SEED + 3/4; nested inner t/skewt SEED + 10/11;
#                  design study default_rng([SEED + 1000, d, rep])
VOLL = 1000.0
# single-bus shedding thresholds (sd above forecast, all other errors 0), from the scan in the brief; 77 and 32: none
# up to 30 sd (30 used for the no-OPF tail events)
THRESH = {112: 9.5, 34: 15.5, 90: 16.0, 15: 19.0, 78: 19.5, 74: 21.5, 4: 22.0, 18: 24.0, 76: 28.0, 77: 30.0, 32: 30.0}
ALLBUS = {"t": ("allbus_t_B1000", 20269000), "skewt": ("allbus_skewt_B1000", 20270000)}
BATCH = 20000
REGION_CAP = 2000  # polytopes kept (about 0.45 MB each at k = 99); 0 = all


# ---- model ----------------------------------------------------------------------------------------------------------

def family_model(family):
    """Base model m (with nu, g per bus), reference changes rc and groups of the allbus 'all' runs
    (cn.family_reference_changes(family): bias, spread and rho as in case118_span_sweep, tail and skew Delta and r from
    nyiso_shape_tracking)."""
    inp = cn.nyiso_inputs()
    m = cn.base_model(inp)
    rc = cn.family_reference_changes(family)
    _, nu_med, g_med = cn.shape_from_fits()
    k = len(m["sd"])
    m.update(family=family, nu=np.full(k, nu_med), g=np.full(k, g_med if family == "skewt" else 0.0))
    groups = ("bias", "spread", "rho", "tail") + (("skew",) if family == "skewt" else ())
    return inp, m, rc, groups


def exact_tail(c, b, s, nu, g):
    """P(x > c sd) for x / sd = b + s e, e the standardised Jones-Faddy (nu, g); elementwise."""
    a, bb, _, _ = _jf_ab(np.asarray(nu, float), np.asarray(g, float))
    mm, st, _, _ = jf_moments(a, bb)
    return _jf_tails(mm + st * (c - b) / s, a, bb)[1]


def proposal_shape(nu, g, S, nu_q):
    """Proposal shapes (k,): at S, 1/nu = max(1/nu_i, 1/nu_q) (never lighter than the target), same g, then clipped
    as in draw_theta (1/nu_L, 1/nu_R in [0.002, 0.45])."""
    u, gq = 1 / np.asarray(nu, float), np.asarray(g, float).copy()
    u[S] = np.maximum(u[S], 1 / nu_q)
    u, gq, _ = cn.clip_shape(u, gq)
    return 1 / u, gq


def sample_prod(rng, n, b, s, sd, R, nu, g, S, nu_q):
    """n proposal samples x (n, k) MW and log w = log p / q (n,) for the 'prod' proposal at theta (b, s, R, nu, g)."""
    k = len(sd)
    b, s = np.broadcast_to(b, k), np.broadcast_to(s, k)
    nu_q_v, g_q_v = proposal_shape(nu, g, S, nu_q)
    x, z, _ = cn.copula_sample(rng.standard_normal((n, k)), b, s, sd, R, cn.shape_table(nu_q_v, g_q_v))
    e = (x[:, S] - b[S] * sd[S]) / (s[S] * sd[S])
    lw = copula_log_ratio(e, z, np.linalg.inv(R), S, (nu[S], g[S]), (nu_q_v[S], g_q_v[S]))
    return x, lw


def sample_mix(rng, n, sd, R, nu, g, S, nu_q, alpha, pi):
    """Defensive mixture at theta0 (b = 0, s = 1): component 0 = p, component j = p with nu_q at bus S[j-1].
    Returns standardised errors at S (n, |S|) and log w (n,) (no OPF use, so x is not formed)."""
    k = len(sd)
    comp = rng.choice(len(S) + 1, n, p=np.r_[1 - alpha, alpha * pi])
    z = rng.standard_normal((n, k)) @ np.linalg.cholesky(R).T
    a, bb, _, _ = _jf_ab(nu[S], g[S])
    mm, st, _, _ = jf_moments(a, bb)
    e = (_jf_from_score(z[:, S], a, bb) - mm) / st
    aq, bq, _, _ = _jf_ab(np.full(len(S), nu_q), g[S])
    mq, sq, _, _ = jf_moments(aq, bq)
    for j in range(len(S)):
        i = comp == j + 1
        e[i, j] = (_jf_from_score(z[i, S[j]], aq[j], bq[j]) - mq[j]) / sq[j]
    z[:, S] = jf_parts(e, nu[S], g[S])[1]  # normal scores under p at S (elsewhere every component agrees)
    return e, mixture_log_weight(e, z, np.linalg.inv(R), S, (nu[S], g[S]), (nu_q, g[S]), alpha, pi)


# ---- estimates and diagnostics --------------------------------------------------------------------------------------

def weight_diag(lw, f=None):
    """ESS fraction (sum w)^2 / (n sum w^2), mean and max w; with an event f (n,) bool also hits, event ESS
    (sum w f)^2 / sum (w f)^2 and the share of sum w f carried by the largest 1 and 5 event weights."""
    w = np.exp(lw)
    out = dict(n=len(w), mean_w=w.mean(), se_mean_w=w.std() / np.sqrt(len(w)), ess_frac=w.sum() ** 2 / (len(w) * (w**2).sum()),
               max_w=w.max())
    if f is not None:
        we = np.sort(w[f])[::-1]
        out.update(hits=int(f.sum()), event_ess=we.sum() ** 2 / (we**2).sum() if len(we) else 0.0,
                   top1=we[:1].sum() / we.sum() if len(we) else np.nan, top5=we[:5].sum() / we.sum() if len(we) else np.nan)
    return out


def is_est(w, F):
    """IS estimate and se (columns of F (n, m) bool), unnormalised: mean of w f."""
    h = w[:, None] * F
    return h.mean(0), h.std(0, ddof=1) / np.sqrt(len(w))


def classify(cache, x, offset):
    """(n,) region ids of errors x (n, k), in batches."""
    return np.concatenate([cache.assign(x[lo:lo + BATCH], offset + lo, {}) for lo in range(0, len(x), BATCH)])


def shed_table(table):
    """(regions, 118) bool: LMP >= VOLL - 1 $/MWh."""
    return np.array(table.lmp) >= VOLL - 1


# ---- parts ----------------------------------------------------------------------------------------------------------

def design_study(m, S, n, reps, designs):
    """No OPF: per proposal design, `reps` IS estimates (n samples each) of P(e_j > c_j) per bus in S and of the union
    ('any', exact = sum of the marginal tails; pairwise overlaps are of order 1e-12 or less), at theta0 (t)."""
    sd, R, nu, g = m["sd"], m["R"], m["nu"], m["g"]
    c = np.array(list(THRESH.values()))
    exact = exact_tail(c, 0.0, 1.0, nu[S], g[S])
    ex = np.r_[exact, exact.sum()]
    names = [str(b) for b in THRESH] + ["any"]
    rows = []
    for d_i, (name, kind, nu_q, alpha, pi) in enumerate(designs):
        t0 = time.perf_counter()
        E, SE, D = [], [], []
        for rep in range(reps):
            rng = np.random.default_rng([SEED + 1000, d_i, rep])  # entropy list: no overlap at any reps
            if kind == "prod":
                x, lw = sample_prod(rng, n, 0.0, 1.0, sd, R, nu, g, S, nu_q)
                e = x[:, S] / sd[S]
                del x
            else:
                e, lw = sample_mix(rng, n, sd, R, nu, g, S, nu_q, alpha, np.asarray(pi))
            f = e > c
            F = np.column_stack([f, f.any(1)])
            est, se = is_est(np.exp(lw), F)
            E.append(est), SE.append(se), D.append(weight_diag(lw, F[:, -1]))
        E, SE = np.array(E), np.array(SE)
        for j, nm in enumerate(names):
            sdv = E[:, j].std(ddof=1)
            rows.append(dict(design=name, kind=kind, nu_q=nu_q, alpha=alpha, event=nm, exact=ex[j], reps=reps, n=n,
                             mean=E[:, j].mean(), se_mean=sdv / np.sqrt(reps), median=np.median(E[:, j]), sd=sdv,
                             se_hat=SE[:, j].mean(), frac_z2=np.mean(np.abs(E[:, j] - ex[j]) > 2 * SE[:, j]),
                             frac_zero=np.mean(E[:, j] == 0),
                             gain=ex[j] * (1 - ex[j]) / (n * sdv**2) if sdv > 0 else np.nan,
                             ess_frac=np.mean([d["ess_frac"] for d in D]), max_w=np.max([d["max_w"] for d in D]),
                             mean_w=np.mean([d["mean_w"] for d in D]),
                             top1_any=np.mean([d["top1"] for d in D if np.isfinite(d["top1"])] or [np.nan]), hits_any=np.mean([d["hits"] for d in D])))
        print(f"design {name}: {time.perf_counter() - t0:.1f} s", flush=True)
    return pd.DataFrame(rows)


def run_samples(name, cache, x, lw, draw=0, offset=0):
    """Region ids for x; tidy rows (without shed columns, filled at the end)."""
    t0 = time.perf_counter()
    n0 = len(cache.t_solve) - cache.resolves
    reg = classify(cache, x, offset)
    return reg, pd.DataFrame({"run": name, "draw": draw, "sample": np.arange(len(x)), "log_w": lw, "region": reg}), \
        time.perf_counter() - t0, len(cache.t_solve) - cache.resolves - n0


def cap_counts(cache):
    """Per-run Regions-cap bookkeeping (case118_sampling.Cache): extra solves, evicted-region skips, boundary proxy."""
    return dict(resolves=cache.resolves, skips=cache.skips, boundary=cache.boundary)


def plain_nested(tag, Bn, family):
    """Plain-MC shedding in a saved allbus run (variant all): per-draw counts (1000 draws) from its regions.parquet and
    nested_samples.parquet. Returns per-draw any-counts (B,), per-draw per-bus counts (B, 118), R, bus ids."""
    d = ROOT / "results" / "case118_nested" / tag
    cn.load_run_rc(d, family)
    rg = pd.read_parquet(d / "regions.parquet").set_index("region").sort_index()
    L = rg.filter(like="lmp_")
    hit = L.to_numpy() >= VOLL - 1
    ns = pd.read_parquet(d / "nested_samples.parquet", columns=["variant", "draw", "region"])
    ns = ns[ns.variant == "all"]
    H = hit[ns.region.to_numpy()]
    dr = ns.draw.to_numpy()
    B = dr.max() + 1
    per_bus = np.zeros((B, H.shape[1]))
    np.add.at(per_bus, dr, H)
    anyc = np.bincount(dr, weights=H.any(1), minlength=B)
    return anyc, per_bus, len(ns) // B, np.array([int(c[4:]) for c in L.columns])


def main():
    from experiments import grid_cases  # local: grid_cases imports this module

    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n", type=int, default=100_000, help="IS samples per theta0 run")
    ap.add_argument("--n-plain", type=int, default=1_000_000, help="plain-MC samples, known case")
    ap.add_argument("--B", type=int, default=100, help="theta draws, nested")
    ap.add_argument("--R", type=int, default=1000, help="IS samples per theta draw, nested")
    ap.add_argument("--nu-q", type=float, default=4.0, help="proposal tail index at S")
    ap.add_argument("--reps", type=int, default=20, help="replicates per design, no-OPF study")
    ap.add_argument("--s-known", type=float, default=1.5, help="spread multiplier of the known case")
    ap.add_argument("--quantile", choices=cn.QUANTILE_NAMES, default=cn.QUANTILE_DEFAULT,
                    help="method for the Jones-Faddy quantiles T_i(z) (lmpsens.quantile)")
    ap.add_argument("--case", choices=("case118", "ny", "texas2k"), default="case118",
                    help="network, dataset fits and bus correlation (ny, texas2k: experiments/grid_cases)")
    ap.add_argument("--tag", default="", help="ny, texas2k: write to results/<case>_is_prod/<tag>/")
    ap.add_argument("--block", type=int, default=None, help="ny, texas2k: samples drawn and solved at a time (default grid_cases.BLOCK)")
    ap.add_argument("--workers", type=int, default=min(12, os.cpu_count() - 4),
                    help="ny, texas2k: processes for the IS and plain-MC OPF solves (the scan stays serial)")
    ap.add_argument("--solver", choices=("monitored", "direct"), default="monitored",
                    help="ny, texas2k: OPF for the samples, lmpsens.monitored.MonitoredOPF (constraint generation) "
                    "or one direct Network.solve each")
    ap.add_argument("--region-cap", type=int, default=None,
                    help=f"case118 (default {REGION_CAP}): region polytopes kept in memory (least-used evicted, shedding regions always kept; "
                    "an evicted region costs one more solve if sampled again); 0 = keep all")
    ap.add_argument("--proposal", choices=("zone", "prod"), default="zone",
                    help="ny, texas2k: shed proposal; zone = pilot-weighted mixture with per-zone directions "
                    "(results/<case>_is_zone), prod = the production prod + common mixture (results/<case>_is_prod)")
    ap.add_argument("--families", nargs="+", choices=("t", "skewt"), default=None, help="ny, texas2k: IS families (default both)")
    ap.add_argument("--pilot-frac", type=float, default=grid_cases.PILOT_FRAC, help="zone: pilot share of --n")
    ap.add_argument("--floor", type=float, default=grid_cases.W_FLOOR, help="zone: floor on the pilot-updated component weights")
    ap.add_argument("--seed-weights", choices=("equal", "scan"), default="equal", help="zone: pilot weights")
    args = ap.parse_args()
    if args.case != "case118" and args.region_cap is not None:
        ap.error("--region-cap applies to --case case118 only")
    if args.region_cap is None:
        args.region_cap = REGION_CAP
    if args.case != "case118":
        from experiments import grid_cases
        cn.set_quantile(args.quantile)
        return grid_cases.is_main(args)
    cn.set_quantile(args.quantile)
    OUT.mkdir(parents=True, exist_ok=True)
    T, est_rows, samp, runs_of_region = {}, [], [], {}

    case, table, _, loaded = cn.setup()
    # LMPs and labels of every region are kept; estimates are the same at any cap up to samples within TOL of an
    # evicted region's face (Cache.boundary counts the candidates, reported per run)
    table.set_cap(args.region_cap or None, lambda lmp: lmp.max() >= VOLL - 1)
    bus_all = case.bus_ids.astype(int)
    models = {f: family_model(f) for f in ("t", "skewt")}
    inp = models["t"][0]
    ids = inp["bus_ids"].astype(int)
    S = np.array([int(np.flatnonzero(ids == b)[0]) for b in THRESH])
    col = {int(b): j for j, b in enumerate(bus_all)}
    Sb = list(THRESH)

    # ---- design study (no OPF)
    m_t = models["t"][1]
    pi_eq = np.full(len(S), 1 / len(S))
    pi_112 = np.r_[0.3, np.full(len(S) - 1, 0.7 / (len(S) - 1))]
    designs = [("prod ν_q 3", "prod", 3.0, None, None), ("prod ν_q 4", "prod", 4.0, None, None),
               ("mix ν_q 3, α 0.9, π equal", "mix", 3.0, 0.9, pi_eq),
               ("mix ν_q 2.5, α 0.9, π_112 0.3", "mix", 2.5, 0.9, pi_112)]
    t0 = time.perf_counter()
    design = design_study(m_t, S, args.n, args.reps, designs)
    design.to_parquet(OUT / "design.parquet", index=False)
    T["design"] = time.perf_counter() - t0

    # ---- theta0 runs (IS, prod) + exact checks on the same samples
    exact_rows, diag_rows, info = [], [], {}
    for fi, fam in enumerate(("t", "skewt")):
        _, m, _, _ = models[fam]
        sd, R, nu, g = m["sd"], m["R"], m["nu"], m["g"]
        t0 = time.perf_counter()
        x, lw = sample_prod(np.random.default_rng(SEED + 1 + fi), args.n, 0.0, 1.0, sd, R, nu, g, S, args.nu_q)
        t_samp = time.perf_counter() - t0
        w = np.exp(lw)
        j112 = S[0]
        for c in (6.0, 9.5):
            f = x[:, j112] / sd[j112] > c
            e_, s_ = is_est(w, f[:, None])
            ex = float(exact_tail(c, 0.0, 1.0, nu[j112], g[j112]))
            exact_rows.append(dict(run=f"theta0 {fam}", event=f"x112 > {c:g} sd", exact=ex, est=e_[0], se=s_[0],
                                   z=sdiv(e_[0] - ex, s_[0]), hits=int(f.sum()), gain=sdiv(ex * (1 - ex), args.n * s_[0] ** 2)))
        cache = Cache(table)
        reg, df, t_cl, nsolve = run_samples(f"theta0 {fam}", cache, x, lw)
        samp.append(df)
        info[f"theta0 {fam}"] = dict(n=args.n, solves=nsolve, **cap_counts(cache), t_solve=float(np.sum(cache.t_solve)), t_lookup=cache.t_lookup,
                                     t_sample=t_samp, t_classify=t_cl, seed=SEED + 1 + fi)
        del x
        print(f"theta0 {fam}: {nsolve} solves, {t_cl:.1f} s classify", flush=True)

    # ---- known case: spreads s = s_known at theta0 (t), IS against plain MC
    _, m, _, _ = models["t"]
    sd, R, nu, g = m["sd"], m["R"], m["nu"], m["g"]
    sk = args.s_known
    t0 = time.perf_counter()
    x, lw = sample_prod(np.random.default_rng(SEED + 3), args.n, 0.0, sk, sd, R, nu, g, S, args.nu_q)
    t_samp = time.perf_counter() - t0
    w = np.exp(lw)
    for c in (6.0, 9.5):
        f = x[:, S[0]] / sd[S[0]] > c
        e_, s_ = is_est(w, f[:, None])
        ex = float(exact_tail(c, 0.0, sk, nu[S[0]], g[S[0]]))
        exact_rows.append(dict(run=f"known IS (s = {sk:g})", event=f"x112 > {c:g} sd", exact=ex, est=e_[0], se=s_[0],
                               z=sdiv(e_[0] - ex, s_[0]), hits=int(f.sum()), gain=sdiv(ex * (1 - ex), args.n * s_[0] ** 2)))
    cache = Cache(table)
    reg, df, t_cl, nsolve = run_samples("known IS", cache, x, lw)
    samp.append(df)
    info["known IS"] = dict(n=args.n, solves=nsolve, **cap_counts(cache), t_solve=float(np.sum(cache.t_solve)), t_lookup=cache.t_lookup,
                            t_sample=t_samp, t_classify=t_cl, seed=SEED + 3)
    del x
    print(f"known IS: {nsolve} solves, {t_cl:.1f} s", flush=True)
    rng = np.random.default_rng(SEED + 4)
    tab0 = cn.shape_table(nu[:1], g[:1])
    cache = Cache(table)
    regs, t_samp, n0 = [], 0.0, 0
    t0 = time.perf_counter()
    plain_exact = []
    for lo in range(0, args.n_plain, 100_000):
        ts = time.perf_counter()
        xb = cn.copula_sample(rng.standard_normal((min(100_000, args.n_plain - lo), len(sd))), 0.0, sk, sd, R, tab0)[0]
        t_samp += time.perf_counter() - ts
        plain_exact.append([(xb[:, S[0]] / sd[S[0]] > c).sum() for c in (6.0, 9.5)])
        regs.append(classify(cache, xb, lo))
        print(f"  known plain {lo + len(xb):,}: {len(cache.t_solve)} solves, {time.perf_counter() - t0:.0f} s", flush=True)
    reg = np.concatenate(regs)
    pe = np.array(plain_exact).sum(0)
    for c, h in zip((6.0, 9.5), pe):
        ex = float(exact_tail(c, 0.0, sk, nu[S[0]], g[S[0]]))
        est = h / args.n_plain
        se = np.sqrt(est * (1 - est) / args.n_plain)
        exact_rows.append(dict(run=f"known plain (s = {sk:g})", event=f"x112 > {c:g} sd", exact=ex, est=est, se=se,
                               z=(est - ex) / se if se > 0 else np.nan, hits=int(h), gain=1.0))
    samp.append(pd.DataFrame({"run": "known plain", "draw": 0, "sample": np.arange(len(reg)), "log_w": 0.0,
                              "region": reg}))
    info["known plain"] = dict(n=args.n_plain, solves=len(cache.t_solve) - cache.resolves, **cap_counts(cache), t_solve=float(np.sum(cache.t_solve)),
                               t_lookup=cache.t_lookup, t_sample=t_samp, t_classify=time.perf_counter() - t0 - t_samp,
                               seed=SEED + 4)
    print(f"known plain: {len(cache.t_solve) - cache.resolves} solves (+{cache.resolves} cap re-solves, "
          f"{cache.boundary} boundary), {time.perf_counter() - t0:.1f} s", flush=True)

    # ---- nested
    nest_draw_rows, nest_check = [], []
    for fi, fam in enumerate(("t", "skewt")):
        inp_, m, rc, groups = models[fam]
        tag, base_seed = ALLBUS[fam]
        cn.load_run_rc(ROOT / "results" / "case118_nested" / tag, fam)
        t0 = time.perf_counter()
        draws, rej = cn.draw_theta(np.random.default_rng(base_seed + 100), m, rc, groups, args.B, {})
        t_draw = time.perf_counter() - t0
        saved = pd.read_parquet(ROOT / "results" / "case118_nested" / tag / "draws.parquet")
        saved = saved[saved.variant == "all"].sort_values("draw").head(args.B)
        repro = max(np.abs(saved.b_mean.to_numpy() - [d[0].mean() for d in draws]).max(),
                    np.abs(saved.s_mean.to_numpy() - [d[1].mean() for d in draws]).max(),
                    np.abs(saved.inv_nu_mean.to_numpy() - [np.mean(1 / d[3]) for d in draws]).max())
        assert repro < 1e-9, f"{fam}: theta redraw does not reproduce {tag}/draws.parquet (max diff {repro:.3g})"
        rng_x = np.random.default_rng(SEED + 10 + fi)
        cache = Cache(table)
        t_samp, t_cl, n0 = 0.0, 0.0, len(cache.t_solve)
        sd = m["sd"]
        for bi, (b, s, Rb, nu_d, g_d) in enumerate(draws):
            ts = time.perf_counter()
            x, lw = sample_prod(rng_x, args.R, b, s, sd, Rb, nu_d, g_d, S, args.nu_q)
            t_samp += time.perf_counter() - ts
            w = np.exp(lw)
            j = S[0]
            f = x[:, j] / sd[j] > 9.5  # x112 > 9.5 base sd
            nest_check.append(dict(family=fam, draw=bi, est=(w * f).mean(), hits=int(f.sum()),
                                   exact=float(exact_tail(9.5, b[j], s[j], nu_d[j], g_d[j]))))
            reg, df, tc, _ = run_samples(f"nested {fam}", cache, x, lw, draw=bi, offset=bi * args.R)
            t_cl += tc
            samp.append(df)
            nest_draw_rows.append(dict(family=fam, draw=bi, b_112=b[j], s_112=s[j], nu_112=nu_d[j], g_112=g_d[j],
                                       **weight_diag(lw)))
        info[f"nested {fam}"] = dict(n=args.B * args.R, solves=len(cache.t_solve) - cache.resolves - n0, **cap_counts(cache), t_solve=float(np.sum(cache.t_solve)),
                                     t_lookup=cache.t_lookup, t_sample=t_samp, t_classify=t_cl, t_draw=t_draw,
                                     seed=SEED + 10 + fi, seed_theta=base_seed + 100, rejected=rej, repro=repro)
        print(f"nested {fam}: {info[f'nested {fam}']['solves']} solves, {time.perf_counter() - t0:.1f} s, "
              f"draw reproduction max diff {repro:.2g}", flush=True)

    # ---- shedding flags from the final region table
    H = shed_table(table)  # (regions, 118)
    S_all = pd.concat(samp, ignore_index=True)
    Hs = H[S_all.region.to_numpy()]
    S_all["shed"] = Hs.any(1)
    labels = np.array([",".join(str(b) for b in bus_all[h]) for h in H])
    S_all["shed_buses"] = np.where(S_all.shed, labels[S_all.region.to_numpy()], "")
    S_all.to_parquet(OUT / "samples.parquet", index=False)
    for r_, grp in S_all.groupby("run"):
        for reg_ in np.unique(grp.region):
            runs_of_region.setdefault(int(reg_), []).append(r_)
    lmp = np.array(table.lmp)
    pd.DataFrame(lmp, columns=[f"lmp_{b}" for b in bus_all]).assign(
        region=np.arange(len(lmp)), shed_mw=[i_["shed_mw"] for i_ in table.info],
        spill_mw=[i_["spill_mw"] for i_ in table.info],
        runs=[";".join(runs_of_region.get(r_, [])) for r_ in range(len(lmp))]).to_parquet(OUT / "regions.parquet",
                                                                                         index=False)
    shed_buses_seen = sorted({int(b) for lab in S_all.shed_buses.unique() if lab for b in lab.split(",")})

    # ---- estimates
    def flat_est(run):
        g_ = S_all[S_all.run == run]
        w = np.exp(g_.log_w.to_numpy())
        Hh = Hs[(S_all.run == run).to_numpy()]
        F = np.column_stack([Hh.any(1), Hh[:, [col[b] for b in shed_buses_seen]]])
        e_, s_ = is_est(w, F)
        return e_, s_, weight_diag(g_.log_w.to_numpy(), F[:, 0]), F

    def nested_est(run, Bn, R):
        g_ = S_all[S_all.run == run]
        w = np.exp(g_.log_w.to_numpy())
        Hh = Hs[(S_all.run == run).to_numpy()]
        F = np.column_stack([Hh.any(1), Hh[:, [col[b] for b in shed_buses_seen]]])
        per = (w[:, None] * F).reshape(Bn, R, -1).mean(1)  # (B, m) per-draw IS estimates
        return per.mean(0), per.std(0, ddof=1) / np.sqrt(Bn), weight_diag(g_.log_w.to_numpy(), F[:, 0]), per

    names = ["any"] + [str(b) for b in shed_buses_seen]
    results = {}
    for run in ("theta0 t", "theta0 skewt", "known IS", "known plain"):
        e_, s_, dg, _ = flat_est(run)
        results[run] = (e_, s_, dg)
        diag_rows.append(dict(run=run, **dg))
        for qi, nm in enumerate(names):
            est_rows.append(dict(run=run, event=nm, est=e_[qi], se=s_[qi], n=info[run]["n"],
                                 var_per_sample=info[run]["n"] * s_[qi] ** 2))
    plain_cmp = {}
    for fam in ("t", "skewt"):
        run = f"nested {fam}"
        e_, s_, dg, per = nested_est(run, args.B, args.R)
        results[run] = (e_, s_, dg)
        diag_rows.append(dict(run=run, **dg))
        for qi, nm in enumerate(names):
            est_rows.append(dict(run=run, event=nm, est=e_[qi], se=s_[qi], n=args.B * args.R,
                                 var_per_sample=args.B * args.R * s_[qi] ** 2))
        anyc, per_bus, Rp, bl = plain_nested(ALLBUS[fam][0], args.B, fam)
        Bp = len(anyc)
        pcol = {int(b): j for j, b in enumerate(bl)}
        sets = {}
        for lab, sl in (("all", slice(None)), (f"first {args.B}", slice(0, args.B))):
            a_, pb_ = anyc[sl], per_bus[sl]
            Bs = len(a_)
            cnt = np.column_stack([a_, pb_[:, [pcol[b] for b in shed_buses_seen]]])
            est = cnt.sum(0) / (Bs * Rp)
            se_cl = (cnt / Rp).std(0, ddof=1) / np.sqrt(Bs)
            sets[lab] = dict(B=Bs, n=Bs * Rp, count=cnt.sum(0), est=est, se=se_cl, var_per_sample=Bs * Rp * se_cl**2)
        plain_cmp[fam] = sets
        # paired by draw (first B draws): correlation of per-draw estimates
        plain_cmp[fam]["per_draw_is"] = per[:, 0]
        plain_cmp[fam]["per_draw_plain"] = anyc[:args.B] / Rp
    est_df = pd.DataFrame(est_rows)
    est_df.to_parquet(OUT / "estimates.parquet", index=False)
    pd.DataFrame(nest_draw_rows).to_parquet(OUT / "nested_draws.parquet", index=False)
    nc = pd.DataFrame(nest_check)
    T["regions_cap"] = (args.region_cap, table.evictions, table.restores)
    write_summary(args, design, exact_rows, results, names, info, plain_cmp, nc, diag_rows, T, len(lmp), S_all)


def sdiv(a, b):
    return a / b if b > 0 else np.nan


def f3(v, d=2):
    if v is None or not np.isfinite(v):
        return "-"
    return f"{v:.{d}g}" if abs(v) < 1e-2 or abs(v) >= 1e4 else f"{v:.{d + 1}g}"


def pm(v, s):
    return f"{f3(v)} ± {f3(s, 2)}"


def write_summary(args, design, exact_rows, results, names, info, plain_cmp, nc, diag_rows, T, n_regions, S_all):
    L = ["# Importance sampling of load-shedding prices, 118-bus copula study\n",
         "Case and error model as in experiments/case118_nested (PGLib IEEE 118-bus, linear costs, VOLL and spill "
         f"1000 $/MWh, k = 99 uncertain loaded buses, Gaussian copula with Jones-Faddy marginals; Student-t ν = 7.708, "
         f"g = 0; skew-t ν = 7.708, g = 0.0095). Event: some bus's LMP ≥ {VOLL - 1:.0f} $/MWh (load shedding); per-bus "
         "rates likewise. Prices from the region cache (one OPF solve per cache miss). Errors in MW, prices in $/MWh; "
         "thresholds c in units of the bus's base sd (MW).\n",
         f"Proposal q_θ ('prod'): the target at θ except at the set S of {len(THRESH)} buses "
         f"({', '.join(str(b) for b in THRESH)}), where 1/ν = max(1/ν_i, 1/ν_q), same g, ν_q = {args.nu_q:g}. Weight "
         "w = p_θ(x)/q_θ(x), the exact joint-density ratio including the copula term (lmpsens.importance.copula_log_ratio; "
         "tests/test_importance.py checks it against GaussianCopulaSkewT.logpdf, the copula density against 2-D "
         "numerical integration, and E_q[w] = 1). Estimates are unnormalised (mean of w·1{event}), se = sd(w·1)/√n; "
         "nested: mean over θ draws of the within-draw estimates, se from their spread (draws as clusters).\n",
         f"Seeds (np.random.default_rng): base {SEED}; θ0 t / skew-t {SEED + 1} / {SEED + 2}; known case IS / plain "
         f"{SEED + 3} / {SEED + 4}; nested inner samples t / skew-t {SEED + 10} / {SEED + 11}, θ draws "
         f"{ALLBUS['t'][1] + 100} / {ALLBUS['skewt'][1] + 100} (the allbus runs' own θ seeds); design study "
         f"default_rng([{SEED + 1000}, d, rep]) (entropy list; d = design index, rep 0..{args.reps - 1}).\n"]

    # design study
    L += ["## 1. Proposal choice (no OPF)\n",
          f"At θ0 (t), {args.reps} replicates of n = {args.n:,} samples per design. Events: the single-bus tails "
          "P(x_j > c_j sd_j) with c_j the bus's single-bus shedding threshold (a no-OPF stand-in for shedding at j), and "
          "'any' = their union (exact = sum of the marginal tails). Exact values from the marginal CDF. 'gain' = "
          "p(1−p) / (n · empirical variance over replicates), i.e. plain-MC variance over IS variance per sample; "
          "'se ratio' = mean reported se / empirical sd (1 if the reported se is honest); '|z|>2' = fraction of "
          "replicates more than 2 reported se from exact; 'zero' = fraction with no hit.\n",
          "| design | ESS frac | max w | event | exact | mean / exact | median / exact | gain | se ratio | abs(z)>2 | zero |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    for _, r in design[design.event.isin(["any", "112", "34", "90", "78", "76"])].iterrows():
        L.append(f"| {r.design} | {r.ess_frac:.3f} | {r.max_w:.3g} | {r.event} | {r.exact:.3g} | "
                 f"{r['mean'] / r.exact:.2f} ± {r.se_mean / r.exact:.2f} | {r['median'] / r.exact:.2f} | {f3(r.gain)} | "
                 f"{f3(r.se_hat / r.sd if r.sd > 0 else np.nan)} | {r.frac_z2:.2f} | {r.frac_zero:.2f} |")
    da = design[design.event == "any"].set_index("design")
    L += ["", "Share of the 'any' estimate carried by the largest event weight (mean over replicates) and hits per "
          "replicate: " + "; ".join(f"{d}: {r.top1_any:.2f}, {r.hits_any:.1f} hits" for d, r in da.iterrows()) + ".\n",
          "All buses and events: design.parquet.\n"]

    # validation
    L += ["## 2. Validation against exact values\n",
          "P(x_112 > c sd_112) from the same weighted samples as the shedding runs, against the exact marginal tail "
          "(1-D Jones-Faddy CDF). Known case: every spread s = " + f"{args.s_known:g}" + " (sd × 1.5) at θ0, t.\n",
          "| run | event | exact | estimate ± se | z | hits | gain |", "|---|---|---|---|---|---|---|"]
    for r in exact_rows:
        L.append(f"| {r['run']} | {r['event']} | {r['exact']:.4g} | {pm(r['est'], r['se'])} | {f3(r['z'])} | "
                 f"{r['hits']} | {f3(r['gain'])} |")
    for fam in ("t", "skewt"):
        g_ = nc[nc.family == fam]
        est, se = g_.est.mean(), g_.est.std(ddof=1) / np.sqrt(len(g_))
        ex = g_.exact.mean()
        L.append(f"| nested {fam} (B = {len(g_)}) | x112 > 9.5 sd, mean over draws | {ex:.4g} | {pm(est, se)} | "
                 f"{f3(sdiv(est - ex, se))} | {int(g_.hits.sum())} | - |")

    # known case shedding
    e_i, s_i, _ = results["known IS"]
    e_p, s_p, _ = results["known plain"]
    L += ["", f"Known OPF case (s = {args.s_known:g}, t, θ0): IS n = {info['known IS']['n']:,} against plain MC n = "
          f"{info['known plain']['n']:,}. Gain = plain variance per sample p̂(1−p̂) / (n_IS se_IS²), "
          "with p̂ the plain estimate; z = (IS − plain)/√(se_IS² + se_plain²).\n",
          "| event | IS ± se | plain ± se | z | gain |", "|---|---|---|---|---|"]
    for qi, nm in enumerate(names):
        if e_p[qi] == 0 and e_i[qi] == 0:
            continue
        z = (e_i[qi] - e_p[qi]) / np.sqrt(s_i[qi] ** 2 + s_p[qi] ** 2) if (s_i[qi] + s_p[qi]) > 0 else np.nan
        gain = e_p[qi] * (1 - e_p[qi]) / (info["known IS"]["n"] * s_i[qi] ** 2) if s_i[qi] > 0 else np.nan
        L.append(f"| {'any bus' if nm == 'any' else 'bus ' + nm} | {pm(e_i[qi], s_i[qi])} | {pm(e_p[qi], s_p[qi])} | "
                 f"{f3(z)} | {f3(gain)} |")

    # theta0
    L += ["", "## 3. Shedding at θ0\n",
          f"n = {args.n:,} IS samples each. Plain MC at θ0 (allbus delta runs, 100,000 samples): t 0 events, skew-t 1 "
          "(bus 112). Gain = p̂(1−p̂) / (n se²) with p̂ the IS estimate.\n",
          "| event | t: IS ± se | t gain | skew-t: IS ± se | skew-t gain |", "|---|---|---|---|---|"]
    for qi, nm in enumerate(names):
        cells = []
        for run in ("theta0 t", "theta0 skewt"):
            e_, s_, _ = results[run]
            cells += [pm(e_[qi], s_[qi]), f3(e_[qi] * (1 - e_[qi]) / (args.n * s_[qi] ** 2)) if s_[qi] > 0 else "-"]
        L.append(f"| {'any bus' if nm == 'any' else 'bus ' + nm} | " + " | ".join(cells) + " |")

    # nested
    L += ["", f"## 4. Nested (B = {args.B} θ draws × R = {args.R})\n",
          "θ draws: the first B of the allbus 'all' runs' draws (same seeds and settings; reproduction checked against "
          "their draws.parquet, max abs difference of the per-draw means of b, s and 1/ν: " +
          ", ".join(f"{fam} {info[f'nested {fam}']['repro']:.1g}" for fam in ("t", "skewt")) + "). Proposal per draw: "
          "1/ν = max(1/ν_i,θ, 1/ν_q) at S. Plain MC: the allbus runs (B = 1000 × R = 1000), all draws and the "
          "same first B draws; rates with draw-cluster se. Gain = (n_plain se_plain²) / (n_IS se_IS²), per sample, "
          "against the 1000-draw run.\n",
          "| model | event | IS ± se (100k) | plain, first B ± se (count) | plain, 1000 draws ± se (count) | gain |",
          "|---|---|---|---|---|---|"]
    for fam in ("t", "skewt"):
        e_, s_, _ = results[f"nested {fam}"]
        pc = plain_cmp[fam]
        for qi, nm in enumerate(names):
            a, fb = pc["all"], pc[f"first {args.B}"]
            if e_[qi] == 0 and a["count"][qi] == 0:
                continue
            gain = a["var_per_sample"][qi] / (args.B * args.R * s_[qi] ** 2) if s_[qi] > 0 else np.nan
            L.append(f"| {fam} | {'any bus' if nm == 'any' else 'bus ' + nm} | {pm(e_[qi], s_[qi])} | "
                     f"{pm(fb['est'][qi], fb['se'][qi])} ({int(fb['count'][qi])}) | {pm(a['est'][qi], a['se'][qi])} "
                     f"({int(a['count'][qi])}) | {f3(gain)} |")
    for fam in ("t", "skewt"):
        pc = plain_cmp[fam]
        pi_, pp = pc["per_draw_is"], pc["per_draw_plain"]
        top = np.sort(pi_)[::-1]
        L.append(f"\n{fam}: draws with a nonzero IS estimate {int((pi_ > 0).sum())} of {args.B}; share of the "
                 f"mean carried by the largest 1 / 5 draws {top[:1].sum() / top.sum():.2f} / {top[:5].sum() / top.sum():.2f}; "
                 f"draws with plain-MC shedding among the same {args.B}: {int((pp > 0).sum())}.")

    # diagnostics
    L += ["", "## 5. Weight diagnostics\n",
          "ESS frac = (Σw)²/(n Σw²); event ESS = (Σ w f)²/Σ (w f)² over the shedding samples; top-1 / top-5 = share "
          "of Σ w f carried by the largest 1 / 5 event weights. Nested rows pool all draws.\n",
          "| run | n | mean w ± se | ESS frac | max w | shedding samples | event ESS | top-1 | top-5 |",
          "|---|---|---|---|---|---|---|---|---|"]
    for d in diag_rows:
        L.append(f"| {d['run']} | {d['n']:,} | {d['mean_w']:.4f} ± {d['se_mean_w']:.4f} | {d['ess_frac']:.3f} | "
                 f"{d['max_w']:.3g} | {d['hits']} | {d['event_ess']:.1f} | {f3(d['top1'])} | {f3(d['top5'])} |")

    # timing
    L += ["", "## 6. OPF solves and timing (serial, one thread)\n",
          f"Region table: {n_regions} regions shared by all runs (each run has its own cache; a cache miss is one "
          f"solve even if another run found that region). Design study (no OPF): {T['design']:.1f} s. "
          f"Region polytopes kept in memory: {T['regions_cap'][0] or 'all'} least-used cap plus shedding regions; "
          f"{T['regions_cap'][1]} evictions, {T['regions_cap'][2]} polytopes stored again. OPF solves = the method's "
          "own (one per region new to the run's cache, as with no cap); cap re-solves = extra solves in regions the run "
          "already held whose polytope was evicted (in the solve time, not in OPF solves); boundary = new regions found "
          "right after an evicted-region skip with the sample within 1e-6 of a face: an upper bound on samples whose "
          "region could differ from the uncapped run (same up to these boundary samples).\n",
          "| run | samples | seed | OPF solves | solve time | look-up | sampling + weights | cap re-solves | boundary |",
          "|---|---|---|---|---|---|---|---|---|"]
    for run, d in info.items():
        L.append(f"| {run} | {d['n']:,} | {d['seed']} | {d['solves']} | {d['t_solve']:.1f} s | {d['t_lookup']:.1f} s | "
                 f"{d['t_sample']:.1f} s | {d['resolves']} | {d['boundary']} |")
    L += ["", "## Files\n",
          "`samples.parquet`: run, draw, sample, log_w (log p/q; 0 for plain MC), region, shed (some bus at VOLL), "
          "shed_buses. `regions.parquet`: region, lmp_<bus> ($/MWh, all 118 buses), shed_mw, spill_mw, runs. "
          "`design.parquet`: the no-OPF design study, per design and event. `estimates.parquet`: run, event, est, se, n, "
          "var_per_sample. `nested_draws.parquet`: per θ draw, bus-112 parameters and weight diagnostics. Errors "
          "regenerate from the seeds.\n"]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
