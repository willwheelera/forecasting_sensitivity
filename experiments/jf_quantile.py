"""Jones-Faddy quantile methods: accuracy against the exact inverse and time per theta draw.

T(z; nu, g) = F^-1(Phi(z)) is needed for every bus and sample of the 118-bus copula runs (case118_nested
copula_sample). Methods (lmpsens.quantile): 'direct' (exact _jf_from_score at the samples), 'table' (per-shape
QuantileTable, rebuilt each theta draw), 'grid' (one JFGrid over z x (1/nu_L, 1/nu_R), built once). Grid designs
compared (u range [0.03, 0.45] unless stated): value standardisation (none / mean-sd / quantile T(0), T(1) - T(-1)), transform (none / asinh), node
spacing in u = 1/nu_side (uniform / uniform in log(u + 0.01)), shape nodes N, Lagrange order p, z nodes n_z, and the
lower end of the grid's u range (exact below). 'per-side 2-D' measures what a table in (z, own-side u) alone would
miss: the grid evaluated with the other side's u fixed at the base shape.

Accuracy: shapes = base (median nu, g of the NYISO zone fits), clip-box corners and edge midpoints, uniform in
[0.002, 0.45]^2, log-uniform in [0.002, 0.06]^2, and the per-bus shapes of theta draws; z on [-9, 9] (4001 points in
[-7.5, 7.5], 200 beyond). Errors against _jf_from_score, as the error of the standardised value (T - m) / st that
enters x: abs = |dT| / st (sd units), rel = |dT| / max(st, |T - m|) (relative, floored at 1 sd).
Timing (serial, one thread): per theta draw, for_shapes + copula_sample at k = 99 buses and R = 60 samples, shapes
from draw_theta with all groups moving (case118_is_prod.family_model('skewt'), the allbus run settings).

Writes results/jf_quantile/: summary.md, accuracy.parquet (design x shape: max errors and where), timing.parquet
(design x draw: seconds, fallback share).

Run:  uv run python experiments/jf_quantile.py [--draws 40]
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")  # serial timing, before numpy loads

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

from lmpsens.distributions import _jf_ab, _jf_cdf_ab, _jf_from_score, _jf_logpdf, _jf_tails, jf_moments
from lmpsens.quantile import JFGrid, _jf_anchors, quantile_method

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "jf_quantile"
SEED = 20261116  # test shapes SEED; theta draws SEED + 1; samples SEED + 2
LO, HI = 0.002, 0.45
K_TIME, R_TIME = 99, 60

LOGC = 0.01
CHOSEN = dict(lo=0.03, n_shape=40, n_z=201, order=6, c=LOGC)  # = JFGrid defaults before 2026-11-17 (now lo 0.002, N 73, c 0.003)
GRID_DESIGNS = [  # (label, JFGrid kwargs); u range [0.03, 0.45] (exact below) unless stated
    ("raw T, uniform u, N=40", dict(CHOSEN, c=0.0, standardise="none", transform="none")),
    ("mean/sd, asinh, uniform u, N=40", dict(CHOSEN, c=0.0, standardise="moment")),
    ("mean/sd, asinh, log u, N=40", dict(CHOSEN, standardise="moment")),
    ("quantile, none, log u, N=40", dict(CHOSEN, transform="none")),
    ("quantile, asinh, uniform u, N=40", dict(CHOSEN, c=0.0)),
    ("quantile, asinh, log u, N=10", dict(CHOSEN, n_shape=10)),
    ("quantile, asinh, log u, N=20", dict(CHOSEN, n_shape=20)),
    ("quantile, asinh, log u, N=30", dict(CHOSEN, n_shape=30)),
    ("quantile, asinh, log u, N=40, p=4", dict(CHOSEN, order=4)),
    ("quantile, asinh, log u, N=40, n_z=101", dict(CHOSEN, n_z=101)),
    ("chosen: quantile, asinh, log u, N=40, p=6, n_z=201", dict(CHOSEN)),
    ("quantile, asinh, log u, N=40, n_z=301", dict(CHOSEN, n_z=301)),
    ("quantile, asinh, log u, N=60", dict(CHOSEN, n_shape=60)),
    ("full clip box u >= 0.002, N=40", dict(CHOSEN, lo=0.002)),
    ("full clip box u >= 0.002, N=60", dict(CHOSEN, lo=0.002, n_shape=60)),
]


# ---- CDF shape derivatives from the grid ---------------------------------------------------------------------------
# At fixed z, F(T(z; a, b); a, b) = Phi(z), so dF/da / phi(z) = -(dT/da) f(T) / phi(z) (same for b). The scores use
# dF/da / phi and dF/db / phi; _jf_cdf_ab gets dF/da by central differences of the CDF (h = 1e-5 a).

def cdf_ab_reference(t, a, b):
    """dF/da, dF/db at fixed t: Richardson-extrapolated central differences (h = 1e-3 a and h / 2) of the smaller
    tail, error O(h^4)."""
    out = []
    for e in ((1.0, 0.0), (0.0, 1.0)):
        lo0 = _jf_tails(t, a, b)[0]

        def cd(h):
            lp, hp = _jf_tails(t, a + e[0] * h * a, b + e[1] * h * b)
            lm, hm = _jf_tails(t, a - e[0] * h * a, b - e[1] * h * b)
            return np.where(lo0 < 0.5, lp - lm, hm - hp) / (2 * h * (a * e[0] + b * e[1]))
        d1, d2 = cd(1e-3), cd(5e-4)
        out.append((4 * d2 - d1) / 3)
    return out


def _lagrange_d(q, q0, h, n, p):
    """p-point Lagrange weights and their q-derivatives on uniform nodes: index i, w (p,), dw/dq (p,) at scalar q."""
    i = int(np.clip(np.floor((q - q0) / h) - (p // 2 - 1), 0, n - p))
    x = (q - q0) / h - i
    w, dw = np.empty(p), np.empty(p)
    for j in range(p):
        oth = [c for c in range(p) if c != j]
        den = np.prod([j - c for c in oth])
        w[j] = np.prod([x - c for c in oth]) / den
        dw[j] = sum(np.prod([x - c for c in oth if c != m]) for m in oth) / den / h
    return i, w, dw


def grid_cdf_ab(grid, a, b, z):
    """dF/da / phi(z), dF/db / phi(z) (len(z),) at T(z) for one shape, from the grid: T = T0 + S sinh(V) differentiated
    in u_L, u_R through the Lagrange interpolant (V) and Richardson central differences of the exact anchors."""
    uL, uR = 0.5 / a, 0.5 / b
    p = grid.p
    iL, wL, dwL = _lagrange_d(grid._fwd(uL), grid.q0, grid.hq, grid.n, p)
    iR, wR, dwR = _lagrange_d(grid._fwd(uR), grid.q0, grid.hq, grid.n, p)
    blk = grid.G[iL:iL + p, iR:iR + p]  # (p, p, n_z, 2)
    dq = (lambda u: 1 / (u + grid.c)) if grid.c > 0 else (lambda u: 1.0)
    VD = np.einsum("i,j,ijzc->zc", wL, wR, blk)
    dVL = np.einsum("i,j,ijzc->zc", dwL, wR, blk) * dq(uL)
    dVR = np.einsum("i,j,ijzc->zc", wL, dwR, blk) * dq(uR)

    def herm(T2, x):
        c = np.clip(((x + grid.z_max) / grid.hz).astype(int), 0, len(grid.z) - 2)
        t = (x - grid.z[c]) / grid.hz
        t2, t3 = t * t, t * t * t
        return ((2 * t3 - 3 * t2 + 1) * T2[c, 0] + (t3 - 2 * t2 + t) * grid.hz * T2[c, 1]
                + (3 * t2 - 2 * t3) * T2[c + 1, 0] + (t3 - t2) * grid.hz * T2[c + 1, 1])
    V, VL, VR = herm(VD, z), herm(dVL, z), herm(dVR, z)
    E = np.sinh(V)
    tm, t0, tp = _jf_anchors(a, b)
    T = t0 + (tp - tm) * E

    def anchor_d(da, db):  # d(T0), d(S) along (da, db) per unit step, Richardson central differences
        def cd(h):
            m1, z1, p1 = _jf_anchors(a + h * da, b + h * db)
            m2, z2, p2 = _jf_anchors(a - h * da, b - h * db)
            return (z1 - z2) / (2 * h), ((p1 - m1) - (p2 - m2)) / (2 * h)
        h = 1e-3 * (a * da + b * db)
        (l1, s1), (l2, s2) = cd(h), cd(h / 2)
        return (4 * l2 - l1) / 3, (4 * s2 - s1) / 3
    f_over_phi = np.exp(_jf_logpdf(T, a, b)[0] - scipy_norm_logpdf(z))
    out = []
    for VX, (da, db), dudx in ((VL, (1.0, 0.0), -2 * uL**2), (VR, (0.0, 1.0), -2 * uR**2)):
        dloc, dsc = anchor_d(da, db)
        dT = dloc + dsc * E + (tp - tm) * np.cosh(V) * VX * dudx  # d/da = d/du * du/da, du/da = -2 u^2
        out.append(-dT * f_over_phi)
    return out


def scipy_norm_logpdf(z):
    return -0.5 * z**2 - 0.5 * np.log(2 * np.pi)


def cdf_ab_study(nu0, g0):
    """Rows per (method, n_shape, shape, parameter): max over |z| <= 7.5 of |error| / max_z |reference| for
    dF/da / phi and dF/db / phi, from _jf_cdf_ab and from grids of n_shape = 40, 60, 80 nodes."""
    shapes = [(1 / nu0 - g0 / 2, 1 / nu0 + g0 / 2), (0.05, 0.05), (0.03, 0.2), (0.3, 0.1), (0.1, 0.4), (0.44, 0.44)]
    z = np.linspace(-7.5, 7.5, 1501)
    grids = {N: JFGrid(**dict(CHOSEN, n_shape=N)) for N in (40, 60, 80)}
    rows = []
    for j, (uL, uR) in enumerate(shapes):
        a, b = 0.5 / uL, 0.5 / uR
        T = _jf_from_score(z, a, b)
        phi = np.exp(scipy_norm_logpdf(z))
        ref = [r_ / phi for r_ in cdf_ab_reference(T, a, b)]
        cur = [c_ / phi for c_ in _jf_cdf_ab(T, a, b)]
        cands = [("_jf_cdf_ab / phi (current)", np.nan, cur)] + \
                [("grid, -(dT/da) f / phi", N, grid_cdf_ab(g_, a, b, z)) for N, g_ in grids.items()]
        for lab, N, val in cands:
            for par, r_, v_ in zip(("a", "b"), ref, val):
                err = np.abs(v_ - r_) / np.abs(r_).max()
                rows.append(dict(method=lab, n_shape=N, shape=j, u_L=uL, u_R=uR, param=par, max_rel=float(err.max()),
                                 z_at_max=float(z[err.argmax()])))
    return pd.DataFrame(rows)


def test_shapes(rng, draw_shapes):
    """(S, 2) shapes (u_L, u_R) and their kinds."""
    nu0, g0 = BASE
    mid = (LO + HI) / 2
    fixed = [(1 / nu0 - g0 / 2, 1 / nu0 + g0 / 2)]
    edge = [(LO, LO), (HI, HI), (LO, HI), (HI, LO), (LO, mid), (mid, HI), (HI, mid), (mid, LO)]
    uni = rng.uniform(LO, HI, (40, 2))
    small = np.exp(rng.uniform(np.log(LO), np.log(0.06), (20, 2)))
    u = np.vstack([fixed, edge, uni, small, draw_shapes])
    kind = ["base"] + ["clip edge"] * len(edge) + ["uniform"] * len(uni) + ["near 0"] * len(small) + \
           ["theta draw"] * len(draw_shapes)
    return u, np.array(kind)


def errors(T, Te, a, b, z):
    """Per shape (columns): max abs (|dT| / st) and rel (|dT| / max(st, |T - m|)) over |z| <= 7.5, the z of the max
    rel, and max rel beyond 7.5."""
    m, s, _, _ = jf_moments(a, b)
    d = np.abs(T - Te)
    ab, rel = d / s, d / np.maximum(s, np.abs(Te - m))
    inn = np.abs(z[:, 0]) <= 7.5
    i = rel[inn].argmax(0)
    return dict(max_abs_sd=ab[inn].max(0), max_rel=rel[inn].max(0), z_at_max=z[inn][i, 0],
                max_rel_beyond=rel[~inn].max(0))


def timing(meth, draws, sd, rng_seed):
    """Seconds per theta draw: for_shapes + copula_sample (k, R_TIME), and the .T part alone."""
    from experiments.case118_nested import copula_sample
    rng = np.random.default_rng(rng_seed)
    rows = []
    for d, (b, s, R, nu, g) in enumerate(draws):
        w = rng.standard_normal((R_TIME, len(sd)))
        t0 = time.perf_counter()
        tab = meth.for_shapes(nu, g)
        copula_sample(w, b, s, sd, R, tab)
        t1 = time.perf_counter()
        z = w @ np.linalg.cholesky(R).T
        t2 = time.perf_counter()
        meth.for_shapes(nu, g).T(z)
        t3 = time.perf_counter()
        out = ~tab.inside if hasattr(tab, "inside") else np.zeros(len(sd), bool)
        lo_z = getattr(getattr(tab, "grid", None), "z_max", np.inf)
        n_fb = out.sum() * R_TIME + int((np.abs(z[:, ~out]) > lo_z).sum())
        t_fb = 0.0
        if out.any():  # the exact fallback alone, on the out-of-range buses' samples
            a_, b_ = tab.a[out], tab.b[out]
            t4 = time.perf_counter()
            _jf_from_score(z[:, out], a_, b_)
            t_fb = time.perf_counter() - t4
        rows.append(dict(draw=d, t_draw=t1 - t0, t_T=t3 - t2, frac_fallback=n_fb / z.size, t_fallback=t_fb))
    return rows


def main():
    global BASE
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--draws", type=int, default=40, help="theta draws timed per method")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    from experiments import case118_nested as cn
    from experiments.case118_is_prod import family_model
    _, nu0, g0 = cn.shape_from_fits()
    BASE = (nu0, g0)
    _, m, rc, groups = family_model("skewt")
    dinfo = {}
    draws, _ = cn.draw_theta(np.random.default_rng(SEED + 1), m, rc, groups, args.draws, dinfo)
    nu_d, g_d = draws[0][3], draws[0][4]
    u_draw = np.column_stack([1 / nu_d - g_d / 2, 1 / nu_d + g_d / 2])
    u_all = np.vstack([np.column_stack([1 / d[3] - d[4] / 2, 1 / d[3] + d[4] / 2]) for d in draws])

    rc2 = {k_: dict(v) if isinstance(v, dict) else v for k_, v in rc.items()}
    for grp, (val, _) in cn.shape_steps().items():  # case118_nested defaults: placeholder steps, r = 0.3
        rc2["delta"][grp], rc2["r"][grp] = val, 0.3
    d2, _ = cn.draw_theta(np.random.default_rng(SEED + 3), m, rc2, ("tail", "skew"), 1000, {})
    u2 = np.vstack([np.column_stack([1 / d[3] - d[4] / 2, 1 / d[3] + d[4] / 2]) for d in d2])
    below = dict(allbus=float((u_all.min(1) < CHOSEN["lo"]).mean()), nested=float((u2.min(1) < CHOSEN["lo"]).mean()),
                 nested_clip=float((u2.min(1) <= LO + 1e-12).mean()), steps=cn.shape_steps())

    u, kind = test_shapes(np.random.default_rng(SEED), u_draw)
    nu, g = 2 / (u[:, 0] + u[:, 1]), u[:, 1] - u[:, 0]
    a, b, _, _ = _jf_ab(nu, g)
    zs = np.r_[np.linspace(-9, -7.5, 101)[:-1], np.linspace(-7.5, 7.5, 4001), np.linspace(7.5, 9, 101)[1:]]
    z = np.tile(zs[:, None], (1, len(nu)))
    t0 = time.perf_counter()
    Te = _jf_from_score(z, a, b)
    t_ref = time.perf_counter() - t0
    print(f"reference: {Te.size} exact values, {t_ref:.1f} s", flush=True)

    acc, tim, info = [], [], []
    methods = [("direct", "direct", lambda: quantile_method("direct")),
               ("table", "table", lambda: quantile_method("table"))]
    methods += [(lab, "grid", (lambda kw=kw: JFGrid(**kw))) for lab, kw in GRID_DESIGNS]
    methods.append(("per-side 2-D (other side's u at base)", "side2d", lambda: JFGrid(**CHOSEN)))
    ub = (1 / nu0 - g0 / 2, 1 / nu0 + g0 / 2)
    for lab, kind_m, make in methods:
        t0 = time.perf_counter()
        meth = make()
        t_build = time.perf_counter() - t0
        if kind_m == "side2d":  # z > 0 from (u_L base, u_R), z < 0 from (u_L, u_R base)
            Tp = meth.for_shapes(*_nu_g(np.full(len(u), ub[0]), u[:, 1])).T(z)
            Tm = meth.for_shapes(*_nu_g(u[:, 0], np.full(len(u), ub[1]))).T(z)
            T = np.where(z > 0, Tp, Tm)
        else:
            T = meth.for_shapes(nu, g).T(z)
        e = errors(T, Te, a, b, z)
        for j in range(len(nu)):
            acc.append(dict(design=lab, method=kind_m, shape=j, kind=kind[j], u_L=u[j, 0], u_R=u[j, 1],
                            **{k_: float(v[j]) for k_, v in e.items()}))
        rows = timing(meth, draws, m["sd"], SEED + 2) if kind_m != "side2d" else []
        for r_ in rows:
            tim.append(dict(design=lab, method=kind_m, **r_))
        info.append(dict(design=lab, method=kind_m, t_build=t_build,
                         ms_draw=1e3 * np.median([r_["t_draw"] for r_ in rows]) if rows else np.nan,
                         ms_T=1e3 * np.median([r_["t_T"] for r_ in rows]) if rows else np.nan,
                         frac_fb=np.mean([r_["frac_fallback"] for r_ in rows]) if rows else np.nan,
                         ms_fb=1e3 * np.mean([r_["t_fallback"] for r_ in rows]) if rows else np.nan,
                         max_rel=e["max_rel"].max(), max_abs_sd=e["max_abs_sd"].max(),
                         max_rel_draw=e["max_rel"][kind == "theta draw"].max(),
                         max_rel_beyond=e["max_rel_beyond"].max(),
                         worst="-" if e["max_rel"].max() == 0 else
                         f"({u[e['max_rel'].argmax(), 0]:.4f}, {u[e['max_rel'].argmax(), 1]:.4f}), "
                         f"z = {e['z_at_max'][e['max_rel'].argmax()]:+.2f}"))
        print(f"{lab}: build {t_build:.2f} s, {info[-1]['ms_draw']:.2f} ms/draw, max rel {info[-1]['max_rel']:.1e}",
              flush=True)
    acc, tim, info = pd.DataFrame(acc), pd.DataFrame(tim), pd.DataFrame(info)
    acc.to_parquet(OUT / "accuracy.parquet", index=False)
    tim.to_parquet(OUT / "timing.parquet", index=False)
    cab = cdf_ab_study(nu0, g0)
    cab.to_parquet(OUT / "cdf_ab.parquet", index=False)
    write_summary(info, acc, len(nu), kind, zs, u_all, dinfo, args.draws, t_ref, Te.size, below, cab)


def _nu_g(uL, uR):
    return 2 / (uL + uR), uR - uL


def write_summary(info, acc, S, kind, zs, u_all, dinfo, n_draws, t_ref, n_ref, below, cab):
    def e(x):
        return "0" if x == 0 else f"{x:.1e}"
    counts = pd.Series(kind).value_counts()
    L = ["# Jones-Faddy quantile methods: accuracy and time per θ draw\n",
         f"T(z; ν, g) = F⁻¹(Φ(z)), the Jones-Faddy value behind every copula error x_i = b_i sd_i + s_i sd_i "
         f"(T_i − m_i)/st_i. Methods in `lmpsens.quantile`; seeds: test shapes {SEED}, θ draws {SEED + 1}, samples "
         f"{SEED + 2}.\n",
         f"Accuracy: {S} shapes (u_L, u_R) = (1/ν_L, 1/ν_R) ({', '.join(f'{v} {k}' for k, v in counts.items())}), "
         f"z on [−9, 9] ({len(zs)} points, 4001 in [−7.5, 7.5]); exact reference `_jf_from_score`, {n_ref:,} values "
         f"in {t_ref:.1f} s. Errors are those of the standardised value (T − m)/st that enters x: **abs** = |ΔT|/st "
         "(sd units), **rel** = |ΔT| / max(st, |T − m|) (relative, floored at 1 sd); max over shapes and |z| ≤ 7.5; "
         "'beyond' = max rel over 7.5 < |z| ≤ 9. Clip box of the runs: u_L, u_R ∈ [0.002, 0.45].\n",
         f"Timing (serial, one thread, median over {n_draws} θ draws): `for_shapes` + `copula_sample` for k = "
         f"{K_TIME} buses and R = {R_TIME} samples per draw ('T only': the quantile evaluation without the Cholesky "
         "and moments). θ draws: `draw_theta`, all groups moving, allbus skew-t settings "
         f"(`case118_is_prod.family_model('skewt')`); over the {n_draws} draws u_L, u_R span "
         f"[{u_all.min():.4f}, {u_all.max():.4f}], {dinfo.get('clipped', 0)} bus-values clipped. Build = once per "
         "run (grid) or inside each draw (table).\n",
         f"Fallback: buses with u_L or u_R outside the grid's range (default below {CHOSEN['lo']}) and |z| > 7.5 are "
         "computed exactly; 'fallback' = share of the k R values per draw, and the mean time of that exact part "
         f"alone (included in ms per draw). Share of bus shapes with min(u_L, u_R) < {CHOSEN['lo']}: "
         f"{100 * below['allbus']:.1f}% in the timed draws (allbus settings, Δ_tail 0.045, Δ_skew 0.029); "
         f"{100 * below['nested']:.1f}% under the case118_nested defaults (Δ_tail {below['steps']['tail'][0]:.3f}, "
         f"Δ_skew {below['steps']['skew'][0]:.3f}, r = 0.3; 1000 draws × 99 buses, seed {SEED + 3}), "
         f"{100 * below['nested_clip']:.1f}% there at the 0.002 clip.\n",
         "| method / design | build (s) | ms per draw | ms T only | fallback share | fallback ms | max rel "
         "| max rel, θ-draw shapes | max abs (sd) | max rel beyond | worst (u_L, u_R), z |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in info.itertuples():
        ms = "-" if np.isnan(r.ms_draw) else f"{r.ms_draw:.2f}"
        mt = "-" if np.isnan(r.ms_T) else f"{r.ms_T:.2f}"
        fb = "-" if np.isnan(r.frac_fb) or r.method != "grid" else f"{100 * r.frac_fb:.1f}%"
        fbt = "-" if np.isnan(r.ms_fb) or r.method != "grid" else f"{r.ms_fb:.2f}"
        L.append(f"| {r.design} | {r.t_build:.2f} | {ms} | {mt} | {fb} | {fbt} | {e(r.max_rel)} | {e(r.max_rel_draw)} | "
                 f"{e(r.max_abs_sd)} | {e(r.max_rel_beyond)} | {r.worst} |")
    ch = acc[acc.design.str.startswith("chosen: ")]
    tb = acc[acc.design == "table"]
    L += ["\nBy shape kind, max rel (chosen grid / table):\n", "| shapes | chosen grid | table |", "|---|---|---|"]
    for k_ in counts.index:
        L.append(f"| {k_} | {e(ch[ch.kind == k_].max_rel.max())} | {e(tb[tb.kind == k_].max_rel.max())} |")
    L += ["\nGrid design (lmpsens.quantile.JFGrid): stores V = asinh((T − T(0)) / (T(1) − T(−1))) and dV/dz (exact, "
          "dT/dz = φ(z)/f(T)) on 201 z × 40 u_L × 40 u_R nodes; u ∈ [0.03, 0.45], nodes uniform in log(u + 0.01); 6-point "
          "Lagrange in each u, cubic Hermite in z, then sinh (included in the timings); T(0), T(±1) exact per shape "
          "(three betaincinv). Exact outside the u range and for |z| > 7.5.\n",
          "## CDF shape derivatives for the scores\n",
          "The scores use dF/da / φ(z) and dF/db / φ(z) at T(z) (`copula_score_parts`); `_jf_cdf_ab` takes central "
          "differences of the CDF (h = 1e-5 a). From the grid instead: at fixed z, F(T(z; a, b); a, b) = Φ(z), so "
          "dF/da / φ = −(dT/da) f(T) / φ(z), with dT/da from the derivative of the 6-point Lagrange interpolant in u "
          "(u = 1/(2a)) and Richardson central differences of the exact anchors T(0), T(±1) (`grid_cdf_ab`). Reference: "
          "Richardson-extrapolated central differences of the smaller tail (h = 1e-3 a and h/2, error O(h⁴)). Error = "
          "max over |z| ≤ 7.5 (1501 points) of |error| / max_z |reference|, the larger of the a and b parts; shapes "
          "(u_L, u_R): " + ", ".join(f"{r.shape}: ({r.u_L:.4f}, {r.u_R:.4f})" for r in
                                      cab.drop_duplicates("shape").itertuples()) + " (0 = base).\n",
          "| method | grid nodes N | " + " | ".join(f"shape {j}" for j in sorted(cab["shape"].unique())) + " |",
          "|---|---|" + "---|" * cab["shape"].nunique()]
    for (lab, N), gdf in cab.groupby(["method", "n_shape"], dropna=False, sort=False):
        v = gdf.groupby("shape").max_rel.max()
        L.append(f"| {lab} | {'-' if np.isnan(N) else int(N)} | " + " | ".join(e(x) for x in v) + " |")
    L += ["",
          "## Files\n",
          "`accuracy.parquet`: design, method, shape, kind, u_L, u_R, max_abs_sd, max_rel, z_at_max, max_rel_beyond "
          "(one row per design and shape). `timing.parquet`: design, method, draw, t_draw, t_T, t_fallback (s), frac_fallback. `cdf_ab.parquet`: method, n_shape, shape, u_L, u_R, param, max_rel, z_at_max."]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
