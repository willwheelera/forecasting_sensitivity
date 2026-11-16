"""Sensitivity of E[LMP_B] to the error model from the region boundaries, PJM 5-bus 2-D and 3-D.

Step 1 of the boundary-flux plan (README). The price regions are polyhedra in error space,
found outward from the forecast (lmpsens.regions.explore: one OPF solve per region, the region
read from the optimal basis). For a mean shift (bias at one bus) and a common change of scale
of all errors (s = sd multiplier, at s = 1), the derivative of E[LMP_B] is a sum over region
boundaries of (price jump) x (probability flux), and each flux is the error density integrated
over the boundary (facet mass) times a geometric factor (lmpsens.regions.facet_fluxes).

Parameters, theta = (bias at each uncertain bus, log s, rho, nu):
  bias_X  MW, mean of the load error at bus X
  log_s   all error sds scaled by s (rho, nu fixed); d/dlog s at s = 1 = d/ds
  rho     equicorrelation of the bus errors (the copula correlation for the t), sds fixed
  nu      Student-t degrees of freedom at fixed sd (t models only)
Error models as in experiments/pjm5_models.py: Gaussian and t4 (Gaussian copula) at each rho,
and the elliptical t4 at rho = 0.

Methods compared:
  flux   boundary flux, bias and scale only; deterministic, solves = regions found
  exact  2-D only: E(theta) = sum_r lam_r P_theta(R_r) and dE/dtheta = sum_r lam_r int_{R_r} p score,
         each by polar quadrature over the region polygon (lmpsens.regions.region_moments);
         all parameters
  rays   3-D only: spherical-radial integration over the known regions. Directions are
         randomised QMC (RAY_REPS scrambles of 2^RAY_LOG2N, se from the scrambles); along each ray
         the price is constant between boundary crossings, so the radial integrals of p and
         p * score are done by quadrature (REF_NODES per stretch). Each ray stops where it could
         add at most REF_TOL to E or a sensitivity (bias per sd) beyond (lmpsens.regions.ray_stop).
         All parameters; no OPF solves
  lr     likelihood ratio from 2^LR_LOG2N OPF solves at samples of the model, needing no regions;
         cached in lr.parquet and reused while the samples, forecast and score steps are unchanged

Regions from degenerate bases with the same LMPs can overlap. Every sum over regions (exact masses,
spherical-radial integrals, facet fluxes) also runs over their intersections with signs
(lmpsens.regions.overlaps, inclusion-exclusion), so each point is counted once.

Writes results/pjm5_flux/:
  regions.parquet        one row per (dim, region): layer, distance from the forecast (sd), LMPs, marginal units, binding lines,
                         vertices (clipped to the box, flattened)
  facets.parquet         one row per (dim, region, facet): normal, offset, layer, label, neighbours
  sensitivities.parquet  one row per (dim, family, rho, param, method): value, se, solves, n
  contributions.parquet  one row per (dim, family, rho, boundary, param): jump x flux
  masses.parquet         2-D: one row per (family, rho, region): exact probability, signed for the
                         intersections of overlapping regions (region < 0), and lmp_B
  lr.parquet             likelihood-ratio results per (dim, family, rho, quantity), with the cache key
  summary.md

Run:  uv run python experiments/pjm5_flux.py
"""

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import qmc

from experiments import pjm5_models as pm
from experiments.pjm5_models import (FORECAST, GEN_NAMES, LINE_NAMES, NU, PRICE_BUS, RHOS, STD_FRAC,
                                     UNCERTAIN, describe)
from lmpsens.dcopf import PJM5_BUSES
from lmpsens.distributions import GaussianCopulaT, MvGaussian, MvStudentT, numerical_score
from lmpsens.estimators import score_function
from lmpsens.regions import (RegionMap, explore, facet_fluxes, facet_mass, overlaps, ray_integrals, ray_stop,
                             region_moments)

OUT = pm.results_dir("pjm5_flux")
SEED = 20261030
DIMS = (2, 3)
BOX_SD = 200.0  # regions are clipped to +-BOX_SD sds of each error
# cross a facet when the unit-variance t4 density of n.xi at its hyperplane, times max(1, distance),
# exceeds this; the t4 projection is the heaviest of the models (elliptical: exact; copula and
# Gaussian: lighter), and the widest projected sd over RHOS is used
CROSS_TOL = 1e-10
LR_LOG2N = 16  # OPF solves per model for the likelihood ratio
RAY_REPS, RAY_LOG2N = 16, 11  # 3-D spherical-radial reference: scrambles x directions
PRICE_SPAN = 2000.0  # $/MWh: LMPs lie in [-spill cost, VOLL] = [-1000, 1000], so this bounds any price jump
REF_TOL, REF_NODES = 1e-6, 16  # 3-D reference: truncation ($/MWh) and radial nodes; both change one
#                                scramble by < 1e-7, against standard errors ~1e-4

lines = []


def report(s=""):
    print(s)
    lines.append(s)


def setup(dim):
    """(P (5, dim), std (dim,), bus names): loads f + P xi for the dim-D model."""
    buses = UNCERTAIN[dim]
    P = np.zeros((5, dim))
    P[list(buses), np.arange(dim)] = 1.0
    return P, STD_FRAC * FORECAST[list(buses)], [PJM5_BUSES[b] for b in buses]


def models(dim, std):
    """[(family, rho, build, theta0, param names, score/FD steps)], theta = (bias..., log_s, rho[, nu])."""
    names = [f"bias_{PJM5_BUSES[b]}" for b in UNCERTAIN[dim]] + ["log_s", "rho"]

    def cov(th):
        s, rho = np.exp(th[dim]), th[dim + 1]
        return s**2 * np.outer(std, std) * ((1 - rho) * np.eye(dim) + rho)

    families = {"Gaussian": (lambda th: MvGaussian(th[:dim], cov(th)), False),
                f"t{NU:g}": (lambda th: GaussianCopulaT(th[:dim], cov(th), th[dim + 2]), True),
                f"t{NU:g} elliptical": (lambda th: MvStudentT(th[:dim], cov(th), th[dim + 2]), True)}
    out = []
    for fam, (build, has_nu) in families.items():
        for rho in (0.0,) if "elliptical" in fam else RHOS:
            th0 = np.r_[np.zeros(dim), 0.0, rho, [NU] if has_nu else []]
            steps = np.r_[1e-3 * std, 1e-4, 1e-4, [1e-3] if has_nu else []]
            out.append((fam, rho, build, th0, names + (["nu"] if has_nu else []), steps))
    return out


def tangents(dim, std, th):
    """Parameter tangents (d mu, d cov, d nu) at th for models(), one per name, in order:
    bias_X moves mu by e_X; log_s scales cov by s^2 (d cov = 2 cov); rho moves the equicorrelation
    (d cov = s^2 std std^T (1 1^T - I)); nu moves nu at fixed cov."""
    s2, rho = np.exp(2 * th[dim]), th[dim + 1]
    cov = s2 * np.outer(std, std) * ((1 - rho) * np.eye(dim) + rho)
    zero, none = np.zeros(dim), np.zeros((dim, dim))
    out = [(np.eye(dim)[j], none, 0.0) for j in range(dim)]
    out += [(zero, 2 * cov, 0.0), (zero, s2 * np.outer(std, std) * (np.ones((dim, dim)) - np.eye(dim)), 0.0)]
    return out + [(zero, none, 1.0)] * (len(th) - dim - 2)


def cross_rule(std, dim):
    covs = [np.outer(std, std) * ((1 - r) * np.eye(dim) + r) for r in RHOS]
    c = np.sqrt((NU - 2) / NU)  # t4 scale for unit variance

    def cross(n, offset):
        sd = max(np.sqrt(n @ C @ n) for C in covs)
        t = abs(offset) / sd
        return stats.t.pdf(t / c, NU) / c * max(1.0, t) > CROSS_TOL
    return cross


def lr_key(x, P, steps):
    """Cache key of a likelihood-ratio run: its samples, forecast, load map and score steps."""
    h = hashlib.sha1()
    for a in (x, FORECAST, P, steps):
        h.update(np.ascontiguousarray(a, dtype=float).tobytes())
    return h.hexdigest()[:16]


def quantity(label, buses):
    kind, i, bound = label
    if kind == "gen":
        return f"{GEN_NAMES[i]} {'at 0' if bound == 'lower' else 'at max'}"
    if kind == "flow":
        return f"line {LINE_NAMES[i]} at {'-' if bound == 'lower' else '+'}limit"
    if kind == "shed":
        return f"{'shedding starts' if bound == 'lower' else 'all load shed'} at {PJM5_BUSES[i]}"
    return f"{kind} {bound} at {PJM5_BUSES[i]}"


def event_label(sides):
    """(inner region, label) from {region: (offset <= 0, facet label)} of the facets on one boundary.

    The label names what changes when crossing outward: the inner facet's variable reaching its bound, except
    that when the outer facet is 'shedding starts' (the same hyperplane seen from the shedding region) it is
    that, since crossing outward is where shedding starts."""
    inner = min(sides, key=lambda r: sides[r][0])
    outer = [v[1] for r, v in sides.items() if r != inner]
    if outer and (outer[0][0], outer[0][-1]) == ("shed", "lower") or (
            outer and isinstance(outer[0], str) and outer[0].startswith("shedding starts")):
        return inner, outer[0]
    return inner, sides[inner][1]


def boundaries(rm):
    """Group crossed facets by the pair of regions they separate.

    Returns {key: dict(regions, layer, label, members [(region, facet)])}; a facet split among
    several neighbours gets its own key (region, -1).
    """
    out = {}
    for ri, r in enumerate(rm.regions):
        for fi, fa in enumerate(r.facets):
            if not fa.crossed:
                continue
            if len(fa.neighbors) == 1:
                s = fa.neighbors[0]
                key = (min(ri, s), max(ri, s))
                layer = max(r.layer, rm.regions[s].layer, 1)
            else:
                key, layer = (ri, -1), r.layer + 1
            b = out.setdefault(key, dict(regions=key, layer=layer, label=None, members=[], inner=None, sides={}))
            b["members"].append((ri, fi))
            # inner = the side the forecast (origin) is on: the facet's offset is positive seen from that region
            # (BFS layer is not reliable: a region one layer out can lie beyond its neighbour)
            b["sides"][ri] = (fa.offset <= 0, fa.label)
    for b in out.values():
        b["inner"], b["label"] = event_label(b["sides"])
    return out


TABLE_HEAD = "## Boundary terms in the arrow figure (2-D, rho 0)"
EVENT = {"line A-B at +limit": "A–B congests", "shedding starts at B": "shedding at B"}


def boundary_table(con):
    """Markdown lines of the per-boundary terms of dE[LMP_B]/dtheta, 2-D at rho 0, Gaussian and t4 copula.

    Same boundaries and grouping as the notes' figure of boundary terms (figures/pjm5_flux.py): those with a
    term of at least 2% of the largest, then the rest summed into "all other boundaries"; the overlap
    corrections are in the total only. Built from contributions.parquet alone, so it needs no OPF solves.
    """
    fams = ("Gaussian", f"t{NU:g}")
    params = (("bias_B", "bias at B ($/MWh/MW)"), ("bias_D", "bias at D ($/MWh/MW)"), ("log_s", "spread s ($/MWh)"))
    d = con[(con.dim == 2) & (con.rho == 0) & con.family.isin(fams)]
    w = d.pivot_table(index=["boundary", "layer", "label", "lmp_from", "lmp_to"], columns=["param", "family"],
                      values="value", aggfunc="sum").fillna(0.0)
    big = (w.abs() >= 0.02 * w.abs().max()).any(axis=1) & (w.index.get_level_values("boundary") != "overlaps")
    shown, rest = w[big].sort_index(level=["layer", "lmp_from"]), w[~big].sum()
    out = [TABLE_HEAD, "",
           "Each row is a boundary between two regions, named by the event at it, with the LMP at B inside (inner, "
           "toward the forecast) and outside it. Entries are its contribution to dE[LMP_B]/dtheta for each model, "
           "in the units of the column header. 'all other boundaries' sums those with every term below 2% of the "
           "largest; the total includes the overlap corrections.", "",
           "| layer | boundary | LMP_B inner → outer ($/MWh) | " + " | ".join(
               f"{lab}: {f}" for _, lab in params for f in fams) + " |",
           "|---|---|---|" + "---|" * (len(params) * len(fams))]
    cell = lambda v: " | ".join(f"{v[p, f]:+.4f}" for p, _ in params for f in fams)  # noqa: E731
    for (_, layer, lab, a, b), v in shown.iterrows():
        out.append(f"| {layer} | {EVENT.get(lab, lab)} | {a:.2f} → {b:.2f} | {cell(v)} |")
    out.append(f"| | all other boundaries | | {cell(rest)} |")
    out.append(f"| | total | | {cell(w.sum())} |")
    return out


def layer_section(con):
    """Markdown lines of the per-layer boundary tables (from contributions.parquet alone)."""
    out = []
    out.append("## Which boundaries carry the sensitivity\n")
    out.append("Each boundary's term is (price jump) x (flux). Layer = how many regions out from the forecast "
           "region (its own facets are layer 1). Boundaries whose terms are all below 1% of the largest "
           "are omitted.\n")
    for dim in DIMS:
        for fam, rho in ((f"Gaussian", 0.0), (f"t{NU:g}", 0.0), ("Gaussian", 0.9)):
            d = con[(con.dim == dim) & (con.family == fam) & (con.rho == rho)]
            w = d.pivot_table(index=["boundary", "layer", "label", "lmp_from", "lmp_to"], columns="param",
                              values="value", sort=False).reset_index()
            pcols = [c for c in w.columns if c.startswith("bias") or c == "log_s"]
            big = (w[pcols].abs() > 0.01 * w[pcols].abs().max()).any(axis=1)
            w = w[big].sort_values("layer")
            out.append(f"### {dim}-D, {fam}, rho {rho:g}\n")
            out.append("| layer | boundary (from the inner region) | LMP_B from → to | " + " | ".join(pcols) + " |")
            out.append("|---|---|---|" + "---|" * len(pcols))
            for r_ in w.itertuples():
                vals = " | ".join(f"{getattr(r_, c):+.4f}" for c in pcols)
                out.append(f"| {r_.layer} | {r_.label} | {r_.lmp_from:.2f} → {r_.lmp_to:.2f} | {vals} |")
            cum = d.groupby(["param", "layer"]).value.sum().groupby(level=0).cumsum().unstack(0)[pcols]
            out.append("\nCumulative over layers: " + "; ".join(
                f"≤ {L}: " + ", ".join(f"{c} {cum.loc[L, c]:+.4f}" for c in pcols) for L in cum.index[:4]) + "\n")

    return out


def fix_inner(con):
    """Re-orient lmp_from/lmp_to and label of saved contributions so 'from' is the side toward the forecast
    (smaller layer, ties broken by the sign of the facet offset), from facets.parquet and regions.parquet only."""
    fac = pd.read_parquet(OUT / "facets.parquet")
    reg = pd.read_parquet(OUT / "regions.parquet").set_index(["dim", "region"])
    sides = {}  # (dim, key) -> {region: (offset <= 0, label)}
    for f in fac.itertuples():
        if not f.crossed or len(f.neighbors) != 1:
            continue
        a, b = f.region, int(f.neighbors[0])
        sides.setdefault((f.dim, str((min(a, b), max(a, b)))), {})[a] = (f.offset <= 0, f.label)
    con = con.copy()
    for (dim, key), sd in sides.items():
        a, lab = event_label(sd)
        b = next((r for r in sd if r != a), None)
        if b is None:  # one side was not crossed; take the neighbour from the key
            b = next(r for r in eval(key) if r != a)
        m = (con.dim == dim) & (con.boundary == key)
        con.loc[m, ["lmp_from", "lmp_to", "label"]] = [reg.lmp_B[dim, a], reg.lmp_B[dim, b], lab]
    return con


def patch_summary():
    """Insert or replace the boundary table in the existing summary.md, from contributions.parquet only
    (no OPF solves): `python -m experiments.pjm5_flux --table`. The rest of the file is left unchanged."""
    path = OUT / "summary.md"
    text = path.read_text()
    con = fix_inner(pd.read_parquet(OUT / "contributions.parquet"))
    con.to_parquet(OUT / "contributions.parquet")
    sec = "## Which boundaries carry the sensitivity"
    i, j = text.index(sec), text.index(TABLE_HEAD) if TABLE_HEAD in text else text.index(f"Seed {SEED}.")
    text = text[:i].rstrip("\n") + "\n\n" + "\n".join(layer_section(con)) + "\n" + text[j:]
    block = "\n".join(boundary_table(con)) + "\n\n"
    if TABLE_HEAD in text:
        i = text.index(TABLE_HEAD)
        j = text.find("\n## ", i + 1)
        j = j + 1 if j >= 0 else text.index(f"Seed {SEED}.")
        text = text[:i] + block + text[j:]
    else:
        i = text.index(f"Seed {SEED}.")
        text = text[:i] + block + text[i:]
    path.write_text(text)


def region_distance(r, std):
    """Distance in sd from the forecast (xi = 0) to region r: min |y| over {y: A (std * y) <= b}, independent
    errors with sd std (k,). This is the Mahalanobis distance of the region's nearest point under the Gaussian."""
    if r.contains(np.zeros(len(std)))[0]:
        return 0.0
    import scipy.optimize
    A = r.A * std
    res = scipy.optimize.minimize(lambda y: y @ y, r.vertices.mean(0) / std, jac=lambda y: 2 * y, method="SLSQP",
                                  constraints=[{"type": "ineq", "fun": lambda y: r.b - A @ y, "jac": lambda y: -A}])
    return float(np.sqrt(res.fun))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    net = pm.network()
    rng = np.random.default_rng(SEED)
    reg_rows, fac_rows, sens_rows, con_rows, mass_rows, info = [], [], [], [], [], {}
    cache = pd.read_parquet(OUT / "lr.parquet") if (OUT / "lr.parquet").exists() else pd.DataFrame(columns=["key"])
    lr_rows, lr_solved = [], 0

    for dim in DIMS:
        P, std, buses = setup(dim)
        box = np.array([-BOX_SD * std, BOX_SD * std])
        rm = explore(net, FORECAST, P, box, cross_rule(std, dim), seed=SEED)
        lam = np.array([r.lmp[PRICE_BUS] for r in rm.regions])
        bnd = boundaries(rm)
        # regions then their signed intersections: sums over `ext` with `sign` count each point once
        ov = overlaps(rm)
        n_reg = len(rm.regions)
        ext = RegionMap(rm.regions + [q for *_, q in ov], rm.box, rm.solves)
        sign = np.r_[np.ones(n_reg), [s_ for s_, *_ in ov]]
        lam_ext = np.r_[lam, [q.lmp[PRICE_BUS] for *_, q in ov]]
        info[dim] = dict(rm=rm, bnd=bnd, lam=lam, ov=ov)
        for ri, r in enumerate(rm.regions):
            m, b = describe(net, FORECAST + P @ r.vertices.mean(0))
            reg_rows.append(dict(dim=dim, region=ri, layer=r.layer, marginal=m, binding=b,
                                 dist_sd=region_distance(r, std), vertices=r.vertices.ravel().tolist(),
                                 **{f"lmp_{x}": r.lmp[j] for j, x in enumerate(PJM5_BUSES)}))
            for fi, fa in enumerate(r.facets):
                fac_rows.append(dict(dim=dim, region=ri, facet=fi, crossed=fa.crossed, label=quantity(fa.label, buses),
                                     offset=fa.offset, neighbors=list(fa.neighbors),
                                     **{f"n_{x}": fa.normal[j] for j, x in enumerate(buses)},
                                     vertices=fa.vertices.ravel().tolist()))

        for fam, rho, build, th0, names, steps in models(dim, std):
            d0, tan = build(th0), tangents(dim, std, th0)
            mu0, cov0 = np.zeros(dim), d0.cov
            tag = dict(dim=dim, family=fam, rho=rho)

            # ---- boundary flux: bias and log_s
            fl = facet_fluxes(ext, d0.logpdf, mu0, cov0)
            term = {(t["region"], t["facet"]): -sign[t["region"]] * lam_ext[t["region"]] * np.r_[t["mu"], t["log_scale"]]
                    for t in fl}
            flux = sum(term.values())
            # unexplored facets: |jump| <= PRICE_SPAN, so each adds at most PRICE_SPAN |flux|
            trunc = np.zeros(dim + 1)
            for r in rm.regions:
                for fa in r.facets:
                    if not fa.crossed:
                        S = facet_mass(d0.logpdf, fa.vertices, fa.normal, fa.offset, mu0, cov0)
                        trunc += PRICE_SPAN * S * np.abs(np.r_[fa.normal, fa.offset])
            for j, p in enumerate(names[:dim + 1]):
                sens_rows.append(dict(**tag, param=p, method="flux", value=flux[j], se=0.0, bound=trunc[j],
                                      solves=rm.solves, n=0))
            for key, b in bnd.items():
                v = sum(term[m] for m in b["members"])
                for j, p in enumerate(names[:dim + 1]):
                    con_rows.append(dict(**tag, boundary=str(key), layer=b["layer"],
                                         label=quantity(b["label"], buses),
                                         lmp_from=lam[b["inner"]],
                                         lmp_to=np.nan if key[1] < 0 else lam[key[1] if key[0] == b["inner"] else key[0]],
                                         param=p, value=v[j]))
            if ov:  # inclusion-exclusion terms, together
                v = sum(t_ for (ri, _), t_ in term.items() if ri >= n_reg)
                for j, p in enumerate(names[:dim + 1]):
                    con_rows.append(dict(**tag, boundary="overlaps", layer=max(q.layer for *_, q in ov),
                                         label="overlapping regions (inclusion-exclusion)", lmp_from=np.nan,
                                         lmp_to=np.nan, param=p, value=v[j]))

            # ---- exact (2-D) or spherical-radial reference (3-D)
            if dim == 2:
                # signed (mass, d mass / dtheta) of the regions and their intersections
                M = sign[:, None] * np.array([region_moments(d0, tan, r.vertices, mu0, cov0) for r in ext.regions])
                m0 = M[:, 0]
                mass_rows += [dict(**tag, region=ri if ri < n_reg else n_reg - 1 - ri, prob=p_, lmp_B=l_)
                              for ri, (p_, l_) in enumerate(zip(m0, lam_ext))]
                info[dim, fam, rho] = dict(E=m0 @ lam_ext, missing=1 - m0.sum())
                for p, g in zip(names, lam_ext @ M[:, 1:]):
                    sens_rows.append(dict(**tag, param=p, method="exact", value=g, se=0.0, bound=np.nan,
                                          solves=rm.solves, n=0))
            else:
                reps = []
                for _ in range(RAY_REPS):
                    z = stats.norm.ppf(qmc.Sobol(dim, scramble=True, seed=rng).random_base2(RAY_LOG2N))
                    u = z / np.linalg.norm(z, axis=1, keepdims=True)
                    r_stop = ray_stop(d0, tan, u, REF_TOL, PRICE_SPAN, np.r_[std, np.ones(len(th0) - dim)])
                    reps.append(ray_integrals(ext, sign * (lam_ext - lam[0]), d0, tan, u, REF_NODES, r_stop).mean(0))
                reps = np.array(reps)
                m_, se_ = reps.mean(0), reps.std(0, ddof=1) / np.sqrt(RAY_REPS)
                info[dim, fam, rho] = dict(E=lam[0] + m_[0], E_se=se_[0])
                for j, p in enumerate(names):
                    sens_rows.append(dict(**tag, param=p, method="rays", value=m_[1 + j], se=se_[1 + j], bound=np.nan,
                                          solves=rm.solves, n=RAY_REPS * 2**RAY_LOG2N))

            # ---- likelihood ratio from OPF solves (cached: the samples are drawn either way, so the
            # random stream, and hence everything after, is the same whether or not it is reused)
            n_lr = 2**LR_LOG2N
            x = d0.sample(n_lr, rng)
            key = lr_key(x, P, steps)
            hit = cache[cache.key == key]
            if len(hit) != 1 + len(names):
                lam_lr = np.array([net.solve(FORECAST + P @ xi).lmp[PRICE_BUS] for xi in x])
                g, se = score_function(lam_lr, numerical_score(build, th0, x, steps))
                hit = pd.DataFrame(dict(**tag, quantity=["E"] + names, value=np.r_[lam_lr.mean(), g[:, 0]],
                                        se=np.r_[lam_lr.std(ddof=1) / np.sqrt(n_lr), se[:, 0]], n=n_lr, key=key))
                lr_solved += n_lr
            lr_rows.append(hit)
            h_ = hit.set_index("quantity")
            info[dim, fam, rho]["E_lr"] = (h_.value["E"], h_.se["E"])
            for p in names:
                sens_rows.append(dict(**tag, param=p, method="lr", value=h_.value[p], se=h_.se[p], bound=np.nan,
                                      solves=n_lr, n=n_lr))
            print(f"done {dim}-D {fam} rho {rho}")

    pd.DataFrame(reg_rows).to_parquet(OUT / "regions.parquet", index=False)
    pd.DataFrame(fac_rows).to_parquet(OUT / "facets.parquet", index=False)
    sens = pd.DataFrame(sens_rows)
    sens.to_parquet(OUT / "sensitivities.parquet", index=False)
    con = pd.DataFrame(con_rows)
    con.to_parquet(OUT / "contributions.parquet", index=False)
    pd.DataFrame(mass_rows).to_parquet(OUT / "masses.parquet", index=False)
    pd.concat(lr_rows, ignore_index=True).to_parquet(OUT / "lr.parquet", index=False)

    # ---- summary
    report("# PJM 5-bus: sensitivity of E[LMP_B] from the region boundaries (2-D, 3-D)\n")
    report(f"Forecast {'/'.join(f'{x:g}' for x in FORECAST[1:4])} MW at B/C/D; error sd {STD_FRAC:.0%} of bus load. "
           "Parameters: bias_X = mean error at bus X (MW); log_s = log of a common sd multiplier s "
           "(d/dlog s = d/ds at s = 1); rho = equicorrelation (sds fixed); nu = t degrees of freedom "
           "(sds fixed). Units: $/MWh per MW (bias), per unit log s, per unit rho, per unit nu.\n")
    report(f"Likelihood ratio: {lr_solved} OPF solves this run (0: all reused from lr.parquet).\n")
    report("## Regions found from the forecast outward\n")
    report("| model | regions | OPF solves | regions by layer (0 = forecast region) | boundaries crossed | facets not crossed |")
    report("|---|---|---|---|---|---|")
    for dim in DIMS:
        rm = info[dim]["rm"]
        nc = sum(not fa.crossed for r in rm.regions for fa in r.facets)
        report(f"| {dim}-D | {len(rm.regions)} | {rm.solves} | {np.bincount([r.layer for r in rm.regions]).tolist()} | "
               f"{len(info[dim]['bnd'])} | {nc} |")
    for dim in DIMS:
        ov = info[dim]["ov"]
        report(f"\n{dim}-D: {len(ov)} intersections of overlapping regions with equal LMPs (degenerate bases), "
               f"added with signs: " + (", ".join(f"{idx} ({s_:+d})" for s_, idx, _ in ov) or "none") + ".")
    report("\nDistance of each region from the forecast, in sd: the smallest |xi / sd| over the region (the "
           "Mahalanobis distance of its nearest point under independent errors). Regions within 4 sd:\n")
    report("| model | distance (sd) | LMP_B ($/MWh) | marginal units | binding lines |")
    report("|---|---|---|---|---|")
    for row in sorted((r_ for r_ in reg_rows if r_["dist_sd"] <= 4.0), key=lambda r_: (r_["dim"], r_["dist_sd"])):
        report(f"| {row['dim']}-D | {row['dist_sd']:.2f} | {row['lmp_B']:.2f} | {row['marginal']} | {row['binding']} |")
    report(f"\nRegions clipped to +-{BOX_SD:g} sd per error. A facet is crossed when the unit-variance t{NU:g} "
           f"density of the projected error at its hyperplane (times max(1, distance in sd)) exceeds {CROSS_TOL:g}.\n")

    report("## Expected LMP at B\n")
    report("2-D: exact (polar quadrature over each region; 'missing' = 1 - total probability, the mass outside the "
           f"box or beyond uncrossed facets). 3-D: spherical-radial integration over the regions. "
           f"Both against the mean of the 2^{LR_LOG2N} OPF solves used for the likelihood ratio.\n")
    report("| model | family | rho | E[LMP_B] regions | E[LMP_B] OPF samples | missing mass |")
    report("|---|---|---|---|---|---|")
    for dim in DIMS:
        for fam, rho, *_ in models(dim, setup(dim)[1]):
            i = info[dim, fam, rho]
            e = f"{i['E']:.4f}" if dim == 2 else f"{i['E']:.4f} ± {i['E_se']:.4f}"
            report(f"| {dim}-D | {fam} | {rho:g} | {e} | {i['E_lr'][0]:.3f} ± {i['E_lr'][1]:.3f} | "
                   f"{i.get('missing', np.nan):.1e} |")

    report("\n## Sensitivities\n")
    report("flux: boundary flux (bias, log_s), deterministic; in brackets, a bound on what uncrossed facets could add. "
           "exact: 2-D integrals of p and p * score over each region polygon. rays: 3-D spherical-radial "
           f"integration over the known regions ({RAY_REPS} x 2^{RAY_LOG2N} directions, {REF_NODES} radial nodes "
           f"per stretch, each ray truncated where it could add at most {REF_TOL:g}). "
           f"lr: 2^{LR_LOG2N} OPF solves, likelihood ratio. ± is one standard error.\n")
    for dim in DIMS:
        refs = ["exact"] if dim == 2 else ["rays"]
        report(f"### {dim}-D\n")
        dev_head = "(flux - exact) / |exact|" if dim == 2 else "(flux - rays) / se"
        report(f"| family | rho | param | flux | {' | '.join(refs)} | lr | {dev_head} |")
        report("|---|---|---|---|" + "---|" * len(refs) + "---|")
        for (fam, rho), d in sens[sens.dim == dim].groupby(["family", "rho"], sort=False):
            for p, dp in d.groupby("param", sort=False):
                m = dp.set_index("method")
                fx = (f"{m.value['flux']:+.5f} [{m.bound['flux']:.0e}]" if "flux" in m.index else "-")
                rs = " | ".join("-" if r not in m.index else f"{m.value[r]:+.5f}" + ("" if r == "exact" else f" ± {m.se[r]:.5f}")
                                for r in refs)
                lr = m.loc["lr"]
                if "flux" in m.index:
                    rf = m.loc[refs[-1]]
                    dev = (m.value["flux"] - rf.value) / (abs(rf.value) if dim == 2 else rf.se)
                    dev = f"{dev:.1e}" if dim == 2 else f"{dev:+.1f}"
                else:
                    dev = "-"
                report(f"| {fam} | {rho:g} | {p} | {fx} | {rs} | {lr.value:+.4f} ± {lr.se:.4f} | {dev} |")
        report()

    report("## Equal budgets\n")
    report(f"The flux method uses one OPF solve per region found. 'lr se at that budget' scales the "
           f"likelihood-ratio se from 2^{LR_LOG2N} solves to that many; 'solves for 1%' is the number of OPF "
           "solves the likelihood ratio needs for a standard error of 1% of the reference value.\n")
    report("| model | family | rho | param | flux solves | lr se at that budget | solves for 1% |")
    report("|---|---|---|---|---|---|---|")
    for dim in DIMS:
        ref = "exact" if dim == 2 else "rays"
        d = sens[(sens.dim == dim) & sens.param.isin(["bias_B", "log_s"])]
        for (fam, rho, p), dp in d.groupby(["family", "rho", "param"], sort=False):
            m = dp.set_index("method")
            nf, lr = m.solves["flux"], m.loc["lr"]
            report(f"| {dim}-D | {fam} | {rho:g} | {p} | {nf} | {lr.se * np.sqrt(lr.n / nf):.3f} | "
                   f"{lr.n * (lr.se / (0.01 * abs(m.value[ref]))) ** 2:,.0f} |")

    for line in layer_section(con):
        report(line)
    for line in boundary_table(con):
        report(line)
    report()
    report(f"Seed {SEED}.")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    import sys

    patch_summary() if "--table" in sys.argv else main()
