"""Worked 2-D example for the ray method (figure ray_tangent fig2): exact price regions of a small DC-OPF.

Network: the 5-bus PJM topology (buses 1-5 as indices 0-4) with reactances of lmpsens.dcopf.pjm5bus and three limited lines,
1-4 (80 MW), 1-5 (300 MW) and 4-5 (120 MW)... see LIMIT. Four generators at different buses, costs 14, 10, 30, 35 $/MWh.
The two uncertain loads are at buses 1 and 4 (load = forecast + 50 MW * xi, xi standard Gaussian in 2-D, so xi is already whitened);
these buses have different PTDFs on the limited lines, so the congestion boundaries have different normals and meet at vertices.
Generator capacities are large enough that few generator-limit steps fall in the +-3.2 sd window, and there are no spill or VOLL prices there.
The price is the LP dual (LMP) at bus 2, $/MWh. Only boundaries where the price changes are saved as `edges`.

Regions come from lmpsens.regions.explore (exact polygons). For rays xi = r u from the forecast:
  volume form  int (lam - lam_0)(r^2 - 2) e^(-r^2/2) r dr,
  facet form   sum over crossings of (price jump) r^2 e^(-r^2/2),
which are equal per ray by integration by parts; their mean over directions is dE[lam]/ds at scale s = 1.
Checks: 2000 equal-angle directions, and a central finite difference of E[lam](s) = sum_j lam_j P_s(R_j)
with region masses (lmpsens.regions.region_mass).

Run:  uv run python -m experiments.ray_example
"""

from pathlib import Path

import numpy as np

from lmpsens.dcopf import Network
from lmpsens.regions import explore, overlaps, region_mass

OUT = Path(__file__).resolve().parents[1] / "results" / "ray_example"
SEED_RAYS, N_RAYS, N_DENSE = 20261106, 8, 2000
STD, BOX, R_STOP, PRICE_BUS, H, N_GL = 50.0, 7.0, 7.0, 1, 0.01, 16
N_BUS, UNCERTAIN = 5, (0, 3)
FORECAST = np.array([250.0, 100.0, 150.0, 100.0, 0.0])
LINES, REACT = [(0, 1), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4)], [0.0281, 0.0304, 0.0064, 0.0108, 0.0297, 0.0297]
LIMIT = [np.inf, 80.0, 300.0, np.inf, 120.0, np.inf]
GEN_BUS, GEN_COST, GEN_PMAX = [0, 4, 2, 3], [14.0, 10.0, 30.0, 35.0], [150.0, 400.0, 150.0, 400.0]


def network():
    return Network(n_bus=N_BUS, lines=LINES, reactance=REACT, flow_limit=LIMIT, gen_bus=GEN_BUS,
                   gen_cost=GEN_COST, gen_pmax=GEN_PMAX, voll=1000.0)


def piece_table(regions, lam, u):
    """Intervals of the ray r u (r in [0, R_STOP]) inside each region: (R, 2) lo, hi, and (R,) exit-facet normals (R, 2)."""
    lo, hi, nrm = np.zeros(len(regions)), np.zeros(len(regions)), np.zeros((len(regions), 2))
    for i, r in enumerate(regions):
        t = r.A @ u
        with np.errstate(divide="ignore", invalid="ignore"):
            lim = r.b / t
        a = np.max(np.where(t < 0, lim, 0.0))
        cand = np.where(t > 0, lim, R_STOP)
        j = int(np.argmin(cand))
        b = min(cand[j], R_STOP)
        lo[i], hi[i] = a, (b if b > a else a)
        nrm[i] = r.A[j] if t[j] > 0 and cand[j] < R_STOP else 0.0
    return lo, hi, nrm


def ray_data(regions, lam, a):
    """Crossings (radii, jumps, flux weights, normals) and volume-form Gauss-Legendre nodes of the ray at angle a."""
    u = np.array([np.cos(a), np.sin(a)])
    lo, hi, nrm = piece_table(regions, lam, u)
    keep = np.flatnonzero(hi - lo > 1e-9)
    o = keep[np.argsort(lo[keep], kind="stable")]
    # merge overlapping or touching intervals of equal price (degenerate bases give overlapping regions with equal LMPs)
    pieces = []  # [lo, hi, price, exit normal]
    for i in o:
        if pieces and lo[i] <= pieces[-1][1] + 1e-6 and abs(lam[i] - pieces[-1][2]) < 1e-6:
            if hi[i] > pieces[-1][1]:
                pieces[-1][1], pieces[-1][3] = hi[i], nrm[i]
        else:
            assert not pieces or abs(lo[i] - pieces[-1][1]) < 1e-6, "gap or price overlap"
            pieces.append([lo[i], hi[i], lam[i], nrm[i]])
    assert abs(pieces[0][0]) < 1e-9 and abs(pieces[-1][1] - R_STOP) < 1e-6, "ray not covered"
    price = np.array([q[2] for q in pieces])
    lam0 = price[0]
    r_x, jumps, nv = np.array([q[1] for q in pieces[:-1]]), np.diff(price), np.array([q[3] for q in pieces[:-1]]).reshape(-1, 2)
    nz = jumps != 0
    r_x, jumps, nv = r_x[nz], jumps[nz], nv[nz]
    cuts = np.r_[0.0, r_x, R_STOP]
    seg_price = np.r_[lam0, lam0 + np.cumsum(jumps)]
    xg, wg = np.polynomial.legendre.leggauss(N_GL)
    vol, nodes, node_price = 0.0, [], []
    for c0, c1, pr in zip(cuts[:-1], cuts[1:], seg_price):
        if pr == lam0:
            continue
        ta, tb = np.arcsinh(c0), np.arcsinh(c1)
        t = 0.5 * (tb - ta) * xg + 0.5 * (tb + ta)
        r = np.sinh(t)
        vol += 0.5 * (tb - ta) * np.sum(wg * (pr - lam0) * (r**2 - 2) * np.exp(-0.5 * r**2) * r * np.cosh(t))
        nodes.append(r[:, None] * u), node_price.append(np.full(N_GL, pr))
    weight = jumps * r_x**2 * np.exp(-0.5 * r_x**2)
    return dict(u=u, r_x=r_x, jumps=jumps, nrm=nv, weight=weight, facet=weight.sum(), vol=vol,
                nodes=np.concatenate(nodes) if nodes else np.empty((0, 2)),
                node_price=np.concatenate(node_price) if node_price else np.empty(0))


def expected_price(rm, lam, s):
    """E[lam] at error scale s ($/MWh): sum_j lam_j P(s * N(0, I) in R_j) from the polygon masses."""
    logpdf = lambda x: -0.5 * (x**2).sum(1) - np.log(2 * np.pi)  # noqa: E731
    cov = s**2 * np.eye(2)
    # region_mass whitens by chol(cov), so the density below is N(0, s^2 I) in xi
    logpdf = lambda x: -0.5 * (x**2).sum(1) / s**2 - np.log(2 * np.pi * s**2)  # noqa: E731
    m = np.array([region_mass(logpdf, r.vertices, np.zeros(2), cov) for r in rm.regions])
    # inclusion-exclusion for overlapping equal-price regions (degenerate bases)
    ov = [(sg, region_mass(logpdf, q.vertices, np.zeros(2), cov), q.lmp[PRICE_BUS]) for sg, _, q in overlaps(rm)]
    return float(m @ lam + sum(sg * mq * lq for sg, mq, lq in ov)), float(m.sum() + sum(sg * mq for sg, mq, _ in ov))


def price_edges(regions, lam, eps=1e-4):
    """Polygon edges (m, 2, 2) across which the price changes (probe a point eps outside each edge midpoint)."""
    out = []
    for r, price in zip(regions, lam):
        V = r.vertices[np.argsort(np.arctan2(*(r.vertices - r.vertices.mean(0)).T[::-1]))]
        for a, b in zip(V, np.roll(V, -1, axis=0)):
            t = b - a
            n = np.array([t[1], -t[0]]) / np.linalg.norm(t)
            n = n if n @ (a - V.mean(0)) > 0 else -n  # outward
            q = ((a + b) / 2 + eps * n)[None]
            if np.abs(q).max() >= BOX:
                continue
            inside = [lam[j] for j, o in enumerate(regions) if o is not r and o.contains(q)[0]]
            if inside and all(abs(x - price) > 1e-6 for x in inside):
                out.append((a, b))
    return np.array(out)


def facet_kinds(regions, lam):
    """Counts of price-changing facets reaching the 3.2 sd window, by kind of the basic variable at its bound.

    Each facet is seen from both sides, so only the side with the lower region index is counted."""
    gx = np.linspace(-3.2, 3.2, 41)
    count = {}
    for i, r in enumerate(regions):
        for f in r.facets:
            seg = [j for j in f.neighbors if j > i and abs(lam[j] - lam[i]) > 1e-6]
            if not seg:
                continue
            v = f.vertices
            t = np.linspace(0, 1, 41)[:, None]
            pts = v[0] + t * (v[-1] - v[0]) if len(v) == 2 else v
            if np.abs(pts).max(1).min() > 3.2 and not (np.abs(pts) < 3.2).all(1).any():
                continue
            count[f.label[0]] = count.get(f.label[0], 0) + 1
    return count


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    net = network()
    P = np.zeros((N_BUS, 2))
    P[UNCERTAIN[0], 0], P[UNCERTAIN[1], 1] = STD, STD
    rm = explore(net, FORECAST, P, np.array([[-BOX, -BOX], [BOX, BOX]]), lambda n, o: abs(o) < R_STOP + 1, seed=0)
    ov = overlaps(rm)
    regions = rm.regions
    lam = np.array([r.lmp[PRICE_BUS] for r in regions])
    gx = np.linspace(-3.2, 3.2, 81)
    grid = np.array([[x, y] for x in gx for y in gx])
    near = np.array([r.contains(grid).any() for r in regions])
    print(f"{len(regions)} regions ({near.sum()} reach the 3.2 sd plot window), overlaps {len(ov)}, solves {rm.solves}")

    rng = np.random.default_rng(SEED_RAYS)
    angles = (np.arange(N_RAYS) + rng.uniform()) * 2 * np.pi / N_RAYS
    rays = [ray_data(regions, lam, a) for a in angles]
    dense = [ray_data(regions, lam, a) for a in (np.arange(N_DENSE) + 0.5) * 2 * np.pi / N_DENSE]
    dense_f, dense_v = np.mean([d["facet"] for d in dense]), np.mean([d["vol"] for d in dense])
    e_0, m_0 = expected_price(rm, lam, 1.0)
    # E(s) has a large second derivative here, so Richardson-extrapolate the central differences at H and 2 H (error O(H^4))
    cd = {h: (expected_price(rm, lam, 1 + h)[0] - expected_price(rm, lam, 1 - h)[0]) / (2 * h) for h in (H, 2 * H)}
    fd = (4 * cd[H] - cd[2 * H]) / 3
    vol8, fac8 = np.mean([r["vol"] for r in rays]), np.mean([r["facet"] for r in rays])
    cross = [len(r["r_x"]) for r in rays]
    print(f"8-ray mean: volume {vol8:+.4f}, facet {fac8:+.4f}; {N_DENSE} rays: volume {dense_v:+.4f}, facet {dense_f:+.4f}; "
          f"finite difference {fd:+.4f}")

    edges = price_edges(regions, lam)
    fac = facet_kinds(regions, lam)
    seg_d = [np.linalg.norm(a + np.clip(-a @ (b - a) / ((b - a) @ (b - a)), 0, 1) * (b - a)) for a, b in edges]
    margin = min(seg_d)
    flat = lambda k: np.concatenate([r[k] for r in rays])  # noqa: E731
    cnt = lambda k: np.array([len(r[k]) for r in rays])  # noqa: E731
    vert_n = np.array([len(r.vertices) for r in regions])
    np.savez(OUT / "data.npz", angles=angles, ray_u=np.array([r["u"] for r in rays]), cross_n=cnt("r_x"),
             cross_pts=np.concatenate([r["r_x"][:, None] * r["u"] for r in rays]), cross_nrm=np.concatenate([r["nrm"] for r in rays]),
             cross_weight=flat("weight"), cross_jump=flat("jumps"), node_n=cnt("node_price"), nodes=np.concatenate([r["nodes"] for r in rays]),
             node_price=flat("node_price"), ray_vol=[r["vol"] for r in rays], ray_facet=[r["facet"] for r in rays],
             region_price=lam, region_near=near, region_vert_n=vert_n, region_vertices=np.concatenate([r.vertices for r in regions]),
             edges=edges, exact=dense_f, fd=fd)

    names = [f"bus {i + 1}" for i in range(N_BUS)]
    L = ["# Ray example (2-D, DC-OPF regions)", "",
         "Script: `experiments/ray_example.py`; figure: `figures/ray_tangent.py` (fig2_rays). Units: prices $/MWh, loads MW.", "",
         "## Network", "",
         f"{N_BUS} buses (PJM 5-bus topology), lines {[(a + 1, b + 1) for a, b in LINES]} with reactance {REACT} and limits {LIMIT} MW.", "",
         "| generator | bus | cost ($/MWh) | pmax (MW) |", "|---|---|---|---|"]
    L += [f"| G{i + 1} | {names[b]} | {c:g} | {p:g} |" for i, (b, c, p) in enumerate(zip(GEN_BUS, GEN_COST, GEN_PMAX))]
    L += ["", f"Forecast loads {FORECAST.tolist()} MW; uncertain: buses {UNCERTAIN[0] + 1} and {UNCERTAIN[1] + 1}, load = forecast + {STD:g} MW x xi, xi ~ N(0, I) (whitened). "
          f"VOLL 1000, price at bus {PRICE_BUS + 1} (LP dual). Box +-{BOX:g} sd, rays stop at r = {R_STOP:g}.", "",
          "## Regions", "",
          f"{len(regions)} regions in the box ({near.sum()} reach the 3.2 sd plot window), {len(ov)} overlaps, {rm.solves} OPF solves. "
          f"Prices at bus {PRICE_BUS + 1} in the plot window: {sorted(set(np.round(lam[near], 2).tolist()))}. "
          f"Total mass at s = 1: {m_0:.6f}. {len(edges)} price-changing boundary segments; the forecast is {margin:.2f} sd from the nearest one. "
          f"Price-changing facets in the window by kind (flow = congestion, gen = generator limit): {fac}.", "",
          "## Rays", "", f"Seed {SEED_RAYS}, {N_RAYS} equal-angle rays with random offset; angles (deg) {np.round(np.degrees(angles), 1).tolist()}.", "",
          "| ray | crossings | volume form | facet form |", "|---|---|---|---|"]
    L += [f"| {i} | {c} | {r['vol']:+.4f} | {r['facet']:+.4f} |" for i, (c, r) in enumerate(zip(cross, rays))]
    L += ["", f"Crossings with a price change: {sum(cross)} total, per ray {cross}; {sum(len(r['nodes']) for r in rays)} volume-form nodes ({N_GL} Gauss-Legendre per constant-price segment in arcsinh r).", "",
          "## dE[lam]/ds at s = 1 ($/MWh per unit scale)", "",
          "| estimate | value |", "|---|---|",
          f"| 8-ray mean, volume form | {vol8:+.4f} |", f"| 8-ray mean, facet form | {fac8:+.4f} |",
          f"| {N_DENSE} rays, volume form | {dense_v:+.4f} |", f"| {N_DENSE} rays, facet form | {dense_f:+.4f} |",
          f"| central difference of E[lam](s), h = {H} | {cd[H]:+.4f} |", f"| central difference, h = {2 * H} | {cd[2 * H]:+.4f} |", f"| Richardson of the two (O(h^4)) | {fd:+.4f} |", "",
          f"E[lam] at s = 1: {e_0:.4f} $/MWh (mass {m_0:.6f})."]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
