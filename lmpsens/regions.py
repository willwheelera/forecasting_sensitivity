"""Price regions in error space, found outward from the forecast, and integrals over them.

With linear costs the LMP is constant on polyhedra in load space (one per optimal basis,
`Network.region`). Here loads are l = f + P xi for an error xi in R^k, so each region is
{xi : A xi <= b}. `explore` finds them breadth-first from the region containing xi = 0:
for each facet it steps just across at a few points and solves only where the point is not
already in a known region.

The expected price is E = sum_r lam_r P(xi in R_r). Its derivative in a parameter theta is
(divergence theorem, notes Eq. flux)

    dE/dtheta = sum_r lam_r d/dtheta P(R_r) = - sum_r lam_r sum_{facets f of R_r} int_f p v.n dS

for any velocity field v that transports p_theta. For a mean shift v = e_i, and for a common
scale (xi = mu + s Z, theta = log s) v = xi - mu, so each facet needs only its mass
S_f = int_f p dS: the flux is n_i S_f or d_f S_f, with d_f = n.(x - mu) on the facet.

Integrals over polygons use polar quadrature in whitened coordinates (error ~1e-10 for
smooth densities; deterministic quadrature, not closed form); facets are integrated in their own hyperplane, whitened by the density's
restriction to it.
"""

import time
from dataclasses import dataclass, field
from itertools import combinations

import numpy as np
import scipy.optimize
import scipy.spatial

_GL = {}


def _gauss_legendre(n):
    if n not in _GL:
        _GL[n] = np.polynomial.legendre.leggauss(n)
    return _GL[n]


# ------------------------------------------------------------------ polytopes


def chebyshev_center(A, b):
    """Centre (k,) and radius of the largest ball in {x : A x <= b}; radius <= 0 if empty or flat."""
    norm = np.linalg.norm(A, axis=1)
    k = A.shape[1]
    res = scipy.optimize.linprog(np.r_[np.zeros(k), -1.0], A_ub=np.column_stack([A, norm]), b_ub=b,
                  bounds=[(None, None)] * k + [(0, None)], method="highs")
    if res.status != 0:
        return None, 0.0
    return res.x[:k], res.x[k]


def polytope_vertices(A, b, interior):
    """Vertices (V, k) of the bounded polytope {x : A x <= b}, duplicates removed."""
    hs = scipy.spatial.HalfspaceIntersection(np.column_stack([A, -b]), interior)
    v = hs.intersections
    scale = max(1.0, np.abs(v).max())
    _, keep = np.unique(np.round(v / scale, 9), axis=0, return_index=True)
    return v[np.sort(keep)]


def face_vertices(A_i, b_i, vertices, tol=1e-7):
    """Vertices on the hyperplane A_i x = b_i, or None if they do not span a facet ((k-1)-dim)."""
    scale = max(1.0, np.abs(vertices).max())
    on = vertices[np.abs(vertices @ A_i - b_i) < tol * scale]
    k = vertices.shape[1]
    if len(on) < k:
        return None
    if np.linalg.matrix_rank(on[1:] - on[0], tol=1e-6 * scale) < k - 1:
        return None
    return on


# ------------------------------------------------------------------ quadrature


def interval_integral(f, a, b, n=64):
    """int_a^b f(w) dw for f concentrated near w = 0, via w = sinh(t) on each side of 0; f maps
    (n,) to (n,) or (n, m) (then (m,) integrals)."""
    total = 0.0
    for lo, hi in ((a, min(b, 0.0)), (max(a, 0.0), b)):
        if hi <= lo:
            continue
        x, wt = _gauss_legendre(n)
        t0, t1 = np.arcsinh(lo), np.arcsinh(hi)
        t = 0.5 * (t1 - t0) * x + 0.5 * (t1 + t0)
        total += 0.5 * (t1 - t0) * np.tensordot(wt * np.cosh(t), f(np.sinh(t)), axes=1)
    return total


def polygon_integral(f, vertices, n_ang=24, n_rad=48, n_split=16):
    """int over the convex polygon with `vertices` (V, 2) of f(w) (m, 2) -> (m,) or (m, Q), for f
    concentrated near w = 0 at unit scale (e.g. a whitened density). Returns a float or (Q,).

    Polar quadrature about 0: Gauss-Legendre in angle on pieces split at every vertex angle
    (and n_split uniform angles), and in w = asinh(r) along each ray, between the ray's
    entry and exit radii.
    """
    hull = scipy.spatial.ConvexHull(vertices)
    a, o = hull.equations[:, :2], hull.equations[:, 2]  # a.w + o <= 0
    cuts = np.unique(np.r_[np.mod(np.arctan2(vertices[:, 1], vertices[:, 0]), 2 * np.pi),
                           np.linspace(0, 2 * np.pi, n_split, endpoint=False)])
    cuts = np.r_[cuts, cuts[0] + 2 * np.pi]
    xg, wg = _gauss_legendre(n_ang)
    lo, hi = cuts[:-1], cuts[1:]
    th = (0.5 * (hi - lo)[:, None] * xg + 0.5 * (hi + lo)[:, None]).ravel()
    wth = (0.5 * (hi - lo)[:, None] * wg).ravel()
    u = np.column_stack([np.cos(th), np.sin(th)])
    # ray w = r u inside a.w + o <= 0  <=>  r (a.u) <= -o
    au = u @ a.T  # (n_theta, faces)
    with np.errstate(divide="ignore", invalid="ignore"):
        lim = -o / au
    r1 = np.max(np.where(au < 0, lim, 0.0), axis=1).clip(min=0.0)
    r2 = np.min(np.where(au > 0, lim, np.inf), axis=1)
    r2 = np.where(((au == 0) & (o > 0)).any(1), 0.0, r2)
    ok = r2 > r1
    xr, wr = _gauss_legendre(n_rad)
    t1, t2 = np.arcsinh(r1[ok]), np.arcsinh(r2[ok])
    t = 0.5 * (t2 - t1)[:, None] * xr + 0.5 * (t2 + t1)[:, None]
    r = np.sinh(t)
    w = (r[:, :, None] * u[ok][:, None, :]).reshape(-1, 2)
    fw = f(w)
    q = fw.shape[1:]
    vals = fw.reshape(r.shape + q) * (r * np.cosh(t)).reshape(r.shape + (1,) * len(q))
    out = np.einsum("i,ij,ij...->...", wth[ok], 0.5 * (t2 - t1)[:, None] * wr, vals)
    return float(out) if not q else out


def region_mass(logpdf, vertices, mu, cov, **kw):
    """P(xi in polygon) for a 2-D density, `vertices` (V, 2) in xi, whitened by chol(cov) about mu."""
    L = np.linalg.cholesky(cov)
    w_vert = np.linalg.solve(L, (vertices - mu).T).T
    det = np.prod(np.diag(L))
    return polygon_integral(lambda w: np.exp(logpdf(mu + w @ L.T)) * det, w_vert, **kw)


def region_moments(dist, tangents, vertices, mu, cov, **kw):
    """(1 + P,): P(xi in polygon) and its derivatives along `tangents`, int p [1, score] over a
    2-D polygon `vertices` (V, 2), with the closed-form scores of `dist`
    (lmpsens.distributions), whitened by chol(cov) about mu as in region_mass."""
    L = np.linalg.cholesky(cov)
    w_vert = np.linalg.solve(L, (vertices - mu).T).T
    det = np.prod(np.diag(L))

    def f(w):
        logp, sc = dist.scores(mu + w @ L.T, tangents)
        return np.exp(logp)[:, None] * np.column_stack([np.ones(len(w)), sc]) * det
    return polygon_integral(f, w_vert, **kw)


def facet_mass(logpdf, vertices, normal, offset, mu, cov, **kw):
    """S_f = int_f p dS over a facet with `vertices` (V, k) in the hyperplane normal.x = offset
    (|normal| = 1), for k = 2 (segment) or 3 (polygon).

    Integrates in hyperplane coordinates about the plane's density-weighted centre
    c = mu + cov n (offset - n.mu) / (n' cov n), whitened by the in-plane covariance
    (U' cov^-1 U)^-1, U an orthonormal basis of the plane.
    """
    k = len(normal)
    c = mu + cov @ normal * (offset - normal @ mu) / (normal @ cov @ normal)
    U = np.linalg.svd(normal[None, :])[2][1:].T  # (k, k-1)
    C = np.linalg.inv(U.T @ np.linalg.solve(cov, U))
    Lp = np.linalg.cholesky(C)
    M = U @ Lp  # plane point x = c + M w, dS = det(Lp) dw
    det = np.prod(np.diag(Lp))
    w_vert = np.linalg.solve(Lp, U.T @ (vertices - c).T).T
    g = lambda w: np.exp(logpdf(c + np.atleast_2d(w).reshape(-1, k - 1) @ M.T)) * det  # noqa: E731
    if k == 2:
        lo, hi = np.sort(w_vert[:, 0])[[0, -1]]
        return interval_integral(lambda w: g(w[:, None]), lo, hi)
    return polygon_integral(g, w_vert, **kw)


# ------------------------------------------------------------------ exploration


@dataclass
class Facet:
    row: int  # constraint row of its region
    normal: np.ndarray  # (k,) unit, outward
    offset: float  # normal . xi = offset on the facet
    vertices: np.ndarray  # (V, k)
    label: tuple  # (kind, index, bound) of the basic variable reaching its bound
    neighbors: list = field(default_factory=list)  # indices of regions across it
    crossed: bool = True  # False: not explored (too little mass near it)


@dataclass
class Region:
    lmp: np.ndarray  # (n_bus,) $/MWh
    A: np.ndarray  # (m, k), rows unit norm
    b: np.ndarray  # (m,)
    labels: list
    layer: int  # BFS depth from the forecast region (0)
    vertices: np.ndarray  # (V, k) of the region clipped to the box
    facets: list  # [Facet], excluding the box
    basis: tuple

    def contains(self, x, tol=1e-7):
        """(n, k) -> (n,) bool."""
        return (np.atleast_2d(x) @ self.A.T <= self.b + tol).all(-1)


@dataclass
class RegionMap:
    regions: list
    box: np.ndarray  # (2, k) lower and upper corners in xi
    solves: int  # OPF solves used

    def locate(self, x):
        """(n, k) -> (n,) index of the region containing each point, -1 if none."""
        out = np.full(len(x), -1)
        for i, r in enumerate(self.regions):
            free = out < 0
            out[np.flatnonzero(free)[r.contains(x[free])]] = i
        return out


def _make_region(net, forecast, P, xi, box, layer):
    pr = net.region(forecast + P @ xi)
    A, b = pr.G @ P, pr.h - pr.G @ forecast
    norm = np.linalg.norm(A, axis=1)
    keep = norm > 1e-12
    A, b, labels = A[keep] / norm[keep, None], b[keep] / norm[keep], [l for l, k_ in zip(pr.labels, keep) if k_]
    reg = _polytope(A, b, box, pr.lmp, labels, layer)
    if reg is not None:
        reg.basis = pr.basis
    return reg


def _polytope(A, b, box, lmp, labels, layer):
    """Region {A x <= b} clipped to the box, with its facets; None if it has no interior."""
    k = A.shape[1]
    Ab, bb = np.vstack([A, np.eye(k), -np.eye(k)]), np.r_[b, box[1], -box[0]]
    center, radius = chebyshev_center(Ab, bb)
    if center is None or radius < 1e-6:
        return None
    vert = polytope_vertices(Ab, bb, center)
    facets, seen = [], []
    for i in range(len(A)):
        fv = face_vertices(A[i], b[i], vert)
        if fv is None or any(np.allclose([*A[i], b[i]], s, atol=1e-8) for s in seen):
            continue
        seen.append(np.r_[A[i], b[i]])
        facets.append(Facet(i, A[i], b[i], fv, labels[i]))
    return Region(lmp, A, b, labels, layer, vert, facets, None)


def overlaps(rmap):
    """Inclusion-exclusion terms for regions that overlap: [(sign, members, Region)].

    Degenerate optimal bases give several regions with the same LMPs that can overlap, so a sum
    over regions counts the overlap more than once. For every set of m >= 2 regions with equal
    LMP vectors whose intersection has interior, returns that intersection (a polytope clipped
    to the box, with its facets) and sign (-1)^(m-1); then for any additive f (mass, E, flux)
        f(union) = sum_r f(R_r) + sum sign f(intersection).
    Regions with different LMPs never overlap (tests/test_regions.py checks this), so only regions
    in the same LMP group whose vertex bounding boxes meet are intersected.
    """
    regs, box = rmap.regions, rmap.box
    _, group = np.unique(np.round([r.lmp for r in regs], 6), axis=0, return_inverse=True)
    lo, hi = np.array([r.vertices.min(0) for r in regs]), np.array([r.vertices.max(0) for r in regs])

    def meet(idx):
        A = np.vstack([regs[i].A for i in idx])
        return _polytope(A, np.concatenate([regs[i].b for i in idx]), box, regs[idx[0]].lmp,
                         [lab for i in idx for lab in regs[i].labels], max(regs[i].layer for i in idx))

    out, m = [], 2
    level = [((i, j), q) for g in np.unique(group) for i, j in combinations(np.flatnonzero(group == g).tolist(), 2)
             if (lo[i] < hi[j]).all() and (lo[j] < hi[i]).all() and (q := meet((i, j))) is not None]
    pairs = {idx for idx, _ in level}
    while level:
        out += [((-1) ** (m - 1), idx, q) for idx, q in level]
        level = [(idx + (j,), q) for idx, _ in level for j in range(idx[-1] + 1, len(regs))
                 if all((i, j) in pairs for i in idx) and (q := meet(idx + (j,))) is not None]
        m += 1
    return out


def _probe_points(facet, rng, n_random):
    """Points on a facet: centroid, each vertex pulled 5% toward it, and n_random uniform points."""
    v = facet.vertices
    c = v.mean(0)
    pts = [c, *(v + 0.05 * (c - v))]
    if len(v) == 2:
        pts += list(v[0] + rng.uniform(size=(n_random, 1)) * (v[1] - v[0]))
    else:  # fan of triangles from the centroid, weighted by area
        k = v.shape[1]
        U = np.linalg.svd(facet.normal[None, :])[2][1:].T
        hull = scipy.spatial.ConvexHull((v - c) @ U)
        ring = v[hull.vertices]
        tri = [(c, ring[i], ring[(i + 1) % len(ring)]) for i in range(len(ring))]
        area = np.array([np.linalg.norm(np.cross(*(np.r_[t[1] - t[0]], np.r_[t[2] - t[0]])))
                         if k == 3 else 1.0 for t in tri])
        pick = rng.choice(len(tri), size=n_random, p=area / area.sum())
        uv = rng.uniform(size=(n_random, 2))
        flip = uv.sum(1) > 1
        uv[flip] = 1 - uv[flip]
        pts += [tri[j][0] + s * (tri[j][1] - tri[j][0]) + t * (tri[j][2] - tri[j][0])
                for j, (s, t) in zip(pick, uv)]
    return np.array(pts)


def explore(net, forecast, P, box, cross, eps=1e-2, n_random=16, seed=0, max_regions=2000):
    """Breadth-first search of price regions from xi = 0.

    forecast (n_bus,), P (n_bus, k): loads f + P xi. box (2, k): regions are clipped to it.
    cross(normal, offset) -> bool decides whether a facet is worth crossing (e.g. enough
    probability near its hyperplane). For each crossed facet, probe points stepped `eps` MW
    across are solved only if no known region contains them.
    """
    rng = np.random.default_rng(seed)
    box = np.asarray(box, dtype=float)
    regions = [_make_region(net, forecast, P, np.zeros(P.shape[1]), box, 0)]
    solves, head = 1, 0
    stack = _Stack(regions)
    while head < len(regions):
        reg = regions[head]
        for fa in reg.facets:
            if not cross(fa.normal, fa.offset):
                fa.crossed = False
                continue
            x = _probe_points(fa, rng, n_random) + eps * fa.normal
            x = x[((x >= box[0]) & (x <= box[1])).all(1)]
            hit = stack.first(x)  # all probe points against all known regions at once
            for i in range(len(x)):
                if hit[i] < 0 and len(regions) < max_regions:
                    new = _make_region(net, forecast, P, x[i], box, reg.layer + 1)
                    solves += 1
                    if new is None or not new.contains(x[i])[0]:
                        continue
                    regions.append(new)
                    stack = _Stack(regions)
                    rest = i + np.flatnonzero(hit[i:] < 0)  # earlier regions were already checked
                    hit[rest[new.contains(x[rest])]] = len(regions) - 1
                if hit[i] >= 0 and hit[i] not in fa.neighbors:
                    fa.neighbors.append(int(hit[i]))
        head += 1
    return RegionMap(regions, box, solves)


class _Stack:
    """All regions' constraints stacked, to test many points against every region in one product."""

    def __init__(self, regions):
        self.A = np.vstack([r.A for r in regions])
        self.b = np.concatenate([r.b for r in regions])
        self.starts = np.cumsum([0] + [len(r.b) for r in regions[:-1]])

    def first(self, x, tol=1e-7):
        """(n, k) -> (n,) index of the first region containing each point, -1 if none."""
        if len(x) == 0:
            return np.zeros(0, dtype=int)
        inside = np.maximum.reduceat(x @ self.A.T - self.b, self.starts, axis=1) <= tol  # (n, regions)
        return np.where(inside.any(1), inside.argmax(1), -1)


def facet_fluxes(rmap, logpdf, mu, cov, **kw):
    """Per-facet terms of dE/dtheta for mean shifts and the common scale.

    Returns a list of dicts, one per (region, crossed facet): region, facet index, S (facet
    mass), d (signed distance n.(x - mu) on the facet), and the outward flux of each velocity
    field: 'mu' (k,) = n S, 'log_scale' = d S. The facet's term in dE/dtheta is -lmp * flux;
    the two sides of a shared boundary sum to (price jump) x flux. kw go to the polygon quadrature
    (lmpsens.regions.polygon_integral) in 3-D.
    """
    out = []
    for ri, r in enumerate(rmap.regions):
        for fi, fa in enumerate(r.facets):
            if not fa.crossed:
                continue
            S = facet_mass(logpdf, fa.vertices, fa.normal, fa.offset, mu, cov, **kw)
            d = fa.offset - fa.normal @ mu
            out.append(dict(region=ri, facet=fi, S=S, d=d, mu=fa.normal * S, log_scale=d * S))
    return out


def ray_integrals(rmap, values, dist, tangents, dirs, n_rad=48, r_stop=None):
    """Spherical-radial integrals of a piecewise-constant function over the known regions.

    The error is written xi = mu + r L u (L L^T = cov of `dist`, u a unit direction); along each
    ray the function is constant between the points where the ray crosses region boundaries,
    so the radial integral is done by quadrature between them, for all regions and rays in one
    batch. For each direction u in dirs (n, k) returns (n, 1 + P):
        sum_j values_j int_{ray in R_j} p(xi) [1, score(xi)] r^(k-1) dr  * det L * |S^(k-1)|,
    with the scores along `tangents` (lmpsens.distributions), whose mean over directions uniform
    on the sphere is (E[f], dE/dtheta) with f = values_j on R_j. Only the directions are random,
    so the variance is far below plain Monte Carlo. Each ray ends at the box, or earlier at
    r_stop (n,) if given (e.g. from ray_stop, which bounds what is left out).
    """
    mu, L = np.asarray(dist.mu, dtype=float), np.linalg.cholesky(dist.cov)
    n, k = dirs.shape
    r_max = np.abs(np.linalg.solve(L, np.r_[rmap.box[0], rmap.box[1]].reshape(2, k).T)).max() * np.sqrt(k)
    Lu = dirs @ L.T  # (n, k) xi per unit r
    end = np.full(n, r_max) if r_stop is None else np.minimum(r_stop, r_max)
    ray, lo, hi, val = [], [], [], []
    for r, v in zip(rmap.regions, values):
        if v == 0:
            continue
        t = Lu @ r.A.T  # (n, m): constraint r t_i <= b_i - A_i mu
        s = r.b - r.A @ mu
        with np.errstate(divide="ignore", invalid="ignore"):
            lim = s / t
        a = np.max(np.where(t < 0, lim, 0.0), axis=1)
        b = np.min(np.where(t > 0, lim, end[:, None]), axis=1)
        b = np.where(((t == 0) & (s < 0)).any(1), 0.0, np.minimum(b, end))
        sel = np.flatnonzero(b > a)
        ray.append(sel), lo.append(a[sel]), hi.append(b[sel]), val.append(np.full(len(sel), v))
    out = np.zeros((n, 1 + len(tangents)))
    if not ray or not sum(map(len, ray)):  # no ray meets a region with v != 0
        return out
    ray, lo, hi, val = map(np.concatenate, (ray, lo, hi, val))
    xr, wr = _gauss_legendre(n_rad)
    ta, tb = np.arcsinh(lo), np.arcsinh(hi)
    tt = 0.5 * (tb - ta)[:, None] * xr + 0.5 * (tb + ta)[:, None]
    rr = np.sinh(tt)  # (pieces, n_rad)
    x = (mu + rr[:, :, None] * Lu[ray][:, None, :]).reshape(-1, k)
    logp, sc = dist.scores(x, tangents)
    g = np.exp(logp)[:, None] * np.column_stack([np.ones(len(x)), sc])
    w = (0.5 * (tb - ta)[:, None] * wr * rr ** (k - 1) * np.cosh(tt)).reshape(-1)
    np.add.at(out, ray, val[:, None] * (g * w[:, None]).reshape(len(ray), n_rad, -1).sum(1))
    return out * np.prod(np.diag(L)) * _sphere_area(k)


# ------------------------------------------------------------------ rays


def _polyhedron(n_points):
    """(n_points, 3) unit vertices: octahedron (6), icosahedron (12), its dual dodecahedron (20), or
    both of the last (32, icosahedron first)."""
    phi = (1 + np.sqrt(5)) / 2

    def cyclic(g):
        return np.vstack([g, np.roll(g, 1, axis=1), np.roll(g, 2, axis=1)])

    if n_points == 6:
        return np.vstack([np.eye(3), -np.eye(3)])
    ico = cyclic(np.array([[0, a, b * phi] for a in (-1, 1) for b in (-1, 1)])) / np.sqrt(1 + phi**2)
    cube = np.array(np.meshgrid([-1, 1], [-1, 1], [-1, 1])).reshape(3, -1).T
    # (0, +-phi, +-1/phi) and its cyclic shifts: the face centres of `ico`, so both share its symmetry group
    dod = np.vstack([cube, cyclic(np.array([[0, a * phi, b / phi] for a in (-1, 1) for b in (-1, 1)]))]) / np.sqrt(3)
    grids = {12: ico, 20: dod, 32: np.vstack([ico, dod])}
    if n_points not in grids:
        raise ValueError("3-D grids: n_points = 6, 12, 20 or 32")
    return grids[n_points]


def direction_grids(k, n_points, n_rot, rng):
    """(n_rot, n_points, k) unit directions: a fixed grid under n_rot random rotations; weights in
    direction_weights. k = 1: the two directions +-1 (n_points = 2).

    k = 2: n_points equispaced angles, each set offset by a uniform random angle; exact for
    trigonometric polynomials of degree < n_points. k = 3, each set under a uniform random rotation:
    the octahedron (n_points = 6, exact for spherical harmonics of degree <= 3), icosahedron (12,
    degree <= 5) or its dual dodecahedron (20, also degree <= 5: any orbit of the icosahedral group is,
    its first invariant harmonic having degree 6), the first two the grids used for nonlocal
    pseudopotentials in diffusion Monte Carlo (Mitas, Shirley & Ceperley 1991); or both of the
    last, weighted to cancel the degree-6 invariant (32, degree <= 9, the next invariant having degree
    10). All hold antipodal pairs, so odd parts of an integrand cancel exactly. Each rotated grid's
    weighted mean is an unbiased estimate of the sphere average.
    """
    if k == 1:  # the 0-sphere is {+1, -1}: exact
        return np.broadcast_to(np.array([[1.0], [-1.0]]), (n_rot, 2, 1)).copy()
    if k == 2:
        a = (np.arange(n_points) + rng.uniform(size=(n_rot, 1))) * 2 * np.pi / n_points
        return np.stack([np.cos(a), np.sin(a)], axis=-1)
    if k != 3:
        raise ValueError("direction grids are implemented for k = 1, 2 and 3")
    from scipy.spatial.transform import Rotation

    R = Rotation.random(n_rot, random_state=rng).as_matrix()  # (n_rot, 3, 3)
    return np.einsum("rij,pj->rpi", R, _polyhedron(n_points))


def direction_weights(k, n_points):
    """(n_points,) weights of the direction_grids grid, summing to 1: equal, except the 32-point grid,
    whose icosahedron and dodecahedron carry 5/14 and 9/14 in total (the degree-6 invariant cancels)."""
    if k == 3 and n_points == 32:
        return np.r_[np.full(12, 5 / 14 / 12), np.full(20, 9 / 14 / 20)]
    return np.full(n_points, 1.0 / n_points)


def stratified_directions(k, n_points, n_rot, rng):
    """(n_rot, n_points, k) unit directions, one uniform in each of n_points equal-area strata, the
    strata independent; equal weights.

    k = 2: arcs of 2 pi / n_points. k = 3: n_z bands of equal height in z (equal area, as z is uniform
    on the sphere) times n_points / n_z equal sectors in azimuth, n_z the divisor of n_points nearest
    sqrt(pi n_points) / 2 (roughly square cells). Unlike direction_grids, no antipodal pairs.
    """
    if k == 2:
        a = (np.arange(n_points) + rng.uniform(size=(n_rot, n_points))) * 2 * np.pi / n_points
        return np.stack([np.cos(a), np.sin(a)], axis=-1)
    if k != 3:
        raise ValueError("stratified directions are implemented for k = 2 and 3")
    div = [d for d in range(1, n_points + 1) if n_points % d == 0]
    n_z = min(div, key=lambda d: abs(d - np.sqrt(np.pi * n_points) / 2))
    n_a = n_points // n_z
    iz, ia = np.divmod(np.arange(n_points), n_a)
    z = -1 + 2 * (iz + rng.uniform(size=(n_rot, n_points))) / n_z
    a = (ia + rng.uniform(size=(n_rot, n_points))) * 2 * np.pi / n_a
    rho = np.sqrt(1 - z**2)
    return np.stack([rho * np.cos(a), rho * np.sin(a), z], axis=-1)


@dataclass
class Cell:
    """A price region found by `RayMap`: {xi : A xi <= b}, rows of A unit norm, LMPs constant."""

    lmp: np.ndarray  # (n_bus,) $/MWh
    A: np.ndarray  # (m, k)
    b: np.ndarray  # (m,)
    labels: list
    basis: tuple

    def contains(self, x, tol=1e-7):
        """(n, k) -> (n,) bool."""
        return (np.atleast_2d(x) @ self.A.T <= self.b + tol).all(-1)


class RayMap:
    """Price regions found lazily along rays from the forecast.

    Points are looked up among the regions found so far; the OPF is solved, and its basis region
    stored, only for a point no known region contains (Ji et al. 2017 do the same for Monte Carlo
    samples). One map serves every error model, since the regions do not depend on the model.
    """

    def __init__(self, net, forecast, P):
        self.net, self.forecast, self.P = net, np.asarray(forecast, dtype=float), np.asarray(P, dtype=float)
        self.cells, self.solves, self.solve_s = [], 0, 0.0  # solve_s: wall-clock seconds in OPF solves

    def locate(self, x):
        """(n, k) -> (n,) index of the first known cell containing each point, -1 if none.

        One matrix product per cell, on the points not yet placed. The first cells found hold most
        of the probability, so later cells see few points; this beats one product of all points with
        all cells' constraints (_Stack), which tests every point against every row.
        """
        out = np.full(len(x), -1)
        for j, c in enumerate(self.cells):
            free = np.flatnonzero(out < 0)
            if len(free) == 0:
                break
            out[free[c.contains(x[free])]] = j
        return out

    def _solve(self, x):
        """Solve at x (k,), store the basis region; its index, or None if degenerate or not containing x."""
        self.solves += 1
        t0 = time.perf_counter()
        try:
            pr = self.net.region(self.forecast + self.P @ x)
        except RuntimeError:  # degenerate basis exactly at x
            return None
        finally:
            self.solve_s += time.perf_counter() - t0
        A, b = pr.G @ self.P, pr.h - pr.G @ self.forecast
        norm = np.linalg.norm(A, axis=1)
        keep = norm > 1e-12
        cell = Cell(pr.lmp, A[keep] / norm[keep, None], b[keep] / norm[keep],
                    [lab for lab, k_ in zip(pr.labels, keep) if k_], pr.basis)
        if not cell.contains(x)[0]:
            return None
        self.cells.append(cell)
        return len(self.cells) - 1

    def assign(self, x):
        """(n, k) -> (n,) cell of each point, solving for points in no known cell (one solve can
        serve many points); -1 where the solve gave no cell containing the point."""
        out = self.locate(x)
        for i in np.flatnonzero(out < 0):
            if out[i] >= 0:
                continue
            j = self._solve(x[i])
            if j is None:
                out[i] = -2
                continue
            miss = np.flatnonzero(out == -1)
            out[miss[self.cells[j].contains(x[miss])]] = j
            out[i] = j
        return np.where(out < 0, -1, out)

    def walk(self, mu, D, r_stop, eps=1e-3, max_steps=1000):
        """Walk all rays mu + r D_i, 0 <= r <= r_stop_i (D (n, k)), through the cells at once.

        Each pass finds, for every unfinished ray, the radius where it leaves its cell (one matrix
        product per cell), then the cell eps MW past that crossing for all of them together
        (10x and 100x further where that point is degenerate). Returns
            segments  (ray, r_lo, r_hi, cell), one entry per piece of a ray inside one cell
            crossings (ray, r, cell_from, row, cell_to), row the constraint of cell_from crossed
        each a tuple of (m,) arrays.
        """
        n = len(D)
        step = eps / np.linalg.norm(D, axis=1)
        j0 = self.assign(np.atleast_2d(mu))[0]
        cur, r, act = np.full(n, j0), np.zeros(n), np.arange(n)
        segs, crs = [], []
        for _ in range(max_steps):
            if len(act) == 0:
                break
            r_exit, row = np.full(len(act), np.inf), np.zeros(len(act), dtype=int)
            for c in np.unique(cur[act]):
                m = cur[act] == c
                cell = self.cells[c]
                t, s = D[act[m]] @ cell.A.T, cell.b - cell.A @ mu
                with np.errstate(divide="ignore", invalid="ignore"):
                    lim = np.where(t > 0, s / t, np.inf)
                lim[lim < (r[act[m]] + 0.5 * step[act[m]])[:, None]] = np.inf  # rows the entry point sits on
                row[m], r_exit[m] = lim.argmin(1), lim.min(1)
            end = r_exit >= r_stop[act]
            e = act[end]
            segs.append((e, r[e], r_stop[e], cur[e]))
            go, rx, rw = act[~end], r_exit[~end], row[~end]
            nxt = np.full(len(go), -1)
            for f in (1, 10, 100):
                todo = np.flatnonzero(nxt < 0)
                if len(todo) == 0:
                    break
                got = self.assign(mu + (rx[todo] + f * step[go[todo]])[:, None] * D[go[todo]])
                ok = (got >= 0) & (got != cur[go[todo]])
                nxt[todo[ok]] = got[ok]
            if (nxt < 0).any():
                raise RuntimeError(f"no region found past a crossing on {(nxt < 0).sum()} rays")
            segs.append((go, r[go], rx, cur[go]))
            crs.append((go, rx, cur[go], rw, nxt))
            cur[go], r[go], act = nxt, rx, go
        else:
            raise RuntimeError("rays crossed more than max_steps regions")
        cat = lambda parts: tuple(np.concatenate(p) for p in zip(*parts))  # noqa: E731
        return cat(segs), cat(crs) if crs else tuple(np.zeros(0, dtype=t) for t in (int, float, int, int, int))


def _sphere_area(k):
    from scipy.special import gamma

    return 2 * np.pi ** (k / 2) / gamma(k / 2)


def ray_stop(dist, tangents, dirs, tol, bound, weights, r0=0.5, n_double=16, n_bisect=6, max_double=24):
    """(n,) truncation radius (in sd) of each ray xi = mu + r L u, u in dirs (n, k), for the error
    model `dist` (mean mu, covariance L L^T) and its parameter tangents (lmpsens.distributions).

    The tail T(r) = bound det L |S^(k-1)| int_r^inf h(s) ds, h = p max(1, max_j weights_j |score_j|) s^(k-1),
    bounds what the ray beyond r adds to E and to each weights_j dE/dtheta_j when |lam - lam_0| <= bound;
    the mean of T over directions bounds the total. T is evaluated for all rays at once at the
    doubling radii r0 2^i, i < n_double, with int_a^b h ds ~ a h(a) ln(b/a) (an upper bound where
    s h(s) decreases, i.e. beyond the density's mode). Rays whose last term is not negligible
    (> 1e-2 tol) get n_double further doublings; past max_double in all it raises. The first doubling
    radius with T <= tol is then tightened by n_bisect bisections in ln r, again for all rays at once.
    """
    n, k = dirs.shape
    mu, L = np.asarray(dist.mu, dtype=float), np.linalg.cholesky(dist.cov)
    Lu = dirs @ L.T
    c = bound * np.prod(np.diag(L)) * _sphere_area(k)

    def sh(rays, s):  # rays (m,), radii (m, q) -> c s h(s), the tail integrand per unit ln s
        x = (mu + s[:, :, None] * Lu[rays][:, None, :]).reshape(-1, k)
        logp, sc = dist.scores(x, tangents)
        return c * (np.exp(logp) * np.maximum(1.0, (np.abs(sc) * weights).max(1))).reshape(s.shape) * s**k

    every = np.arange(n)
    r = r0 * 2.0 ** np.arange(n_double)
    H = sh(every, np.broadcast_to(r, (n, len(r)))) * np.log(2)
    while (more := np.flatnonzero(H[:, -1] > 1e-2 * tol)).size:  # extend only the rays that need it
        if len(r) >= max_double:
            raise ValueError(f"tail not negligible at {r[-1]:g} sd on {more.size} rays")
        new = r[-1] * 2.0 ** np.arange(1, n_double + 1)
        H = np.pad(H, ((0, 0), (0, n_double)))  # the other rays' tails beyond r[-1] are already negligible
        H[more, len(r):] = sh(more, np.broadcast_to(new, (more.size, n_double))) * np.log(2)
        r = np.r_[r, new]
    T = np.cumsum(H[:, ::-1], axis=1)[:, ::-1]  # T[:, i] ~ tail from r_i
    i = np.argmax(T <= tol, axis=1)
    if not (T[every, i] <= tol).all():
        raise ValueError("tail above tol at every radius")
    hi, t_hi = r[i], T[every, i]
    lo = np.where(i > 0, r[np.maximum(i - 1, 0)], hi)
    for _ in range(n_bisect):
        mid = np.sqrt(lo * hi)
        t_mid = t_hi + sh(every, mid[:, None])[:, 0] * np.log(hi / mid)
        below = (t_mid <= tol) & (i > 0)
        hi, t_hi = np.where(below, mid, hi), np.where(below, t_mid, t_hi)
        lo = np.where(below, lo, mid)
    return hi


def ray_terms(rmap, bus, dist, tangents, dirs, r_stop, n_rad=16):
    """Volume and flux forms of E[lam] and dE/dtheta along rays xi = mu + r L u, walking `rmap`.

    lam is the LMP at `bus`, constant between the crossings of the walk. For each u in dirs (n, k):
        volume (n, 1+P) = sum_segments (lam - lam_0) int p [1, score] r^(k-1) dr,
        flux   (n, P)   = sum_crossings (lam_after - lam_before) p (v . n) r^(k-1) / (n . L u),
    each times det L |S^(k-1)|, with mu, L L^T the mean and covariance of `dist`, score and v its
    scores and velocity fields along `tangents` (lmpsens.distributions), and n the crossed facet's
    unit normal. lam_0 is the price at mu, added back to the first column of volume. On a facet
    dS = det L r^(k-1) dOmega / (n . L u), so the means over directions uniform on the sphere are
    (E, dE/dtheta) and dE/dtheta (notes, Facet terms along rays). Also returns the number of
    crossings on each ray.
    """
    n, k = dirs.shape
    mu, L = np.asarray(dist.mu, dtype=float), np.linalg.cholesky(dist.cov)
    Lu = dirs @ L.T  # (n, k) xi per unit r
    (ray, a, b, cell), (cray, cr, cfrom, crow, cto) = rmap.walk(mu, Lu, r_stop)
    lam = np.array([c.lmp[bus] for c in rmap.cells])
    lam0 = lam[rmap.locate(np.atleast_2d(mu))[0]]
    scale = np.prod(np.diag(L)) * _sphere_area(k)
    volume, flux = np.zeros((n, 1 + len(tangents))), np.zeros((n, len(tangents)))

    dv = lam[cell] - lam0
    sel = (dv != 0) & (b > a)
    ray, a, b, dv = ray[sel], a[sel], b[sel], dv[sel]
    if len(ray):
        xr, wr = _gauss_legendre(n_rad)
        ta, tb = np.arcsinh(a), np.arcsinh(b)
        tt = 0.5 * (tb - ta)[:, None] * xr + 0.5 * (tb + ta)[:, None]
        rr = np.sinh(tt)
        x = (mu + rr[:, :, None] * Lu[ray][:, None, :]).reshape(-1, k)
        logp, sc = dist.scores(x, tangents)
        g = np.exp(logp)[:, None] * np.column_stack([np.ones(len(x)), sc])
        w = (0.5 * (tb - ta)[:, None] * wr * rr ** (k - 1) * np.cosh(tt)).reshape(-1)
        np.add.at(volume, ray, dv[:, None] * (g * w[:, None]).reshape(len(ray), n_rad, -1).sum(1))

    n_cross = np.bincount(cray, minlength=n)
    jump = lam[cto] - lam[cfrom]
    sel = jump != 0
    cray, cr, cfrom, crow, jump = cray[sel], cr[sel], cfrom[sel], crow[sel], jump[sel]
    if len(cray):
        nrm = np.empty((len(cray), k))
        for c in np.unique(cfrom):
            m = cfrom == c
            nrm[m] = rmap.cells[c].A[crow[m]]
        x = mu + cr[:, None] * Lu[cray]
        vn = np.einsum("npk,nk->np", dist.velocities(x, tangents), nrm)
        wt = jump * np.exp(dist.logpdf(x)) * cr ** (k - 1) / np.einsum("nk,nk->n", nrm, Lu[cray])
        np.add.at(flux, cray, wt[:, None] * vn)
    volume *= scale
    volume[:, 0] += lam0
    return volume, flux * scale, n_cross


# ------------------------------------------------------------------ sampled radii along rays

_CHI = {}


def _chi_ppf(k, U):
    """Inverse chi_k CDF by interpolation in -log(1 - U) on a fine table (|error| < 1e-5, ~20 ns per point)."""
    if k not in _CHI:
        from scipy import stats

        r = np.linspace(0.0, np.sqrt(k) + 16.0, 40001)
        _CHI[k] = (-stats.chi.logsf(r, k), r)
    return np.interp(-np.log1p(-U), *_CHI[k])


def _chi_logpdf(k, r):
    from scipy.special import gammaln

    return (k - 1) * np.log(r) - 0.5 * r**2 - (0.5 * k - 1) * np.log(2.0) - gammaln(0.5 * k)


def burr_radius(k, scale, tail):
    """Burr XII radius law with CDF Q(r) = 1 - (1 + (r/s)^k)^(-a/k), s = scale, a = tail.

    Its density is ~ r^(k-1) near 0, as for chi_k, and ~ r^(-a-1) in the tail. Returns vectorised
    (cdf, ppf, logpdf), all closed form.
    """
    c, d = k, tail / k
    cdf = lambda r: 1.0 - (1.0 + (r / scale) ** c) ** -d  # noqa: E731
    ppf = lambda U: scale * ((1.0 - U) ** (-1.0 / d) - 1.0) ** (1.0 / c)  # noqa: E731
    logpdf = lambda r: np.log(c * d / scale) + (c - 1) * np.log(r / scale) - (d + 1) * np.log1p((r / scale) ** c)  # noqa: E731
    return cdf, ppf, logpdf


def ray_samples(rmap, bus, dist, tangents, dirs, n_rad, rng, space="latent", tail=3.0, scale=None, r_max=None,
                by_level=False):
    """Sampled-radius counterpart of ray_terms' volume form: E and dE/dtheta per direction.

    For each u in dirs (n, k), n_rad radii stratified in a radius law q with CDF Q on [0, r_max],
    r_j = Q^-1(Q(r_max) (j + U_j) / n_rad) with U_j uniform, give
        (n, 1+P) = mean_j (lam(x_j) - lam_0) [1, score(x_j)] w_j,
      space 'latent'  x_j = from_latent(r_j u),  w_j = Q(r_max) chi_k(r_j) / q(r_j)
      space 'rays'    x_j = mu + r_j L u,        w_j = Q(r_max) det L |S^(k-1)| p(x_j) r_j^(k-1) / q(r_j)
    with lam the LMP at `bus`, lam_0 its value at mu (added back to the first column), L L^T the
    covariance and score the scores of `dist` along `tangents`. Over directions uniform on the sphere
    the mean is (E, dE/dtheta): in 'latent', r u with r ~ chi_k is a standard normal w and
    x = from_latent(w) ~ p; in 'rays', the integrand is the one ray_terms integrates by quadrature.

    q is Burr XII (burr_radius) with the given tail and scale (default sqrt(k)), or chi_k itself for
    tail=None ('latent': w_j = 1). Weights stay bounded when q decays no faster than the target
    along r: always in 'latent' (chi_k is light-tailed); in 'rays' only if p r^(k-1) decays at least
    as fast as r^(-tail-1) on every ray (a t_nu copula needs tail <= nu + 1 - k, from rays along its
    axes), else rare far-out samples dominate the variance. r_max defaults to the chi_k 1 - 1e-14
    quantile in 'latent' (the latent maps overflow far beyond) and to infinity in 'rays'.

    by_level=True splits the result by price level instead: returns (levels (L,), out (n, L, 1+P)),
    levels the distinct LMPs met (and lam_0), out[:, v] the same mean with lam - lam_0 replaced by
    1{lam = v} - 1{lam_0 = v} (and 1{lam_0 = v} added back to the first column), whose mean over
    directions is (P(lam = v), dP(lam = v)/dtheta). Summed with the levels as weights it is the
    by_level=False result.
    """
    n, k = dirs.shape
    mu, L = np.asarray(dist.mu, dtype=float), np.linalg.cholesky(dist.cov)
    if r_max is None:
        from scipy import stats

        r_max = stats.chi.isf(1e-14, k) if space == "latent" else np.inf
    if tail is None:
        from scipy import stats

        hi = stats.chi.cdf(r_max, k)
        ppf, logq = (lambda U: _chi_ppf(k, U)), (lambda r: _chi_logpdf(k, r))
    else:
        cdf, ppf, logq = burr_radius(k, np.sqrt(k) if scale is None else scale, tail)
        hi = cdf(r_max)
    r = ppf(hi * (np.arange(n_rad) + rng.uniform(size=(n, n_rad))) / n_rad).ravel()  # (n n_rad,)
    if space == "latent":
        x = dist.from_latent(r[:, None] * np.repeat(dirs, n_rad, axis=0))
        logp, sc = dist.scores(x, tangents)
        logw = np.zeros_like(r) if tail is None else _chi_logpdf(k, r) - logq(r)
    elif space == "rays":
        x = mu + r[:, None] * np.repeat(dirs @ L.T, n_rad, axis=0)
        logp, sc = dist.scores(x, tangents)
        logw = logp + (k - 1) * np.log(r) - logq(r) + np.log(np.prod(np.diag(L)) * _sphere_area(k))
    else:
        raise ValueError("space is 'latent' or 'rays'")
    cell = rmap.assign(np.vstack([mu, x]))
    lam = np.array([c.lmp[bus] for c in rmap.cells] + [np.nan])[cell]  # -1 (no basis region) -> nan
    for i in np.flatnonzero(np.isnan(lam)):  # degenerate exactly at the point: the solve's LMP
        lam[i] = rmap.net.solve(rmap.forecast + rmap.P @ np.vstack([mu, x])[i]).lmp[bus]
    wt = hi * np.exp(logw)
    if not by_level:
        out = ((lam[1:] - lam[0]) * wt)[:, None] * np.column_stack([np.ones(len(x)), sc])
        out = out.reshape(n, n_rad, -1).mean(1)
        out[:, 0] += lam[0]
        return out
    u_lam, inv = np.unique(lam, return_inverse=True)
    first = np.r_[True, np.diff(u_lam) > 1e-6]  # one level per LMP, whatever the solver's rounding
    levels, lev = u_lam[first], (np.cumsum(first) - 1)[inv]
    L, g = len(levels), wt[:, None] * np.column_stack([np.ones(len(x)), sc]) / n_rad  # (n n_rad, 1+P)
    ray = np.repeat(np.arange(n), n_rad)
    # each point adds g at its own level and takes g off lam_0's: sums per (direction, level) by bincount
    out = np.stack([np.bincount(ray * L + lev[1:], gq, n * L) for gq in g.T], axis=-1).reshape(n, L, -1)
    out[:, lev[0]] -= g.reshape(n, n_rad, -1).sum(1)
    out[:, lev[0], 0] += 1.0
    return levels, out
