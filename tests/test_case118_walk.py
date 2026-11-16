"""case118_sampling.Walk assigns every sample the region a direct OPF solve gives (same LMPs, and the sample inside
the region's polytope), on random points of the 118-bus case and on points 1e-3 and 1e-4 MW (the walk's STEP)
either side of region boundaries. Closer than about 1e-5 MW the direct solve itself is ambiguous (Gurobi's
feasibility tolerance 1e-6), so it is no reference there."""

import numpy as np

from experiments.case118_sampling import TOL, Regions, Walk
from lmpsens.matpower import pglib_case


def case118():
    case, net = pglib_case()
    pd0 = case.pd
    loaded = np.flatnonzero(pd0 > 0)
    P = np.zeros((net.n_bus, len(loaded)))
    P[loaded, np.arange(len(loaded))] = 1.0
    return net, pd0, P, 0.1 * pd0[loaded]


def boundary_points(net, pd0, P, x, rng, n, eps):
    """Points eps MW (along the segment) either side of a price change between pairs of points of x."""
    out = []
    for _ in range(50 * n):
        if len(out) >= 2 * n:
            break
        a, b = x[rng.choice(len(x), 2, replace=False)]
        la, lb = net.solve(pd0 + P @ a).lmp, net.solve(pd0 + P @ b).lmp
        if np.allclose(la, lb, atol=1e-6):
            continue
        lo, hi = 0.0, 1.0  # bisect on t in a + t (b - a) for a change of LMPs
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if np.allclose(net.solve(pd0 + P @ (a + mid * (b - a))).lmp, la, atol=1e-6):
                lo = mid
            else:
                hi = mid
        dt = eps / np.abs(b - a).max()
        out += [a + (lo - dt) * (b - a), a + (hi + dt) * (b - a)]
    return np.array(out)


def test_walk_matches_direct_solve():
    net, pd0, P, sd = case118()
    rng = np.random.default_rng(20261116)
    x = rng.standard_normal((600, len(sd))) * sd * rng.choice([1.0, 2.0, 3.0], (600, 1))
    near = np.vstack([boundary_points(net, pd0, P, x, rng, 15, eps) for eps in (1e-3, 1e-4)])
    assert len(near) >= 40
    pts = np.vstack([x, near])
    table = Regions(net, pd0, P, {})
    walk = Walk(table)
    first = {}
    reg = np.concatenate([walk.assign(pts[lo:lo + 250], lo, first) for lo in range(0, len(pts), 250)])
    lmp = np.array(table.lmp)[reg]
    direct = np.array([net.solve(pd0 + P @ p).lmp for p in pts])
    assert np.abs(lmp - direct).max() < 1e-6
    for r in np.unique(reg):  # every sample inside its region's polytope
        i = reg == r
        assert (pts[i] @ table.A[r].T <= table.b[r] + TOL).all()
    assert all(reg[first[r]] == r and first[r] == np.flatnonzero(reg == r)[0] for r in first)
