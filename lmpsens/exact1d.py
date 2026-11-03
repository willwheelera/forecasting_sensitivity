"""Exact expectations of a piecewise-constant price map of one scalar input.

With linear costs, the LMP vector is constant on critical regions of the input
space. Along a single scalar input those regions are intervals, so for any
input distribution F_theta

    E[lmp]          = sum_j level_j * (F(b_j) - F(b_{j-1}))
    dE[lmp]/dtheta  = sum_j (level_j - level_{j+1}) * dF(b_j)/dtheta

i.e. all sensitivity comes from probability flux across breakpoints b_j.
"""

from dataclasses import dataclass

import numpy as np


@dataclass
class PiecewiseConstant:
    breakpoints: np.ndarray  # (J,) increasing
    levels: np.ndarray  # (J+1, K); levels[j] holds left of breakpoints[j]

    def __call__(self, x):
        return self.levels[np.searchsorted(self.breakpoints, x)]

    def region_probs(self, dist):
        F = dist.cdf(self.breakpoints)
        return np.diff(np.concatenate([[0.0], F, [1.0]]))

    def expectation(self, dist):
        return self.region_probs(dist) @ self.levels

    def expectation_grad(self, dist):
        """(P, K) gradient of E[levels] with respect to the distribution parameters."""
        jumps = self.levels[:-1] - self.levels[1:]
        return dist.cdf_grad(self.breakpoints).T @ jumps


def find_breakpoints(fn, lo, hi, n_grid=200, tol=1e-9, atol=1e-6) -> PiecewiseConstant:
    """Tabulate a piecewise-constant vector function of a scalar on [lo, hi].

    A coarse grid locates changes, then bisection refines each to `tol`. Every
    interval is re-checked so several breakpoints inside one grid cell are found.
    Outside [lo, hi] the function is assumed to keep its end values.
    """
    same = lambda a, b: np.allclose(a, b, atol=atol)
    xs = np.linspace(lo, hi, n_grid)
    vals = [np.atleast_1d(fn(x)) for x in xs]
    bps = []
    for a, b, fa, fb in zip(xs[:-1], xs[1:], vals[:-1], vals[1:]):
        if not same(fa, fb):
            bps.extend(_bisect_all(fn, a, fa, b, fb, tol, same))
    bps = np.array(sorted(bps))
    # an LP solved within its feasibility tolerance of a breakpoint can return a second dual
    # there, so bisection may report the same breakpoint twice; keep the first of each cluster
    if len(bps):
        bps = bps[np.concatenate([[True], np.diff(bps) > 1e3 * tol])]
    mids = np.concatenate([[lo], 0.5 * (bps[:-1] + bps[1:]), [hi]]) if len(bps) else np.array([lo])
    levels = np.array([np.atleast_1d(fn(m)) for m in mids])
    keep = np.array([not same(levels[j], levels[j + 1]) for j in range(len(bps))], dtype=bool)
    return PiecewiseConstant(bps[keep], levels[np.concatenate([[True], keep])])


def _bisect_all(fn, a, fa, b, fb, tol, same):
    """All breakpoints in (a, b] where fn(a)=fa and fn(b)=fb differ."""
    lo, hi = a, b
    while hi - lo > tol:
        m = 0.5 * (lo + hi)
        if same(fn(m), fa):
            lo = m
        else:
            hi = m
    found = [hi]
    right = np.atleast_1d(fn(hi + tol))
    if not same(right, fb) and hi + tol < b:
        found += _bisect_all(fn, hi + tol, right, b, fb, tol, same)
    return found
