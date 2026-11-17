"""Jones-Faddy quantile T = F^-1(Phi(z)) for per-bus shapes (nu_i, g_i): interchangeable methods.

A method is built once per run (`quantile_method(name)`); `method.for_shapes(nu, g)` returns an object with `.a`, `.b`
(k,) or (1,) and `.T(z)` (n, k), as `copula_sample` needs. Shapes of length 1 apply to every column.
  direct: exact `_jf_from_score` at the sampled points (two betaincinv per value).
  table:  per-shape cubic spline in z on ZGRID from exact values (QuantileTable), rebuilt for each set of shapes
          (the experiments' default before 2026-11-16).
  grid:   one 3-D table over z x (1/nu_L, 1/nu_R), built once (JFGrid); exact outside its z and shape ranges
          (default 1/nu_L, 1/nu_R in [0.03, 0.45], |z| <= 7.5). The experiments' default.
"""
import numpy as np
import scipy.interpolate
import scipy.stats

from lmpsens.distributions import _jf_ab, _jf_cdf_ab, _jf_from_score, _jf_logpdf, jf_moments

ZGRID = np.linspace(-7.5, 7.5, 301)  # normal-score grid of the per-shape quantile and CDF-gradient tables


def _columns(v, k):
    """(k,) per-column values of a length-1 or length-k array."""
    return np.broadcast_to(v if len(v) > 1 else v[0], (k,))


class QuantileTable:
    """Per-bus cubic splines in the normal score z of T_i(z) = F_i^-1(Phi(z)) (Jones-Faddy, shapes nu_i, g_i), on
    ZGRID; points outside the grid are computed exactly. Optionally (gradients=True, one shape for all buses) also
    dF/da / phi(z) and dF/db / phi(z) at T(z), for the scores."""

    def __init__(self, nu, g, gradients=False):
        a, b, _, _ = _jf_ab(np.asarray(nu, float), np.asarray(g, float))
        self.a, self.b = np.atleast_1d(a), np.atleast_1d(b)
        T = _jf_from_score(ZGRID[:, None], self.a[None, :], self.b[None, :])  # (G, k)
        self.c = scipy.interpolate.CubicSpline(ZGRID, T, axis=0).c  # (4, G - 1, k)
        if gradients:
            assert np.allclose(self.a, self.a[0]) and np.allclose(self.b, self.b[0])
            t0 = T[:, 0]
            dFa, dFb = _jf_cdf_ab(t0, self.a[0], self.b[0])
            phi = scipy.stats.norm.pdf(ZGRID)
            self.cg = scipy.interpolate.CubicSpline(ZGRID, np.column_stack([dFa / phi, dFb / phi]), axis=0).c

    @staticmethod
    def _eval(c, z, cols):
        i = np.clip(np.searchsorted(ZGRID, z) - 1, 0, len(ZGRID) - 2)
        dx = z - ZGRID[i]
        cc = c[:, i, cols]
        return ((cc[0] * dx + cc[1]) * dx + cc[2]) * dx + cc[3]

    def T(self, z):
        """(n, k) T_i(z_i)."""
        k = z.shape[1]
        cols = np.broadcast_to(np.arange(k) if self.c.shape[2] > 1 else np.zeros(k, int), z.shape)
        out = self._eval(self.c, z, cols)
        bad = np.abs(z) > ZGRID[-1]
        if bad.any():
            ai = np.broadcast_to(self.a if len(self.a) > 1 else self.a[0], z.shape)[bad]
            bi = np.broadcast_to(self.b if len(self.b) > 1 else self.b[0], z.shape)[bad]
            out[bad] = _jf_from_score(z[bad], ai, bi)
        return out

    def dF_over_phi(self, z):
        """(n, k) each: dF/da / phi(z), dF/db / phi(z) at T(z) (one shape); exact outside the grid."""
        cols0, cols1 = np.zeros(z.shape, int), np.ones(z.shape, int)
        qa, qb = self._eval(self.cg, z, cols0), self._eval(self.cg, z, cols1)
        bad = np.abs(z) > ZGRID[-1]
        if bad.any():
            t_ = _jf_from_score(z[bad], self.a[0], self.b[0])
            dFa, dFb = _jf_cdf_ab(t_, self.a[0], self.b[0])
            ph = scipy.stats.norm.pdf(z[bad])
            qa[bad], qb[bad] = dFa / ph, dFb / ph
        return qa, qb


class _Shapes:
    """Common part of the direct and grid evaluators: a, b (k,) or (1,), and the CDF-gradient spline of
    QuantileTable when gradients=True (one shape), so dF_over_phi is the same for every method."""

    def __init__(self, nu, g, gradients=False):
        a, b, _, _ = _jf_ab(np.asarray(nu, float), np.asarray(g, float))
        self.a, self.b = np.atleast_1d(a), np.atleast_1d(b)
        self._grad = QuantileTable(nu, g, gradients=True) if gradients else None

    def dF_over_phi(self, z):
        return self._grad.dF_over_phi(z)


class DirectShapes(_Shapes):
    def T(self, z):
        """(n, k) T_i(z_i) = F_i^-1(Phi(z_i)), exact."""
        k = z.shape[1]
        return _jf_from_score(z, _columns(self.a, k), _columns(self.b, k))


class Direct:
    name = "direct"

    def for_shapes(self, nu, g, gradients=False):
        return DirectShapes(nu, g, gradients)


class Table:
    name = "table"

    def for_shapes(self, nu, g, gradients=False):
        return QuantileTable(nu, g, gradients)


def _jf_anchors(a, b):
    """T(-1), T(0), T(1) (shape of a), one betaincinv each: the lower tail for z <= 0, the upper for z > 0, as in
    _jf_from_score (which evaluates both tails for every value)."""
    import scipy.special
    p1 = scipy.special.ndtr(-1.0)
    Bm, B0, Bcp = (scipy.special.betaincinv(a, b, p1), scipy.special.betaincinv(a, b, 0.5),
                   scipy.special.betaincinv(b, a, p1))
    sc = np.sqrt(a + b) / 2
    return (sc * (2 * Bm - 1) / np.sqrt(Bm * (1 - Bm)), sc * (2 * B0 - 1) / np.sqrt(B0 * (1 - B0)),
            sc * (1 - 2 * Bcp) / np.sqrt(Bcp * (1 - Bcp)))


def _lagrange(q, q0, h, n, p):
    """p-point Lagrange weights on the uniform nodes q0 + h j (j < n): first index i (m,) and weights (m, p)."""
    i = np.clip(np.floor((q - q0) / h).astype(int) - (p // 2 - 1), 0, n - p)
    x = (q - q0) / h - i
    w = np.empty((len(q), p))
    for j in range(p):
        w[:, j] = np.prod([(x - c) / (j - c) for c in range(p) if c != j], axis=0)
    return i, w


class JFGrid:
    """One table of the Jones-Faddy quantile over z and both tail parameters u_L = 1/nu_L, u_R = 1/nu_R.

    Stored: V = asinh(E), E = (T - T(0)) / (T(1) - T(-1)), and dV/dz (from dT/dz = phi(z) / f(T), exact), on
    z_j (n_z uniform on [-z_max, z_max]) x u_L, u_R nodes uniform in q = log(u + c) on [lo, hi] (c = 0: uniform in u).
    T(0), T(+-1) of each evaluated shape are exact. Evaluation: p-point Lagrange in q_L and q_R, cubic Hermite in z,
    then T = T(0) + (T(1) - T(-1)) sinh(V). Shapes outside [lo, hi]^2 and |z| > z_max are computed exactly.

    Why these choices: raw T moves by tens across shapes (its mean is ~ sqrt(c)(sqrt(a/b) - sqrt(b/a)) / 2 for large
    a, b), so it is centred and scaled first; moment scaling has a pole at u = 1/2 (variance), quantile scaling does
    not. In the tails T ~ C exp(z^2 u / 2), so asinh(E) ~ log 2E is nearly linear in u; the change from Gaussian to
    power-law tail sits at u ~ 1/z^2, which the log(u + c) spacing resolves. standardise ('quantile', 'moment',
    'none') and transform ('asinh', 'none') select the alternatives for comparison. Default range: u from 0.03 (below
    the lightest NYISO zone fit, 0.044; lighter values are rare in the runs and computed exactly) to the 0.45 clip."""

    name = "grid"

    def __init__(self, lo=0.03, hi=0.45, n_shape=40, n_z=201, z_max=7.5, order=6, c=0.01,
                 standardise="quantile", transform="asinh"):
        self.lo, self.hi, self.p, self.c = lo, hi, order, c
        self.standardise, self.transform = standardise, transform
        self.q0, q1 = self._fwd(lo), self._fwd(hi)
        self.hq = (q1 - self.q0) / (n_shape - 1)
        u = self._inv(self.q0 + self.hq * np.arange(n_shape))
        u[0], u[-1] = lo, hi
        self.u, self.n = u, n_shape
        self.z = np.linspace(-z_max, z_max, n_z)
        self.hz, self.z_max = self.z[1] - self.z[0], z_max
        a, b = 0.5 / u[:, None, None], 0.5 / u[None, :, None]
        T = _jf_from_score(self.z, a, b)  # (N, N, n_z)
        dT = np.exp(scipy.stats.norm.logpdf(self.z) - _jf_logpdf(T, a, b)[0])
        loc, scale = self._anchors(a[..., 0], b[..., 0])
        E, dE = (T - loc[..., None]) / scale[..., None], dT / scale[..., None]
        V, D = (np.arcsinh(E), dE / np.sqrt(1 + E**2)) if transform == "asinh" else (E, dE)
        self.G = np.ascontiguousarray(np.stack([V, D], -1))  # (N, N, n_z, 2)

    def _fwd(self, u):
        return np.log(u + self.c) if self.c > 0 else u

    def _inv(self, q):
        return np.exp(q) - self.c if self.c > 0 else q

    def _anchors(self, a, b):
        """Centre and scale (shape of a): T(0), T(1) - T(-1); or mean, sd; or 0, 1."""
        if self.standardise == "quantile":
            tm, t0, tp = _jf_anchors(a, b)
            return t0, tp - tm
        if self.standardise == "moment":
            m, s, _, _ = jf_moments(a, b)
            return m, s
        return np.zeros(np.shape(a)), np.ones(np.shape(a))

    def for_shapes(self, nu, g, gradients=False):
        return GridShapes(self, nu, g, gradients)


class GridShapes(_Shapes):
    """JFGrid evaluator for shapes (k,) or (1,); the shape interpolation is done once per T call, over the z nodes
    that call needs."""

    def __init__(self, grid, nu, g, gradients=False):
        super().__init__(nu, g, gradients)
        self.grid = grid
        uL, uR = 0.5 / self.a, 0.5 / self.b
        tol = 1e-12
        self.inside = (uL >= grid.lo - tol) & (uL <= grid.hi + tol) & (uR >= grid.lo - tol) & (uR <= grid.hi + tol)
        j = np.flatnonzero(self.inside)
        self.j = j
        if len(j):
            self.loc, self.scale = grid._anchors(self.a[j], self.b[j])
            self.iL, self.wL = _lagrange(grid._fwd(np.clip(uL[j], grid.lo, grid.hi)), grid.q0, grid.hq, grid.n, grid.p)
            self.iR, self.wR = _lagrange(grid._fwd(np.clip(uR[j], grid.lo, grid.hi)), grid.q0, grid.hq, grid.n, grid.p)

    def _collapse(self, z0, z1):
        """(m, z1 - z0, 2) V and dV/dz on z nodes z0..z1-1 at the m in-range shapes: sum_pq wL_p wR_q G[iL+p, iR+q]."""
        gr, p, m = self.grid, self.grid.p, len(self.j)
        r = np.arange(p)
        blk = gr.G[(self.iL[:, None] + r)[:, :, None], (self.iR[:, None] + r)[:, None, :], z0:z1]  # (m, p, p, nz, 2)
        w = (self.wL[:, :, None] * self.wR[:, None, :]).reshape(m, 1, p * p)
        return np.matmul(w, blk.reshape(m, p * p, -1)).reshape(m, z1 - z0, 2)

    def T(self, z):
        """(n, k) T_i(z_i): grid for in-range shapes and |z| <= z_max, exact otherwise."""
        gr = self.grid
        n, k = z.shape
        a, b = _columns(self.a, k), _columns(self.b, k)
        out = np.empty(z.shape)
        col_of = np.full(len(self.a), -1)
        col_of[self.j] = np.arange(len(self.j))
        cm = col_of[np.arange(k)] if len(self.a) > 1 else np.full(k, col_of[0])  # (k,) row of the collapsed table
        use = (cm >= 0)[None, :] & (np.abs(z) <= gr.z_max)
        if use.any():
            zi = z[use]
            ci = np.broadcast_to(cm, z.shape)[use]
            cell = np.clip(((zi + gr.z_max) / gr.hz).astype(int), 0, len(gr.z) - 2)
            z0, z1 = cell.min(), cell.max() + 2
            VD = self._collapse(z0, z1)
            t = (zi - gr.z[cell]) / gr.hz
            c_ = cell - z0
            t2, t3 = t * t, t * t * t
            v = ((2 * t3 - 3 * t2 + 1) * VD[ci, c_, 0] + (t3 - 2 * t2 + t) * gr.hz * VD[ci, c_, 1]
                 + (3 * t2 - 2 * t3) * VD[ci, c_ + 1, 0] + (t3 - t2) * gr.hz * VD[ci, c_ + 1, 1])
            e = np.sinh(v) if gr.transform == "asinh" else v
            out[use] = self.loc[ci] + self.scale[ci] * e
        rest = ~use
        if rest.any():
            out[rest] = _jf_from_score(z[rest], np.broadcast_to(a, z.shape)[rest], np.broadcast_to(b, z.shape)[rest])
        return out


METHODS = {"direct": Direct, "table": Table, "grid": JFGrid}


def quantile_method(name, **kw):
    """The quantile method `name` ('direct', 'table' or 'grid'); kw go to its constructor (JFGrid options)."""
    return METHODS[name](**kw)
