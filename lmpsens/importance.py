"""Importance weights between Gaussian-copula Jones-Faddy (skew-t) error models that differ in marginal shape.

Model: x_i = mu_i + sigma_i e_i, e_i = (T_i - m_i) / st_i the standardised Jones-Faddy variable with shapes
(nu_i, g_i), T_i = F_i^-1(Phi(z_i)), z ~ N(0, R) (lmpsens.distributions.GaussianCopulaSkewT). Two such models
with the same mu, sigma and R that differ in shape only at a set of columns S have the joint log-density ratio

    log p(x) / q(x) = -1/2 (z_p + z_q)^T R^-1 (z_p - z_q) + 1/2 sum_S (z_p,i^2 - z_q,i^2)
                      + sum_S [log f_p,i(T_p,i) + log st_p,i - log f_q,i(T_q,i) - log st_q,i],

with T_.,i = m_.,i + st_.,i e_i and z_.,i = Phi^-1(F_.,i(T_.,i)); outside S, z_p = z_q and every term cancels.
The copula term stays because moving a marginal's shape moves that bus's normal score z_i.

The normal score z = Phi^-1(F(T)) needs the incomplete beta and dominates the cost. With table=True it comes from a
per-shape interpolation table (ScoreTable, cached on (nu, g)), worthwhile only when few distinct shapes are reused over
many samples; the log density stays exact. mixture_log_weight_latent (every run since 2026-11-17, fixed or drawn
shapes) takes the normal scores from the JF quantile grid instead (lmpsens.quantile.GridShapes): the score of the
model a cell was drawn from is its latent z, the other model's by inverting the grid (Z_at). To reweight the same
samples to other mixtures (settings studies), latent_p_scores gives p's scores once and mixture_log_weight_reweight
each other mixture's weights by inverting the grid in every cell.
"""

from functools import lru_cache

import numpy as np

from lmpsens.distributions import _jf_ab, _jf_from_score, _jf_logf, _jf_logpdf, _jf_normal_score, jf_moments

# normal-score nodes of ScoreTable; spacing 0.025 keeps |dz| < 2e-7 down to nu = 3 (0.05: 2e-6, error ~ h^4)
ZGRID = np.linspace(-7.5, 7.5, 601)


class ScoreTable:
    """z(e) = Phi^-1(F(m + st e)) for one shape (nu, g), e the standardised error: a cubic Hermite spline in e through
    nodes e_j = (F^-1(Phi(ZGRID_j)) - m) / st (G,), with node values z_j = Phi^-1(F(T_j)) recomputed by the exact
    forward map and exact slopes dz/de = st f(T) / phi(z). Covers [e_0, e_{G-1}] only; callers do the rest exactly."""

    def __init__(self, nu, g):
        import scipy.interpolate
        import scipy.stats
        a, b, _, _ = _jf_ab(float(nu), float(g))
        m, st, _, _ = jf_moments(a, b)
        T = _jf_from_score(ZGRID, a, b)
        z = _jf_normal_score(T, a, b)  # nodes consistent with the exact forward map, not the inverse
        self.e = (T - m) / st
        assert np.all(np.diff(self.e) > 0)
        slope = st * np.exp(_jf_logpdf(T, a, b)[0] - scipy.stats.norm.logpdf(z))
        self.spline = scipy.interpolate.CubicHermiteSpline(self.e, z, slope)
        self.lo, self.hi = self.e[0], self.e[-1]

    def __call__(self, e):
        """z (shape of e); values outside [lo, hi] are meaningless and must be replaced by the caller."""
        return self.spline(e)


@lru_cache(maxsize=64)
def score_table(nu, g):
    """Cached ScoreTable for the shape (nu, g) (floats)."""
    return ScoreTable(nu, g)


def _table_score(e, T, a, b, nu, g):
    """Normal scores (n, s) of e (n, s) at T = m + st e: ScoreTable per distinct (nu_j, g_j) column shape, and the exact
    _jf_normal_score (same T, a, b, so bitwise equal to the exact path) beyond each table's ends."""
    s = e.shape[-1]
    nu, g = np.broadcast_to(nu, s), np.broadcast_to(g, s)
    z = np.empty(e.shape)
    out = np.zeros(e.shape, bool)
    for nu_j, g_j in set(zip(nu.tolist(), g.tolist())):
        cols = np.flatnonzero((nu == nu_j) & (g == g_j))
        tab = score_table(nu_j, g_j)
        ec = e[..., cols]
        z[..., cols] = tab(ec)
        out[..., cols] = (ec < tab.lo) | (ec > tab.hi)
    if out.any():
        A, B = np.broadcast_to(a, e.shape), np.broadcast_to(b, e.shape)
        z[out] = _jf_normal_score(T[out], A[out], B[out])
    return z


def jf_parts(e, nu, g, table=False):
    """Standardised errors e (n, s) under shapes nu, g (s,): T (n, s), normal scores z (n, s), and
    log f(T) + log st (n, s), the log density of e. table=True takes z from cached per-shape ScoreTables (exact beyond
    the table ends); for shapes reused over many samples only, since each new shape builds a table."""
    nu, g = np.asarray(nu, float), np.asarray(g, float)
    a, b, _, _ = _jf_ab(nu, g)
    m, st, _, _ = jf_moments(a, b)
    T = m + st * e
    z = _table_score(e, T, a, b, nu, g) if table else _jf_normal_score(T, a, b)
    return T, z, _jf_logpdf(T, a, b)[0] + np.log(st)


def copula_log_ratio(e, z_base, Rinv, cols, shape_num, shape_den):
    """log num(x) / den(x), (n,), for two copula models equal except for the shapes at `cols` (s,).

    e (n, s): standardised errors (x - mu) / sigma at cols; z_base (n, k): normal scores of x under any model that
    agrees with both outside cols (values at cols are ignored); Rinv (k, k) = R^-1; shape_num, shape_den: (nu, g),
    each (s,) or scalar."""
    _, z_n, lf_n = jf_parts(e, *shape_num)
    _, z_d, lf_d = jf_parts(e, *shape_den)
    d = z_n - z_d  # (n, s)
    zsum = 2.0 * z_base
    zsum[:, cols] = z_n + z_d
    quad = -0.5 * np.einsum("ni,ni->n", zsum, d @ Rinv[cols, :])
    return quad + 0.5 * (z_n**2 - z_d**2).sum(1) + (lf_n - lf_d).sum(1)


def _log_weight_from_components(L, alpha):
    """log p / q (n,) for q = (1 - alpha) p + sum_m exp(L_m) p, from L (n, M) = log(alpha pi_m) + log(q_m / p) per
    component: -log((1 - alpha) + sum_m exp(L_m)), factored by the largest term (at most -log(1 - alpha))."""
    top = np.maximum(L.max(1, initial=-np.inf), np.log1p(-alpha))
    top = np.where(np.isfinite(top), top, 0.0)  # alpha = 1 with every L = -inf: the sum is 0, weight +inf
    with np.errstate(divide="ignore"):
        return -(top + np.log((1 - alpha) * np.exp(-top) + np.exp(L - top[:, None]).sum(1)))


def mixture_log_weight_sets(E, z_p, Rinv, comps, shape_p, shape_q, alpha, pi, table=False):
    """Defensive mixture q = (1 - alpha) p + alpha sum_m pi_m q_m, q_m = p with shape_q at the columns comps[m].
    Returns log p(x) / q(x) (n,), at most -log(1 - alpha). E (n, k) standardised errors (x - mu) / sigma (only
    the columns in comps are read), z_p (n, k) normal scores of x under p (columns in comps are recomputed from E),
    shape_p / shape_q (nu (k,), g (k,)), comps a list of M int arrays, pi (M,) summing to 1.
    Per component, with d = z_qm - z_p on its columns c: log q_m / p = -(z_p . R^-1 d) - d R^-1_cc d / 2
    + sum_c [(z_q^2 - z_p^2) / 2 + log f_q + log st_q - log f_p - log st_p].
    table=True: normal scores from cached ScoreTables (see jf_parts); for fixed shapes only."""
    nu_p, g_p = (np.asarray(v, float) for v in shape_p)
    nu_q, g_q = (np.asarray(v, float) for v in shape_q)
    U = np.unique(np.concatenate(comps))
    pos = np.full(len(nu_p), -1)
    pos[U] = np.arange(len(U))
    _, zq, lq = jf_parts(E[:, U], nu_q[U], g_q[U], table)
    _, zp, lp = jf_parts(E[:, U], nu_p[U], g_p[U], table)
    zfull = np.array(z_p, float, copy=True)
    zfull[:, U] = zp
    marg = 0.5 * (zq**2 - zp**2) + lq - lp  # (n, |U|)
    terms = []
    for c, p_m in zip(comps, pi):
        if p_m <= 0:
            continue
        ic = pos[c]
        d = zq[:, ic] - zp[:, ic]
        v = d @ Rinv[c, :]  # (n, k)
        lr = -(zfull * v).sum(1) - 0.5 * (v[:, c] * d).sum(1) + marg[:, ic].sum(1)
        terms.append(np.log(alpha * p_m) + lr)
    return _log_weight_from_components(np.column_stack(terms), alpha)


def component_cells(comp, comps):
    """Columns U = the union of comps (sorted, (u,)) and the mask H (n, u) of cells drawn from a heavier component:
    H[i, j] = sample i's component comp_i (0 = p, m + 1 = q_m) has column U_j."""
    U = np.unique(np.concatenate(comps))
    member = np.zeros((len(comps) + 1, len(U)), bool)
    for mi, c in enumerate(comps):
        member[mi + 1, np.searchsorted(U, c)] = True
    return U, member[comp]


def mixture_log_weight_latent(E, z, comp, Rinv, comps, ev_p, ev_q, alpha, pi):
    """log p(x) / q(x) (n,) for the defensive mixture of mixture_log_weight_sets, from the latent normal scores the
    samples were drawn with instead of recomputing both models' scores exactly.

    E (n, k) standardised errors, z (n, k) latent scores (E = (T(z) - m) / st under the model each cell was drawn
    from: q's shape in the cells of a heavier component's columns, p's elsewhere), comp (n,) component (0 = p,
    m + 1 = q_m), ev_p / ev_q: quantile-grid evaluators (lmpsens.quantile.GridShapes: .a, .b, .Z_at) of p's and q's
    shapes at the columns U of component_cells, in U's order. In each cell of U the drawing model's score is z itself;
    the other model's is Z_at at its T = m + st e, the inverse of the grid draw (exact for shapes outside the grid and
    beyond its z range). log f in closed form (_jf_logf). Same formula as mixture_log_weight_sets, with
    z_full R^-1 restricted to U computed once and the per-component sums of its linear terms as one matrix product."""
    U, H = component_cells(comp, comps)
    zp, lp = latent_p_scores(E, z, U, H, ev_p)
    zq, lq = _grid_scores(E, U, ev_q, z, ~H)
    return _mixture_from_scores(z, U, zp, lp, zq, lq, Rinv, comps, alpha, pi)


def _grid_scores(E, U, ev, z=None, cells=None):
    """Normal scores (n, u) and log densities log f + log st (n, u) of E[:, U] under the shapes of the grid evaluator
    ev (U's order): Z_at in the flat cells `cells` (n, u) bool (all if None), the latent z[:, U] elsewhere."""
    u = len(U)
    m, st, _, _ = jf_moments(ev.a, ev.b)
    T = m + st * E[:, U]
    if cells is None:
        zs = ev.Z_at(T.ravel(), np.tile(np.arange(u), len(T))).reshape(T.shape)
    else:
        zs = np.ascontiguousarray(z[:, U])  # a copy; ravel() must be a view
        o = np.flatnonzero(cells)
        zs.ravel()[o] = ev.Z_at(T.ravel()[o], o % u)
    # F underflows to 0 or 1 (score -+inf) far in a light tail (1/nu_L,R near 0.002) under the model a cell was not
    # drawn from; +-38.5 is beyond every finite double score (ndtri(5e-324) = -38.47), so the weight stays finite
    # (and tiny when R^-1_ii > 1) instead of inf - inf
    np.clip(zs, -38.5, 38.5, out=zs)
    return zs, _jf_logf(T, ev.a, ev.b) + np.log(st)


def latent_p_scores(E, z, U, H, ev_p):
    """p's normal scores (n, u) and log densities (n, u) at the columns U from latent scores: z itself where the cell
    was drawn from p (~H), Z_at of p's grid evaluator ev_p (U's order) in the heavier cells H (n, u)."""
    return _grid_scores(E, U, ev_p, z, H)


def mixture_log_weight_reweight(E, z, U, zp, lp, Rinv, comps, ev_q, alpha, pi):
    """log p(x) / q(x) (n,) for a defensive mixture q (alpha, pi, heavier shapes ev_q at the columns U) other than the
    one the samples were drawn from: p's scores and log densities zp, lp (n, u) at U (latent_p_scores, shared by every
    q), q's from Z_at in every cell of U. z (n, k): latent scores (only the columns outside U are read)."""
    zq, lq = _grid_scores(E, U, ev_q)
    return _mixture_from_scores(z, U, zp, lp, zq, lq, Rinv, comps, alpha, pi)


def _mixture_from_scores(z, U, zp, lp, zq, lq, Rinv, comps, alpha, pi):
    """log p / q (n,) of the defensive mixture from both models' normal scores and log densities (n, u) at U; z (n, k)
    p's scores outside U."""
    u = len(U)
    marg = 0.5 * (zq**2 - zp**2) + lq - lp  # (n, u)
    zfull = np.array(z, float, copy=True)
    zfull[:, U] = zp
    d = zq - zp
    use = [mi for mi, p_m in enumerate(pi) if p_m > 0]
    ind = np.zeros((u, len(use)))
    for col, mi in enumerate(use):
        ind[np.searchsorted(U, comps[mi]), col] = 1.0
    # log q_m / p for every used component (n, M): the terms linear in d and marg as one product with the
    # column-membership matrix, the quadratic d R^-1_cc d per component
    L = (marg - (zfull @ Rinv[U, :].T) * d) @ ind
    for col, mi in enumerate(use):
        c = comps[mi]
        dc = d[:, np.searchsorted(U, c)]
        L[:, col] -= 0.5 * ((dc @ Rinv[np.ix_(c, c)]) * dc).sum(1)
    L += np.log(alpha * np.asarray(pi)[use])
    return _log_weight_from_components(L, alpha)


def mixture_log_weight(e, z_p, Rinv, cols, shape_p, shape_q, alpha, pi):
    """Defensive mixture q = (1 - alpha) p + alpha sum_j pi_j q_j, q_j = p with shape_q at column cols[j] only.
    Returns log p(x) / q(x) (n,), bounded above by -log(1 - alpha). e (n, s) standardised errors at cols, z_p (n, k)
    normal scores of x under p (at all columns), shape_p / shape_q (nu, g) each (s,), pi (s,) summing to 1."""
    nu_p, g_p = (np.broadcast_to(np.asarray(v, float), len(cols)) for v in shape_p)
    nu_q, g_q = (np.broadcast_to(np.asarray(v, float), len(cols)) for v in shape_q)
    lr = np.column_stack([copula_log_ratio(e[:, [j]], z_p, Rinv, [c], (nu_q[j], g_q[j]), (nu_p[j], g_p[j]))
                          for j, c in enumerate(cols)])  # log q_j / p, (n, s)
    with np.errstate(divide="ignore"):  # a zero pi_j is a component of weight 0
        return _log_weight_from_components(lr + np.log(alpha * np.asarray(pi, float)), alpha)


def copula_logdens(x, b, s, sd, nu, g, Rinv, loc=0.0, scale=1.0):
    """Log density (n,) of the Gaussian-copula Jones-Faddy model x = b sd + sd (loc + s scale e), e standardised
    JF(nu, g) per column (loc, scale: lmpsens.copula.marg), up to the constant -log|R| / 2 (the same for every model with
    this R, so differences between models are exact). x (n, k) MW; b, s, sd, nu, g, loc, scale (k,); Rinv (k, k). With z
    the normal scores of e: log p = -z^T R^-1 z / 2 + sum z^2 / 2 + sum (log f(e) - log(s scale sd)).
    Returns log p (n,), z (n, k) (scores clipped to +-38.5)."""
    e = ((x - b * sd) / sd - loc) / (s * scale)
    _, z, lf = jf_parts(e, nu, g)
    z = np.clip(z, -38.5, 38.5)  # as _grid_scores: beyond every finite double score, keeps the density finite where a score is +-inf
    return -0.5 * np.einsum("ni,ni->n", z @ Rinv, z) + 0.5 * (z**2).sum(1) + (lf - np.log(s * scale * sd)).sum(1), z


def defensive_log_weight(log_g_over_p, alpha):
    """log w (n,), w = p / q for q = alpha p + (1 - alpha) g, from log g / p (n,): w = 1 / (alpha + (1 - alpha) g / p) <= 1 / alpha."""
    with np.errstate(divide="ignore"):  # alpha = 1: log1p(-1) = -inf, w = 1
        return -np.logaddexp(np.log(alpha), np.log1p(-alpha) + log_g_over_p)


def weighted_tail_mean(w, lam, c):
    """Ratio estimate of T = E_p[lambda | lambda > c] from samples of q with weights w = p / q (n, ...), lam (n, ...):
    T = c + sum w (lam - c)+ / sum w 1{lam > c}, and its delta-method variance per sample (var(T) = s2 / n):
    s2 = var_i(w_i ((lam_i - c)+ - (T - c) 1{lam_i > c})) / Pbar^2, Pbar = mean(w 1{lam > c}). Reduces axis 0. NaN if no exceeder.
    Returns T, s2, k (raw count of exceeders)."""
    ex = lam > c
    E, P = w * np.maximum(lam - c, 0.0), w * ex
    with np.errstate(divide="ignore", invalid="ignore"):
        d = E.sum(0) / P.sum(0)
        s2 = (E - d * P).var(0, ddof=1) / P.mean(0) ** 2
    k = ex.sum(0)
    return np.where(k > 0, c + d, np.nan), np.where(k > 0, s2, np.nan), k
