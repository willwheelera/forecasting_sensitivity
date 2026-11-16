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
many samples; the log density stays exact.
"""

from functools import lru_cache

import numpy as np

from lmpsens.distributions import _jf_ab, _jf_from_score, _jf_logpdf, _jf_normal_score, jf_moments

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
    terms = [np.full(len(E), np.log1p(-alpha))]
    for c, p_m in zip(comps, pi):
        if p_m <= 0:
            continue
        ic = pos[c]
        d = zq[:, ic] - zp[:, ic]
        v = d @ Rinv[c, :]  # (n, k)
        lr = -(zfull * v).sum(1) - 0.5 * (v[:, c] * d).sum(1) + marg[:, ic].sum(1)
        terms.append(np.log(alpha * p_m) + lr)
    return -np.logaddexp.reduce(np.column_stack(terms), axis=1)


def mixture_log_weight(e, z_p, Rinv, cols, shape_p, shape_q, alpha, pi):
    """Defensive mixture q = (1 - alpha) p + alpha sum_j pi_j q_j, q_j = p with shape_q at column cols[j] only.
    Returns log p(x) / q(x) (n,), bounded above by -log(1 - alpha). e (n, s) standardised errors at cols, z_p (n, k)
    normal scores of x under p (at all columns), shape_p / shape_q (nu, g) each (s,), pi (s,) summing to 1."""
    nu_p, g_p = (np.broadcast_to(np.asarray(v, float), len(cols)) for v in shape_p)
    nu_q, g_q = (np.broadcast_to(np.asarray(v, float), len(cols)) for v in shape_q)
    lr = np.column_stack([copula_log_ratio(e[:, [j]], z_p, Rinv, [c], (nu_q[j], g_q[j]), (nu_p[j], g_p[j]))
                          for j, c in enumerate(cols)])  # log q_j / p, (n, s)
    top = np.maximum(lr.max(1), 0.0)
    mix = (1 - alpha) * np.exp(-top) + alpha * (np.exp(lr - top[:, None]) * pi).sum(1)
    return -(top + np.log(mix))
