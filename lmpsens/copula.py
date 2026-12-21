"""Gaussian copula with Jones-Faddy skew-t marginals: shape clipping, the quantile method, sampling and score parts."""
from lmpsens.distributions import _jf_ab
from lmpsens.distributions import _jf_cdf_ab
from lmpsens.distributions import _jf_logpdf
from lmpsens.distributions import jf_moments
from lmpsens.quantile import quantile_method
import numpy as np


def clip_shape(inv_nu, g, lo=0.002, hi=0.45):
    """Clip so that 1/nu_L = 1/nu - g/2 and 1/nu_R = 1/nu + g/2 lie in [lo, hi] (finite variance, nu_L,R <= 500):
    g first to |g| <= 2 (hi - lo) ... then 1/nu into [lo + |g|/2, hi - |g|/2]. Returns inv_nu, g, clipped (bool)."""
    g2 = np.clip(g, -(hi - lo), hi - lo)
    u2 = np.clip(inv_nu, lo + np.abs(g2) / 2, hi - np.abs(g2) / 2)
    return u2, g2, (u2 != inv_nu) | (g2 != g)


# Quantile method for T_i(z) (lmpsens.quantile: 'direct', 'table', 'grid' or 'grid-v1'), chosen once per run with
# --quantile; every per-shape evaluator in this module and its importers comes from shape_table. Default 'grid' (since
# 2026-11-16; 'table' before, which reproduces earlier runs; the grid's shape range grew to the whole clip box on
# 2026-11-17, and 'grid-v1' is the grid of 2026-11-16), built on first use so importing this module stays cheap.
QUANTILE_DEFAULT = "grid"


QUANTILE = None


def set_quantile(name, **kw):
    """Select the quantile method used by shape_table (built once here; the grid takes ~1.6 s)."""
    global QUANTILE
    QUANTILE = quantile_method(name, **kw)


def shape_table(nu, g, gradients=False):
    """Evaluator of T_i(z) = F_i^-1(Phi(z)) for shapes nu, g (k,) or (1,), by the selected method: .a, .b, .T(z)
    (n, k), and .dF_over_phi(z) when gradients=True (one shape)."""
    if QUANTILE is None:
        set_quantile(QUANTILE_DEFAULT)
    return QUANTILE.for_shapes(nu, g, gradients)


def marg(m, cols=None):
    """Per-bus marginal location and scale (loc, scale) (k,) of the standardised marginal, in sd units: the zone fit's own
    mean and sd (m["fit_mean"], m["fit_sd"], set by experiments.grid_cases.build_model), else (0, 1) (moment-matched)."""
    k = len(m["sd"])
    loc, scale = np.asarray(m.get("fit_mean", np.zeros(k)), float), np.asarray(m.get("fit_sd", np.ones(k)), float)
    return (loc, scale) if cols is None else (loc[cols], scale[cols])


def std_err(x, b, s, sd, loc=0.0, scale=1.0):
    """Unit-moment standardised errors e = ((x - b sd) / sd - loc) / (s scale) (n, k) of errors x (n, k) MW: the inverse
    of x = b sd + sd (loc + s scale e), e = (T - m) / st, as jf_parts expects."""
    return ((x - b * sd) / sd - loc) / (s * scale)


def copula_sample(w, b, s, sd, R, table, loc=0.0, scale=1.0):
    """Errors (n, k) MW from standard normals w (n, k): z = w L^T (L L^T = R), x = b sd + sd (loc + s scale (T(z) - m) / st),
    loc, scale (k,) the fitted marginal's mean and sd in sd units (marg); s multiplies the deviation at fixed mean
    (b + loc) sd. Returns x, z, T."""
    z = w @ np.linalg.cholesky(R).T
    T = table.T(z)
    m_, st, _, _ = jf_moments(table.a, table.b)
    return b * sd + sd * (loc + s * scale * (T - m_) / st), z, T


def copula_score_parts(z, T, R, nu, g, qab=None, scale=1.0):
    """Per-bus scores (n, k) at theta0 (b = 0, s = 1) of the copula model with marginal shapes nu, g (k,), from the
    normal scores z and Jones-Faddy values T (n, k), x = b sd + sd (loc + s scale r) as in copula_sample (loc enters
    only the bias score). h = d log p / d T = u f / phi + d_T log f, u = z - R^-1 z;
    bias b_i: -st h / scale;  log s_i: -st r h - 1 (r = (T - m) / st);
    rho_ij: (R^-1 z)_i (R^-1 z)_j - (R^-1)_ij (not here);
    1/nu_i and g_i: h dT + u (dF/da da + dF/db db) / phi + d_a log f da + d_b log f db + dst / st, with
    da, db = J (dnu, dg), dnu = -nu^2 d(1/nu), dT = dm + dst r. qab = (dF/da / phi, dF/db / phi) or None (exact).
    Returns dict bias, spread, tail, skew (n, k) and Rz (n, k)."""
    a, b, ja, jb = _jf_ab(np.asarray(nu, float), np.asarray(g, float))
    m_, st, dm, ds = jf_moments(a, b)
    Rinv = np.linalg.inv(R)
    Rz = z @ Rinv
    u = z - Rz
    logf, ft, fa, fb = _jf_logpdf(T, a, b)
    logphi = -0.5 * z**2 - 0.5 * np.log(2 * np.pi)
    h = u * np.exp(logf - logphi) + ft
    r = (T - m_) / st
    if qab is None:
        dFa, dFb = _jf_cdf_ab(T, a, b)
        qab = (dFa * np.exp(-logphi), dFb * np.exp(-logphi))
    out = {"bias": -st * h / scale, "spread": -st * r * h - 1, "Rz": Rz}
    for name, (dab_a, dab_b) in (("tail", (ja[0] * -np.asarray(nu, float) ** 2, jb[0] * -np.asarray(nu, float) ** 2)),
                                 ("skew", (ja[1], jb[1]))):
        dmt, dst = dm[0] * dab_a + dm[1] * dab_b, ds[0] * dab_a + ds[1] * dab_b
        out[name] = (h * (dmt + dst * r) + u * (qab[0] * dab_a + qab[1] * dab_b) + fa * dab_a + fb * dab_b
                     + dst / st)
    return out
