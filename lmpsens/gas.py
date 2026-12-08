"""Scores of the unit-variance Student-t log density for score-driven (GAS) updates."""
import numpy as np

U_MAX = 0.45   # keep nu = 1/u above 2 (unit-variance t needs nu > 2)


def t_scores(y, u):
    """Scores (n,) of log f for the unit-variance Student-t (1/nu = u; Gaussian as u -> 0) at standardised residual
    y = (x - mu)/sd, plus the Fisher information (n,) of each parameter.
    sc_y   = d log f / d(mu/sd)  = (nu+1)/(nu-2) * y/(1+q),  q = y^2/(nu-2)
    sc_ls  = d log f / d log sd  = -1 + (nu+1) q/(1+q)
    info_y = nu(nu+1)/((nu+3)(nu-2)),  info_ls = 2 nu/(nu+3)  (per observation).
    Returns (sc_y, sc_ls, info_y, info_ls)."""
    nu = 1.0 / np.clip(u, 1e-6, U_MAX)
    q = y ** 2 / (nu - 2)
    sc_y = (nu + 1) / (nu - 2) * y / (1 + q)
    sc_ls = -1 + (nu + 1) * q / (1 + q)
    return sc_y, sc_ls, nu * (nu + 1) / ((nu + 3) * (nu - 2)), 2 * nu / (nu + 3)
