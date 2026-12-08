"""Scoring of predictive Student-t distributions of forecast errors, with a day bootstrap."""
import numpy as np
import scipy.stats

from lmpsens.distributions import t_logconst


def t_unit_logconst(nu):
    """Log normalising constant (elementwise) of the unit-variance Student-t (scale sqrt((nu - 2)/nu)):
    log G((nu+1)/2) - log G(nu/2) - log(pi (nu - 2)) / 2 = t_logconst(nu) - log1p(-2/nu) / 2, without the cancellation
    of the gammaln difference at large nu."""
    return t_logconst(nu) - 0.5 * np.log1p(-2 / nu)


def t_logpdf(x, mu, sd, u):
    """Log density (n,) of the Student-t with mean mu, standard deviation sd and 1/nu = u (Gaussian where u == 0).
    All arguments (n,). Unit-variance t has scale sqrt((nu-2)/nu); log f = log g((x-mu)/sd) - log sd.
    The constant is t_unit_logconst (stable at any nu; u ~ 1e-17 from round-off is the Gaussian to rounding)."""
    z2 = ((x - mu) / sd) ** 2
    nu = 1 / np.where(u > 0, u, 0.25)
    c = t_unit_logconst(nu)
    lt = c - (nu + 1) / 2 * np.log1p(z2 / (nu - 2))
    lg = -0.5 * np.log(2 * np.pi) - 0.5 * z2
    return np.where(u > 0, lt, lg) - np.log(sd)


def t_ppf(p, mu, sd, u):
    """Quantile (n,) at probability p (scalar) of the same distribution: mu + sd * q, q the unit-variance quantile."""
    nu = 1 / np.where(u > 0, u, 0.25)
    q = np.where(u > 0, scipy.stats.t.ppf(p, nu) * np.sqrt((nu - 2) / nu), scipy.stats.norm.ppf(p))
    return mu + sd * q


def day_sums(x, mu, sd, u, day, zone, n_days, n_zones, level=0.9):
    """Per (zone, day) sums (3, Z, D) of squared residual (x - mu)^2, log density, and 1{x in central `level` interval}
    plus counts (Z, D). x, mu, sd, u, day, zone are (n,); day and zone are integer indices."""
    lo, hi = t_ppf((1 - level) / 2, mu, sd, u), t_ppf((1 + level) / 2, mu, sd, u)
    vals = np.stack([(x - mu) ** 2, t_logpdf(x, mu, sd, u), ((x >= lo) & (x <= hi)).astype(float)])
    out = np.zeros((3, n_zones, n_days))
    for k in range(3):
        np.add.at(out[k], (zone, day), vals[k])
    cnt = np.zeros((n_zones, n_days))
    np.add.at(cnt, (zone, day), 1.0)
    return out, cnt


def metrics(sums, cnt):
    """(rmse, mean log density, coverage) from summed day sums (3, ...) and counts (...)."""
    return np.sqrt(sums[0] / cnt), sums[1] / cnt, sums[2] / cnt


def day_weights(n_days, n_boot, rng):
    """Multinomial counts (n_boot, D) of resampling the D days with replacement."""
    return rng.multinomial(n_days, np.full(n_days, 1 / n_days), size=n_boot).astype(float)
