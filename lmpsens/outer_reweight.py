"""Reweight stored outer draws z (n, D) of a nested run to a new Gaussian outer law.

The draws came from N(0, I), possibly stratified (stratum h has probability W_h and n_h draws, so the sampling
density is q(z) = N(z; 0, I) n_h / (n W_h)). The new law is N(mu_z, Sigma_z) in the same latent coordinates.
Only outer weights change; per-draw conditional means Qbar (n,) and inner variances s2R (n,) are reused.
"""
import numpy as np

from lmpsens import outer_is


def latent_gauss(A, m0, m1, Sigma1):
    """(mu_z, Sigma_z) of the law of z when p = m0 + A z (affine, pre-clip) is N(m1, Sigma1): A (D, D)."""
    Ai = np.linalg.inv(A)
    return Ai @ (m1 - m0), Ai @ Sigma1 @ Ai.T


def log_gauss(z, mu, Sigma):
    """log N(z; mu, Sigma) for z (n, D)."""
    d = z - mu
    L = np.linalg.cholesky(Sigma)
    y = np.linalg.solve(L, d.T)
    return -0.5 * (y**2).sum(0) - np.log(np.diag(L)).sum() - 0.5 * z.shape[1] * np.log(2 * np.pi)


def log_sampling(z, stratum=None, Wh=None):
    """log q(z) (n,) of the stored design: plain N(0, I), or stratified with n_h counted from `stratum` (n,)."""
    lq = outer_is.log_std_normal(z)
    if stratum is None:
        return lq
    nh = np.bincount(stratum, minlength=len(Wh))
    return lq + np.log(nh[stratum] / (len(z) * np.asarray(Wh)[stratum]))


def gauss_weights(z, mu, Sigma, stratum=None, Wh=None):
    """Normalised weights (n,) = N(z; mu, Sigma) / q(z)."""
    return outer_is.norm_weights(log_gauss(z, mu, Sigma) - log_sampling(z, stratum, Wh))


def nested_stats(Qbar, s2R, w):
    """(nested mean, nested sd with inner noise removed) for normalised weights w; sd = nan if variance < 0."""
    v = outer_is.sigma_dist2(Qbar, np.sqrt(s2R), w)  # sigma_dist2 takes the inner se, s2R is its square
    return outer_is.wmean(Qbar, w), np.sqrt(v) if v > 0 else np.nan


def ess(w):
    """Kish effective sample size 1 / sum w^2."""
    return 1.0 / float(w @ w)


def boot_stats(Qbar, s2R, logw, rng, nboot=500, stratum=None):
    """Bootstrap se of (mean, sd): resample draws (within strata if given), renormalise logw. Returns (2,)."""
    n = len(Qbar)
    out = np.empty((nboot, 2))
    groups = [np.arange(n)] if stratum is None else [np.flatnonzero(stratum == h) for h in np.unique(stratum)]
    for b in range(nboot):
        idx = np.concatenate([rng.choice(g, len(g)) for g in groups])
        out[b] = nested_stats(Qbar[idx], s2R[idx], outer_is.norm_weights(logw[idx]))
    return np.nanstd(out, axis=0, ddof=1)


def lighter_tail(Sigma0, Sigma1):
    """(min eigenvalue of Sigma0 - Sigma1, per-coordinate sd ratio sqrt(diag Sigma1 / diag Sigma0)).
    The weight N1/N0 is bounded iff Sigma0 - Sigma1 is PSD (with equal means); the ratio is the marginal view."""
    ev = np.linalg.eigvalsh(0.5 * (Sigma0 - Sigma1 + (Sigma0 - Sigma1).T))
    return float(ev[0]), np.sqrt(np.diag(Sigma1) / np.diag(Sigma0))
