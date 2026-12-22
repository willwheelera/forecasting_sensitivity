"""Importance sampling of the outer (parameter) draws on the latent standard-normal vector z (D,) of the theta map.
Weights are w = N(z; 0, I) / q(z); the theta map (transforms, clipping) is shared, so it needs no extra term. Estimators are
self-normalized (w / sum w), which also covers a truncated nominal density (rejection)."""
import numpy as np


def log_std_normal(z):
    """log N(z; 0, I), z (n, D) -> (n,)."""
    return -0.5 * (z**2).sum(1) - 0.5 * z.shape[1] * np.log(2 * np.pi)


def _log_shifted(z, u, delta, kappa):
    """log N(z; delta u, I + (kappa^2 - 1) u u^T), z (n, D), unit u (D,): the coordinate along u has mean delta and sd kappa."""
    x = z - delta * u
    a = x @ u
    q = (x**2).sum(1) - a**2 + a**2 / kappa**2
    return -0.5 * q - 0.5 * z.shape[1] * np.log(2 * np.pi) - np.log(kappa)


def sample_mixture(rng, n, u, delta=1.0, kappa=1.5, w0=0.5):
    """n draws z (n, D) from (1 - w0) N(0, I) + w0 N(delta u, I + (kappa^2 - 1) u u^T); returns z, log q (n,). u (D,) unit."""
    z = rng.standard_normal((n, len(u)))
    comp = rng.random(n) < w0
    a = z @ u
    z = np.where(comp[:, None], z + ((kappa - 1) * a + delta)[:, None] * u, z)
    return z, log_mixture(z, u, delta, kappa, w0)


def log_mixture(z, u, delta=1.0, kappa=1.5, w0=0.5):
    """log q(z) of sample_mixture, z (n, D)."""
    return np.logaddexp(np.log(1 - w0) + log_std_normal(z), np.log(w0) + _log_shifted(z, u, delta, kappa))


def sample_inflated(rng, n, D, kappa):
    """n draws z (n, D) ~ N(0, kappa^2 I); returns z, log q (n,)."""
    z = kappa * rng.standard_normal((n, D))
    return z, log_inflated(z, kappa)


def log_inflated(z, kappa):
    """log N(z; 0, kappa^2 I), z (n, D)."""
    return -0.5 * (z**2).sum(1) / kappa**2 - z.shape[1] * (np.log(kappa) + 0.5 * np.log(2 * np.pi))


def norm_weights(logw):
    """Self-normalized weights (n,), sum 1, from log weights (n,)."""
    w = np.exp(logw - logw.max())
    return w / w.sum()


def ess_frac(w):
    """Kish effective sample size over n, 1 / (n sum w^2), for normalized weights w (n,)."""
    return 1.0 / (len(w) * np.sum(w**2))


def wmean(v, w):
    """sum w v for normalized weights w (n,), v (n,)."""
    return float(w @ v)


def wvar(v, w):
    """Weighted variance sum w (v - mean)^2 / (1 - sum w^2) (equals the ddof=1 variance for equal weights)."""
    return float(w @ (v - w @ v) ** 2 / (1 - w @ w))


def wquantile(v, w, q):
    """Weighted quantile q of v (n,) with normalized weights w: linear interpolation of the cumulative weight at the
    mid-points (the Hazen rule for equal weights)."""
    o = np.argsort(v)
    cw = np.cumsum(w[o]) - 0.5 * w[o]
    return float(np.interp(q, cw, v[o]))


def sigma_dist2(v, se, w):
    """Outer variance of V net of the inner noise: weighted variance of V (n,) minus the weighted mean of se^2 (n,)."""
    return wvar(v, w) - float(w @ se**2)


def shrunk_quantiles(v, se, w, qs):
    """Weighted quantiles qs of the draws v (n,) shrunk toward their weighted mean m so that their sd is sigma_dist (inner noise removed):
    m + (v - m) sqrt(max(sigma_dist2, 0) / var_w(v)); se (n,) the per-draw inner se, w (n,) normalized weights. Returns (len(qs),)."""
    m = wmean(v, w)
    var = float(w @ (v - m) ** 2)
    f = np.sqrt(max(sigma_dist2(v, se, w), 0.0) / var) if var > 0 else 1.0
    return np.array([wquantile(m + (v - m) * f, w, q) for q in qs])


def targets(v, se, w, level=60.0, q=0.95):
    """E[V], sigma_dist^2 (inner noise removed), P(V > level), q-quantile of V, for normalized weights w."""
    return np.array([wmean(v, w), sigma_dist2(v, se, w), wmean((v > level).astype(float), w), wquantile(v, w, q)])


def boot_targets(v, se, logw, rng, nboot=1000, level=60.0, q=0.95):
    """Bootstrap over draws (resampling (v, se, logw) triples, self-normalizing within the resample): returns
    (nboot, 4) of `targets`."""
    n = len(v)
    out = np.empty((nboot, 4))
    for b in range(nboot):
        i = rng.integers(0, n, n)
        out[b] = targets(v[i], se[i], norm_weights(logw[i]), level, q)
    return out
