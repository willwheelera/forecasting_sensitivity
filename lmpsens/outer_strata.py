"""Stratified / density-reweighted designs on the scalar s = u . z ~ N(0, 1) (outer draws of the nested estimator), and the variance
of the target estimators under a design, computed by resampling plain draws. Designs return (idx (nres, n), w (nres, n)): draw
indices and normalized weights, so `design_targets` gives (nres, 3): E[V], sigma_dist^2 (inner noise removed), P(V > level)."""
import numpy as np
from scipy import stats


def strata_of(s, cuts):
    """Stratum index (n,) of s (n,) for interior cut points cuts (H-1,) (ascending)."""
    return np.searchsorted(np.asarray(cuts), s)


def stratum_probs(cuts):
    """P(stratum h) under N(0, 1), (H,), for cut points cuts (H-1,)."""
    c = np.concatenate([[-np.inf], cuts, [np.inf]])
    return np.diff(stats.norm.cdf(c))


def neyman(W, S, n):
    """Integer allocation (H,) summing to n with n_h proportional to W_h S_h (each at least 2)."""
    x = W * S
    x = x / x.sum() * n
    k = np.maximum(np.floor(x).astype(int), 2)
    while k.sum() < n:
        k[np.argmax(x - k)] += 1
    while k.sum() > n:
        k[np.argmax(k - x)] -= 1
    return k


def stratified_resample(h, W, nh, nres, rng):
    """nres stratified resamples of the plain draws (stratum labels h (N,)): nh[j] draws from stratum j with weight W_j / nh[j].
    Returns idx (nres, sum nh), w (nres, sum nh)."""
    idx, w = [], []
    for j, k in enumerate(nh):
        pool = np.flatnonzero(h == j)
        idx.append(pool[rng.integers(0, len(pool), (nres, k))])
        w.append(np.full((nres, k), W[j] / k))
    return np.concatenate(idx, 1), np.concatenate(w, 1)


def reweight_ratio(s, t, a):
    """q/p (N,) for q proportional to p * a on s < t (p = N(0, 1)), p elsewhere; normalized so that E_p[q/p] = 1."""
    r = np.where(s < t, a, 1.0)
    return r / (a * stats.norm.cdf(t) + 1 - stats.norm.cdf(t))


def reweighted_resample(ratio, n, nres, rng):
    """nres resamples of n draws with probability proportional to ratio (q/p); weights p/q self-normalized. (idx, w) (nres, n)."""
    p = ratio / ratio.sum()
    idx = rng.choice(len(ratio), (nres, n), p=p)
    w = 1 / ratio[idx]
    return idx, w / w.sum(1, keepdims=True)


def design_targets(v, se, idx, w, level=60.0):
    """(nres, 3): weighted mean, sigma_dist^2 = weighted var - weighted mean se^2, P(V > level) for idx, w (nres, n)."""
    x = v[idx]
    m = (w * x).sum(1)
    var = (w * (x - m[:, None]) ** 2).sum(1) / (1 - (w**2).sum(1))
    return np.column_stack([m, var - (w * se[idx] ** 2).sum(1), (w * (x > level)).sum(1)])


def plain_resample(N, n, nres, rng):
    """nres plain resamples of n draws: idx, w (nres, n)."""
    return rng.integers(0, N, (nres, n)), np.full((nres, n), 1.0 / n)


def var_ratio(v, se, designs, n, nres, rng, level=60.0):
    """Variance ratio (3,) of plain over design for the three targets (sigma_dist as the sd, sqrt of max(sigma^2, 0));
    designs is a function (rng, nres) -> (idx, w)."""
    def sd(t):
        t = t.copy()
        t[:, 1] = np.sqrt(np.maximum(t[:, 1], 0))
        return t.var(0)
    return sd(design_targets(v, se, *plain_resample(len(v), n, nres, rng), level)) / sd(design_targets(v, se, *designs(rng, nres), level))
