"""Direct-sampling error model: zone-total errors spread to buses, and the two-level Bayesian bootstrap over days."""
import numpy as np


def spread_zone_totals(rng, sd, R, zone, targets):
    """Bus errors x (n, k) MW whose zone sums equal targets (n, Z) MW exactly, from the Gaussian bus model
    x ~ N(0, S), S = diag(sd) R diag(sd), conditioned on W^T x = targets (W (k, Z) bus-to-zone indicator):
    x = S W G^-1 t + (e - S W G^-1 W^T e), e ~ N(0, S) one draw per row, G = W^T S W. The residual has zero zone sums
    and covariance S - S W G^-1 W^T S. Zero prior mean: the targets carry the bias. sd (k,), R (k, k), zone (k,) ints."""
    k, Z = len(sd), targets.shape[1]
    W = (np.asarray(zone)[:, None] == np.arange(Z)).astype(float)
    S = sd[:, None] * R * sd[None, :]
    SW = S @ W
    A = np.linalg.solve(W.T @ SW, SW.T).T  # (k, Z) = S W G^-1  (G symmetric)
    e = rng.standard_normal((len(targets), k)) @ np.linalg.cholesky(S).T
    return targets @ A.T + e - (e @ W) @ A.T


def two_level_weights(rng, day_year, B):
    """Bayesian-bootstrap day weights (B, D): year weights v ~ Dirichlet(1_Y) over the Y distinct years and day weights
    u ~ Dirichlet(1) within each year, w_day = v_y u_yd (rows sum to 1). day_year (D,): year of each day. Each day's
    weight is split over its hours by the caller. E[w_day] = 1 / (Y D_y): the year-balanced mean, equal to the plain
    mean over days only when every year has the same number of days."""
    yrs, yi = np.unique(day_year, return_inverse=True)
    Y = len(yrs)
    Iy = (yi[:, None] == np.arange(Y)).astype(float)  # (D, Y)
    ge, gv = rng.standard_exponential((B, len(yi))), rng.standard_exponential((B, Y))
    u = ge / (ge @ Iy)[:, yi]
    v = gv / gv.sum(1, keepdims=True)
    return v[:, yi] * u


def predictive_weights(rng, day_year, B):
    """Predictive-bootstrap day weights (B, D): one year drawn uniformly per replicate, Dirichlet(1) day weights within
    it, zero elsewhere (rows sum to 1). day_year (D,): year of each day."""
    yrs, yi = np.unique(day_year, return_inverse=True)
    pick = rng.integers(len(yrs), size=B)
    ge = rng.standard_exponential((B, len(yi))) * (yi[None, :] == pick[:, None])
    return ge / ge.sum(1, keepdims=True)
