"""Delta-method intervals on a transformed scale, mapped back: asymmetric, and inside the range of the statistic.

A linear interval Q0 +- z B (B the delta-method sd of a statistic Q) ignores that Q is bounded: E[lam] or an excess
E[(lam - c)+] is >= 0, a tail mean T is >= c, a probability is in (0, 1). On g(Q) the delta method gives sd g'(Q0) B, and
the interval maps back through g^-1, which keeps the end points in range. g = log(Q - floor) or g = logit(Q).
The floor 0 for prices is an assumption, not a bound: Texas prices reach -30 $/MWh (share 4e-5 of samples), so E[lam] > 0 is
safe only because the mean is positive.
"""
import numpy as np
from scipy import stats

Z90 = stats.norm.isf(0.05)  # 1.645: the 5-95% interval


def log_interval(Q0, B, floor=0.0, z=Z90):
    """(m,) values Q0 > floor, (m,) local sensitivities B -> (lo, hi) (m,) each: floor + (Q0 - floor) exp(-+ z B / (Q0 - floor)).
    B is a heuristic linearised spread of Q, not an sd of anything; B / (Q0 - floor) is the same spread
    expressed on the log(Q - floor) scale, which keeps the interval above the floor."""
    Q0, B = np.asarray(Q0, float), np.asarray(B, float)
    w = z * B / (Q0 - floor)
    return floor + (Q0 - floor) * np.exp(-w), floor + (Q0 - floor) * np.exp(w)


def logit_interval(p0, B, z=Z90):
    """(m,) probabilities 0 < p0 < 1, (m,) local sensitivities B -> (lo, hi) (m,) each: expit(logit(p0) -+ z B / (p0 (1 - p0))).
    B is a heuristic linearised spread of p, not an sd of anything; B / (p0 (1 - p0)) is the same spread
    on the logit scale, which keeps the interval inside (0, 1)."""
    p0, B = np.asarray(p0, float), np.asarray(B, float)
    t, w = np.log(p0 / (1 - p0)), z * B / (p0 * (1 - p0))
    return stats.logistic.cdf(t - w), stats.logistic.cdf(t + w)
