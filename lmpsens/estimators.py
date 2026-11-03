"""Monte Carlo estimators of distributional sensitivity.

All take precomputed outputs f(x_i) (e.g. LMPs from OPF solves), so one set of
solves serves every parameter and every candidate distribution.
"""

import numpy as np
import scipy.optimize
import scipy.special


def score_function(f, score, baseline=True):
    """Likelihood-ratio estimate of d/dtheta E_theta[f].

    f: (n, K) outputs at samples drawn from p_theta; score: (n, P).
    The baseline is a control variate: E[score] = 0, so subtracting a constant b
    leaves E[(f - b) score] unchanged. With b the leave-one-out mean of f the
    estimate is the sample covariance of f and score (denominator n - 1), which is
    exactly unbiased; the plain sample mean would bias it by -grad/n.
    Returns (estimate (P, K), standard error (P, K)).
    """
    f = np.atleast_2d(np.asarray(f, dtype=float).T).T
    n = len(f)
    centered = (f - f.mean(axis=0)) * n / (n - 1) if baseline else f
    terms = score[:, :, None] * centered[:, None, :]  # (n, P, K)
    return terms.mean(axis=0), terms.std(axis=0, ddof=1) / np.sqrt(n)


def fisher_information(dist, tangents, n, rng):
    """Fisher information I = E[s s^T] (P, P) of `dist` along `tangents`, s the scores (P,) of one
    observation, by n samples of dist; and its standard error (P, P). Asymptotically the maximum-
    likelihood estimate from m independent observations has covariance I^-1 / m."""
    _, s = dist.scores(dist.sample(n, rng), tangents)
    t = s[:, :, None] * s[:, None, :]
    return t.mean(0), t.std(0, ddof=1) / np.sqrt(n)


def bootstrap_se(x, rng, n_boot=1000):
    """Bootstrap standard error of the mean of independent samples x (n, ...) along axis 0.

    Resamples the n samples with replacement n_boot times; returns the standard deviation of the
    resampled means, shape x.shape[1:]. Like sigma / sqrt(n) it cannot see a tail that no sample hit.
    Each resample is drawn as multinomial counts (n_boot, n), so the means are one matrix product.
    """
    x = np.asarray(x, dtype=float)
    n = len(x)
    counts = rng.multinomial(n, np.full(n, 1.0 / n), size=n_boot)
    means = counts @ x.reshape(n, -1) / n
    return means.std(axis=0, ddof=1).reshape(x.shape[1:])


def importance_weights(x, target, proposal):
    """Weights p_target / q_proposal and the Kish effective sample size."""
    w = np.exp(target.logpdf(x) - proposal.logpdf(x))
    return w, w.sum() ** 2 / (w**2).sum()


def reweighted_mean(f, w):
    """Unbiased importance-sampling estimate of the target mean and its standard error."""
    f = np.atleast_2d(np.asarray(f, dtype=float).T).T
    terms = w[:, None] * f
    return terms.mean(axis=0), terms.std(axis=0, ddof=1) / np.sqrt(len(f))


def pareto_khat(w):
    """Pareto k-hat of importance weights w (n,), the PSIS diagnostic (Vehtari et al., arXiv:1507.02646).

    Fits a generalized Pareto distribution to the largest M = ceil(min(n/5, 3 sqrt(n)))
    weights, by the Zhang-Stephens (2009) posterior-mean estimator with the PSIS
    weakly informative prior that shrinks k toward 0.5. k is the tail shape: the
    weights have finite variance only if k < 1/2, and estimates are unreliable
    above 0.7. Returns nan when M < 5.
    """
    w = np.sort(np.asarray(w, dtype=float))
    n = len(w)
    m_tail = int(np.ceil(min(0.2 * n, 3.0 * np.sqrt(n))))
    if m_tail < 5:
        return np.nan
    x = w[-m_tail:] - w[-m_tail - 1]  # exceedances over the threshold, ascending
    if x[-1] <= 0:
        return np.nan
    x = x / x[-1]  # k is scale-free; rescaling avoids overflow
    # Zhang-Stephens: average the profile likelihood over a grid of theta = -k / sigma
    m = 30 + int(np.sqrt(m_tail))
    theta = 1.0 / x[-1] + (1.0 - np.sqrt(m / (np.arange(1, m + 1) - 0.5))) / (3.0 * x[int(m_tail / 4 + 0.5) - 1])
    k = np.mean(np.log1p(-theta[:, None] * x), axis=1)
    loglik = m_tail * (np.log(-theta / k) - k - 1.0)
    post = np.exp(loglik - scipy.special.logsumexp(loglik))
    k_hat = np.mean(np.log1p(-(post @ theta) * x))
    return (m_tail * k_hat + 10 * 0.5) / (m_tail + 10)


def kl_worst_case(values, probs, eta, upper=True):
    """sup (or inf) of E_Q[v] over Q with KL(Q || P) <= eta, P discrete.

    The extremal Q is an exponential tilt q_i ~ p_i exp(t v_i); t >= 0 is chosen so
    that KL(Q || P) = eta. Works for sample-based P too (probs = weights / n).
    """
    v = np.asarray(values, dtype=float) * (1.0 if upper else -1.0)
    logp = np.log(np.asarray(probs, dtype=float))
    keep = np.isfinite(logp)
    v, logp = v[keep], logp[keep]
    scale = max(np.ptp(v), 1e-12)

    def tilt(t):
        logq = logp + t * v / scale
        logq -= scipy.special.logsumexp(logq)
        q = np.exp(logq)
        return q, float(q @ (logq - logp))

    top = v >= v.max() - 1e-12 * scale
    kl_max = -scipy.special.logsumexp(logp[top])  # KL of P restricted to its maximisers
    if eta >= kl_max:
        best = v.max()
    else:
        t_hi = 1.0
        while tilt(t_hi)[1] < eta:
            t_hi *= 2.0
        t = scipy.optimize.brentq(lambda t: tilt(t)[1] - eta, 0.0, t_hi, xtol=1e-12)
        best = tilt(t)[0] @ v
    return best if upper else -best
