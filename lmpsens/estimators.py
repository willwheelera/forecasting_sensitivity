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


def scores(group, x, mu, sd, Sinv, s=None):
    """Scores (n, P) of the Gaussian log p for errors x (n, k) MW with mean mu (k,), covariance Sigma, Sinv = Sigma^-1,
    Sigma = diag(s sd) R diag(s sd), at the given s (default 1).
    d log p / d Sigma = G = (y y^T - Sinv) / 2, y = Sinv (x - mu); chained:
      bias   b_i (mu_i = b_i sd_i):           sd_i y_i                        (P = k)
      spread s_i (sd multiplier):             2 (G Sigma)_ii / s_i = (y_i e_i - 1) / s_i, e = x - mu     (P = k)
      rho    rho_ij, i < j (Sigma_ij = s_i s_j sd_i sd_j rho_ij):  s_i s_j sd_i sd_j (y_i y_j - Sinv_ij)  (P = k(k-1)/2)"""
    k = len(sd)
    s = np.ones(k) if s is None else s
    e = x - mu
    y = e @ Sinv
    if group == "bias":
        return y * sd
    if group == "spread":
        return (y * e - 1) / s
    i, j = np.triu_indices(k, 1)
    ss = s * sd
    return (y[:, i] * y[:, j] - Sinv[i, j]) * (ss[i] * ss[j])


def band(group_scores, n, fc, dvec, r, batch=4000, return_infl=False, blk=None, rb=None, n_probe=32, seed=0,
         exact_max=300, blocks=None, moments=None, return_cov=False):
    """Delta-method interval for one parameter group (or several pooled), LR derivatives on n samples.
    group_scores(lo, hi) -> (hi - lo, P) scores; fc (n, Q) centred statistics (times n/(n-1)); dvec (P,) reference
    changes; r the correlation of the changes within the group (covariance dvec_j dvec_l ((1 - r) delta_jl + r)).
    Pooling: blk (P,) ints label the group of each parameter and rb (B,) the r of each group (independent across
    groups); or blocks = [(idx, r, M)] with idx the parameter indices of each block and M None (equicorrelated r) or a
    full covariance (P_b, P_b) of the changes (then dvec_idx should be 1). Default: one group with r.
    u_nj = dvec_j S_nj fc_n, g = mean_n u_n, V = cov_n(u) / n (covariance of g_hat), C the block covariance of the changes.
    B_naive^2 = g^T C g;  B^2 = g^T C g - tr(C V)  (E[g_hat^T C g_hat] = g^T C g + tr(C V)); tr(C V) is exact
    ((mean f^2 s^T C s - g^T C g) / n, s = dvec S).
    se(B^2)^2 = var_infl + chi2 with chi2 = 2 tr((C V)^2) (chi-square part of the noise, keeps all off-diagonals of V) and
    var_infl = 4 g^T C V C g (delta method), estimated by var_n(influence)/n minus 4 tr((C V)^2) = 2 chi2 (the plug-in
    at g_hat is biased up by that; floor 0). tr((C V)^2) is exact for P <= exact_max (P x P moment matrices), else
    Hutchinson with n_probe seeded Rademacher probes z, zT C V C V z = (V C z).(C V z) (rng seed `seed`); chi2_se is the
    probe standard error (0 if exact). V is the sample covariance, so tr((C V)^2) is biased up by about rank/n relative
    (P^2 / n for a full-rank V); negligible for P = 99, n >= 1e5.
    moments (Q, P, P) = sum_n S_n S_n^T f_n^2 of the unscaled scores (see `score_moments`) skips that accumulation
    (it does not depend on dvec or r, so callers can compute it once and slice it per group).
    Returns dict of (Q,) arrays B, B_naive, B2, B2_naive, se_B2, se_B, var_infl, chi2, chi2_se, noise, G (sum of g), se_G
    (nan with a full-covariance block) and g (P, Q), se_g, plus infl (n, Q), the influence of B^2, if return_infl, and
    with return_cov the unscaled gradients grad (P, Q) = g / dvec (d Q / d theta_j) and Sigma (P, P) = dvec C dvec, the
    covariance of the parameter changes, so B2_naive = grad^T Sigma grad."""
    Q = fc.shape[1]
    sf = s2f2 = qf2 = None
    rs = np.empty(n)
    exact = None
    for lo in range(0, n, batch):
        hi = min(lo + batch, n)
        S = group_scores(lo, hi) * dvec
        if exact is None:
            P = S.shape[1]
            if blocks is None:
                blk = np.zeros(P, int) if blk is None else np.asarray(blk)
                rb = np.atleast_1d(np.asarray(r, float)) if rb is None else np.asarray(rb, float)
                blocks = [(np.flatnonzero(blk == b_), rb[b_], None) for b_ in range(len(rb))]
            exact = P <= exact_max
            if exact:
                C = np.zeros((P, P))
                for idx, r_, M in blocks:
                    C[np.ix_(idx, idx)] = M if M is not None else (1 - r_) * np.eye(len(idx)) + r_
                UU = np.zeros((Q, P, P)) if moments is None else moments * np.outer(dvec, dvec)
            else:
                Z1 = np.random.default_rng(seed).choice([-1.0, 1.0], size=(P, n_probe))
                Z = np.concatenate([Z1, _apply_C(Z1, blocks)], 1)
                A = np.zeros((Q, P, 2 * n_probe))
        f_ = fc[lo:hi]
        sf = S.T @ f_ if sf is None else sf + S.T @ f_
        s2f2 = (S**2).T @ f_**2 if s2f2 is None else s2f2 + (S**2).T @ f_**2
        qn = (S.T * _apply_C(S.T, blocks)).sum(0)  # s^T C s per sample
        qf2 = (f_**2).T @ qn if qf2 is None else qf2 + (f_**2).T @ qn
        rs[lo:hi] = S.sum(1)
        if exact and moments is None:
            UU += np.stack([(S * f_[:, q:q + 1] ** 2).T @ S for q in range(Q)])
        elif not exact:
            SZ = S @ Z
            for q in range(Q):
                A[q] += S.T @ (f_[:, q:q + 1] ** 2 * SZ)
    g = sf / n
    se2 = np.maximum(s2f2 / n - g**2, 0.0) / n  # (P, Q)
    G = g.sum(0)
    se_G2 = (rs[:, None] * fc).var(0) / n
    Cg = _apply_C(g, blocks)
    B2n = (g * Cg).sum(0)
    noise = (qf2 / n - B2n) / n
    chi2, chi2_se = np.empty(Q), np.zeros(Q)
    if exact:
        for q in range(Q):
            MV = C @ ((UU[q] / n - np.outer(g[:, q], g[:, q])) / n)
            chi2[q] = 2 * np.trace(MV @ MV)
    else:
        m = n_probe
        for q in range(Q):
            VZ = (A[q] / n - np.outer(g[:, q], g[:, q] @ Z)) / n  # V [z, C z]
            per = 2 * (VZ[:, m:] * _apply_C(VZ[:, :m], blocks)).sum(0)
            chi2[q], chi2_se[q] = per.mean(), per.std(ddof=1) / np.sqrt(m)
    chi2 = np.maximum(chi2, 0.0)
    infl = np.empty((n, Q))
    for lo in range(0, n, batch):
        hi = min(lo + batch, n)
        infl[lo:hi] = 2 * fc[lo:hi] * (group_scores(lo, hi) * dvec @ Cg)
    B2 = B2n - noise
    var_infl = np.maximum(infl.var(0, ddof=1) / n - 2 * chi2, 0.0)
    se_B2 = np.sqrt(var_infl + chi2)
    B = np.sqrt(np.maximum(B2, 0.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        se_B = np.where(B > 0, se_B2 / (2 * B), np.nan)
    full = any(M is not None for _, _, M in blocks)
    return dict(B=B, B_naive=np.sqrt(np.maximum(B2n, 0.0)), B2=B2, B2_naive=B2n, se_B2=se_B2, se_B=se_B,
                var_infl=var_infl, chi2=chi2, chi2_se=chi2_se, noise=noise,
                G=np.full(Q, np.nan) if full else G, se_G=np.full(Q, np.nan) if full else np.sqrt(se_G2), g=g,
                se_g=np.sqrt(se2), **({"infl": infl} if return_infl else {}),
                **({"grad": g / dvec[:, None], "Sigma": _apply_C(np.eye(len(dvec)), blocks) * np.outer(dvec, dvec)}
                   if return_cov else {}))


def score_moments(group_scores, n, fc, batch=4000):
    """(Q, P, P) = sum_n S_n S_n^T fc_nq^2 for scores S (n, P) (unscaled), the exact-chi2 input of `interval`."""
    UU = None
    for lo in range(0, n, batch):
        hi = min(lo + batch, n)
        S, f_ = group_scores(lo, hi), fc[lo:hi]
        U = np.stack([(S * f_[:, q:q + 1] ** 2).T @ S for q in range(fc.shape[1])])
        UU = U if UU is None else UU + U
    return UU


def _apply_C(x, blocks):
    """C x for x (P,) or (P, m); C block diagonal over blocks [(idx, r, M)]: M if given else (1 - r) I + r 11^T."""
    x = np.asarray(x, float)
    out = np.empty_like(x)
    for idx, r, M in blocks:
        xb = x[idx]
        out[idx] = M @ xb if M is not None else (1 - r) * xb + r * xb.sum(0)
    return out


def band_cov(group_scores, n, fc, M, batch=4000, return_infl=False, **kw):
    """`interval` for one group with a full covariance M (P, P) of the parameter changes (same debiased se; G, se_G nan)."""
    P = group_scores(0, 1).shape[1]
    return band(group_scores, n, fc, np.ones(P), None, batch, return_infl, blocks=[(np.arange(P), 0.0, M)], **kw)
