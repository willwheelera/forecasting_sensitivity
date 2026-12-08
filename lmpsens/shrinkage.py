"""Normal-normal partial pooling of cell parameter estimates (Gelman 2006 variance components, method of moments)."""
import numpy as np

EPS = 1e-12


def shrink(theta, v, means, tau2):
    """Precision-weighted posterior mean of one estimate and K prior means.

    theta (...,) estimate with sampling variance v (...,); means (K, ...) prior means with between-group variances
    tau2 (K,).  Returns (est (...,), w (...,)):
      est = (theta/v + sum_k means_k/tau2_k) / (1/v + sum_k 1/tau2_k),   w = (1/v) / (1/v + sum_k 1/tau2_k)
    (K = 1: w = tau2/(tau2+v)).  tau2_k <= 0 is floored at EPS, i.e. the prior mean is used (w -> 0)."""
    prec = 1.0 / np.maximum(np.asarray(tau2, float), EPS)
    pv = 1.0 / np.maximum(v, EPS)
    den = pv + np.tensordot(prec, np.ones_like(means), axes=(0, 0))
    num = theta * pv + np.tensordot(prec, means, axes=(0, 0))
    return num / den, pv / den


def tau2_mom(x, v, axis):
    """Method-of-moments between-group variance: variance of x along `axis` (ddof 1) minus mean of v, pooled (mean over
    all other entries), floored at 0.  x, v same shape; NaNs ignored."""
    return max(np.nanmean(np.nanvar(x, axis=axis, ddof=1)) - np.nanmean(v), 0.0)


def tau2_mom_safe(x, v, axis):
    """tau2_mom, but returns 0 (the floor) when the moment estimate is NaN (too few years / zones)."""
    t = tau2_mom(x, v, axis)
    return float(t) if np.isfinite(t) else 0.0


# ---- local-level model: theta_y = mu_y + eta_y + eps_y, mu a random walk (step var q), eta var h, eps var v ----
P0 = 1e8   # diffuse initial variance of mu


def local_level_filter(y, v, q, h):
    """Kalman filter of mu_t from y (N, T) (NaN = missing) with noise variance v (N, T): obs var R_t = h + v_t, state step q.
    Returns (m (N,), ll (N,)): filtered mean of mu_T (also the one-step prediction of mu_{T+1}) and the log likelihood
    excluding each series' first observation (diffuse start)."""
    N, T = y.shape
    m, P = np.zeros(N), np.full(N, P0)
    seen, ll = np.zeros(N, bool), np.zeros(N)
    for t in range(T):
        Pp = P + q
        S = np.maximum(Pp + h + v[:, t], 1e-300)
        obs = np.isfinite(y[:, t])
        e = np.where(obs, y[:, t] - m, 0.0)
        ll += np.where(obs & seen, -0.5 * (np.log(S) + e ** 2 / S), 0.0)
        K = np.where(obs, Pp / S, 0.0)
        m = m + K * e
        P = np.where(obs, (1 - K) * Pp, Pp)
        seen |= obs
    return m, ll


def fit_local_level(y, v, lo=-18.0, grid=np.linspace(-12.0, 2.0, 29)):
    """ML estimates (q, h) pooled over the N series y, v (N, T): the log likelihood is evaluated on a grid of
    (log q, log h) (`grid` x `grid`), then polished by bounded Nelder-Mead on [lo, 5]^2 from the best grid point.
    (L-BFGS-B from a moment start stopped on finite-difference line-search failures and short of the maximum.)
    Returns (q, h, at_floor, converged); at_floor True if either log-variance sits at the lower bound."""
    from scipy.optimize import minimize
    f = lambda p: -local_level_filter(y, v, np.exp(p[0]), np.exp(p[1]))[1].sum()
    G = np.array([[f((a, b)) for b in grid] for a in grid])
    i, j = np.unravel_index(np.argmin(G), G.shape)
    r = minimize(f, [grid[i], grid[j]], method="Nelder-Mead", bounds=[(lo, 5.0)] * 2,
                 options=dict(xatol=1e-4, fatol=1e-6, maxiter=2000))
    return float(np.exp(r.x[0])), float(np.exp(r.x[1])), bool((r.x <= lo + 1e-3).any()), bool(r.success and r.fun <= G.min())


def local_level_nll(y, v, q, h):
    """Negative log likelihood (scalar) of the local-level model at (q, h) for y, v (N, T), as maximised in fit_local_level."""
    return float(-local_level_filter(y, v, q, h)[1].sum())


def moment_qh(x, v):
    """Moment estimates of (q, h) for x, v (N, T): with D = diff of x, cov(D_t, D_{t-1}) = -(h + mean v) and
    var(D) = q + 2h + 2 mean v.  Returns (q, h) (not floored)."""
    d = np.diff(x, axis=1)
    d = d - np.nanmean(d)
    c1 = np.nanmean(d[:, 1:] * d[:, :-1])
    vb = np.nanmean(v)
    h = -c1 - vb
    return float(np.nanmean(d ** 2) - 2 * h - 2 * vb), float(h)


# ---- two-way random effects: theta_{z,y} = mu + a_z + c_y + d_{zy} + eps, Var eps = v known ----
def _group_design(x, v):
    ok = np.isfinite(x)
    zi, ti = np.nonzero(ok)
    return dict(zi=zi, ti=ti, y=x[ok], v=v[ok], Ea=(zi[:, None] == zi[None]).astype(float),
                Ec=(ti[:, None] == ti[None]).astype(float))


def _vmat(g, s):
    return s[0] * g["Ea"] + s[1] * g["Ec"] + np.diag(s[2] + g["v"])


def _reml_nll(logs, designs):
    from scipy.linalg import cho_factor, cho_solve
    s, nll = np.exp(logs), 0.0
    for g in designs:
        c = cho_factor(_vmat(g, s))
        Vi1, Viy = cho_solve(c, np.ones(len(g["y"]))), cho_solve(c, g["y"])
        sw = Vi1.sum()
        r = g["y"] - Viy.sum() / sw
        nll += 0.5 * (2 * np.log(np.diag(c[0])).sum() + np.log(sw) + r @ cho_solve(c, r))
    return nll


def fit_reml_two_way(x, v, lo=-18.0):
    """REML estimates of (var_a, var_c, var_d) shared over groups; x, v (G, Z, T) (NaN = missing), each group has its own mean mu.
    Returns (s (3,), at_floor (3,) bool, converged bool)."""
    from scipy.optimize import minimize
    designs = [_group_design(x[g], v[g]) for g in range(x.shape[0])]
    s0 = max(float(np.nanvar(x)) / 3, 1e-6)
    f = lambda p: _reml_nll(np.maximum(p, lo), designs)
    r = minimize(f, np.log([s0] * 3), method="Nelder-Mead", options=dict(xatol=1e-2, fatol=1e-3, maxiter=400))
    p = np.maximum(r.x, lo)
    return np.exp(p), p <= lo + 1e-6, bool(r.success)


def reml_blup_last(x, v, s):
    """Denoised last-year value mu + a_z + c_T + d_{zT} (BLUP) for every zone: x, v (G, Z, T) -> (G, Z), variances s (3,).
    Prediction = mu_hat + C V^-1 (y - mu_hat), C the covariance of the target with the observations."""
    from scipy.linalg import cho_solve, cho_factor
    G, Z, T = x.shape
    out = np.full((G, Z), np.nan)
    for g in range(G):
        d = _group_design(x[g], v[g])
        c = cho_factor(_vmat(d, s))
        Vi1 = cho_solve(c, np.ones(len(d["y"])))
        mu = cho_solve(c, d["y"]).sum() / Vi1.sum()
        alpha = cho_solve(c, d["y"] - mu)
        zs = np.arange(Z)[:, None]
        last = d["ti"][None] == T - 1
        C = s[0] * (d["zi"][None] == zs) + s[1] * last + s[2] * (last & (d["zi"][None] == zs))
        out[g] = mu + C @ alpha
    return out
