"""Joint load-forecast errors of a block of H consecutive hours at one parameter draw theta.

Normal scores follow an AR(1) across hours, Z_{h+1} = rho Z_h + sqrt(1 - rho^2) eps_h with eps_h ~ N(0, R) (the within-hour
bus correlation), so every hour has Z_h ~ N(0, R) and Corr(Z_h, Z_{h+l}) = rho^l per bus. Each hour then goes through the
same copula marginal map as the single-hour sampler (lmpsens.copula.copula_sample): x = b sd + sd (loc + s scale (T(z) - m)/st).
Errors are raw ISO day-ahead forecast errors (actual - forecast), MW. All hours share the zone marginals of the season's
16-19 cell (summer or winter; there are no per-hour fits), and one theta for the whole block.
"""
import numpy as np

from lmpsens import copula as cop
from lmpsens import zone_theta as zth


def ar1_weights(rho, H):
    """(H, H) matrix A with A[h, j] = rho^(h-j) sqrt(1 - rho^2) for 0 < j <= h, A[h, 0] = rho^h and 0 above the diagonal:
    the AR(1) Z_h = sum_j A[h, j] w_j of iid w_j, stationary with unit variance."""
    h = np.arange(H)
    d = h[:, None] - h[None, :]
    A = np.where(d >= 0, rho ** np.clip(d, 0, None), 0.0) * np.sqrt(1 - rho ** 2)
    A[:, 0] = rho ** h
    return A


def ar1_normals(w, rho):
    """AR(1) in the leading axis of iid standard normals w (H, n, k) -> (H, n, k), unit variance, lag-l correlation rho^l.
    Hour 0 is w[0] itself."""
    return np.einsum("hj,jnk->hnk", ar1_weights(rho, len(w)), w)


def block_errors(rng, m, b, s, tab, n, H, rho, Lc=None):
    """n blocks of H hours of errors x (n, H, k) MW at one theta (b, s per bus (k,), tab the shape_table of the draw, m the
    model with sd, R and the fit marginals). Normals are drawn as (H, n, k), so hour 0 of rng is exactly the draw of the
    single-hour sampler (zone_theta.draw_errors / sample) with the same rng state."""
    k = len(m["sd"])
    w = ar1_normals(rng.standard_normal((H, n, k)), rho)
    x = cop.copula_sample(w.reshape(H * n, k), b, s, m["sd"], m["R"], tab, *cop.marg(m))[0]
    return x.reshape(H, n, k).transpose(1, 0, 2)


def block_errors_draw(rng, m, th, i, n, H, rho):
    """block_errors at draw i of zone_theta's th (as experiments.nested.inner_errors: draw's own correlation model, bias,
    spread and shapes). Returns (n, H, k) MW."""
    mi = zth.theta_corr(m, th, i)
    b, s, nu, g = zth.theta_model(mi, th, i)
    return block_errors(rng, mi, b, s, cop.shape_table(nu, g), n, H, rho)


def block_is_draw(rng, mi, mod, tab, n0, ns, props, rho, H):
    """N = n0 + sum(ns) blocks (H hours, one theta) from the shared design on the block latent Z = (Z_0..Z_{H-1}) ~ AR(1) over N(0, R_b):
    n0 rows from p (block_errors' normals), then ns[j] rows from bus j's mixture. A mixture component is (hour h uniform, direction k by the
    hour proposal's omega_j): y = u_k . Z_h is replaced by loc_k + scale_k t_nu (inner_is.mix_place on this draw) and the conditional of Z
    given y kept, so Z_h' = Z_h + rho^|h'-h| R u_k (y' - y) / sig_k^2 in every hour h' (neighbours follow through the AR(1) correlation).
    Weights from the exact joint density: log g_hk / p = the 1-D ratio of y = u_k . Z_h (inner_is.mix_log_ratios), w = p / Q by shared_log_w
    with components (h, k) of weight omega_jk / H; w <= N / n0. props: inner_is.mix_bus_proposal(...)["props"], mod = (b, s, nu, g) of the
    draw. Returns x (N, H, k) MW, w (N,), strat (N,) (0 p, 1 + j bus j's group)."""
    from lmpsens import inner_is as iis

    k = len(mi["sd"])
    counts = np.array([n0, *ns])
    N = counts.sum()
    Z = ar1_normals(rng.standard_normal((H, N, k)), rho) @ np.linalg.cholesky(mi["R"]).T  # (H, N, k)
    places = [(p_["U"],) + iis.mix_place(p_, mi, mod) for p_ in props]
    off = np.concatenate([[0], np.cumsum(counts)])
    hh = np.arange(H)
    for j, (p_, (U, RU, sig, loc, scale)) in enumerate(zip(props, places)):
        sl = slice(off[j + 1], off[j + 2])
        n_j = counts[j + 1]
        kidx, hidx = rng.choice(len(p_["omega"]), size=n_j, p=p_["omega"]), rng.integers(H, size=n_j)
        t = rng.standard_t(p_["nu"], n_j)
        y = (Z[:, sl][hidx, np.arange(n_j)] * U[kidx]).sum(1)
        coef = (loc[kidx] + scale[kidx] * t - y) / sig[kidx] ** 2
        Z[:, sl] += (rho ** np.abs(hh[:, None] - hidx[None]))[:, :, None] * (RU[kidx] * coef[:, None])[None]
    Ls = [np.concatenate([iis.mix_log_ratios(Z[h], pl[0], pl[2], pl[3], pl[4], p_["nu"]) for h in range(H)], 1) for p_, pl in zip(props, places)]
    lw = iis.shared_log_w(Ls, [np.tile(p_["omega"], H) / H for p_ in props], counts / N)
    b, s, nu, g = mod
    x = iis.x_from_z(Z.reshape(H * N, k), b, s, mi["sd"], tab, *cop.marg(mi)).reshape(H, N, k).transpose(1, 0, 2)
    return x, np.exp(lw), np.repeat(np.arange(len(counts)), counts)


def battery_stats(lam, c0, spike, energy=2, tol=1e-6):
    """Per-block quantities of lam (n, H) prices $/MWh at one bus -> dict of (n,) arrays: none (1 if no hour above c0), spike (1 if
    max_h lam_h > spike), mean (mean_h lam_h), rev ($ of the energy MWh / 1 MW rule: discharge 1 MWh in each of the first `energy`
    hours with lam > c0 + tol; energy left at the end is discharged in the last hours not yet used, going backwards)."""
    n, H = lam.shape
    ex = lam > c0 + tol  # LMPs sit on atoms (c0 is one); solver noise of 1e-9 must not count as an exceedance
    sell = ex & (np.cumsum(ex, 1) <= energy)
    key = np.where(sell, 0, 1 + (H - 1 - np.arange(H)))
    pick = np.argsort(key, axis=1, kind="stable")[:, :energy]
    return dict(none=(~ex.any(1)).astype(float), spike=(lam.max(1) > spike + tol).astype(float), mean=lam.mean(1),
                rev=np.take_along_axis(lam, pick, 1).sum(1))


def weighted_mean_se(f, w):
    """Mean and se of E_p[f] from rows f (n,) with weights w (n,) = p / Q of the (stratified) mixture Q, E_Q[w] = 1 exactly: the regression
    (control variate) estimator mean(f w - beta (w - 1)), beta = cov(f w, w) / var(w) fitted on the rows (bias O(1/n); it removes the noise
    of mean(w) around 1, which dominates for a statistic that is nearly constant such as a mean price). se = sd of the adjusted rows /
    sqrt(n), treating the rows as iid draws of Q (conservative for the stratified counts). w None: plain sampling, mean and sd / sqrt(n). Returns mean, se."""
    if w is None:
        return f.mean(), f.std(ddof=1) / np.sqrt(len(f))
    v = f * w
    beta = np.cov(v, w)[0, 1] / w.var(ddof=1)
    u = v - beta * (w - 1.0)
    return u.mean(), u.std(ddof=1) / np.sqrt(len(u))


# ---- battery rules over hours 16-19 (evening) and 12-15 (midday) -------------------------------------------------------------

PAIRS = np.array([(a, b) for a in range(4) for b in range(a + 1, 4)])  # (6, 2): the pairs of evening hours (index 0 = hour 16)


def coupled_latent(rng, z, coupling=0.8):
    """Midday latent (n, D) from the evening latent z (n, D) of the same draws: coupling z + sqrt(1 - coupling^2) e, e iid N(0, 1),
    so every coordinate stays standard normal and Corr(midday, evening) = coupling coordinate by coordinate."""
    return coupling * z + np.sqrt(1 - coupling ** 2) * rng.standard_normal(z.shape)


def pair_sums(lam):
    """lam (..., 4) prices of hours 16-19 -> (..., 6) price sum of each pair of PAIRS."""
    return lam[..., PAIRS].sum(-1)


def duration_net(lam_e, lam_m, c0, d, eff=0.85, tol=1e-6):
    """Per-block net revenue $ (n_e,) evening part and (n_m,) charging cost part of a 1 MW, d MWh battery: it buys d MWh at the mean
    price of the charging-hour block lam_m (n_m, H_m) divided by eff, and sells by battery_stats' rule (1 MWh in each of the first d
    hours of lam_e (n_e, 4) above c0, the rest at the end). Returns rev (n_e,), cost (n_m,); net = E rev - E cost."""
    return battery_stats(lam_e, c0, np.inf, energy=d, tol=tol)["rev"], d * lam_m.mean(1) / eff


def reversal_share(V, V0, K):
    """Share of draws whose choice 'hold' (V > K) or 'accept' differs from the choice at theta0 (V0 > K). V (n,) hold revenue per MWh
    of the draws, V0 scalar, K (q,) payments -> (q,)."""
    return ((V[:, None] > K[None]) != (V0 > K)[None]).mean(0)


def between_sd(x, se):
    """Between-draw sd with inner sampling noise removed: sqrt(max(var(x, ddof=1) - mean(se^2), 0)). x, se (n,) -> scalar."""
    return np.sqrt(max(x.var(ddof=1) - np.mean(se ** 2), 0.0))


def hold_commit_evpi(V, K):
    """EVPI of knowing theta in hold-or-commit: mean_draws max(V, K) - max(mean V, K). V (..., n) hold values, K (q,) payments, or
    (..., q) with the leading axes of V (e.g. the mean of each replicate) -> (..., q)."""
    K = np.asarray(K, float)
    return np.maximum(V[..., :, None], K[..., None, :]).mean(-2) - np.maximum(V.mean(-1)[..., None], K)


def pair_evpi(ps):
    """Mean over draws of the draw's best pair value minus the value of the pair best on average. ps (..., n, 6) pair price sums
    (pair value = sum / 2) -> (...) (a scalar for (n, 6))."""
    return (ps.max(-1).mean(-1) - ps.mean(-2).max(-1)) / 2


def noisy_curve(fn, x, se, z, lams):
    """Mean over noise replicates of fn at data with extra noise: fn(x + sqrt(lam) se z_b) for lam in lams, b = 1..B. x, se (n, d) per-draw
    estimates and their inner sampling se, z (B, n, d) fixed standard normals (the d columns independent unless the caller correlates z),
    lams (L,) multiples of the inner variance (lam = 0 is the data itself). fn maps (..., n, d) -> (...) or (..., q) and must accept leading
    axes. Returns (L,) or (L, q)."""
    lams = np.asarray(lams, float)
    out = []
    for lam in lams:  # L is 4; the replicates are in the leading axis of fn
        out.append(fn(x) if lam == 0 else fn(x[None] + np.sqrt(lam) * se[None] * z).mean(0))
    return np.array(out)


def simex_extrapolate(lams, curve, deg, at=-1.0):
    """Polynomial of degree deg fitted by least squares to curve (L, ...) over lams (L,), evaluated at `at` (lam = -1: zero noise when the
    data carry one unit of inner variance). Returns (...)."""
    lams = np.asarray(lams, float)
    coef = np.linalg.lstsq(lams[:, None] ** np.arange(deg + 1), curve.reshape(len(lams), -1), rcond=None)[0]
    return ((at ** np.arange(deg + 1)) @ coef).reshape(curve.shape[1:])


def simex_evpi(fn, x, se, z, lams=(0, 1, 2, 3)):
    """Noise-corrected EVPI by extrapolation (SIMEX). The EVPI of per-draw estimates x (n, d) with inner sampling se (n, d) is biased up
    (the max of noisy values). Recompute it with extra independent noise of variance lam se^2 (total variance (1 + lam) se^2), lam in
    lams, fit a line and a quadratic in lam, and evaluate at lam = -1 (no noise). fn as in noisy_curve. Returns raw (lam = 0), linear and
    quadratic corrected values, each (...) or (q,)."""
    c = noisy_curve(fn, x, se, z, lams)
    return c[0], simex_extrapolate(lams, c, 1), simex_extrapolate(lams, c, 2)


def hour_noise(rng, B, n, d, r=0.0):
    """Standard normals (B, n, d) whose d columns have correlation r (equicorrelated): sqrt(r) shared + sqrt(1 - r) own."""
    return np.sqrt(r) * rng.standard_normal((B, n, 1)) + np.sqrt(1 - r) * rng.standard_normal((B, n, d))


def fitted_pair_loss(ps, ps0):
    """Loss per draw of the pair best at theta0 against the pair best on average, (sum_avg - sum_fit)/2. ps (n, 6) draw pair sums,
    ps0 (6,) theta0 pair sums -> (loss (n,), index of averaged pair, index of fitted pair)."""
    ia, i0 = int(ps.mean(0).argmax()), int(ps0.argmax())
    return (ps[:, ia] - ps[:, i0]) / 2, ia, i0


def risk_split_ratio(sw, sb, n, f=1.0):
    """Ratio of real-time shares uncertain/fitted, (f sw^2/n) / (f sw^2/n + sb^2). sw, sb scalars (or broadcastable), n, f arrays -> array."""
    a = f * sw ** 2 / n
    return a / (a + sb ** 2)
