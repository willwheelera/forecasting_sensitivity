"""Bus-level load-forecast-error correlation fitted to zone-level correlations.

Model for the k loaded buses (load L_i > 0 MW, zone z(i), coordinates in km):
    e_i = s_z(i) (L_i u_i + sqrt(kappa L_i) eps_i),   u a unit-variance field with Corr(u_i, u_j) = c(d_ij),
    eps_i iid N(0, 1) local noise, so
    sd_i = s_z L_i sqrt(1 + kappa / L_i)  (MW),   rho_ij = c(d_ij) a_i a_j,  a_i^2 = 1 / (1 + kappa / L_i),
    c(d) = w + (1 - w) r(d / ell),  r one of SHAPES (r(0) = 1), w >= 0 a system-wide common share.
Richer r (kernel): generalised Cauchy, two-scale mixtures, and a nonstationary exponential with a per-zone length
scale interpolated to the buses; kappa may also be per zone (kappa_z(i) in a_i, diag(kappa_A L_A) in G). `share` (scalar or per zone beta_A in [0, 1])
multiplies the cross-zone smooth correlation by sqrt(beta_A beta_B); it is confounded with kappa (the zone correlation
depends on sqrt(beta_A) f_A, f_A = (1 + kappa L_A / Q_AA)^(-1/2)), so fit per-zone share with kappa fixed (`fixed`).
share and the floor w cannot be combined.
A zone error is the sum of its buses' errors, so with W (k, Z) the load-weighted zone membership (W_iA = L_i 1{z(i)=A})
    Cov(Z_A, Z_B) = s_A s_B G_AB,   G = W^T C W + kappa diag(L_A),   C_ij = c(d_ij)  (C_ii = 1),
and the zone correlation G_AB / sqrt(G_AA G_BB) does not depend on the zone scales s_A. The correlation parameters
(ell, kappa, w) are fitted to observed zone correlations by weighted least squares; s_A is then set so the zone sd
matches an observed sd fraction of zone load.
Fractional variant (nug in [0, 1), scalar or per zone nug_z): the independent noise is a fixed fraction of each
bus's load instead of kappa L_i,
    e_i = s_z(i) L_i (sqrt(1 - nug_z(i)) x_i + sqrt(nug_z(i)) eps_i),   x the unit-variance field above (Corr = C),
    sd_i = s_z L_i  (MW),   rho_ij = sqrt((1 - nug_i)(1 - nug_j)) C_ij  (i != j),
    G_AB = sqrt((1 - nug_A)(1 - nug_B)) (W^T C W)_AB + nug_A H_A 1{A = B},   H_A = sum_{i in A} L_i^2  (MW^2).
kappa and nug cannot both be set. nug > 0 keeps the bus R positive definite when buses share coordinates.
Distances are chordal (straight line through the earth) so every shape valid in R^3 gives a PSD C.
"""

import numpy as np

EARTH_KM = 6371.0

# Correlation shapes r(h), h = d / ell, r(0) = 1 (as in experiments/distance.py); all positive definite in R^3
# (Matern family and the Gaussian are valid in every dimension).
SHAPES = {"exponential": lambda h: np.exp(-h),
          "gaussian": lambda h: np.exp(-h**2),
          "matern32": lambda h: (1 + np.sqrt(3) * h) * np.exp(-np.sqrt(3) * h),
          "matern52": lambda h: (1 + np.sqrt(5) * h + 5 * h**2 / 3) * np.exp(-np.sqrt(5) * h)}
# Shapes with extra parameters (see kernel): cauchy (beta), exp2 / exp_gauss (ell2, p), ns_exp (per-bus ell),
# <long>_local (ell2 = short scale ell_s, p = local weight): p e^(-d/ell_s) + (1 - p) r_long(d/ell).
LOCAL = {"exp_local": "exponential", "matern52_local": "matern52"}
SHAPES_EXTRA = ("cauchy", "exp2", "exp_gauss", "ns_exp") + tuple(LOCAL)
NAMES = ("ell", "kappa", "w", "ell2", "p", "beta", "share", "ellz", "kappaz", "sharez", "nug", "nugz")
LOG = {"ell", "kappa", "ell2", "beta", "ellz", "kappaz"}  # fitted on the log scale
# per-zone (Z,) parameters -> model parameter they fill
VECTOR = {"ellz": "ell", "kappaz": "kappa", "sharez": "share", "nugz": "nug"}
BOUNDS = {"ell": (1.0, 1e5), "kappa": (1e-3, 1e6), "w": (0.0, 0.95), "ell2": (1.0, 1e5), "p": (0.0, 1.0),
          "beta": (1e-2, 1e2), "share": (0.0, 1.0), "ellz": (1.0, 1e5), "kappaz": (1e-3, 1e6), "sharez": (0.0, 1.0),
          "nug": (0.0, 0.999), "nugz": (0.0, 0.999)}
GRID = {"ell": [50.0, 300.0, 1500.0], "kappa": [1.0, 100.0, 3000.0], "w": [0.1], "ell2": [20.0, 200.0, 2000.0],
        "p": [0.3, 0.7], "beta": [0.3, 1.0, 3.0], "share": [0.3, 0.7], "nug": [0.1, 0.5, 0.9]}  # default multi-start grid (natural units)
BOUND_TOL = 1e-3  # a fitted value within this of a bound (fitted scale: log for LOG names) counts as at the bound
COND_MAX = 1e6  # interior Jacobian condition number above which Gauss-Newton se are not reported (J^T J ~ 1e12)


def xyz(lat, lon):
    """(k, 3) Cartesian km of points at lat, lon (k,) degrees on a sphere of radius EARTH_KM."""
    la, lo = np.radians(lat), np.radians(lon)
    return EARTH_KM * np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], 1)


def chord_km(lat, lon, lat2=None, lon2=None):
    """(k, m) chordal distance, km, |x_i - x_j| between points (lat, lon) (k,) and (lat2, lon2) (m,) degrees
    (default: the same points, (k, k))."""
    x = xyz(lat, lon)
    x2 = x if lat2 is None else xyz(lat2, lon2)
    d2 = np.sum(x**2, 1)[:, None] + np.sum(x2**2, 1)[None] - 2 * x @ x2.T
    return np.sqrt(np.maximum(d2, 0.0))


def zone_centroids(lat, lon, load, zone, n_zones):
    """Load-weighted zone centroids: lat, lon (Z,) degrees of the normalised load-weighted mean of the buses'
    unit vectors (load (k,) MW, zone (k,) int)."""
    x = zone_matrix(zone, load, n_zones).T @ xyz(lat, lon)
    x /= np.linalg.norm(x, axis=1, keepdims=True)
    return np.degrees(np.arcsin(x[:, 2])), np.degrees(np.arctan2(x[:, 1], x[:, 0]))


def idw_weights(d, power=2.0, floor=1.0):
    """(k, Z) inverse-distance interpolation weights M_iA = d_iA^-power / sum_B d_iB^-power from bus-to-centroid
    distances d (k, Z) km (floored at `floor` km). Rows sum to 1; a bus at a centroid gets that zone's value."""
    v = np.maximum(d, floor) ** -power
    return v / v.sum(1, keepdims=True)


def bus_ell(M, ellz):
    """(k,) bus length scale ell_i = exp(sum_A M_iA log ell_A), M (k, Z) interpolation weights, ellz (Z,) km."""
    return np.exp(M @ np.log(ellz))


def ns_exp(km, ell):
    """(k, k) Paciorek-Schervish nonstationary exponential correlation, isotropic in R^3 with ell (k,) km per point:
        C_ij = (2 ell_i ell_j / (ell_i^2 + ell_j^2))^(3/2) exp(-sqrt(2) d_ij / sqrt(ell_i^2 + ell_j^2)).
    This is |S_i|^(1/4) |S_j|^(1/4) |(S_i + S_j)/2|^(-1/2) exp(-sqrt(Q_ij)), Q_ij = x^T ((S_i + S_j)/2)^-1 x,
    with S_i = ell_i^2 I_3 (Paciorek and Schervish 2006, Environmetrics 17:483-506, doi:10.1002/env.785, Thm 1:
    PD in R^p whenever the stationary correlation, here exp(-tau), is PD in every R^p). C_ii = 1, and C reduces to
    exp(-d / ell) when all ell_i = ell."""
    l2 = ell**2
    s = l2[:, None] + l2[None]
    u = np.outer(2 * ell, ell)
    u /= s  # in-place on (k, k) temporaries: about 2x faster than the direct expression (fits call this often)
    np.sqrt(s, out=s)
    np.divide(km, s, out=s)
    s *= -np.sqrt(2)
    np.exp(s, out=s)
    s *= u
    np.sqrt(u, out=u)
    s *= u  # u^(3/2) exp(-sqrt(2) d / sqrt(l_i^2 + l_j^2))
    return s


def kernel(km, shape, ell, ell2=None, p=1.0, beta=1.0):
    """(k, k) smooth correlation r with r(0) = 1, from distances km (k, k):
    SHAPES: r(km / ell); cauchy: (1 + (km / ell)^2)^-beta; exp2: p e^(-km/ell) + (1 - p) e^(-km/ell2);
    exp_gauss: p e^(-km/ell) + (1 - p) e^(-(km/ell2)^2); ns_exp: ns_exp(km, ell) with ell (k,) per bus;
    LOCAL (<long>_local): p e^(-km/ell2) + (1 - p) r_long(km/ell), a short-range local part (ell2 = ell_s, weight p)
    added to the long-range form r_long (note p weights ell2 here, ell in exp2).
    Each is PD in R^3 (mixtures of PD kernels with weights p, 1 - p >= 0 are PD; the generalised Cauchy is a
    scale mixture of Gaussians)."""
    if shape in SHAPES:
        return SHAPES[shape](km / ell)
    if shape == "cauchy":
        return (1 + (km / ell) ** 2) ** -beta
    if shape == "exp2":
        return p * np.exp(-km / ell) + (1 - p) * np.exp(-km / ell2)
    if shape == "exp_gauss":
        return p * np.exp(-km / ell) + (1 - p) * np.exp(-((km / ell2) ** 2))
    if shape == "ns_exp":
        return ns_exp(km, np.asarray(ell, float))
    if shape in LOCAL:
        return p * np.exp(-km / ell2) + (1 - p) * SHAPES[LOCAL[shape]](km / ell)
    raise ValueError(shape)


def field_corr(km, ell, w=0.0, shape="exponential", **kw):
    """(k, k) C = w + (1 - w) r, r = kernel(km, shape, ell, **kw)."""
    return w + (1 - w) * kernel(km, shape, ell, **kw)


def zone_matrix(zone, load, n_zones):
    """(k, Z) W_iA = L_i 1{zone_i = A}; zone (k,) int in 0..Z-1, load (k,) MW."""
    W = np.zeros((len(zone), n_zones))
    W[np.arange(len(zone)), zone] = load
    return W


def shape_sum(km, W, ell, shape="exponential", **kw):
    """(Z, Z) Q = W^T r W, the load-weighted sum of the shape over bus pairs of two zones (MW^2)."""
    return W.T @ kernel(km, shape, ell, **kw) @ W


def smooth_q(km, W, q, shape, M=None, cache=None):
    """(Z, Z) Q = W^T r W for model parameters q (dict ell, ell2, p, beta; ell (Z,) zone values for ns_exp, mapped
    to buses by bus_ell(M, ell)). Mixtures are p Q1 + (1 - p) Q2, so each component Q is cached (in `cache`) by its
    own length scale and p steps are free. ns_exp keys include id(M), so a cache shared across fits with different
    interpolation matrices M stays correct (M must not be mutated while the cache lives)."""
    cache = {} if cache is None else cache

    def part(sh, ell, beta=1.0):
        key = (sh, beta, id(M) if sh == "ns_exp" else None) + tuple(np.ravel(ell))
        if key not in cache:
            cache[key] = shape_sum(km, W, bus_ell(M, ell) if sh == "ns_exp" else ell, sh, beta=beta)
        return cache[key]

    if shape == "exp2":
        return q["p"] * part("exponential", q["ell"]) + (1 - q["p"]) * part("exponential", q["ell2"])
    if shape == "exp_gauss":
        return q["p"] * part("exponential", q["ell"]) + (1 - q["p"]) * part("gaussian", q["ell2"])
    if shape in LOCAL:
        return q["p"] * part("exponential", q["ell2"]) + (1 - q["p"]) * part(LOCAL[shape], q["ell"])
    return part(shape, q["ell"], q["beta"] if shape == "cauchy" else 1.0)


def share_factor(share, zone, n_zones):
    """Shared-fraction factor F (n, n): 1 within a zone, sqrt(beta_A beta_B) across zones A != B; share scalar or
    (Z,) beta in [0, 1], zone (n,) zone indices, n_zones Z."""
    if np.ndim(share) == 2:  # (Z, Z) free per-pair cross-zone factor B (unit diagonal), not sqrt(beta_A beta_B)
        B = np.asarray(share, float)
        return np.where(zone[:, None] == zone[None, :], 1.0, B[np.ix_(zone, zone)])
    s = np.sqrt(np.broadcast_to(np.asarray(share, float), (n_zones,)))[zone]
    return np.where(zone[:, None] == zone[None, :], 1.0, np.outer(s, s))


def zone_cov_q(Q, LA, kappa, w=0.0, share=1.0, nug=0.0, HA=None):
    """(Z, Z) G = W^T C W + diag(kappa_A L_A) from Q (Z, Z) = W^T r W and zone loads L_A (Z,) MW, kappa scalar or
    (Z,) per zone (MW), using W^T C W = w L L^T + (1 - w) Q since C = w + (1 - w) r.
    Fractional noise nug (scalar or (Z,), needs HA (Z,) = sum_{i in A} L_i^2, MW^2):
    G = (W^T C W) * sqrt((1 - nug_A)(1 - nug_B)) + diag(nug_A H_A); kappa and nug cannot both be nonzero.
    share (scalar or (Z,)) beta_A: smooth error sqrt(beta) u + sqrt(1 - beta) v, u one network field, v the same
    field shape but independent between zones, so C_ij = r_ij within a zone and sqrt(beta_A beta_B) r_ij across;
    the zone sum only rescales Q: (W^T C W)_AB = sqrt(beta_A beta_B) Q_AB for A != B, Q_AA on the diagonal."""
    Z = len(LA)
    if w != 0.0 and np.any(np.asarray(share) != 1.0):
        raise ValueError("share and the floor w cannot both be set")
    sm = w * np.outer(LA, LA) + (1 - w) * Q
    if np.any(np.asarray(share) != 1.0):
        sm = sm * share_factor(share, np.arange(Z), Z)
    if np.any(np.asarray(nug) != 0.0):
        if np.any(np.asarray(kappa) != 0.0):
            raise ValueError("kappa and nug cannot both be set")
        b = np.sqrt(1 - np.broadcast_to(np.asarray(nug, float), (Z,)))
        return sm * np.outer(b, b) + np.diag((1 - b**2) * HA)
    return sm + np.diag(kappa * LA)


def zone_cov(km, load, zone, n_zones, ell, kappa, w=0.0, shape="exponential", share=1.0, nug=0.0, **kw):
    """(Z, Z) zone covariance per unit zone scale, G = W^T C W + diag(kappa_A L_A)  (MW^2 / s^2); ell per bus (k,)
    for ns_exp, kappa scalar or (Z,), share scalar or (Z,), nug scalar or (Z,) fractional noise (see zone_cov_q)."""
    W = zone_matrix(zone, load, n_zones)
    return zone_cov_q(shape_sum(km, W, ell, shape, **kw), W.sum(0), kappa, w, share, nug, (W**2).sum(0))


def zone_corr(G):
    """(Z, Z) correlation G_AB / sqrt(G_AA G_BB)."""
    s = np.sqrt(np.diag(G))
    return G / np.outer(s, s)


def _sizes(free, n_groups, tie):
    """Number of theta entries per free name: 1, or the group count (one less if a group is tied) for per-zone
    names."""
    return [(n_groups - (tie is not None)) if n in VECTOR else 1 for n in free]


def _groups(groups, n_zones):
    """(Z,) zone -> group index (default: each zone its own group) and the number of groups."""
    g = np.arange(n_zones) if groups is None else np.asarray(groups)
    return g, int(g.max()) + 1


def unpack(theta, free, n_zones=None, tie=None, groups=None, fixed=None):
    """theta (fitted scale: log for LOG names) -> (q, named). q: model parameters ell, kappa, w, ell2, p, beta
    (absent ones: kappa 0, w 0, p 1, beta 1, share 1, nug 0; ellz / kappaz / sharez / nugz fill ell / kappa / share / nug as (Z,)
    arrays); named: free name ->
    natural value (float or (n_groups,)). groups (Z,) int: per-zone names take one value per group (default one
    per zone), expanded to zones in q. With `tie` = group index, per-zone names carry one entry less and the tied
    group gets the mean of the others on the fitted scale: geometric mean for log-scale names, arithmetic mean for
    share. fixed: dict of model parameters held at given natural values (not fitted)."""
    q = dict(ell=None, kappa=0.0, w=0.0, ell2=None, p=1.0, beta=1.0, share=1.0, nug=0.0) | (fixed or {})
    g, n_groups = _groups(groups, n_zones) if any(n in VECTOR for n in free) else (None, 0)
    named, k = {}, 0
    for n, m in zip(free, _sizes(free, n_groups, tie)):
        t = np.asarray(theta[k:k + m], float)
        k += m
        if n in VECTOR and tie is not None:
            t = np.insert(t, tie, t.mean())
        v = np.exp(t) if n in LOG else t
        named[n] = v if n in VECTOR else float(v[0])
        q[VECTOR.get(n, n)] = named[n][g] if n in VECTOR else named[n]
    return q, named


def pack(named, free, tie=None):
    """Inverse of unpack: dict free name -> natural value(s) -> theta on the fitted scale (tied zone dropped)."""
    out = []
    for n in free:
        v = np.atleast_1d(np.asarray(named[n], float))
        if n in VECTOR and tie is not None:
            v = np.delete(v, tie)
        out.append(np.log(v) if n in LOG else v)
    return np.concatenate(out)


def fit_bus_corr(km, load, zone, n_zones, pairs, y, se, free=("ell", "kappa"), shape="exponential", x0=None,
                 starts=None, M=None, tie=None, cache=None, groups=None, fixed=None, max_nfev=None):
    """Weighted least squares of the implied zone correlations on observed ones.
    km (k, k), load (k,) MW, zone (k,) int, pairs (P, 2) zone indices, y (P,) observed correlations, se (P,).
    Minimises sum ((corr_implied - y) / se)^2 over the parameters in `free` (subset of NAMES; LOG names on the log
    scale; ellz / kappaz are per-zone (Z,), ellz needs M (k, Z) bus interpolation weights and shape ns_exp).
    Starts: x0 (one dict, natural units), else `starts` (list of dicts), else the product of GRID over `free`.
    groups (Z,) int: per-zone parameters shared within groups of zones (default one group per zone); named values
    are per group. tie: group index whose per-zone parameters are tied to the mean of the other groups' (geometric
    for log-scale names, arithmetic for share; leave-one-zone-out). fixed: dict of model parameters (e.g. kappa)
    held at given natural values, not fitted. max_nfev: cap on residual evaluations per start (least_squares;
    default None, its own limit), for warm-started refits.
    Component Q = W^T r W is cached by its own shape parameters, so kappa, w and p steps reuse it.
    exp2 grid starts keep ell < ell2 only (the model is symmetric in the two scales).
    Returns dict: params (model q), named (free name -> value), theta, at_bound (name -> bool or (Z,) bool: active
    in least_squares or within BOUND_TOL of a bound in the fitted scale, log for LOG names), cov (n, n) on the fitted
    scale from the Gauss-Newton pinv(J^T J) over the interior entries, scaled by max(1, chi2 / dof), se (name ->
    natural-unit se by the delta method; nan at a bound, tied, or for all parameters when jac_cond > COND_MAX, i.e.
    unidentified), jac_cond (largest / smallest singular value of the interior J), chi2, dof (pairs minus interior
    parameters), implied (P,)."""
    import scipy.optimize
    free = tuple(free)
    W = zone_matrix(zone, load, n_zones)
    LA, HA = W.sum(0), (W**2).sum(0)
    i, j = np.asarray(pairs).T
    cache = {} if cache is None else cache
    sizes = _sizes(free, _groups(groups, n_zones)[1], tie)

    def implied(theta):
        q = unpack(theta, free, n_zones, tie, groups, fixed)[0]
        G = zone_cov_q(smooth_q(km, W, q, shape, M, cache), LA, q["kappa"], q["w"], q["share"], q["nug"], HA)
        return zone_corr(G)[i, j]

    def res(theta):
        return (implied(theta) - y) / se

    tr = lambda n, v: np.log(v) if n in LOG else v  # noqa: E731
    lo = np.concatenate([np.full(m, tr(n, BOUNDS[n][0])) for n, m in zip(free, sizes)])
    hi = np.concatenate([np.full(m, tr(n, BOUNDS[n][1])) for n, m in zip(free, sizes)])
    if x0 is not None:
        starts = [x0]
    if starts is None:
        if any(n in VECTOR for n in free):
            raise ValueError("per-zone parameters need explicit starts")
        g = np.array(np.meshgrid(*[GRID[n] for n in free], indexing="ij")).reshape(len(free), -1).T
        starts = [dict(zip(free, s)) for s in g]
        if shape == "exp2" and "ell2" in free:
            starts = [s for s in starts if s["ell"] < s["ell2"]]
    best = None
    for s in starts:
        t0 = np.clip(pack(s, free, tie), lo, hi)
        sol = scipy.optimize.least_squares(res, t0, bounds=(lo, hi), max_nfev=max_nfev)
        if best is None or sol.cost < best.cost:
            best = sol
    chi2 = 2 * best.cost
    n_th = len(best.x)
    bound = (best.active_mask != 0) | (best.x - lo < BOUND_TOL) | (hi - best.x < BOUND_TOL)
    dof = max(len(y) - int((~bound).sum()), 1)
    J = best.jac[:, ~bound]
    sv = np.linalg.svd(J, compute_uv=False)
    cond = float(sv[0] / sv[-1]) if len(sv) else np.nan
    cov = np.full((n_th, n_th), np.nan)
    if not cond > COND_MAX:
        cov[np.ix_(~bound, ~bound)] = np.linalg.pinv(J.T @ J) * max(1.0, chi2 / dof)
    se_t = np.where(bound, np.nan, np.sqrt(np.diag(cov)))
    q, named = unpack(best.x, free, n_zones, tie, groups, fixed)
    at_bound, se_n, k = {}, {}, 0
    for n, m in zip(free, sizes):
        b, s = bound[k:k + m], se_t[k:k + m]
        k += m
        if n in VECTOR and tie is not None:
            b, s = np.insert(b, tie, False), np.insert(s, tie, np.nan)
        s = named[n] * s if n in LOG else s
        at_bound[n] = b if n in VECTOR else bool(b[0])
        se_n[n] = s if n in VECTOR else float(np.ravel(s)[0])
    return dict(params=q, named=named, at_bound=at_bound, theta=best.x, cov=cov, se=se_n, chi2=chi2, dof=dof,
                jac_cond=cond, implied=implied(best.x))


def bus_model(km, load, zone, n_zones, ell, kappa=0.0, w=0.0, shape="exponential", sd_frac=None, s0=None, share=1.0,
              nug=0.0, **kw):
    """Bus error model from fitted correlation parameters (ell (k,) per bus for ns_exp; kappa scalar or (Z,) per
    zone, MW; share scalar or (Z,) zone shared fraction, C_ij scaled by sqrt(beta_A beta_B) across zones, see
    zone_cov_q; nug scalar or (Z,) fractional independent noise, exclusive with kappa; kw: ell2, p, beta for kernel).
    Zone scales s_A (Z,): from sd_frac (Z,) observed zone sd / zone load, s_A = sd_frac_A L_A / sqrt(G_AA), or one
    s0 for all zones. Returns sd (k,) MW = s_z L_i sqrt(1 + kappa_z / L_i), R (k, k) = C a a^T off the diagonal, 1 on
    it, a (k,) with a_i^2 = 1 / (1 + kappa_z(i) / L_i), s_zone (Z,), G (Z, Z) zone covariance per unit scale,
    WCW (Z, Z) its smooth part (W^T C W, scaled by sqrt((1 - nug_A)(1 - nug_B)) when nug is set).
    With nug: sd_i = s_z L_i (a fixed fraction of load), a_i = sqrt(1 - nug_z(i)), G = WCW + diag(nug_A H_A).
    kappa > 0 (or nug > 0) is required in the zone of at least one bus of each co-located pair: otherwise R has two
    equal rows."""
    if w != 0.0 and np.any(np.asarray(share) != 1.0):
        raise ValueError("share and the floor w cannot both be set")
    k = len(load)
    kap = np.broadcast_to(np.asarray(kappa, float), (n_zones,))
    nugz = np.broadcast_to(np.asarray(nug, float), (n_zones,))
    frac = bool(np.any(nugz != 0.0))
    if frac and np.any(kap != 0.0):
        raise ValueError("kappa and nug cannot both be set")
    iu = np.triu_indices(k, 1)
    same = km[iu] == 0  # co-located bus pairs: R has two equal rows unless one of the pair has a local term
    loc = (nugz if frac else kap)[np.asarray(zone)] > 0
    if np.any(same & ~loc[iu[0]] & ~loc[iu[1]]):
        raise ValueError("co-located buses with kappa = 0 (or nug = 0) in their zones give a singular R")
    C = field_corr(km, ell, w, shape, **kw)
    if np.any(np.asarray(share) != 1.0):  # zone shared fraction (see zone_cov_q); PSD as Hadamard sums
        C = C * share_factor(share, np.asarray(zone), n_zones)
    W = zone_matrix(zone, load, n_zones)
    LA = W.sum(0)
    if frac:
        bz = np.sqrt(1 - nugz)
        WCW = (W.T @ C @ W) * np.outer(bz, bz)
        G = WCW + np.diag(nugz * (W**2).sum(0))
        a = bz[zone]
    else:
        WCW = W.T @ C @ W
        G = WCW + np.diag(kap * LA)
        a = 1 / np.sqrt(1 + kap[zone] / load)
    s_zone = (np.asarray(sd_frac) * LA / np.sqrt(np.diag(G)) if sd_frac is not None
              else np.full(n_zones, float(s0)))
    R = C * np.outer(a, a)
    np.fill_diagonal(R, 1.0)
    sd = s_zone[zone] * load * (1.0 if frac else np.sqrt(1 + kap[zone] / load))
    return dict(sd=sd, R=R, a=a, s_zone=s_zone, G=G, WCW=WCW)
