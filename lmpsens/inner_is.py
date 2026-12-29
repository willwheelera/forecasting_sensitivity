"""Inner importance sampling for tail prices: scans, zone and bus mixture proposals, weights and estimates."""
from lmpsens import importance as li
import numpy as np
import pandas as pd
import time
from lmpsens.distributions import _jf_ab, jf_moments
from lmpsens import copula as cop
from lmpsens import opfpool as opool
from lmpsens import zone_theta as zth


SCAN_MAX, SCAN_ITERS, S_MAX = 30.0, 6, 11  # single-bus scan: up to 30 sd, bisection steps, IS set size


# weight of the common-mode IS component (0 when the scan finds no common shift). 1/2: no tuning, and since
# w <= (p / q_m) / pi_m each mechanism (single-bus tails, system-wide shift) loses at most a factor 2 in weight
# against its own proposal
ALPHA_C = 0.5


# defensive nominal component (weight DELTA_D of the mixture, so every w <= 1 / DELTA_D) and the common component's
# t dof and scale factor on the sd of phi pi_hat (heavier than the ideal marginal, which ends sharply at low s)
DELTA_D, NU_C, SCALE_C = 0.1, 5.0, 1.5


# fine s grid for the mode / sd of phi Phi(a + b s): starts at 0 because shedding needs above-forecast total load
# (P(shed | s < 0) is negligible in both cases' scans), and phi has negligible mass beyond 6
FINE_GRID = np.arange(0.0, 6.0 + 1e-9, 0.01)


# conditional common-mode scan: s grid (normal-score units) and z_perp draws per grid point (seed SEED + 5);
# 19 x 30 = 570 solves
COND_GRID, COND_M = np.arange(0.0, 4.5 + 1e-9, 0.25), 30


def scan_thresholds(net, pd0, loaded, sd, buses=None, cmax=SCAN_MAX, iters=SCAN_ITERS):
    """Forecast-based single-bus scan (no sampled data): with every other error 0 (the forecast), the smallest c in
    sd_j units with shedding when x_j = c sd_j, by one solve at cmax per bus then bisection (iters steps, upper end
    returned; assumes shedding is monotone in x_j). Returns thresholds (k,) (inf: none up to cmax), solve count."""
    k = len(sd)
    buses = np.arange(k) if buses is None else np.asarray(buses)
    E = np.zeros((len(buses), k))
    E[np.arange(len(buses)), buses] = cmax * sd[buses]
    hit = opool.sheds(net, pd0, loaded, E)
    solves = len(buses)
    th = np.full(k, np.inf)
    lo, hi = np.zeros(hit.sum()), np.full(hit.sum(), cmax)
    jb = buses[hit]
    for _ in range(iters):
        mid = (lo + hi) / 2
        E = np.zeros((len(jb), k))
        E[np.arange(len(jb)), jb] = mid * sd[jb]
        h = opool.sheds(net, pd0, loaded, E)
        solves += len(jb)
        hi, lo = np.where(h, mid, hi), np.where(h, lo, mid)
    th[jb] = hi
    return th, solves


def scan_common(net, pd0, loaded, sd, cmax=SCAN_MAX, iters=12):
    """Smallest common shift c (sd units, x = c sd at every bus, from the forecast) with shedding, by bisection;
    inf if none at cmax. Returns c, solves."""
    if not opool.sheds(net, pd0, loaded, (cmax * sd)[None])[0]:
        return np.inf, 1
    lo, hi = 0.0, cmax
    for _ in range(iters):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if opool.sheds(net, pd0, loaded, (mid * sd)[None])[0] else (mid, hi)
    return hi, iters + 1


def common_direction(sd, R):
    """Common-mode (total-load) direction in normal-score space: v = sd / sqrt(sd^T R sd) (k,), so s = z v ~ N(0, 1)
    under p (the linearised total error sum_i sd_i z_i, standardised), and a = R v (k,), the regression E[z | s] = a s.
    z_perp = z - a s is independent of s (Cov(z_perp, s) = R v - a v^T R v = 0)."""
    v = sd / np.sqrt(sd @ R @ sd)
    return v, R @ v


def common_threshold(m, c_sys, v):
    """s at the scan's common shift x = c_sys sd (all buses, from the forecast): normal scores of the standardised
    error e = (c_sys - b - loc) / scale (lmpsens.copula.std_err, loc, scale = copula.marg(m)) under the target marginals,
    projected on v. inf if c_sys is inf."""
    if not np.isfinite(c_sys):
        return np.inf
    return float(li.jf_parts(cop.std_err(c_sys * m["sd"], m["b"], 1.0, m["sd"], *cop.marg(m))[None], m["nu"], m["g"])[1][0] @ v)


def z_to_x(m, z):
    """Errors x (n, k) MW from normal scores z (n, k) under the target marginals: x = b sd + sd (loc + scale (T(z) - mean) / sd_T),
    loc, scale = lmpsens.copula.marg(m)."""
    T = cop.shape_table(m["nu"], m["g"]).T(z)
    mj, st, _, _ = jf_moments(*_jf_ab(m["nu"], m["g"])[:2])
    loc, scale = cop.marg(m)
    return m["b"] * m["sd"] + m["sd"] * (loc + scale * (T - mj) / st)


def x_to_s(m, x, v):
    """Common-mode score s = z v (n,) from errors x (n, k) MW (z: normal scores under the target marginals)."""
    return li.jf_parts(cop.std_err(x, m["b"], 1.0, m["sd"], *cop.marg(m)), m["nu"], m["g"])[1] @ v


def common_scan(net, pd0, loaded, m, va, rng, grid=COND_GRID, n_per=COND_M, mw=False):
    """Forecast-based conditional scan along the common mode: n_per draws z_perp = z - a (z v), z ~ N(0, R) (shared
    across the grid), set z = z_perp + a s for each s in grid (G,), map to x and solve. Returns the shed outcomes
    (G, n_per) bool and the solve count G n_per; with mw, also the shed MW (G, n_per) as a third value."""
    v, a = va
    z = rng.standard_normal((n_per, len(v))) @ np.linalg.cholesky(m["R"]).T
    zperp = z - np.outer(z @ v, a)
    Z = (zperp[None] + grid[:, None, None] * a).reshape(-1, len(v))
    if mw:
        shed = opool.solve_samples(net, pd0, loaded, z_to_x(m, Z), np.array([0]))[1].reshape(len(grid), n_per)
        return shed > opool.SHED_TOL, shed.size, shed
    hit = opool.sheds(net, pd0, loaded, z_to_x(m, Z)).reshape(len(grid), n_per)
    return hit, hit.size


def probit_se(s, y, a, b):
    """Standard errors (se_a, se_b) of the probit ML fit from the observed information at (a, b); nan if singular."""
    import scipy.stats

    u = a + b * s
    sg = np.where(y, 1.0, -1.0)
    r = scipy.stats.norm.pdf(sg * u) / np.maximum(scipy.stats.norm.cdf(sg * u), 1e-300)
    w = r * (r + sg * u)  # -d2 log Phi(sg u) / du2
    X = np.c_[np.ones_like(s), s]
    try:
        return tuple(np.sqrt(np.diag(np.linalg.inv(X.T @ (w[:, None] * X)))))
    except np.linalg.LinAlgError:
        return np.nan, np.nan


def probit_fit(s, y):
    """Maximum-likelihood probit P(y | s) = Phi(a + b s) for outcomes y (n,) bool at s (n,). b is bounded to
    [0, 50]: b >= 0 because raising every load along the common mode cannot make shedding less likely (monotone
    in s), and the upper bound stops perfect separation sending b to infinity. Returns a, b, converged (bool);
    (nan, nan, False) if y has no hits."""
    import scipy.optimize
    import scipy.stats

    if not y.any():
        return np.nan, np.nan, False
    sg = np.where(y, 1.0, -1.0)

    def nll(p):
        return -scipy.stats.norm.logcdf(sg * (p[0] + p[1] * s)).sum()

    r = scipy.optimize.minimize(nll, np.array([-3.0, 1.0]), method="L-BFGS-B", bounds=[(-200, 200), (0, 50)])
    return float(r.x[0]), float(r.x[1]), bool(r.success)


def common_proposal(grid, pi, floor=None):
    """Mode and sd of the ideal s-marginal phi(s) pi(s), normalised on grid (G,) (sd floored at floor, default the
    grid step). (nan, nan) if pi = 0 everywhere."""
    import scipy.stats

    d = scipy.stats.norm.pdf(grid) * pi
    if d.sum() == 0:
        return np.nan, np.nan
    d = d / d.sum()
    mu = d @ grid
    floor = grid[1] - grid[0] if floor is None else floor
    return float(grid[np.argmax(d)]), float(max(np.sqrt(d @ (grid - mu) ** 2), floor))


def sample_common_mix_blocks(rng, n, m, S, nu_q, loc, scale, alpha, va, nu_c=NU_C, delta=DELTA_D, block=opool.BLOCK):
    """sample_common_mix in blocks of `block` rows: yields (x, log w, z_p, comp) per block, identical draws. The stream
    is u (n), then eps (n, k), then tq (n): u and tq are small and drawn whole (tq after skipping the eps draws, whose
    rows are consumed in order, so the block draws below reproduce them), then the generator state is rewound to the
    start of eps and the blocks draw their rows. See sample_common_mix for the mixture."""
    import scipy.stats

    k = len(m["sd"])
    S = np.asarray(S, int)
    alpha = alpha if np.isfinite(loc) else 0.0
    v, a = va
    Lc = np.linalg.cholesky(m["R"])
    u = rng.random(n)
    comp = np.where(u < delta, 2, np.where(u < delta + (1 - delta) * alpha, 1, 0))
    nu_q_v, g_q_v = proposal_shape(m["nu"], m["g"], S, nu_q) if len(S) else (m["nu"], m["g"])
    one = n <= block
    if not one:
        state = rng.bit_generator.state
        for lo in range(0, n, block):
            rng.standard_normal((min(block, n - lo), k))  # skipped: advance the stream to tq
    tq = None
    if not one:
        tq = scipy.stats.t.rvs(nu_c, size=n, random_state=rng)
        end, rng.bit_generator.state = rng.bit_generator.state, state
    tab = cop.shape_table(nu_q_v, g_q_v)
    D, om = common_D(m, loc, scale, alpha, va)
    for lo in range(0, n, block):
        nb = min(block, n - lo)
        eps = rng.standard_normal((nb, k))
        if one:
            tq = scipy.stats.t.rvs(nu_c, size=n, random_state=rng)
        tqb, cb = tq[lo:lo + nb], comp[lo:lo + nb]
        x = np.empty((nb, k))
        zp = np.empty((nb, k))
        i0, i1, i2 = cb == 0, cb == 1, cb == 2
        x[i0], zp[i0], _ = cop.copula_sample(eps[i0], m["b"], 1.0, m["sd"], m["R"], tab, *cop.marg(m))
        z1 = eps[i1] @ Lc.T
        z1 += np.outer(loc + scale * tqb[i1] - z1 @ v, a) if i1.any() else 0.0
        x[i1], zp[i1] = z_to_x(m, z1), z1
        zp[i2] = eps[i2] @ Lc.T
        x[i2] = z_to_x(m, zp[i2])
        if len(S):
            e = cop.std_err(x[:, S], m["b"][S], 1.0, m["sd"][S], *cop.marg(m, S))
            zS = li.jf_parts(e, m["nu"][S], m["g"][S])[1]
            zp[:, S] = np.where(i0[:, None], zS, zp[:, S])
        yield x, mix_log_w(zone_mix_log_parts(x, zp, m, S, nu_q, D, nu_c), om, delta), zp, cb
    if not one:
        rng.bit_generator.state = end


def sample_common_mix(rng, n, m, S, nu_q, loc, scale, alpha, va, nu_c=NU_C, delta=DELTA_D):
    """Mixture proposal q = delta p + (1 - delta) ((1 - alpha) q_prod + alpha q_c) at theta0 (b, s = 1, sd, R, nu, g
    from m). p: defensive nominal component, so w <= 1 / delta.
    q_prod: the 'prod' proposal (1/nu = max(1/nu_i, 1/nu_q) at S). q_c: p with the common-mode score s = z v replaced
    by loc + scale t_nu_c (z_perp kept), i.e. z = z_p + a (s' - s), target marginals; va = (v, a) from common_direction.
    Exact density ratios, with z_p the normal scores of x under p and e_S = (x_S - b_S sd_S) / sd_S:
      log q_prod / p = -copula_log_ratio(e_S, z_p; p shapes, q shapes),
      log q_c / p = log t_nu_c((s - loc) / scale) - log scale - log phi(s),
    log w = log p / q = -log(delta + (1 - delta)(1 - alpha) q_prod / p + (1 - delta) alpha q_c / p). Returns x (n, k)
    MW, log w (n,), z_p (n, k), comp (n,) (0 prod, 1 common, 2 nominal). alpha = 0 or loc not finite: no q_c.
    All n rows at once; sample_common_mix_blocks gives the same draws in blocks."""
    if n == 0:
        k = len(m["sd"])
        return np.empty((0, k)), np.empty(0), np.empty((0, k)), np.empty(0, int)
    out = list(sample_common_mix_blocks(rng, n, m, S, nu_q, loc, scale, alpha, va, nu_c, delta, block=n))
    return tuple(np.concatenate([o[j] for o in out]) for j in range(4))


def common_D(m, loc, scale, alpha, va):
    """The production mixture (1 - alpha) q_prod + alpha q_c in zone-mixture form: directions D (only the common one,
    none if alpha = 0 or loc not finite) and weights omega ([1 - alpha, alpha] or [1])."""
    use = alpha > 0 and np.isfinite(loc)
    J = 1 if use else 0
    D = dict(V=va[0][:, None][:, :J], A=va[1][:, None][:, :J], loc=np.array([loc])[:J], scale=np.array([scale])[:J])
    return D, (np.array([1 - alpha, alpha]) if use else np.ones(1))


def common_mix_log_w(x, z_p, m, S, nu_q, loc, scale, alpha, va, nu_c=NU_C, delta=DELTA_D):
    """log p0 / g (n,) of the theta0 shed proposal g = sample_common_mix's mixture, for any errors x (n, k) MW with z_p (n, k) their
    normal scores under p0 (the model m): the weight sample_common_mix_blocks returns for its own draws, but from x alone
    (so it also weighs draws of another model). alpha = 0 or loc not finite: no q_c. Computed as
    mix_log_w(zone_mix_log_parts(...)) with the common direction only (common_D)."""
    D, om = common_D(m, loc, scale, alpha, va)
    return mix_log_w(zone_mix_log_parts(x, z_p, m, np.asarray(S, int), nu_q, D, nu_c), om, delta)


# Zone-mixture shed proposal: q = delta p + (1 - delta) sum_j omega_j q_j over j = prod, common, zone directions.
# Zone scan (per zone direction): s on ZONE_GRID, ZONE_M z_perp draws per s, seed [SEED + 6, zone index].
ZONE_GRID, ZONE_M, ZONE_FINE = np.arange(0.0, 6.0 + 1e-9, 0.25), 20, np.arange(0.0, 8.0, 0.01)


PILOT_FRAC, W_FLOOR, W_PROD = 0.1, 0.02, 0.5


def zone_direction(m, j):
    """Zone-total direction of zone j in normal-score space: v = w / sqrt(w^T R w), w = sd 1_{zone j} (k,), so
    s = z v ~ N(0, 1) under p (the zone's linearised total error, standardised); a = R v (k,), E[z | s] = a s."""
    w = m["sd"] * (m["zone"] == j)
    v = w / np.sqrt(w @ m["R"] @ w)
    return v, m["R"] @ v


def scan_mass(pa, pb, grid=ZONE_FINE):
    """Scan-estimated shed mass along a direction: int phi(s) Phi(pa + pb s) ds on grid (G,) (Riemann sum); 0 if pa is nan."""
    import scipy.stats

    if not np.isfinite(pa):
        return 0.0
    return float((scipy.stats.norm.pdf(grid) * scipy.stats.norm.cdf(pa + pb * grid)).sum() * (grid[1] - grid[0]))


def zone_scans(net, pd0, loaded, m, seed):
    """Forecast-based conditional scan along each zone direction (common_scan with zone_direction(m, j), grid ZONE_GRID,
    ZONE_M draws, rng [seed + 6, j]), probit fit, and the placement of that zone's t component: loc = mode and sd of
    phi(s) Phi(a + b s) on ZONE_FINE (sd floor 0.05), scale = SCALE_C sd. Returns a DataFrame with one row per zone
    (zone index j, pa, pb, p_ok, hits, solves, loc, sd_s, scale, mass = scan_mass), loc nan if no hit."""
    import scipy.stats

    rows = []
    for j in range(len(m["zones"])):
        hit, n = common_scan(net, pd0, loaded, m, zone_direction(m, j), np.random.default_rng([seed + 6, j]),
                             grid=ZONE_GRID, n_per=ZONE_M)
        pa, pb, ok = probit_fit(np.repeat(ZONE_GRID, ZONE_M), hit.ravel())
        if not ok and np.isfinite(pa):
            print(f"WARNING: zone_scans: the probit fit for zone {m['zones'][j]} did not converge", flush=True)
        loc, sd_s = (common_proposal(ZONE_FINE, scipy.stats.norm.cdf(pa + pb * ZONE_FINE), floor=0.05)
                     if np.isfinite(pa) else (np.nan, np.nan))
        rows.append(dict(j=j, zone=str(m["zones"][j]), pa=pa, pb=pb, p_ok=ok, hits=int(hit.sum()), solves=n, loc=loc,
                         sd_s=sd_s, scale=SCALE_C * sd_s, mass=scan_mass(pa, pb)))
    return pd.DataFrame(rows)


def mix_directions(m, P, zs):
    """Directional components of the zone mixture for model m: the common direction (loc, scale from shed_proposal's P,
    mass from its probit) if its loc is finite, then each zone of zs (zone_scans) with finite loc. Returns dict
    V, A (k, J) (directions v_j, a_j = R v_j), loc, scale, mass (J,), names (J,)."""
    va = [common_direction(m["sd"], m["R"])] if np.isfinite(P["loc"]) else []
    loc, scale, mass = ([P["loc"]], [P["scale"]], [scan_mass(P["pa"], P["pb"])]) if va else ([], [], [])
    names = ["common"] if va else []
    for r in zs[np.isfinite(zs["loc"])].itertuples():
        va.append(zone_direction(m, r.j))
        loc.append(r.loc), scale.append(r.scale), mass.append(r.mass), names.append(f"zone {r.zone}")
    k = len(m["sd"])
    V, A = (np.stack([d[i] for d in va], 1) if va else np.empty((k, 0)) for i in (0, 1))
    return dict(V=V, A=A, loc=np.array(loc), scale=np.array(scale), mass=np.array(mass), names=names)


def seed_weights(D, mode="equal", w_prod=W_PROD, floor=W_FLOOR):
    """Initial mixture weights omega (1 + J,) over [prod, directions of D], sum 1. prod gets w_prod; the directions share
    1 - w_prod: 'equal': common half, zones the other half equally (all to the zones if no common, all to common if no
    zones); 'scan': proportional to each direction's scan mass D['mass'], floored at `floor` (floor_weights)."""
    J = len(D["names"])
    if J == 0:
        return np.ones(1)
    if mode == "scan" and D["mass"].sum() > 0:
        d = floor_weights(D["mass"] / D["mass"].sum(), floor / (1 - w_prod))
    else:
        has_c = D["names"][0] == "common"
        nz = J - has_c
        d = np.r_[[0.5 if nz else 1.0] if has_c else [], np.full(nz, (0.5 if has_c else 1.0) / max(nz, 1))]
    return np.r_[w_prod, (1 - w_prod) * d]


def floor_weights(share, floor):
    """Weights (K,) from shares (K,) summing to 1, with each weight >= floor and the sum kept at 1:
    omega_j = floor + (1 - K floor) share_j (needs K floor < 1)."""
    K = len(share)
    if K * floor >= 1:
        raise ValueError(f"floor {floor} too large for {K} components")
    return floor + (1 - K * floor) * share


def zone_mix_log_parts(x, z_p, m, S, nu_q, D, nu_c=NU_C):
    """log q_j / p (n, 1 + J) for errors x (n, k) MW with normal scores z_p (n, k) under p (model m): column 0 the prod
    component (1/nu = max(1/nu_i, 1/nu_q) at S; 0 if S is empty), column 1 + j the direction j of D:
    log t_nu_c((s_j - loc_j) / scale_j) - log scale_j - log phi(s_j), s_j = z_p v_j."""
    import scipy.stats

    S = np.asarray(S, int)
    if len(S):
        nu_q_v, g_q_v = proposal_shape(m["nu"], m["g"], S, nu_q)
        Rinv = m["Rinv"] if "Rinv" in m else np.linalg.inv(m["R"])
        e = cop.std_err(x[:, S], m["b"][S], 1.0, m["sd"][S], *cop.marg(m, S))
        L_prod = -li.copula_log_ratio(e, z_p, Rinv, S, (m["nu"][S], m["g"][S]), (nu_q_v[S], g_q_v[S]))
    else:
        L_prod = np.zeros(len(x))
    s = z_p @ D["V"]
    L_d = scipy.stats.t.logpdf((s - D["loc"]) / D["scale"], nu_c) - np.log(D["scale"]) - scipy.stats.norm.logpdf(s)
    return np.c_[L_prod, L_d]


def mix_log_w(L, omega, delta=DELTA_D):
    """log w = log p / q (n,) of q = delta p + (1 - delta) sum_j omega_j q_j, from L = log q_j / p (n, K), omega (K,)."""
    import scipy.special

    with np.errstate(divide="ignore"):
        return -np.logaddexp(np.log(delta), np.log1p(-delta) + scipy.special.logsumexp(L + np.log(omega), axis=1))


def responsibilities(L, omega):
    """r_ij = omega_j q_j(x_i) / sum_k omega_k q_k(x_i) (n, K) over the non-defensive components; rows sum to 1."""
    import scipy.special

    with np.errstate(divide="ignore"):
        u = L + np.log(omega)
    return np.exp(u - scipy.special.logsumexp(u, axis=1, keepdims=True))


def pilot_weights(L, lw, f, omega, floor=W_FLOOR):
    """Pilot update of the mixture weights (K,): each hit's weighted mass w_i f_i is split over the components by
    responsibility r_ij (responsibilities(L, omega)); share_j = sum_i w_i f_i r_ij / sum_i w_i f_i (the EM / cross-entropy
    step for the weights towards the zero-variance density p f / P); omega' = floor_weights(share, floor). L (n, K),
    lw (n,) log w under omega, f (n,) bool. No hits: omega unchanged."""
    h = np.exp(lw) * f
    if h.sum() == 0:
        return np.asarray(omega, float)
    i = h > 0  # rows with h = 0 may have all L = -inf (one-sided components) and NaN responsibilities; 0 * NaN would poison the sum
    return floor_weights(h[i] @ responsibilities(L[i], omega) / h.sum(), floor)


def two_stage_omega(n1, omega1, n2, omega2):
    """Weights (K,) of the balance-heuristic mixture (n1 q(omega1) + n2 q(omega2)) / (n1 + n2) = q((n1 omega1 + n2 omega2) / (n1 + n2))
    (the defensive part delta p is the same in both stages)."""
    return (n1 * np.asarray(omega1) + n2 * np.asarray(omega2)) / (n1 + n2)


def sample_zone_mix_blocks(rng, n, m, S, nu_q, D, omega, nu_c=NU_C, delta=DELTA_D, block=opool.BLOCK):
    """Draws from q = delta p + (1 - delta) sum_j omega_j q_j (prod, then the directions of D; see zone_mix_log_parts), in
    blocks of `block` rows. Stream: comp (n) from rng.choice, t_nu_c draws (n), then eps (n, k) rows in order, so the
    draws do not depend on block. Direction j: z = z_p + a_j (loc_j + scale_j t - z_p v_j) with z_p ~ N(0, R), i.e. s_j
    replaced, z - E[z | s_j] kept; prod: lmpsens.copula.copula_sample with the q shapes at S. Yields (x (b, k) MW, L (b, K) = log q_j / p,
    z_p (b, k) normal scores under p, comp (b,)): comp j < K the component, K the defensive nominal p."""
    k, K = len(m["sd"]), len(omega)
    S = np.asarray(S, int)
    comp = rng.choice(K + 1, n, p=np.r_[(1 - delta) * np.asarray(omega), delta])
    tq = rng.standard_t(nu_c, n)
    nu_q_v, g_q_v = proposal_shape(m["nu"], m["g"], S, nu_q) if len(S) else (m["nu"], m["g"])
    tab = cop.shape_table(nu_q_v, g_q_v)
    Lc = np.linalg.cholesky(m["R"])
    for lo in range(0, n, block):
        nb = min(block, n - lo)
        eps = rng.standard_normal((nb, k))
        cb, tb = comp[lo:lo + nb], tq[lo:lo + nb]
        x, zp = np.empty((nb, k)), eps @ Lc.T
        i0 = cb == 0
        x[i0], zq, _ = cop.copula_sample(eps[i0], m["b"], 1.0, m["sd"], m["R"], tab, *cop.marg(m))
        idir = (cb >= 1) & (cb < K)
        jd = cb[idir] - 1
        zd = zp[idir]
        zp[idir] = zd + D["A"][:, jd].T * (D["loc"][jd] + D["scale"][jd] * tb[idir] - np.einsum("ik,ki->i", zd, D["V"][:, jd]))[:, None]
        x[~i0] = z_to_x(m, zp[~i0])
        zp[i0] = zq
        if len(S) and i0.any():  # normal scores under p at S (zq holds them under the q shapes)
            zp[np.ix_(np.flatnonzero(i0), S)] = li.jf_parts(cop.std_err(x[i0][:, S], m["b"][S], 1.0, m["sd"][S], *cop.marg(m, S)),
                                                           m["nu"][S], m["g"][S])[1]
        yield x, zone_mix_log_parts(x, zp, m, S, nu_q, D, nu_c), zp, cb


def pilot_size(n, pilot_frac):
    """Pilot sample count n1 = round(pilot_frac n); both stages must be non-empty (0 < n1 < n)."""
    n1 = int(round(pilot_frac * n))
    if not 0 < n1 < n:
        raise ValueError(f"pilot of {n1} of {n} samples: need 0 < round(pilot_frac n) < n (pilot_frac {pilot_frac:g})")
    return n1


def combine_stages(L, n1, omega1, omega2):
    """Balance-heuristic weights of a two-stage run: L (n, K) log q_j / p of the n1 pilot rows (drawn from q(omega1))
    followed by the n - n1 main rows (from q(omega2)). Returns stage (n,) (1 pilot, 2 main), omega_bar (K,)
    = two_stage_omega, lw (n,) = mix_log_w(L, omega_bar), lw2 (n - n1,) = mix_log_w(L[n1:], omega2)."""
    n = len(L)
    om_bar = two_stage_omega(n1, omega1, n - n1, omega2)
    return dict(stage=np.r_[np.ones(n1, int), np.full(n - n1, 2)], omega_bar=om_bar, lw=mix_log_w(L, om_bar),
                lw2=mix_log_w(L[n1:], omega2))


def zone_is(pool, rng, n, m, S, nu_q, D, omega1, v, loaded, col, block, pilot_frac=PILOT_FRAC, floor=W_FLOOR):
    """Two-stage zone-mixture IS for P(shed) (one OPF per sample, solve_blocks): pilot of n1 = round(pilot_frac n) draws from
    q(omega1), weights updated by pilot_weights (floor), then n2 = n - n1 draws from q(omega2). All n samples are weighted
    by the balance heuristic, as draws from q_bar = (n1 q(omega1) + n2 q(omega2)) / n = q(omega_bar):
      P_hat = (1/n) sum_i f(x_i) p(x_i) / q_bar(x_i),  omega_bar = (n1 omega1 + n2 omega2) / n,
    unbiased for fixed omega2; omega2 depends on the pilot draws (adaptive), a small bias checked by the stage-2-only
    estimate (1/n2) sum_{stage 2} f p / q(omega2), unbiased given omega2. se: the iid formula over all n terms.
    v (k,): common direction, for the score s = z_p v kept per sample. Returns dict lmp, shed, st, bd (cat_solves), L (n, K),
    comp, s, stage (1 pilot, 2 main) (n,), omega1, omega2, omega_bar, lw (n,), lw2 (n2,) stage-2 log w, t_sample, t_wall (s)."""
    n1 = pilot_size(n, pilot_frac)
    keep = dict(L=[], comp=[], s=[])
    ts = [0.0]

    def blocks(gen):
        while True:
            t0 = time.perf_counter()
            try:
                x, L, zp, cb = next(gen)
            except StopIteration:
                return
            keep["L"].append(L), keep["comp"].append(cb), keep["s"].append(zp @ v)
            ts[0] += time.perf_counter() - t0
            yield x

    t0 = time.perf_counter()
    o1 = opool.solve_blocks(pool, blocks(sample_zone_mix_blocks(rng, n1, m, S, nu_q, D, omega1, block=block)), loaded, col, col[0], opool.IS_CHUNK)
    L1 = np.concatenate(keep["L"])
    omega2 = pilot_weights(L1, mix_log_w(L1, omega1), o1[1] > opool.SHED_TOL, omega1, floor)
    o2 = opool.solve_blocks(pool, blocks(sample_zone_mix_blocks(rng, n - n1, m, S, nu_q, D, omega2, block=block)), loaded, col, col[0], opool.IS_CHUNK)
    t_wall = time.perf_counter() - t0
    lmp, shed, st, bd = opool.cat_solves([o1, o2])
    L = np.concatenate(keep["L"])
    return dict(lmp=lmp, shed=shed, st=st, bd=bd, L=L, comp=np.concatenate(keep["comp"]), s=np.concatenate(keep["s"]),
                omega1=np.asarray(omega1), omega2=omega2, n1=n1, t_sample=ts[0], t_wall=t_wall,
                **combine_stages(L, n1, omega1, omega2))


def log_p_exact(x, m, b, s, nu, g):
    """Exact log density (n,) of the copula model x = b sd + s sd e of model m (its own sd (k,) and R (k, k); drawn rho / nug
    give each draw its own): li.copula_logdens plus the dropped -log|R| / 2. x (n, k) MW; b, s, nu, g as theta_model. Returns log p, z."""
    lp, z = li.copula_logdens(x, b, s, m["sd"], nu, g, np.linalg.inv(m["R"]), *cop.marg(m))
    return lp - 0.5 * np.linalg.slogdet(m["R"])[1], z


def tail_proposal(X, masks, m, nu, infl=1.2, cos_min=0.8, clusters=0, seed=0):
    """1-D tilt proposal g_c for lambda > c in the whitened normal-score space of theta0 (copula N(0, I) after w = Lc^-1 z, z the normal scores
    of m's marginals, Lc Lc^T = R). X (n, k) MW theta0 errors, masks (n, L) bool exceedance of c at each test bus. u = normalised mean of w
    over the exceeders of the union event; if the per-bus means u_j have a cosine < cos_min with u (any bus), one tilt per bus (equal mixture).
    Tilt j: w' = w + (s - u_j.w) u_j, s ~ loc_j + scale_j t_nu with loc, scale fitted to u_j.w of its exceeders (scale = infl sd sqrt((nu - 2) / nu),
    so g_c has sd infl x theirs along u_j); the orthogonal part stays N(0, I). Returns dict kind 'tail', U (J, k), loc (J,), scale (J,), nu, Lc,
    n_exc (J,), cos (J,) (u_j . u). clusters = K > 1: instead k-means (scipy.cluster.vq.kmeans2, seeded, 'points' init from a seeded permutation) of the whitened
    union exceeders into K clusters, one tilt (u_j, loc_j, scale_j) per cluster of >= 2 members, equal mixture."""
    import scipy.linalg
    import scipy.cluster.vq

    Lc = np.linalg.cholesky(m["R"])

    def whiten(rows):
        z = np.clip(li.jf_parts(cop.std_err(rows.astype(float), m["b"], 1.0, m["sd"], *cop.marg(m)), m["nu"], m["g"])[1], -38.5, 38.5)
        return scipy.linalg.solve_triangular(Lc, z.T, lower=True).T

    def tilt(mask, w=None):
        w = whiten(X[mask]) if w is None else w
        if len(w) < 2:
            raise ValueError(f"tail proposal: {len(w)} theta0 exceeders; raise --n")
        u = w.mean(0)
        u = u / np.linalg.norm(u)
        s = w @ u
        return u, s.mean(), infl * s.std(ddof=1) * np.sqrt((nu - 2) / nu), len(w)

    ref = tilt(masks.any(1))
    if clusters > 1:
        wu = whiten(X[masks.any(1)])
        lab = scipy.cluster.vq.kmeans2(wu, clusters, minit="++", seed=np.random.default_rng(seed), missing="warn")[1]
        use = [tilt(None, wu[lab == j]) for j in range(clusters) if (lab == j).sum() >= 2]
        return dict(kind="tail", U=np.array([p[0] for p in use]), loc=np.array([p[1] for p in use]), scale=np.array([p[2] for p in use]), nu=float(nu),
                    Lc=Lc, n_exc=np.array([p[3] for p in use]), cos=np.array([p[0] @ ref[0] for p in use]))
    per = [tilt(masks[:, j]) for j in range(masks.shape[1]) if masks[:, j].any()]
    cos = np.array([p[0] @ ref[0] for p in per])
    use = per if cos.min() < cos_min else [ref]
    return dict(kind="tail", U=np.array([p[0] for p in use]), loc=np.array([p[1] for p in use]), scale=np.array([p[2] for p in use]), nu=float(nu),
                Lc=Lc, n_exc=np.array([p[3] for p in use]), cos=np.array([p[0] @ ref[0] for p in use]))


def tail_tilt_w(rng, prop, eps):
    """Tilt standard normals eps (n, k) (the whitened scores w of a draw) with the proposal of tail_proposal: component j uniform, w' = eps + (s - u_j.eps) u_j,
    s ~ loc_j + scale_j t_nu. Returns w' (n, k)."""
    import scipy.stats

    n = len(eps)
    j = rng.integers(len(prop["loc"]), size=n)
    s = prop["loc"][j] + prop["scale"][j] * scipy.stats.t.rvs(prop["nu"], size=n, random_state=rng)
    U = prop["U"][j]
    return eps + (s - (eps * U).sum(1))[:, None] * U


def tail_log_ratio(w, prop):
    """log g_c / p (n,) at whitened scores w (n, k) of the density p the tilt is applied to (N(0, I) in w): with s_j = u_j.w,
    log mean_j [f_t((s_j - loc_j) / scale_j) / scale_j / phi(s_j)] (exact, the orthogonal part cancels)."""
    import scipy.special
    import scipy.stats

    s = w @ prop["U"].T  # (n, J)
    lr = scipy.stats.t.logpdf((s - prop["loc"]) / prop["scale"], prop["nu"]) - np.log(prop["scale"]) - scipy.stats.norm.logpdf(s)
    return scipy.special.logsumexp(lr, axis=1) - np.log(len(prop["loc"]))


def tail_is_draw(rng, mod, mi, tab, R, prop, alpha):
    """R inner errors for one theta draw from q_b = alpha p_thetab + (1 - alpha) g_b, g_b = p_thetab with the 1-D tilt of tail_proposal applied in the
    draw's own whitened normal-score space (own R, shapes, bias, scale): g_b / p_thetab = tail_log_ratio exactly, no chain through theta0, so q_b
    differs from p_thetab in 1 coordinate. w = p_thetab / q_b <= 1 / alpha. Returns x (R, k) MW, w (R,), comp (R,) (0 p_thetab, 1 g_b)."""
    b, s, nu, g = mod
    npth = int((rng.random(R) < alpha).sum())
    eps = rng.standard_normal((R, len(mi["sd"])))
    wt = np.concatenate([eps[:npth], tail_tilt_w(rng, prop, eps[npth:])])
    x = cop.copula_sample(wt, b, s, mi["sd"], mi["R"], tab, *cop.marg(mi))[0]
    lr = tail_log_ratio(wt, prop)
    return x, np.exp(li.defensive_log_weight(lr, alpha)), np.concatenate([np.zeros(npth, int), np.ones(R - npth, int)])


# scan-placed multi-direction mixture for the tail mean (--is-target mix): pilot size, total floor mass of omega, component scale
# (x the draw's own sd of y), scan range (in sd of y) and bisection steps, single-bus components kept
MIX_PILOT, MIX_FLOOR, MIX_SC, MIX_CMAX, MIX_ITERS, MIX_NBUS = 2000, 0.16, 0.5, 5.0, 12, 10


# latent scores are clipped at +-MIX_ZMAX before the MW map: heavy-tailed T(z) overflows near z = 38 (T(20) ~ 1e20 for nu ~ 5), and a t_4 component
# reaches such z; the clip is part of the map x(z) under both p and q, so the weights stay exact (it changes the target only where |z| > 8, P ~ 1e-15)
MIX_ZMAX = 8.0


def x_from_z(z, b, s, sd, tab, loc=0.0, scale=1.0):
    """Errors (n, k) MW from latent normal scores z (n, k) of the copula (z ~ N(0, R)): x = b sd + sd (loc + s scale (T(clip(z, +-MIX_ZMAX)) - m) / st),
    tab the shape_table, loc, scale (k,) lmpsens.copula.marg."""
    m_, st, _, _ = jf_moments(tab.a, tab.b)
    return b * sd + sd * (loc + s * scale * (tab.T(np.clip(z, -MIX_ZMAX, MIX_ZMAX)) - m_) / st)


def z_from_x(x, b, s, sd, nu, g, loc=0.0, scale=1.0):
    """Latent normal scores (n, k) of errors x (n, k) MW under the marginals (b, s, sd, nu, g, loc, scale) (the inverse of x_from_z), clipped at +-38.5."""
    return np.clip(li.jf_parts(cop.std_err(x, b, s, sd, loc, scale), nu, g)[1], -38.5, 38.5)


def scan_directions(m, P, lines):
    """Latent unit directions U (K, k) and names of the candidate components: every single bus (e_j), the total (prop. sd, the linearised
    MW total), each zone (indicator), and both signs of each line l in lines (prop. -/+ sd_i P[l, loaded_i]: flows are P times injections,
    so a load increase along -P[l] raises the flow on l). P (L, N) the PTDF."""
    k, Z = len(m["sd"]), m["Z"]
    A = np.concatenate([np.eye(k), m["sd"][None], (m["zone"][None] == np.arange(Z)[:, None]).astype(float)])
    names = [f"bus{b}" for b in m["bus_ids"]] + ["total"] + [f"zone {z}" for z in m["zones"]]
    if len(lines):
        Pl = np.asarray(P)[np.ix_(lines, m["loaded"])] * m["sd"]  # (nl, k)
        A = np.concatenate([A, -Pl, Pl])
        names += [f"line{l}+" for l in lines] + [f"line{l}-" for l in lines]
    return A / np.linalg.norm(A, axis=1, keepdims=True), names


def mix_points(U, y, R, xz):
    """MW points (K, k): z = R u_k y_k / (u_k' R u_k), the conditional mean of z ~ N(0, R) given u_k.z = y_k (where a component puts its
    mass when the rest is at its mean), mapped by xz (z (K, k) -> x (K, k) MW). U (K, k), y (K,)."""
    RU = U @ R  # (K, k), R symmetric
    return xz(RU * (y / (RU * U).sum(1))[:, None])


def mix_scan(solve, U, R, xz, cmax=MIX_CMAX, iters=MIX_ITERS, hit=None):
    """Threshold of each direction at theta0: the smallest y = t sig_k (sig_k = sd of u_k.z, t in [0, cmax]) at which the event occurs at
    mix_points, by one solve at cmax then bisection on the directions that hit (iters steps, upper end returned; assumes the event is
    monotone in t). solve: x (n, k) MW -> event (n,) bool. hit (K,) bool: the event at cmax already solved by the caller (not counted).
    Returns y (K,) (inf: no event at cmax), solves."""
    sig = np.sqrt(((U @ R) * U).sum(1))
    solves = 0 if hit is not None else len(U)
    if hit is None:
        hit = solve(mix_points(U, cmax * sig, R, xz))
    j = np.flatnonzero(hit)
    lo, hi = np.zeros(len(j)), np.full(len(j), cmax)
    t0 = time.perf_counter()
    print(f"mix scan: {len(U)} directions at cmax {cmax:g}, {len(j)} hit", flush=True)
    for it in range(iters):
        mid = (lo + hi) / 2
        h = solve(mix_points(U[j], mid * sig[j], R, xz))
        solves += len(j)
        print(f"mix scan: bisection {it + 1}/{iters}, {time.perf_counter() - t0:.0f} s", flush=True)
        hi, lo = np.where(h, mid, hi), np.where(h, lo, mid)
    y = np.full(len(U), np.inf)
    y[j] = hi * sig[j]
    return y, solves


def mix_select(y, names, nbus=MIX_NBUS):
    """Indices of the kept components: the nbus single buses with the lowest finite threshold y (sd of y is 1 for a bus), and every other
    direction with a finite threshold."""
    bus = np.array([n.startswith("bus") for n in names])
    fb = np.flatnonzero(bus & np.isfinite(y))
    return np.concatenate([fb[np.argsort(y[fb], kind="stable")[:nbus]], np.flatnonzero(~bus & np.isfinite(y))])


def mix_place(prop, mi, mod):
    """Per-draw placement of the components on the draw's own latent model: RU (K, k) = U R_b, sig (K,) = sd of y = u.z under N(0, R_b),
    loc (K,) = u_k . z_b(x*_k), the draw's normal scores of the theta0 scan point x*_k (exact for a single bus, a linearisation for combined
    directions; any placement keeps the estimator unbiased) less prop["margin"] sig (default 0; the start of a one-sided component), scale = sc sig."""
    b, s, nu, g = mod
    U = prop["U"]
    RU = U @ mi["R"]
    sig = np.sqrt((RU * U).sum(1))
    loc = (z_from_x(prop["xs"], b, s, mi["sd"], nu, g, *cop.marg(mi)) * U).sum(1) - prop.get("margin", 0.0) * sig
    return RU, sig, loc, prop["sc"] * sig


def mix_shift(rng, z, kidx, U, RU, sig, loc, scale, nu, onesided=False):
    """Component draws: in rows z (n, k) of N(0, R) replace y = u_k.z (k = kidx (n,)) by y' = loc_k + scale_k t_nu (nu = inf: normal; onesided:
    loc_k + scale_k |t_nu|) and keep the conditional of z given y: z' = z + R u_k (y' - y) / sig_k^2. RU (K, k) = U R. Returns z' (n, k)."""
    t = rng.standard_normal(len(z)) if np.isinf(nu) else rng.standard_t(nu, len(z))
    t = np.abs(t) if onesided else t
    dy = loc[kidx] + scale[kidx] * t - (z * U[kidx]).sum(1)
    return z + RU[kidx] * (dy / sig[kidx] ** 2)[:, None]


def mix_log_ratios(z, U, sig, loc, scale, nu, onesided=False):
    """log g_k / p (n, K) at latent z (n, k): with y = z U' , g_k / p = f_nu((y - loc_k) / scale_k) / scale_k / N(y; 0, sig_k^2), exactly
    (the conditional of z given y is the same under both). onesided: the half density 2 f_nu(.) / scale_k on y >= loc_k, 0 (log -inf) below."""
    import scipy.stats

    y = z @ U.T
    u = (y - loc) / scale
    lf = scipy.stats.norm.logpdf(u) if np.isinf(nu) else scipy.stats.t.logpdf(u, nu)
    if onesided:
        lf = np.where(u >= 0, lf + np.log(2.0), -np.inf)
    return lf - np.log(scale) - scipy.stats.norm.logpdf(y, 0.0, sig)


def mix_sample_z(rng, R_, L_, U, RU, sig, loc, scale, nu, omega, alpha, onesided=False):
    """R_ latent draws (R_, k) from q = alpha N(0, R) + (1 - alpha) sum_k omega_k g_k (L_ L_' = R): the first Binomial(R_, alpha) rows from
    N(0, R), the rest from components chosen by omega. Returns z (R_, k), comp (R_,) (0 p, 1 + k for component k), log w (R_,) = log p / q."""
    npth = int((rng.random(R_) < alpha).sum())
    z = rng.standard_normal((R_, L_.shape[0])) @ L_.T
    kidx = rng.choice(len(omega), size=R_ - npth, p=omega)
    z[npth:] = mix_shift(rng, z[npth:], kidx, U, RU, sig, loc, scale, nu, onesided)
    lw = mix_log_w(mix_log_ratios(z, U, sig, loc, scale, nu, onesided), omega, alpha)
    return z, np.concatenate([np.zeros(npth, int), 1 + kidx]), lw


def mix_is_draw(rng, mod, mi, tab, R, prop, alpha):
    """R inner errors for one theta draw from q_b = alpha p_thetab + (1 - alpha) sum_k omega_k g_kb (prop from mix_proposal, placed on the
    draw by mix_place, its own R_b and marginals): w = p_thetab / q_b <= 1 / alpha, exact (1-D ratios in latent space). Returns x (R, k) MW,
    w (R,), comp (R,) (0 p_thetab, 1 a component)."""
    b, s, nu, g = mod
    RU, sig, loc, scale = mix_place(prop, mi, mod)
    z, comp, lw = mix_sample_z(rng, R, np.linalg.cholesky(mi["R"]), prop["U"], RU, sig, loc, scale, prop["nu"], prop["omega"], alpha,
                               prop.get("onesided", False))
    return x_from_z(z, b, s, mi["sd"], tab, *cop.marg(mi)), np.exp(lw), np.minimum(comp, 1)


def mix_event(lam, shed, thr, bus=None, shed_event=False, lam_shed=3000.0):
    """Event (n,) bool of the scan and the pilot, from lam (n, len(cols)) $/MWh and shed (n,) MW. Default: lam > thr at any test bus (all
    columns), or at column bus only. shed_event: shed > SHED_TOL or lam > lam_shed at the same column(s) (the rare shedding tier only)."""
    if shed_event:
        high = (lam > lam_shed).any(1) if bus is None else lam[:, bus] > lam_shed
        return (shed > opool.SHED_TOL) | high
    return (lam > np.asarray(thr)).any(1) if bus is None else lam[:, bus] > np.asarray(thr)[bus]


def solve_lam(pool, m, cols, x, chunk=None):
    """lam (n, len(cols)) $/MWh and shed (n,) MW at the MW points x (n, k); target None (no dual face), so _solve_chunk directly
    (solve_chunks expects the face output). chunk: samples per pool task (None: opfpool.IS_CHUNK)."""
    chunk = opool.IS_CHUNK if chunk is None else chunk
    tasks = ((x[lo:lo + chunk], m["loaded"], cols, None) for lo in range(0, len(x), chunk))
    outs = list(pool.imap(opool._solve_chunk, tasks) if pool is not None else map(opool._solve_chunk, tasks))
    return np.concatenate([o[0] for o in outs]), np.concatenate([o[1] for o in outs])


def solve_lam_hours(pool, m, cols, x, hours, chunk=None):
    """lam (n, H, len(cols)) $/MWh and shed (n, H) MW of the blocks x (n, H, k) MW, hour index h solved at the operating point of hour
    hours[h] (opfpool hour_states; hours[h] None: the snapshot). All chunks of all hours go to the pool at once."""
    n, H, _ = x.shape
    chunk = opool.IS_CHUNK if chunk is None else chunk
    tasks = [(x[lo:lo + chunk, h], m["loaded"], cols, None, hours[h]) for h in range(H) for lo in range(0, n, chunk)]
    outs = list(pool.imap(opool._solve_chunk, tasks) if pool is not None else map(opool._solve_chunk, tasks))
    per = -(-n // chunk)
    lam = np.stack([np.concatenate([o[0] for o in outs[h * per:(h + 1) * per]]) for h in range(H)], 1)
    shed = np.stack([np.concatenate([o[1] for o in outs[h * per:(h + 1) * per]]) for h in range(H)], 1)
    return lam, shed


def cmax_scan(pool, m, P, lines, cols, cmax=MIX_CMAX):
    """scan_directions and one solve per direction at t = cmax sd (all test buses at once). Returns U (K, k), names, lam_c (K, len(cols))."""
    U, names = scan_directions(m, P, lines)
    tab0 = cop.shape_table(m["nu"], m["g"])
    sig = np.sqrt(((U @ m["R"]) * U).sum(1))
    lam_c, _ = solve_lam(pool, m, cols, mix_points(U, cmax * sig, m["R"], lambda z: x_from_z(z, m["b"], 1.0, m["sd"], tab0, *cop.marg(m))))
    return U, names, lam_c


def mix_proposal(pool, m, P, lines, cols, thr, seed, alpha, nu=4.0, n_pilot=MIX_PILOT, floor=MIX_FLOOR, sc=MIX_SC, nbus=MIX_NBUS, bus=None,
                 onesided=False, margin=0.0, scan_iters=MIX_ITERS, shed_event=False, lam_shed=3000.0, scan0=None):
    """scan0 = (U, names, lam_c) from cmax_scan (shared by the per-bus calls of mix_bus_proposal; its cmax solves are not counted in n_scan).
    Scan-placed mixture at theta0 for the event lambda > thr at any test bus (cols), or with bus = j (index into cols) at cols[j] only
    (lambda_j > thr[j]; per-bus placement); scan_directions, mix_scan (solves through pool / solve_chunks), mix_select; then one pilot of
    n_pilot draws from q at theta0 with equal omega (rng seed [seed, 17], or [seed, 17, j] per bus) and omega = pilot_weights
    (responsibility-attributed weighted hits, floor floor / K each). scan_iters: bisection steps per direction. shed_event: the event is mix_event's
    shed event (shed or lam > lam_shed) in scan and pilot instead of lam > thr (components with no crossing up to cmax are dropped by mix_select). onesided: components start + sc sig |t_nu|, start = scan point - margin sig.
    Returns dict kind 'mix', U (K, k), xs (K, k) MW scan points, y0 (K,) theta0 thresholds, names, omega (K,), nu, sc, onesided, margin, bus,
    n_cand, n_scan, n_pilot, pilot_hits, t_scan, t_pilot."""
    t0 = time.perf_counter()
    tab0 = cop.shape_table(m["nu"], m["g"])
    xz = lambda z: x_from_z(z, m["b"], 1.0, m["sd"], tab0, *cop.marg(m))
    def event(x):  # lambda > thr at any test bus, (n,) bool
        lam, shed = solve_lam(pool, m, cols, x)
        return mix_event(lam, shed, thr, bus, shed_event, lam_shed)

    if scan0 is None:
        U, names = scan_directions(m, P, lines)
        hit0 = None
    else:
        U, names, lam_c = scan0
        hit0 = mix_event(lam_c, np.zeros(len(U)), thr, bus, False)
    keep_all = names
    y, n_scan = mix_scan(event, U, m["R"], xz, iters=scan_iters, hit=hit0)
    keep = mix_select(y, names, nbus)
    U, y, names = U[keep], y[keep], [names[i] for i in keep]
    xs = mix_points(U, y, m["R"], xz)
    t1 = time.perf_counter()
    K = len(keep)
    RU = U @ m["R"]
    sig = np.sqrt((RU * U).sum(1))
    om = np.full(K, 1.0 / K)
    rng = np.random.default_rng([seed, 17] if bus is None else [seed, 17, bus])
    start = y - margin * sig
    z, _, lw = mix_sample_z(rng, n_pilot, np.linalg.cholesky(m["R"]), U, RU, sig, start, sc * sig, nu, om, alpha, onesided)
    f = event(xz(z))
    L = mix_log_ratios(z, U, sig, start, sc * sig, nu, onesided)
    # one-sided: a hit below every component's start has no responsibility to split (all L = -inf); leave it out of the omega update
    omega = pilot_weights(L, lw, f & np.isfinite(L).any(1), om, floor / K)
    return dict(kind="mix", U=U, xs=xs, y0=y, names=names, omega=omega, nu=float(nu), sc=sc, onesided=bool(onesided), margin=float(margin),
                bus=bus, n_cand=int(len(keep_all)), n_scan=n_scan,
                n_pilot=n_pilot, pilot_hits=int(f.sum()), t_scan=t1 - t0, t_pilot=time.perf_counter() - t1)


# per-bus mixtures with a shared base (--is-target mix_bus): the settings chosen on the synthetic and TX checks (mix_v2 notes): symmetric t
# components at scale 1 sd of y, 4 bisection steps per direction (order-one precision of the placement is enough)
MIXB_SC, MIXB_ITERS = 1.0, 4


def mix_bus_counts(R, alpha, m_bus, fracs=None):
    """Fixed sample counts per draw of the shared design: n0 = round(alpha R) from p_thetab, and the component budget m_bus (R - n0) split over
    the price buses by fracs (m_bus,) (normalised; default equal, n_j = R - n0). Returns n0, ns (m_bus,) int."""
    n0 = int(round(alpha * R))
    f = np.full(m_bus, 1.0 / m_bus) if fracs is None else np.asarray(fracs, float) / np.sum(fracs)
    tot = m_bus * (R - n0)
    ns = np.floor(f * tot).astype(int)
    ns[-1] += tot - ns.sum()
    assert n0 >= 2 and np.all((ns == 0) | (ns >= 2)), (
        f"mix_bus needs n0 >= 2 and each n_j = 0 or >= 2 (stratum variances use ddof 1); got n0 = {n0}, n_j = {ns.tolist()} "
        f"from R = {R}, alpha = {alpha}, fracs = {fracs}")
    return n0, ns


def shared_log_w(Ls, omegas, a):
    """log w = log p / Q (N,) of the deterministic mixture Q = a_0 p + sum_j a_j sum_k omega_jk g_jk, a = (n_0, n_1, ...) / N the stratum
    shares, from Ls[j] = log g_jk / p (N, K_j) (mix_log_ratios of bus j's placed components) and omegas[j] (K_j,). w <= 1 / a_0."""
    import scipy.special

    with np.errstate(divide="ignore"):
        M = np.concatenate([np.full((len(Ls[0]), 1), np.log(a[0]))] + [L + np.log(a[j + 1] * om) for j, (L, om) in enumerate(zip(Ls, omegas))], 1)
    return -scipy.special.logsumexp(M, axis=1)


def shared_sample_z(rng, n0, ns, L_, places, omegas, nu, onesided=False):
    """Stratified latent draws (N, k), N = n0 + sum ns: n0 rows from p = N(0, L_ L_'), then ns[j] rows from bus j's mixture
    G_j = sum_k omega_jk g_jk (component by omega_j, mix_shift), fixed counts. places[j] = (U, RU, sig, loc, scale) of bus j (mix_place, with U).
    Returns z (N, k), strat (N,) (0 base, 1 + j bus j's group), log w (N,) = log p / Q (shared_log_w, a = counts / N): the same weights serve
    every bus, and sum_s (n_s / N) E_{q_s}[f w] = E_p[f], so mean(f w) over all N rows is unbiased."""
    counts = np.array([n0, *ns])
    z = rng.standard_normal((counts.sum(), L_.shape[0])) @ L_.T
    off = np.concatenate([[0], np.cumsum(counts)])
    for j, (pl, om) in enumerate(zip(places, omegas)):  # over price buses (2), not samples
        U, RU, sig, loc, scale = pl
        sl = slice(off[j + 1], off[j + 2])
        kidx = rng.choice(len(om), size=counts[j + 1], p=om)
        z[sl] = mix_shift(rng, z[sl], kidx, U, RU, sig, loc, scale, nu, onesided)
    Ls = [mix_log_ratios(z, pl[0], pl[2], pl[3], pl[4], nu, onesided) for pl in places]
    return z, np.repeat(np.arange(len(counts)), counts), shared_log_w(Ls, omegas, counts / counts.sum())


def mix_bus_is_draw(rng, mod, mi, tab, R, prop, alpha):
    """N = n0 + sum n_j inner errors for one theta draw from the shared design (mix_bus_counts(R, alpha, ...)): n0 from p_thetab and n_j
    from bus j's mixture (prop["props"][j] from mix_proposal(bus=j), placed on the draw by mix_place). w = p_thetab / Q_b <= N / n0, exact
    (1-D ratios in latent space). Returns x (N, k) MW, w (N,), strat (N,) (0 p_thetab, 1 + j bus j's components)."""
    b, s, nu, g = mod
    props = prop["props"]
    n0, ns = mix_bus_counts(R, alpha, len(props), prop.get("fracs"))
    places = [(p_["U"],) + mix_place(p_, mi, mod) for p_ in props]
    z, strat, lw = shared_sample_z(rng, n0, ns, np.linalg.cholesky(mi["R"]), places, [p_["omega"] for p_ in props], props[0]["nu"],
                                   props[0].get("onesided", False))
    return x_from_z(z, b, s, mi["sd"], tab, *cop.marg(mi)), np.exp(lw), strat


def mix_bus_proposal(pool, m, P, lines, cols, thr, seed, alpha, nu=4.0, sc=MIXB_SC, scan_iters=MIXB_ITERS, fracs=None):
    """One mix_proposal per price bus j (event lambda_j > thr[j] only, pilot rng [seed, 17, j]), for the shared design (mix_bus_is_draw).
    The directions and the cmax solve (lambda at all buses) are shared (cmax_scan, counted once); each bus then bisects only its hit directions.
    Returns dict kind 'mix_bus', props (list), fracs, n_scan, n_pilot (totals over buses), t_scan, t_pilot."""
    t0 = time.perf_counter()
    scan0 = cmax_scan(pool, m, P, lines, cols)
    t_shared = time.perf_counter() - t0
    props = [mix_proposal(pool, m, P, lines, cols, thr, seed, alpha, nu, sc=sc, bus=j, scan_iters=scan_iters, scan0=scan0) for j in range(len(cols))]
    return dict(kind="mix_bus", props=props, fracs=fracs, sc=sc, scan_iters=scan_iters, n_scan=len(scan0[0]) + sum(p_["n_scan"] for p_ in props),
                n_pilot=sum(p_["n_pilot"] for p_ in props), t_scan=t_shared + sum(p_["t_scan"] for p_ in props), t_pilot=sum(p_["t_pilot"] for p_ in props))


def inner_is_draw(rng, m, mod, tab, Lc, R, prop, alpha, nu_q=4.0, mi=None):
    """R inner errors for one theta draw from q_b = alpha p_thetab + (1 - alpha) g, g the theta0 proposal: the shed proposal
    (prop: shed_proposal dict, drawn by sample_common_mix with the model m at theta0) or, if prop["kind"] == "tail", the
    1-D tilt g_b of tail_proposal applied to p_thetab (tail_is_draw). mod = theta_model(...) of the draw, tab its shape table (draw_errors), mi = theta_corr(m, ...) the
    draw's own model (own sd, R when rho / nug are drawn; default m). Component per sample from u = rng.random(R) < alpha.
    w = p_thetab / q_b <= 1 / alpha. Shed: log g / p_thetab = log g / p0 + log p0 / p_thetab (copula_logdens on both, each with its
    R's -log|R| / 2); tail: tail_is_draw, log g_b / p_thetab = tail_log_ratio exactly. Returns x (R, k) MW, w (R,), comp (R,)
    (0 p_thetab, 1 g's prod part (tail: g_c), 2 g's common part, 3 g's nominal part)."""
    if not 0 < alpha <= 1:
        raise ValueError(f"inner IS needs 0 < alpha <= 1, got {alpha}")
    mi = m if mi is None else mi
    b, s, nu, g = mod
    if prop.get("kind") == "tail":
        assert tab is not None, "the tail tilt needs a copula family"
        return tail_is_draw(rng, mod, mi, tab, R, prop, alpha)
    if prop.get("kind") == "mix":
        assert tab is not None, "the mixture needs a copula family"
        return mix_is_draw(rng, mod, mi, tab, R, prop, alpha)
    if prop.get("kind") == "mix_bus":
        assert tab is not None, "the mixture needs a copula family"
        return mix_bus_is_draw(rng, mod, mi, tab, R, prop, alpha)
    npth = int((rng.random(R) < alpha).sum())  # binomial split: exactly q_b's mixture, so w = p_thetab / q_b is unbiased for any alpha
    xp = zth.draw_errors(rng, mi, b, s, tab, Lc if (mi is m or tab is not None) else np.linalg.cholesky(mi["R"]), npth)
    xg, _, _, cg = sample_common_mix(rng, R - npth, m, prop["S"], nu_q, prop["loc"], prop["scale"], ALPHA_C, prop["va0"])
    x = np.concatenate([xp, xg])
    comp = np.concatenate([np.zeros(npth, int), 1 + cg])
    Rinv = m["Rinv"] if "Rinv" in m else np.linalg.inv(m["R"])
    lp0, z0 = li.copula_logdens(x, m["b"], 1.0, m["sd"], m["nu"], m["g"], Rinv, *cop.marg(m))
    with np.errstate(invalid="ignore"):
        lpt, _ = li.copula_logdens(x, b, s, mi["sd"], nu, g, Rinv if mi is m else np.linalg.inv(mi["R"]), *cop.marg(mi))
    if mi is not m:  # the dropped -log|R| / 2 differs between the draw's R and theta0's
        lpt = lpt - 0.5 * (np.linalg.slogdet(mi["R"])[1] - np.linalg.slogdet(m["R"])[1])
    lpt = np.where(np.isnan(lpt), -np.inf, lpt)  # a normal score of +-inf (e beyond the double-precision tail of p_thetab): p_thetab = 0, w = 0
    lg_p0 = -common_mix_log_w(x, z0, m, prop["S"], nu_q, prop["loc"], prop["scale"], ALPHA_C, prop["va0"])
    return x, np.exp(li.defensive_log_weight(lg_p0 + lp0 - lpt, alpha)), comp


def proposal_shape(nu, g, S, nu_q):
    """Proposal shapes (k,): at S, 1/nu = max(1/nu_i, 1/nu_q) (never lighter than the target), same g, then clipped
    as in draw_theta (1/nu_L, 1/nu_R in [0.002, 0.45])."""
    u, gq = 1 / np.asarray(nu, float), np.asarray(g, float).copy()
    u[S] = np.maximum(u[S], 1 / nu_q)
    u, gq, _ = cop.clip_shape(u, gq)
    return 1 / u, gq


def weight_diag(lw, f=None):
    """ESS fraction (sum w)^2 / (n sum w^2), mean and max w; with an event f (n,) bool also hits, event ESS
    (sum w f)^2 / sum (w f)^2 and the share of sum w f carried by the largest 1 and 5 event weights."""
    w = np.exp(lw)
    out = dict(n=len(w), mean_w=w.mean(), se_mean_w=w.std() / np.sqrt(len(w)), ess_frac=w.sum() ** 2 / (len(w) * (w**2).sum()),
               max_w=w.max())
    if f is not None:
        we = np.sort(w[f])[::-1]
        out.update(hits=int(f.sum()), event_ess=we.sum() ** 2 / (we**2).sum() if len(we) else 0.0,
                   top1=we[:1].sum() / we.sum() if len(we) else np.nan, top5=we[:5].sum() / we.sum() if len(we) else np.nan)
    return out


def is_est(w, F):
    """IS estimate and se (columns of F (n, m) bool), unnormalised: mean of w f."""
    h = w[:, None] * F
    return h.mean(0), h.std(0, ddof=1) / np.sqrt(len(w))
