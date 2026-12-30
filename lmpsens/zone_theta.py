"""Outer parameter draws for zone error models: per-bus parameters, bias/scale/shape correlation, and error sampling."""
from lmpsens import buscorr as bc
import pathlib
import numpy as np
from lmpsens import copula as cop


def bus_corr_model(km, load, zone, Z, cp, sd_frac):
    """bc.bus_model of the fractional-nugget model (module docstring) at cp (shape, ell km, share (Z,), nug); adds
    Q (Z, Z) = W^T C W = WCW / (1 - nug) and H (Z,) = sum_{i in z} L_i^2 (MW^2), so G = (1 - nug) Q + nug diag(H)."""
    bm = bc.bus_model(km, load, zone, Z, ell=cp["ell"], shape=cp["shape"], sd_frac=sd_frac, share=cp["share"],
                      nug=cp["nug"])
    return dict(bm, Q=bm["WCW"] / (1 - cp["nug"]), H=np.bincount(zone, load**2, minlength=Z))


def bias_scale(sd, zone, load, sd_frac, Z):
    """(Z,) c_z = sd_frac_z L_z / sum_{i in z} sd_i: b_i = b_z c_z gives zone-total mean sum_i b_i sd_i = b_z sd_frac_z
    L_z (b_z sd_i at every bus would multiply it by sum_i sd_i / zone sd, 1.1-1.3 on NY, as the bus noise diversifies)."""
    return sd_frac * np.bincount(zone, load, minlength=Z) / np.bincount(zone, sd, minlength=Z)


def bus_params(km, load, zone, Z, cp, sd_frac, b_zone, loc_zone=None):
    """bus_corr_model plus the bias: bias_scale (Z,), b (k,) sd units, mu = b sd (k,) MW; with loc_zone (Z,) (the zone ML
    fit's own mean, in zone sds like b_zone) also fit_mean = (loc_zone bias_scale)_z (k,) sd units, so the zone-total
    mean shift is (b_z + loc_z) zone sd."""
    bm = bus_corr_model(km, load, zone, Z, cp, sd_frac)
    bsc = bias_scale(bm["sd"], zone, load, sd_frac, Z)
    b = (b_zone * bsc)[zone]
    fit = {} if loc_zone is None else dict(fit_mean=(np.asarray(loc_zone, float) * bsc)[zone])
    return dict(bm, **fit, bias_scale=bsc, b=b, mu=b * bm["sd"])


def _zone_B(m):
    """(Z, Z) cross-zone factor B with the diagonal set to 1 (nonzero: the rho direction divides by B)."""
    B = np.asarray(m["cp"]["share"], float)
    assert np.all(np.abs(B[~np.eye(len(B), dtype=bool)]) > 1e-9), "zone factor B_AB = 0: the rho direction is undefined"
    return B


def _pair_B(m):
    """(k, k) B_{z(i) z(j)} per bus pair (1 within a zone)."""
    return _zone_B(m)[np.ix_(m["zone"], m["zone"])]


def beta_derivs(m):
    """Exact derivatives in t, a common shift of logit beta_A (ell, nug fixed): dbeta_A / dt = beta_A (1 - beta_A), so
    dR_ij = R_ij (2 - beta_A - beta_B) / 2 for buses in zones A != B, 0 within a zone and on the diagonal (k, k);
    dls = 0 and dmu = 0 (k,), since Q_AA, hence G_AA and s_z, do not depend on beta (b_i sd_i fixed as well)."""
    if np.ndim(m["cp"]["share"]) == 2:  # (Z, Z) B: t shifts arctanh B_AB, dB/dt = 1 - B^2, dR_ij = R_ij (1 - B^2) / B across zones
        B = _pair_B(m)
        dR = m["R"] * (1 - B**2) / B
        return dict(dls=np.zeros(len(B)), dmu=np.zeros(len(B)), dR=dR)

    beta = m["cp"]["share"][m["zone"]]
    dR = m["R"] * (1 - 0.5 * (beta[:, None] + beta[None, :]))
    dR[m["zone"][:, None] == m["zone"][None, :]] = 0.0
    k = len(beta)
    return dict(dls=np.zeros(k), dmu=np.zeros(k), dR=dR)


def mean_zone_z(m, t):
    """Equal-weight mean over zone pairs of arctanh(zone corr) of G(t) = (1 - nug) Q(t) + nug diag(H), where
    Q(t)_AB = Q_AB sqrt(beta_A(t) beta_B(t) / (beta_A beta_B)) for A != B, logit beta_A(t) = logit beta_A + t."""
    import scipy.special

    if np.ndim(m["cp"]["share"]) == 2:  # (Z, Z) B: arctanh B_AB(t) = arctanh B_AB + t, Q_AB(t) = Q_AB B_AB(t) / B_AB
        B = _zone_B(m)
        np.fill_diagonal(B, 0.5)  # placeholder, the diagonal of Ff is set to 1 below
        Ff = np.tanh(np.arctanh(B) + t) / B
        np.fill_diagonal(Ff, 1.0)
    else:
        beta = m["cp"]["share"]
        f = np.sqrt(scipy.special.expit(scipy.special.logit(beta) + t) / beta)
        Ff = np.outer(f, f)
        np.fill_diagonal(Ff, 1.0)
    r = bc.zone_corr((1 - m["nug"]) * m["Q"] * Ff + np.diag(m["nug"] * m["H"]))
    i, j = np.triu_indices(m["Z"], 1)
    return float(np.mean(np.arctanh(r[i, j])))


def beta_step(m, delta_z, tmax=30.0):
    """Common logit-beta shift for rho: dt with (d zbar / dt) dt = Delta_z, the analytic slope
    d zbar / dt = mean over pairs A < B of r_AB (2 - beta_A - beta_B) / (2 (1 - r_AB^2)) (G_AB = (1 - nug) Q_AB
    scales as sqrt(beta_A beta_B), G_AA fixed), and the exact
    shifts t_up > 0 > t_dn with zbar(t) - zbar(0) = +Delta_z, -Delta_z (zbar rises with t; nan if no root within
    |t| < tmax). zmax_up / zmax_dn: the largest reachable changes zbar(+tmax) - zbar(0) (beta -> 1) and
    zbar(-tmax) - zbar(0) (beta -> 0). Returns dict slope, z0, dt, t_up, t_dn, zmax_up, zmax_dn."""
    import scipy.optimize

    import warnings

    z0 = mean_zone_z(m, 0.0)
    r, share = bc.zone_corr(m["G"]), m["cp"]["share"]
    i, j = np.triu_indices(m["Z"], 1)
    if np.ndim(share) == 2:  # dr/dt = r (1 - B^2) / B
        slope = float(np.mean(r[i, j] * (1 - share[i, j] ** 2) / (share[i, j] * (1 - r[i, j] ** 2))))
    else:
        slope = float(np.mean(r[i, j] * (2 - share[i] - share[j]) / (2 * (1 - r[i, j] ** 2))))

    def root(target, lo, hi):
        f = lambda t: mean_zone_z(m, t) - z0 - target  # noqa: E731
        return scipy.optimize.brentq(f, lo, hi, xtol=1e-12) if f(lo) * f(hi) < 0 else np.nan
    ks = dict(slope=slope, z0=z0, dt=abs(delta_z / slope), t_up=root(delta_z, 0.0, tmax),
              t_dn=root(-delta_z, -tmax, 0.0), zmax_up=mean_zone_z(m, tmax) - z0, zmax_dn=mean_zone_z(m, -tmax) - z0)
    if np.isnan(ks["t_up"]) or np.isnan(ks["t_dn"]):
        warnings.warn(f"beta_step: +/-Delta_z = {delta_z:.4g} not reachable (t_up {ks['t_up']:.4g}, t_dn "
                      f"{ks['t_dn']:.4g}); largest changes zmax_up {ks['zmax_up']:+.4f}, zmax_dn {ks['zmax_dn']:+.4f}")
    return ks


def rho_t(m, dz, tmax=30.0, n=4001):
    """Common logit-beta shift t (n_draw,) with zbar(t) - zbar(0) = dz (n_draw,) (mean_zone_z, monotone in t): inverse
    interpolation of zbar on an n-point t grid in [-tmax, tmax]; dz beyond the bounds zbar(-/+tmax) - zbar(0) gives t = -/+tmax."""
    tg = np.linspace(-tmax, tmax, n)
    zg = np.array([mean_zone_z(m, t) for t in tg]) - mean_zone_z(m, 0.0)
    assert np.all(np.diff(zg) > 0), "zbar(t) is not strictly increasing on the grid"
    return np.interp(np.asarray(dz, float), zg, tg)  # a dz beyond the bound zg[0] or zg[-1] is clipped to t = -/+tmax


def shift_share(share, t):
    """Per-zone beta (Z,) or (n, Z) after a common shift t (scalar or (n,)) of logit beta: expit(logit beta + t)
    (beta = 1 stays 1, beta = 0 stays 0)."""
    import scipy.special
    with np.errstate(divide="ignore"):
        return scipy.special.expit(scipy.special.logit(share) + np.asarray(t)[..., None])


def cp_at_nug(grid, nug, zones):
    """Linear interpolation of the equal-fit refits of nug_grid at nug (n,): ell (n,) km, share (n, Z) in the order of
    zones."""
    nug = np.asarray(nug, float)
    assert nug.min() >= grid["nug"][0] - 1e-12 and nug.max() <= grid["nug"][-1] + 1e-12, "nug outside the refit grid"
    j = [grid["zones"].index(z) for z in zones]
    share = np.column_stack([np.interp(nug, grid["nug"], grid["share"][:, k_]) for k_ in j])
    return np.interp(nug, grid["nug"], grid["ell"]), share


def theta_corr(m, th, i):
    """Model of draw i with its own bus correlation: m itself if th has no rho / nug draws, else m with cp (ell, share,
    nug of th["ell"][i], th["share"][i] (already shifted by th["t"][i]), th["nug"][i]) and the bus_params at cp (sd, R, G,
    Q, H, bias_scale, b, mu, and fit_mean if m has fit_mean_zone); Rinv dropped (the Network and b_zone, shapes unchanged)."""
    if "share" not in th:
        return m
    cp = dict(m["cp"], ell=float(th["ell"][i]), share=th["share"][i], nug=float(th["nug"][i]))
    bp = bus_params(m["km"], m["load"], m["zone"], m["Z"], cp, m["sd_frac"], m["b_zone"], m.get("fit_mean_zone"))
    mi = {k_: v for k_, v in m.items() if k_ != "Rinv"}
    mi.update(cp=cp, nug=cp["nug"], **{k_: bp[k_] for k_ in ("sd", "R", "a", "G", "Q", "H", "b", "bias_scale", "mu", "fit_mean")
                                       if k_ in bp})
    return mi


def gauss_parts(x, mu, sd, R, Rinv=None):
    """Gaussian per-bus scores (n, k) at theta0 in the copula parametrisation: z = (x - mu) / sd, Rz = z R^-1;
    bias Rz (per unit b, mean b sd), spread z Rz - 1 (log sd at fixed mean). Returns dict bias, spread, Rz."""
    z = (x - mu) / sd
    Rz = z @ (np.linalg.inv(R) if Rinv is None else Rinv)
    return {"bias": Rz, "spread": z * Rz - 1, "Rz": Rz}


def sample(rng, m, n):
    """n errors x (n, k) MW at theta0 and their per-bus score parts (dict bias, spread, Rz, and tail, skew for copulas)."""
    k = len(m["sd"])
    if m["family"] == "gauss":
        x = m["mu"] + (rng.standard_normal((n, k)) @ np.linalg.cholesky(m["R"]).T) * m["sd"]
        return x, gauss_parts(x, m["mu"], m["sd"], m["R"], m.get("Rinv"))
    loc, scale = cop.marg(m)
    x, z, T = cop.copula_sample(rng.standard_normal((n, k)), m["b"], 1.0, m["sd"], m["R"],
                               cop.shape_table(m["nu"], m["g"]), loc, scale)
    parts = cop.copula_score_parts(z, T, m["R"], m["nu"], m["g"], scale=scale)  # location free: valid at b != 0
    return x, parts


def latent_dim(m, groups):
    """Length D of the latent standard-normal vector of one zone_theta draw: Z per group of bias, spread, tail, skew in
    `groups` (a joint corr_pairs block uses its groups' Z each too), plus 1 for rho (nug is uniform, not latent)."""
    return m["Z"] * len({"bias", "spread", "tail", "skew"} & set(groups)) + int("rho" in groups)


def plain_latent(seed, m, rc, groups, n_draw, return_theta=False):
    """Latent normals z (n_draw, D) behind zone_theta(np.random.default_rng(seed), m, rc, groups, n_draw): its stream draws, draw by
    draw, Z normals per group of bias, spread, tail, skew (row-major, so one (n_draw, D - 1) block), then the n_draw rho normals.
    Checked here: zone_theta with latent=z gives the same theta as the plain call (nug and the keys that depend on it excepted:
    nug is drawn from rng after the normals in the plain call, first with latent). Used to stratify on directions fitted to a finished plain run.
    return_theta: also return the plain call's theta."""
    D, r = latent_dim(m, groups), int("rho" in groups)
    rng = np.random.default_rng(seed)
    z = np.empty((n_draw, D))
    z[:, :D - r] = rng.standard_normal((n_draw, D - r))
    if r:
        z[:, -1] = rng.standard_normal(n_draw)
    a = zone_theta(np.random.default_rng(seed), m, rc, groups, n_draw)
    b = zone_theta(np.random.default_rng(seed), m, rc, groups, n_draw, latent=z)
    # nug comes from rng after the normals in the plain call and first with latent, so the keys that depend on it differ
    skip = {"nug", "ell", "share", "t", "rho_clip"} if "nug" in groups else set()
    for k_ in set(a) - skip:
        if isinstance(a[k_], np.ndarray) and a[k_].dtype.kind == "f":
            assert np.allclose(a[k_], b[k_], rtol=1e-12, atol=1e-12), f"plain_latent: {k_} differs (stream order of zone_theta changed?)"
    return (z, a) if return_theta else z


def zone_theta(rng, m, rc, groups, n_draw, latent=None):
    """n_draw parameter sets around theta0, only `groups` perturbed (the model of the delta interval, per zone):
    dict b_zone (n_draw, Z) zone-sd units = theta0 + Delta_b L e (L L^T = C, e ~ N(0, I): Cov Delta_b^2 C), log_s,
    inv_nu, g (n_draw, Z) = theta0 + Delta L_r e, L_r L_r^T = (1 - r) I + r 11^T, for spread (log s), tail (1/nu), skew (g)
    (a Cholesky factor, since the tracked r of tail is negative; needs r > -1/(Z-1)); shapes clipped by lmpsens.copula.clip_shape.
    Marginal sd: with ML-fit marginals (m["fit_sd"], lmpsens.copula.marg) the bus marginal sd at theta0 is sd_i fit_sd, the
    joint ML fit's own sd (it can exceed the sample sd 1 because of the tail fit); log_s (and Delta_s) scale it multiplicatively.
    Stream per draw: bias e (Z), then spread, tail, skew (Z each, if in groups).
    rc["corr_pairs"] = {("spread", "tail"): r, ("bias", "tail"): r'} (optional): same-zone errors of the groups are correlated,
    Cov(a_z, b_z') = r Delta_a Delta_b delta_zz', so the involved groups (stream order bias, spread, tail) are drawn from the
    Cholesky factor of their joint (kZ, kZ) covariance (blocks Delta^2 C or Delta^2 L_r L_r^T, cross blocks r Delta Delta I) on
    the same kZ normals. Cholesky is block lower triangular in stream order, so bias is unchanged, spread is unchanged
    unless it is correlated with bias, and tail changes; a PSD check of the joint matrix is asserted.
    latent (n_draw, D), D = latent_dim: the standard normals of the draws given instead of drawn from rng (row i feeds draw i in the
    stream order above, then the rho normal in the last column); the theta map is the same, so weights N(z; 0, I) / q(z) on the latent
    reweight to the nominal draws. The default (None) uses rng exactly as before. nug (uniform) is still drawn from rng."""
    Z, first = m["Z"], np.array([np.flatnonzero(m["zone"] == z)[0] for z in range(m["Z"])])
    out = dict(b_zone=np.tile(m["b_zone"], (n_draw, 1)), log_s=np.zeros((n_draw, Z)),
               inv_nu=np.tile(1 / m["nu"][first], (n_draw, 1)), g=np.tile(m["g"][first], (n_draw, 1)))
    Lc = np.linalg.cholesky(rc["C"]) if "bias" in groups else None
    Lr = {g: np.linalg.cholesky((1 - rc["r"][g]) * np.eye(Z) + rc["r"][g]) for g in ("spread", "tail", "skew") if g in groups}
    cp = rc.get("corr_pairs") or {}
    assert set(cp) <= {("spread", "tail"), ("bias", "tail")}, "corr_pairs: only (spread, tail), (bias, tail) are supported"
    key = dict(bias="b_zone", spread="log_s", tail="inv_nu")
    jg = [g for g in ("bias", "spread", "tail") if g in groups and any(g in pr for pr in cp)]
    if "bias" in jg and "tail" in jg and "spread" in groups:
        jg = [g for g in ("bias", "spread", "tail") if g in groups]  # stream order bias, spread, tail must stay contiguous
    if len(jg) < 2 or not any(set(pr) <= set(jg) for pr in cp):
        jg = []
    if jg:
        D = {g: rc["delta"][g] for g in jg}
        within = {g: D[g] ** 2 * (rc["C"] if g == "bias" else Lr[g] @ Lr[g].T) for g in jg}  # per-zone sd D (C, Lr unit diagonal)
        S = np.block([[within[a] if a == b else (cp.get((a, b), cp.get((b, a), 0.0)) * D[a] * D[b] * np.eye(Z))
                       for b in jg] for a in jg])
        assert np.linalg.eigvalsh(S).min() > -1e-12, "corr_pairs: joint covariance is not PSD"
        Lj = np.linalg.cholesky(S)
    if latent is not None:
        assert latent.shape == (n_draw, latent_dim(m, groups)), "latent: (n_draw, latent_dim) standard normals"
    pos = 0

    def normal(i, size):
        nonlocal pos
        if latent is None:
            return rng.standard_normal(size)
        pos += size
        return latent[i, pos - size:pos]

    for i in range(n_draw):
        pos = 0
        if "bias" in groups and "bias" not in jg:
            out["b_zone"][i] += rc["delta"]["bias"] * (Lc @ normal(i, Z))
        if jg:
            v = Lj @ normal(i, len(jg) * Z)
            for j, g in enumerate(jg):
                out[key[g]][i] += v[j * Z:(j + 1) * Z]
        for g, k_ in (("spread", "log_s"), ("tail", "inv_nu"), ("skew", "g")):
            if g in groups and g not in jg:
                out[k_][i] += rc["delta"][g] * (Lr[g] @ normal(i, Z))
    if rc.get("law"):
        apply_law(out, m, rc)
    if m["family"] != "gauss":
        out["inv_nu"], out["g"], _ = cop.clip_shape(out["inv_nu"], out["g"])
    if {"rho", "nug"} & set(groups):  # drawn after the loop, so the other groups' draws are those of a run without them
        out.update(theta_corr_draws(rng, m, rc, groups, n_draw, None if latent is None or "rho" not in groups else latent[:, -1]))
    return out


TRACKER_CASES = dict(ny=("ny", "nyiso"), texas2k=("tx", "ercot"))  # nested case -> (results/tracker_range/<dir>, results/<dataset>_bias_tracking)


def tracker_law(case, zones, cell="16_19", season=""):
    """rc["law"] of the tracker law (results/tracker_range/<case>/summary.md): per-zone bias range bias_delta (Z,) = tracker error
    about today's bias (results/<dataset>_bias_tracking/delta.parquet, curve+ewma 14, target i, zone sd units; replaces the scalar
    yearly Delta_b), and shape centre shifts shift[log_s | inv_nu | g] (Z,) = tracked fit - raw fit of the cell
    (results/tracker_range/<case>/shifts.parquet, parameter units), added to theta0. Zone order as `zones`. cell "16_19" (default) or "12_15": the shifts file
    shifts_12_15.parquet of the other block (the bias tracker is the whole-day one, the same for both).
    season "" (default, summer files as before) or "winter": the Dec-Feb centre shifts tracker_range/<case>/shifts_winter[_12_15].parquet (the
    bias range delta.parquet is a year-round fit, the same in both seasons)."""
    import pandas as pd
    root = pathlib.Path(__file__).resolve().parents[1]
    key, ds = TRACKER_CASES[case]
    sfx = f"_{season}" if season else ""
    t = pd.read_parquet(root / "results" / f"{ds}_bias_tracking" / "delta.parquet")
    t = t[(t.estimator == "curve+ewma 14") & (t.target == "i")].set_index("series").delta
    sh = pd.read_parquet(root / "results" / "tracker_range" / key / (f"shifts{sfx}.parquet" if cell == "16_19" else f"shifts{sfx}_{cell}.parquet"))
    sh = sh.assign(d=sh.tracked - sh.raw).pivot(index="zone", columns="parameter", values="d")
    zones = [str(z) for z in zones]
    assert set(zones) <= set(t.index) and set(zones) <= set(sh.index), "tracker_law: zone names differ from the tracker files"
    return dict(name="tracker", bias_delta=t.loc[zones].to_numpy(float),
                shift={"log_s": sh.loc[zones, "log_sd"].to_numpy(float), "inv_nu": sh.loc[zones, "inv_nu"].to_numpy(float),
                       "g": sh.loc[zones, "g"].to_numpy(float)})


def apply_law(out, m, rc):
    """In place on the draws of zone_theta (before the shape clip): b_zone = theta0 + (Delta'_z / Delta_b) (b_zone - theta0)
    (every bias increment, within and across groups, is linear in the zone's range), log_s, inv_nu, g += shift (n_draw, Z)."""
    law = rc["law"]
    out["b_zone"] = m["b_zone"] + (law["bias_delta"] / rc["delta"]["bias"]) * (out["b_zone"] - m["b_zone"])
    for k_, v in law["shift"].items():
        out[k_] = out[k_] + v


def theta_corr_draws(rng, m, rc, groups, n_draw, z_rho=None):
    """Bus-correlation draws of zone_theta (stream: rho (n_draw,), then nug (n_draw,), each if in groups): rho, the
    zone-mean Fisher z change dz ~ N(0, rc["rho_sd"]^2), mapped to the common logit-beta shift t = zbar_shift of the draw's own
    model (at its nug, ell, beta); nug ~ U(rc["nug_range"]) with ell, beta on the equal-fit curve (cp_at_nug of rc["nug_grid"], the
    case's nug_grid: linear interpolation of refits), then beta shifted by t. zbar(t) is bounded, so a tail dz can be unattainable; such a draw gets
    t = +/-tmax (beta at 1 or 0 to within e^-30) and rho_clip True. Returns dz (target), t, nug, ell (n_draw,), share (n_draw, Z),
    rho_clip (n_draw,) bool."""
    assert np.ndim(m["cp"]["share"]) == 1, "rho / nug draws need the per-zone beta (CORR_VARIANT '')"
    dz = rc["rho_sd"] * (rng.standard_normal(n_draw) if z_rho is None else z_rho) if "rho" in groups else np.zeros(n_draw)
    if "nug" in groups:
        nug = rng.uniform(*rc["nug_range"], n_draw)
        ell, share = cp_at_nug(rc["nug_grid"], nug, m["zones"])
    else:
        nug, ell, share = np.full(n_draw, m["nug"]), np.full(n_draw, m["cp"]["ell"]), np.tile(m["cp"]["share"], (n_draw, 1))
    th0 = dict(nug=nug, ell=ell, share=share)
    # invert zbar(t) on each draw's own (nug, ell, beta) model, so dz is the realised zone-mean Fisher z change
    if "rho" not in groups:
        t = np.zeros(n_draw)
    elif "nug" in groups:
        import gc as pygc
        t = np.empty(n_draw)
        for i in range(n_draw):
            t[i] = zbar_shift(theta_corr(m, th0, i), dz[i])
            pygc.collect()  # each draw's dense (k, k) model sits in a reference cycle: 16 MB per draw until collected
    else:  # one model for every draw
        t = rho_t(m, dz)
    return dict(dz=dz, t=t, nug=nug, ell=ell, share=shift_share(share, t), rho_clip=np.abs(t) >= 30.0)


def zbar_shift(m, dz, tmax=30.0):
    """Common logit-beta shift t of model m with mean_zone_z(m, t) - mean_zone_z(m, 0) = dz (scalar, brentq; zbar is
    increasing in t). zbar is bounded: as t -> +inf (beta -> 1) it tends to zbar(beta = 1), as t -> -inf (beta -> 0) to 0.
    A dz beyond zbar(+/-tmax) - zbar(0) (the bound, to within e^-tmax in beta) is unattainable: t is clipped to +/-tmax.
    A non-finite dz raises ValueError (it used to reach brentq as NaN)."""
    import scipy.optimize
    if not np.isfinite(dz):
        raise ValueError(f"zbar_shift: dz must be finite, got {dz}")
    if dz == 0:
        return 0.0
    z0 = mean_zone_z(m, 0.0)
    f = lambda t: mean_zone_z(m, t) - z0 - dz  # noqa: E731
    lo, hi = (0.0, tmax) if dz > 0 else (-tmax, 0.0)
    if f(lo) * f(hi) >= 0:  # target beyond the bound of zbar
        return float(np.sign(dz) * tmax)
    return scipy.optimize.brentq(f, lo, hi, xtol=1e-12)


def theta_model(m, th, i):
    """(b, s, nu, g) per bus (k,) of draw i of zone_theta: b = b_zone bias_scale (sd units), s = exp(log s_z), shapes."""
    z = m["zone"]
    return ((th["b_zone"][i] * m["bias_scale"])[z], np.exp(th["log_s"][i])[z], 1 / th["inv_nu"][i][z], th["g"][i][z])


def draw_errors(rng, m, b, s, tab, Lc, R):
    """(R, k) MW errors at one theta draw: x = b sd + sd (loc + s scale (T(z) - m) / st) (copula families, z = w Lc^T, tab
    the shape_table of the draw's shapes, loc, scale = lmpsens.copula.marg(m)), or b sd + s sd z (gauss). s multiplies
    the deviation at fixed b."""
    w = rng.standard_normal((R, len(m["sd"])))
    if tab is None:
        return b * m["sd"] + s * m["sd"] * (w @ Lc.T)
    return cop.copula_sample(w, b, s, m["sd"], m["R"], tab, *cop.marg(m))[0]
