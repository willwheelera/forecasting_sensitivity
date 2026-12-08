"""LMP sensitivity on the NY (NYISO fits) and Texas2k (ERCOT fits) cases: the delta-method interval of
experiments/case118_nested and the shedding importance sampling of experiments/case118_is_prod, with one direct OPF
solve per sample (lmpsens.dcopf.Network; the region cache is infeasible at this size). Reached through
`--case ny|texas2k` of those two scripts.

Errors are raw ISO day-ahead forecast errors (actual - raw ISO forecast, MW). Base model theta0, per loaded bus i in
zone z (all per-zone values from the summer x 16-19 season cell of results/<iso>_params/variation.parquet, column
mean, unless stated):
  x_i = b_i sd_i + sd_i (T_i(z_i) - m_i) / st_i, z ~ N(0, R), b_i = b_z (zone sd) / sum_{j in z} sd_j (so the
        zone-total mean is b_z zone sds), T_i Jones-Faddy (nu_z, g_z) from results/<iso>_params/fits_families.parquet
        (family skewt; family t sets g = 0; gauss: x_i = b_i sd_i + sd_i z_i);
  sd_i, R: lmpsens.buscorr.bus_model of the fractional-nugget model, e_i = s_z L_i (sqrt(1 - nug) u_i + sqrt(nug) eps_i),
        u a unit-variance field with Corr C_ij = r(d_ij / ell) sqrt(beta_A beta_B)^{1{A != B}}: the adopted variant
        experiments.buscorr.ADOPTED[case] (shape, scalar ell, per-zone beta) refitted at nug0 = nug_cfg(case)[0]
        (results/<case>_buscorr_frac_s1619/adopted.parquet, the default fit to the summer 16-19 zone correlations; env
        LMPSENS_CORR_SUFFIX="" selects the pooled-target fit with nug0 = 0.5, a choice).
        sd_i = s_z L_i, R_ij = (1 - nug) C_ij (i != j), G = (1 - nug) W^T C W + nug diag(H_z), H_z = sum_{i in z} L_i^2,
        s_z = sd_frac_z L_z / sqrt(G_zz) with sd_frac_z = exp(log_s_z), so the zone-total sd is sd_frac_z L_z.
Parameter changes (Delta from results/<iso>_param_table/uncertainty.parquet, never retyped, except bias and nug):
  bias   b_z per zone, spread over the zone's buses as in theta0 (b_i = b_z c_z, c_z = zone sd / sum_{j in z} sd_j),
         Cov = Delta_b^2 C: Delta_b the 'b, zones pooled' row of results/<iso>_param_table/tracking.parquet, C the
         measured zone error correlation (results/<case>_buscorr_frac/pairs.parquet, column observed);
  spread log s_z per zone (s multiplies the deviation at fixed b), Delta_s, between-zone r;
  rho    t, a common shift of logit beta_z over zones (scalar), ell and nug held fixed (zone correlation estimation
         uncertainty): dt chosen so that the equal-weight mean over the P = Z (Z - 1) / 2 zone pairs of the implied
         zone-pair Fisher z moves by its own sd, Delta_zbar = Delta_z sqrt(r + (1 - r) / P) (Delta_z, r the per-pair
         'rho (Fisher z)' row: P pairs equicorrelated at r; NY r 0.29, P 55; ERCOT r 0.015) (linear: analytic
         tangent at t = 0; exact: the +Delta_zbar / -Delta_zbar roots, i.e. the secant step, each its own interval row;
         a warning if a root is unreachable);
  nug    the bus-level split at a constant zone fit: the equal-fit curve theta(nug) (ell, beta, s_z refitted, chi2
         flat), nug in the range of nug_cfg(case) (s1619: chi2/dof-scaled dchi2 <= 1; pooled: [0.3, 0.7], a choice). Row nug: tangent from the 0.49 / 0.51 refits, step 0.2;
         rows nug_up / nug_dn: the secant directions theta(0.7) - theta0 and theta(0.3) - theta0, step 1;
  tail   1/nu_z per zone, Delta and r of the inv_nu (tracking) row;
  skew   g_z per zone, Delta and r of the g row.
Score along a direction of the bus parameters (dlog sd_i, db_i, dR; z held fixed by the marginals):
  S = sum_i [dls_i (S_spread,i + b_i S_bias,i) + db_i S_bias,i] + 1/2 (R^-1 z)^T dR (R^-1 z) - 1/2 tr(R^-1 dR).
  rho (per unit t, logit beta_A(t) = logit beta_A + t): dls = db = 0 (Q_zz, hence s_z, does not depend on beta),
  dR_ij = R_ij (2 - beta_A - beta_B) / 2 for zones A != B, 0 within a zone. rho_up is t > 0 (+Delta_z), rho_dn t < 0.
  nug group: dls, db, dR the differences of log sd, b, R between the refits (tangent: (theta(0.51) - theta(0.49)) /
  0.02; secants: theta(0.7) - theta0, theta(0.3) - theta0), i.e. a central difference of the exact log density in
  the curve parameter, with the exact gradient in the bus parameters.
"""

import os
import time
from pathlib import Path

import numpy as np
import pandas as pd

from experiments import case118_nested as cn
from experiments import case118_is_prod as ip
from experiments import buscorr as bcx
from lmpsens import buscorr as bc
from lmpsens import importance as li
from lmpsens import matpower as mp
from lmpsens.dcopf import DualFace
from lmpsens.monitored import MonitoredOPF

ROOT = Path(__file__).resolve().parents[1]
CASES = {"ny": dict(dataset="nyiso", buses=(1486, 1493), zones=ROOT / "data" / "UW_PERFORM_NY" / "bus_zones.csv",
                    seed=20261900, low_s=2.75, corr_pairs="log_s:inv_nu,bias:inv_nu"),
         "texas2k": dict(dataset="ercot", buses=(7293, 7049),
                         zones=ROOT / "data" / "Texas2k_series2025" / "bus_zones.csv", seed=20261950, low_s=1.75,
                         shape_groups="zone")}   # shape_groups: None = shared ALL fit; "zone" = per-zone fits
# seeds: nested delta run SEED; IS theta0 t / skewt SEED + 1 / + 2, plain skewt SEED + 4, conditional common-mode
# scan SEED + 5; zone scans (is_main --proposal zone) default_rng([SEED + 6, j]); Hutchinson probes seed 0
# low_s: common-direction score below which a shed sample counts as "low s" in the zone-mixture summary
CELL = dict(grouping="season", period="summer", block="16-19")
SHED_TOL = 1e-6  # MW
FD_H0, FD_TOL, FD_FLOOR = 1.0, 0.01, 1e-3  # lmp_up/dn finite differences: MW, $/MWh, MW
# tangent step of the nug direction (refits at nug0 -/+ NUG_H); nug0 and the range ends per case: nug_cfg
NUG_H = bcx.ADOPT_NUG_H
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
PLAIN_BATCH = 20_000  # plain MC rows per batch: (20000, ~1450) float arrays are ~230 MB each
# conditional common-mode scan: s grid (normal-score units) and z_perp draws per grid point (seed SEED + 5);
# 19 x 30 = 570 solves
COND_GRID, COND_M = np.arange(0.0, 4.5 + 1e-9, 0.25), 30


# ---- inputs ---------------------------------------------------------------------------------------------------------

def zone_cell(dataset):
    """Per-zone b (sd units) and log_s of the summer x 16-19 cell: DataFrame indexed by zone."""
    v = pd.read_parquet(ROOT / "results" / f"{dataset}_params" / "variation.parquet")
    c = v[(v.grouping == CELL["grouping"]) & (v.period == CELL["period"]) & (v.block == CELL["block"])
          & ~v.zone.str.contains("|", regex=False)]
    return c.pivot_table(index="zone", columns="parameter", values="mean")[["b", "log_s"]]


def zone_shapes(dataset, source="cells", groups=None):
    """Per-zone skew-t nu and g, DataFrame indexed by zone. source "cells" (default): the CELL (summer x 16-19) cell of
    results/<dataset>_params/tail_cells.parquet (experiments/tail_cells.py; separate by season x 4-h block), nu = 1/inv_nu;
    same (nu, g) convention as lmpsens (1/nu_L,R = 1/nu -+ g/2). groups None: the shared all-zone fit (zone "ALL");
    groups "zone": each zone its own fit; groups a dict zone -> region: the rows named region in tail_regions_fit.parquet
    (experiments/tail_regions.py --fit-best, zone column = the region's zones joined by "+"; region = that name).
    source "families": the all-year per-zone fits_families.parquet (family skewt)."""
    d = ROOT / "results" / f"{dataset}_params"
    if source == "families":
        f = pd.read_parquet(d / "fits_families.parquet")
        return f[f.family == "skewt"].set_index("zone")[["nu", "g"]]
    cell = f"{CELL['period']}|{CELL['block']}"
    zones = zone_cell(dataset).index
    t = pd.read_parquet(d / "tail_cells.parquet")
    if groups == "zone":
        t = t[(t.cell == cell)].pivot(index="zone", columns="parameter", values="value").reindex(zones)
    elif groups is None:
        t = t[(t.zone == "ALL") & (t.cell == cell)].set_index("parameter").value
        return pd.DataFrame({"nu": 1 / t["inv_nu"], "g": t["g"]}, index=zones)
    else:
        t = pd.read_parquet(d / "tail_regions_fit.parquet")
        t = t[t.cell == cell].pivot(index="zone", columns="parameter", values="value")
        t = t.reindex([groups[z] for z in zones]).set_axis(zones)
    return pd.DataFrame({"nu": 1 / t["inv_nu"], "g": t["g"]}, index=zones)


# "_s1619" = summer 16-19 fit (default); "" = pooled-target fit (env LMPSENS_CORR_SUFFIX='')
CORR_SUFFIX = os.environ.get("LMPSENS_CORR_SUFFIX", "_s1619")
CORR_VARIANT = os.environ.get("LMPSENS_CORR_VARIANT", "")  # "" = adopted per-zone beta; "pairz" = free per-pair B; "higham" = Higham-projected pairz B (ny only)


def nug_cfg(case):
    """(nug0, (lo, hi)): central nug and the nug_dirs range ends. Summer 16-19 fit: results/<case>_buscorr_frac_s1619/
    nug_range.parquet (written by buscorr --adopt --target summer1619: the nug values with chi2-scaled dchi2 <= 1);
    pooled fit: the choices 0.5, [0.3, 0.7]."""
    if CORR_VARIANT == "higham":  # buscorr --higham: higham_range.parquet, same dchi2 <= 1 rule on the Higham-B profile
        assert case == "ny" and CORR_SUFFIX == "_s1619", "LMPSENS_CORR_VARIANT=higham exists for ny on the summer 16-19 fit only"
        r = pd.read_parquet(ROOT / "results" / f"{case}_buscorr_frac{CORR_SUFFIX}" / "higham_range.parquet").iloc[0]
        return float(r.nug0), (float(r.lo), float(r.hi))
    if not CORR_SUFFIX:
        return bcx.ADOPT_NUG0, bcx.ADOPT_NUG_BAND
    r = pd.read_parquet(ROOT / "results" / f"{case}_buscorr_frac{CORR_SUFFIX}" / "nug_range.parquet").iloc[0]
    return float(r.nug0), (float(r.lo), float(r.hi))


def corr_params(case, zones, nug=None):
    """Adopted fractional-nugget fit at fixed nug (results/<case>_buscorr_frac/adopted.parquet, variant
    bcx.ADOPTED[case]): dict variant, shape, ell (km), nug, share (Z,) per-zone beta in the order of zones."""
    nug = nug_cfg(case)[0] if nug is None else nug
    v = bcx.ADOPTED[case]
    if CORR_VARIANT == "higham":  # (Z, Z) Higham B and its fixed ell at this nug (buscorr --higham rows: range ends, nug0 -/+ NUG_H, nug0)
        hz = pd.read_parquet(ROOT / "results" / f"{case}_buscorr_frac{CORR_SUFFIX}" / "higham.parquet")
        hz = hz[np.isclose(hz.nug, nug)]
        assert len(hz), (case, nug, "no Higham refit at this nug (rows: range ends, nug0, nug0 -/+ NUG_H)")
        zi = {n: j for j, n in enumerate(zones)}
        i, j = hz.a.map(zi).to_numpy(), hz.b.map(zi).to_numpy()
        assert len(hz) == len(zones) * (len(zones) - 1) // 2, "higham: missing zone pairs"
        share = np.eye(len(zones))
        share[i, j] = share[j, i] = hz.B.to_numpy()
        assert np.linalg.eigvalsh(share).min() > -1e-8 and np.abs(share).max() <= 1, "higham B not PSD or |B| > 1"
        return dict(variant="higham", shape=bcx.FRAC[v][1], ell=float(hz.ell.iloc[0]), nug=float(nug), share=share)
    a = pd.read_parquet(ROOT / "results" / f"{case}_buscorr_frac{CORR_SUFFIX}" / "adopted.parquet")
    a = a[(a.variant == v) & a.fixed & np.isclose(a.nug, nug)]
    assert len(a) and a.flat.all(), (case, CORR_SUFFIX, nug, "adopted refit is off the flat nug curve (rows used: theta0 and nug_dirs endpoints)")
    p = a.set_index("param").value
    sh = p[p.index.str.startswith("share[")]
    sh.index = sh.index.str[6:-1]
    assert set(sh.index) == set(zones), (sh.index, zones)
    share = sh.reindex(zones).to_numpy()
    if CORR_VARIANT == "pairz":  # free per-pair cross-zone factor B (results/<case>_buscorr_frac<suffix>/pairz.parquet), (Z, Z)
        pz = pd.read_parquet(ROOT / "results" / f"{case}_buscorr_frac{CORR_SUFFIX}" / "pairz.parquet")
        zi = {n: j for j, n in enumerate(zones)}
        i, j = pz.a.map(zi).to_numpy(), pz.b.map(zi).to_numpy()
        assert len(pz) == len(zones) * (len(zones) - 1) // 2 and not pz[["a", "b"]].isna().any().any(), "pairz: missing zone pairs"
        share = np.eye(len(zones))
        share[i, j] = share[j, i] = pz.B.to_numpy()
        assert np.linalg.eigvalsh(share).min() > 0 and np.abs(share).max() <= 1, "pairz B not PSD or |B| > 1"
    return dict(variant=CORR_VARIANT or v, shape=bcx.FRAC[v][1], ell=float(p["ell"]), nug=float(p["nug"]), share=share)


def share_text(share):
    """Summary phrase for the (Z,) per-zone beta or the (Z, Z) per-pair B (off-diagonal range)."""
    if share.ndim == 2:
        v = share[np.triu_indices(len(share), 1)]
        return f"free per-pair B {v.min():.3f}-{v.max():.3f}"
    return f"per-zone beta {share.min():.3f}-{share.max():.3f}"


def reference_changes(dataset, case):
    """rc dict (delta, r per group; bias_cov 'C') from results/<dataset>_param_table/uncertainty.parquet; nug from
    nug_cfg(case)."""
    nug0, band = nug_cfg(case)
    u = pd.read_parquet(ROOT / "results" / f"{dataset}_param_table" / "uncertainty.parquet").set_index("parameter")
    rows = {"bias": "b", "spread": "log_s", "rho": "rho (Fisher z)", "tail": "inv_nu", "skew": "g"}
    rc = dict(delta={g: float(u.delta[p]) for g, p in rows.items()},
              delta_se={g: float(u.se[p]) for g, p in rows.items()},
              r={g: float(u.r[p]) for g, p in rows.items()}, source={g: u.source[p] for g, p in rows.items()})
    t = pd.read_parquet(ROOT / "results" / f"{dataset}_param_table" / "tracking.parquet").set_index("parameter")
    tb = t.loc["b, zones pooled (hour's sd units)"]
    rc["delta"]["bias"], rc["delta_se"]["bias"] = float(tb.delta), float(tb.se)
    rc["source"]["bias"] = f"{dataset}_param_table/tracking.parquet ('b, zones pooled'), {tb.source}"
    rc["r"]["bias"], rc["bias_cov"] = np.nan, "C"
    rc["delta"]["nug"], rc["delta_se"]["nug"], rc["r"]["nug"] = (band[1] - band[0]) / np.sqrt(12), np.nan, 0.0
    rc["nug_range"] = band
    rc["source"]["nug"] = (f"nug uniform on [{band[0]:g}, {band[1]:g}] (summer 16-19 zone fit: chi2/dof-scaled dchi2 <= 1 range; pooled fit: a choice), "
                           f"Delta = its sd (hi - lo) / sqrt(12); equal-fit refits <case>_buscorr_frac/adopted.parquet")
    return rc


def zone_corr(case, zones):
    """(Z, Z) measured zone error correlation C (observed column of results/<case>_buscorr_frac/pairs.parquet,
    variant bcx.ADOPTED[case]; the observed values are the same for every variant and equal the pooled file's), ones
    on the diagonal; asserts it is positive definite."""
    p = pd.read_parquet(ROOT / "results" / f"{case}_buscorr_frac{CORR_SUFFIX}" / "pairs.parquet")
    p = p[p.variant == bcx.ADOPTED[case]]
    zi = {n: j for j, n in enumerate(zones)}
    C = np.eye(len(zones))
    i, j = p.a.map(zi).to_numpy(), p.b.map(zi).to_numpy()
    C[i, j] = C[j, i] = p.observed.to_numpy()
    assert len(p) == len(zones) * (len(zones) - 1) // 2 and np.linalg.eigvalsh(C).min() > 0
    return C


def load_network(case):
    """(MatpowerCase, Network, zone names per bus (N,)) of the case; Texas2k at mp.texas2k_operating_point()."""
    if case == "ny":
        c, net = mp.ny_case()
    else:
        op = mp.texas2k_operating_point()
        c, net = op["case"], op["network"]
    z = pd.read_csv(CASES[case]["zones"]).set_index("bus").zone.reindex(c.bus_ids).to_numpy()
    return c, net, z


# ---- base model -----------------------------------------------------------------------------------------------------

def bus_corr_model(km, load, zone, Z, cp, sd_frac):
    """bc.bus_model of the fractional-nugget model (module docstring) at cp (shape, ell km, share (Z,), nug); adds
    Q (Z, Z) = W^T C W = WCW / (1 - nug) and H (Z,) = sum_{i in z} L_i^2 (MW^2), so G = (1 - nug) Q + nug diag(H)."""
    bm = bc.bus_model(km, load, zone, Z, ell=cp["ell"], shape=cp["shape"], sd_frac=sd_frac, share=cp["share"],
                      nug=cp["nug"])
    return dict(bm, Q=bm["WCW"] / (1 - cp["nug"]), H=np.bincount(zone, load**2, minlength=Z))


def bias_scale(sd, zone, load, sd_frac, Z):
    """(Z,) c_z = sd_frac_z L_z / sum_{i in z} sd_i: b_i = b_z c_z gives zone-total mean sum_i b_i sd_i = b_z sd_frac_z
    L_z (b_z sd_i at every bus would multiply it by sum_i sd_i / zone sd, ~5 on NY, as the bus noise diversifies)."""
    return sd_frac * np.bincount(zone, load, minlength=Z) / np.bincount(zone, sd, minlength=Z)


def bus_params(km, load, zone, Z, cp, sd_frac, b_zone):
    """bus_corr_model plus the bias: bias_scale (Z,), b (k,) sd units, mu = b sd (k,) MW."""
    bm = bus_corr_model(km, load, zone, Z, cp, sd_frac)
    bsc = bias_scale(bm["sd"], zone, load, sd_frac, Z)
    b = (b_zone * bsc)[zone]
    return dict(bm, bias_scale=bsc, b=b, mu=b * bm["sd"])


def build_model(case, family="skewt", c=None, zone_all=None, nug=None):
    """Base model dict of the case: loaded (k,) bus indices, bus_ids, load, zone (k,) ints, zones (names), Z, km,
    cp (corr_params at nug, default nug_cfg(case)[0]), nug, sd_frac (Z,), sd (k,) MW, R (k, k), Rinv (k, k), a, G, Q (Z, Z), H (Z,), b (k,) sd units,
    b_zone, bias_scale (Z,), mu = b sd (MW), nu, g (k,), family."""
    spec = CASES[case]
    if c is None:
        c, _, zone_all = load_network(case)
    bus = pd.read_csv(spec["zones"]).set_index("bus").loc[c.bus_ids]
    loaded = np.flatnonzero(c.pd > 0)
    cell, shp = zone_cell(spec["dataset"]), zone_shapes(spec["dataset"], groups=spec.get("shape_groups"))
    zones = sorted(set(zone_all[loaded]))
    assert set(zones) == set(cell.index), (zones, cell.index)
    cp = corr_params(case, zones, nug)
    zi = {n: j for j, n in enumerate(zones)}
    zone = np.array([zi[n] for n in zone_all[loaded]])
    Z, load = len(zones), c.pd[loaded]
    lat, lon = bus.lat.to_numpy()[loaded], bus.lon.to_numpy()[loaded]
    km = bc.chord_km(lat, lon)
    sd_frac = np.exp(cell.log_s.reindex(zones).to_numpy())
    b_zone = cell.b.reindex(zones).to_numpy()  # units of the zone-total sd
    bp = bus_params(km, load, zone, Z, cp, sd_frac, b_zone)
    nu = shp.nu.reindex(zones).to_numpy()[zone]
    g = shp.g.reindex(zones).to_numpy()[zone] if family == "skewt" else np.zeros(len(load))
    if family != "gauss":
        u, g, _ = cn.clip_shape(1 / nu, g)
        nu = 1 / u
    return dict(case=case, loaded=loaded, bus_ids=c.bus_ids[loaded].astype(int), load=load, zone=zone, zones=zones,
                Z=Z, km=km, cp=cp, nug=cp["nug"], sd_frac=sd_frac, b_zone=b_zone, nu=nu, g=g, family=family,
                Rinv=np.linalg.inv(bp["R"]), **{k_: bp[k_] for k_ in ("sd", "R", "a", "G", "Q", "H", "b", "bias_scale", "mu")})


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


def nug_grid(case):
    """Equal-fit refits on a nug grid (results/<case>_buscorr_frac<suffix>/nug_grid.parquet, buscorr --nug-grid,
    non-check rows): nug (G,), ell (G,) km, share (G, Z) per-zone beta, columns in the order of nug_grid's zones list."""
    assert CORR_VARIANT == "" and CORR_SUFFIX == "_s1619", "nug draws use the adopted per-zone beta, summer 16-19 fit"
    g = pd.read_parquet(ROOT / "results" / f"{case}_buscorr_frac{CORR_SUFFIX}" / "nug_grid.parquet")
    g = g[~g.check].sort_values("nug")
    sc = [c_ for c_ in g.columns if c_.startswith("share[")]
    return dict(nug=g.nug.to_numpy(), ell=g.ell.to_numpy(), share=g[sc].to_numpy(), zones=[c_[6:-1] for c_ in sc])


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
    Q, H, bias_scale, b, mu); Rinv dropped (the Network and b_zone, shapes unchanged)."""
    if "share" not in th:
        return m
    cp = dict(m["cp"], ell=float(th["ell"][i]), share=th["share"][i], nug=float(th["nug"][i]))
    bp = bus_params(m["km"], m["load"], m["zone"], m["Z"], cp, m["sd_frac"], m["b_zone"])
    mi = {k_: v for k_, v in m.items() if k_ != "Rinv"}
    mi.update(cp=cp, nug=cp["nug"], **{k_: bp[k_] for k_ in ("sd", "R", "a", "G", "Q", "H", "b", "bias_scale", "mu")})
    return mi


def curve_dir(m, cp1, cp0, den):
    """Direction (dls (k,), dmu (k,) MW, dR (k, k)) from the bus parameters at cp0 to those at cp1 per unit curve
    parameter: (log sd, mu, R)(cp1) - (cp0), divided by den."""
    p1, p0 = (bus_params(m["km"], m["load"], m["zone"], m["Z"], cp, m["sd_frac"], m["b_zone"]) for cp in (cp1, cp0))
    return dict(dls=np.log(p1["sd"] / p0["sd"]) / den, dmu=(p1["mu"] - p0["mu"]) / den, dR=(p1["R"] - p0["R"]) / den)


def nug_dirs(m):
    """Directions along the equal-fit curve theta(nug) (refits of corr_params): nug, the tangent per unit nug from
    the nug0 -/+ NUG_H refits; nug_up / nug_dn, the secants theta(band[1]) - theta0 and theta(band[0]) -
    theta0 (per unit secant)."""
    cp = lambda v: corr_params(m["case"], m["zones"], v)  # noqa: E731
    nug0, band = nug_cfg(m["case"])
    c0 = cp(nug0)
    return {"nug": curve_dir(m, cp(nug0 + NUG_H), cp(nug0 - NUG_H), 2 * NUG_H),
            "nug_up": curve_dir(m, cp(band[1]), c0, 1.0), "nug_dn": curve_dir(m, cp(band[0]), c0, 1.0)}


# ---- scores ---------------------------------------------------------------------------------------------------------

def gauss_parts(x, mu, sd, R, Rinv=None):
    """Gaussian per-bus scores (n, k) at theta0 in the copula parametrisation: z = (x - mu) / sd, Rz = z R^-1;
    bias Rz (per unit b, mean b sd), spread z Rz - 1 (log sd at fixed mean). Returns dict bias, spread, Rz."""
    z = (x - mu) / sd
    Rz = z @ (np.linalg.inv(R) if Rinv is None else Rinv)
    return {"bias": Rz, "spread": z * Rz - 1, "Rz": Rz}


def dir_score(parts, sd, d, Rinv):
    """(n,) score along the bus-parameter direction d (dls (k,) dlog sd, dmu (k,) MW, dR (k, k)) from per-bus parts
    (bias, spread, Rz (n, k)), sd (k,) MW, R^-1 (k, k): spread @ dls + bias @ (dmu / sd) + 1/2 Rz dR Rz^T
    - 1/2 tr(R^-1 dR) (spread at fixed mean, bias per unit mean / sd; the normal scores z are fixed by the
    marginals)."""
    Rz = parts["Rz"]
    return (parts["spread"] @ d["dls"] + parts["bias"] @ (d["dmu"] / sd)
            + 0.5 * np.einsum("nk,nk->n", Rz @ d["dR"], Rz) - 0.5 * np.sum(Rinv * d["dR"]))


def onehot(zone, Z):
    """(k, Z) bus-to-zone indicator."""
    return (np.asarray(zone)[:, None] == np.arange(Z)).astype(float)


def sample(rng, m, n):
    """n errors x (n, k) MW at theta0 and their per-bus score parts (dict bias, spread, Rz, and tail, skew for copulas)."""
    k = len(m["sd"])
    if m["family"] == "gauss":
        x = m["mu"] + (rng.standard_normal((n, k)) @ np.linalg.cholesky(m["R"]).T) * m["sd"]
        return x, gauss_parts(x, m["mu"], m["sd"], m["R"], m.get("Rinv"))
    x, z, T = cn.copula_sample(rng.standard_normal((n, k)), m["b"], 1.0, m["sd"], m["R"],
                               cn.shape_table(m["nu"], m["g"]))
    parts = cn.copula_score_parts(z, T, m["R"], m["nu"], m["g"])  # location/scale free: valid at b != 0
    return x, parts


def group_scores(m, parts, dirs):
    """dict group -> (n, P) scores: bias per zone (b_z, bus scores times c_z summed), spread / tail / skew per zone
    (bus scores summed), and one scalar score (n, 1) per direction in dirs (dir_score: rho in the logit-beta shift, nug tangent,
    nug_up / nug_dn secants)."""
    H = onehot(m["zone"], m["Z"])
    out = {"bias": (parts["bias"] @ H) * m["bias_scale"], "spread": parts["spread"] @ H}
    for g in ("tail", "skew"):
        if g in parts and (g == "tail" or m["family"] == "skewt"):
            out[g] = parts[g] @ H
    Rinv = m["Rinv"] if "Rinv" in m else np.linalg.inv(m["R"])
    for g, d in dirs.items():
        out[g] = dir_score(parts, m["sd"], d, Rinv)[:, None]
    return out


def bands(S, m, rc, fc, batch=4000, **kw):
    """cn.band per group on stored scores S (dict group -> (n, P)): bias Cov Delta_b^2 C, zone groups equicorrelated
    (Delta, r), scalar groups with the steps rc['step']: rho dt (linear) plus rho_up / rho_dn on the same
    scores with the exact (secant) steps to +Delta_z / -Delta_z; nug, nug_up, nug_dn. Returns dict group -> interval.
    kw go to cn.band (e.g. return_infl=True, return_cov=True for the gradient vectors and Sigma)."""
    n = len(fc)
    out = {}
    for g, Sg in S.items():
        sc = lambda lo, hi, Sg=Sg: Sg[lo:hi]
        if g == "bias":
            out[g] = cn.band_cov(sc, n, fc, rc["delta"]["bias"] ** 2 * rc["C"], batch, **kw)
        elif g in rc["step"]:
            for g_ in ((g, f"{g}_up", f"{g}_dn") if g == "rho" else (g,)):
                out[g_] = cn.band(sc, n, fc, np.array([abs(rc["step"][g_])]), 0.0, batch, **kw)
        else:
            out[g] = cn.band(sc, n, fc, np.full(Sg.shape[1], rc["delta"][g]), rc["r"][g], batch, **kw)
    return out


def nug_arms(m, rc):
    """The two models of the paired (common random numbers) nug slope: nug0 -/+ h on the equal-fit curve (cp_at_nug of
    nug_grid, theta_corr), h = Delta_nug = (hi - lo) / sqrt(12) clipped so both arms stay in the range. Returns h, (m_dn,
    m_up)."""
    nug0, (lo, hi) = nug_cfg(m["case"])
    h = min(rc["delta"]["nug"], hi - nug0, nug0 - lo)
    nug = np.array([nug0 - h, nug0 + h])
    ell, share = cp_at_nug(nug_grid(m["case"]), nug, m["zones"])
    th = dict(nug=nug, ell=ell, share=share)
    return h, tuple(theta_corr(m, th, j) for j in range(2))


def arm_errors(w, m, tab=None):
    """Errors (n, k) MW of model m from standard normals w (n, k), as `sample` (b = model b, s = 1): the same w through
    every arm gives common random numbers. tab: cn.shape_table(m nu, g), computed if None (copula families)."""
    if m["family"] == "gauss":
        return m["mu"] + (w @ np.linalg.cholesky(m["R"]).T) * m["sd"]
    tab = cn.shape_table(m["nu"], m["g"]) if tab is None else tab
    return cn.copula_sample(w, m["b"], 1.0, m["sd"], m["R"], tab)[0]


def with_tail(F, thr, L):
    """Statistic means (Q + L,) and centred per-sample influences (n, Q + L) of F (n, Q) (columns L:2L the P, last L the
    excess (lambda - c)+), with the tail means T = c + E / P appended: influence (e - E - (T - c)(p - P)) / P (delta method
    of the ratio; NaN where P = 0)."""
    Fm = F.mean(0)
    E, P = Fm[-L:], Fm[L:2 * L]
    with np.errstate(divide="ignore", invalid="ignore"):
        T = thr + E / P
        psi = (F[:, -L:] - E - (T - thr) * (F[:, L:2 * L] - P)) / P
    return np.concatenate([Fm, T]), np.concatenate([F - Fm, psi], 1)


def crn_band(Fd, Fu, h, delta, thr=None, L=None):
    """Interval row of a scalar parameter from paired samples: Fd, Fu (n, Q) statistics at theta0 -/+ h on common random
    numbers; with thr, L the tail means appended (with_tail). Signed slope times step g = (Qbar_u - Qbar_d) / (2h) delta
    (central secant), se from the paired differences of the influences; B2 = g^2 - se^2 (unbiased), se_B2 =
    sqrt(4 max(B2, 0) se^2 + 2 se^4), B = sqrt(max(B2, 0)), se_B = se_B2 / (2B). Returns dict as cn.band (B, se_B, B2,
    se_B2, noise, G, se_G) of (Q,) arrays."""
    n = len(Fd)
    if thr is None:
        (md, Id), (mu_, Iu) = ((F.mean(0), F - F.mean(0)) for F in (Fd, Fu))
    else:
        (md, Id), (mu_, Iu) = (with_tail(F, thr, L) for F in (Fd, Fu))
    c = delta / (2 * h)
    g = (mu_ - md) * c
    se = (Iu - Id).std(0, ddof=1) / np.sqrt(n) * abs(c)
    B2 = g**2 - se**2
    se_B2 = np.sqrt(4 * np.maximum(B2, 0) * se**2 + 2 * se**4)
    B = np.sqrt(np.maximum(B2, 0.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        se_B = np.where(B > 0, se_B2 / (2 * B), np.nan)
    return dict(B=B, se_B=se_B, B2=B2, se_B2=se_B2, noise=se**2, G=g, se_G=se)


# ---- OPF ------------------------------------------------------------------------------------------------------------

def cost_slope(net, load, i, c0, sgn, h0=FD_H0, tol=FD_TOL, floor=FD_FLOOR):
    """One-sided derivative of the optimal cost C at nodal load `load` (N,) MW along sgn * e_i, shed bounds fixed at
    max(load, 0), $/MWh:
    (C(d + sgn h e_i) - C(d)) / (sgn h), with c0 = C(d). Halve h from h0 until the slopes at h and h/2 agree within tol
    (they are then exact: C is piecewise linear); stop before h/2 < floor. Returns (slope at the last h, agreed, solves).
    sgn = +1 gives the right derivative (max over optimal duals), -1 the left (min). A cross-check of DualFace in tests;
    on large cases the cost noise at small h makes it unreliable."""
    e, cap = load.copy(), np.maximum(load, 0.0)

    # shed bounds stay at the sample's load: the extra MW (a battery) is not sheddable, and this is the derivative
    # the balance-row dual measures, so lambda_dn <= Gurobi lambda <= lambda_up
    def slope(h):
        e[i] = load[i] + sgn * h
        return (net.solve(e, shed_cap=cap).cost - c0) / (sgn * h)

    h, a, k = h0, slope(h0), 1
    while True:
        b, k = slope(h / 2), k + 1
        if abs(a - b) <= tol:
            return b, True, k
        h, a = h / 2, b
        if h / 2 < floor:
            return b, False, k


def solve_samples(net, pd0, loaded, x, cols, target=None, face=None, mon=None):
    """OPF of each row of x (n, k) MW added to the loads: LMP (n, len(cols)) $/MWh at bus indices cols, shed (n,) MW,
    and solve counters st: t (s, OPF wall time, face LPs excluded), lp (LP solves), resolves (constraint-generation
    re-solves), lines (lines monitored afterwards; 0 for direct), basis (direct solves made only to warm-start the
    face LPs, monitored path), t_warm (s, their time, also inside t_face; direct path: 0, the face LPs warm-start from
    the sample's own solve, which is inside t). mon None: one direct Network.solve per sample;
    else mon (a lmpsens.monitored.MonitoredOPF of net) solves the whole batch by constraint generation (its
    monitored set grows and is kept). With target (a bus index), also returns a dict of up/dn (n,) $/MWh, the max and
    min LMP at that bus over the optimal dual face (lmpsens.dcopf.DualFace, a separate model, so the OPF warm
    start is untouched), computed only where shed > SHED_TOL (the dual can be non-unique there; spill alone does not gate: at the forecast load
    texas2k already spills ~65 MW, and without shed the up - dn gap is only chord-slope tolerance) and set to
    the solver's LMP elsewhere and where the face LPs fail; gated (n,) bool, ok (n,) bool (all face LPs optimal and
    |D* - cost| check passed), dfail (n,) bool (|D* - cost| check failed), solves (int, face LPs actually solved), t_face (s, their total time).
    face: a DualFace of net to reuse (default: a new one)."""
    n = len(x)
    D = np.repeat(pd0.astype(float)[None], n, 0)
    D[:, loaded] += x
    face = (DualFace(net) if face is None else face) if target is not None else None
    j = None if target is None else int(np.flatnonzero(np.asarray(cols) == target)[0])
    ok, dfail, extra, t_face = np.ones(n, bool), np.zeros(n, bool), 0, 0.0
    up = dn = None

    def faces(i):  # face LPs of sample i; the Network's last solve must be at D[i]
        nonlocal extra, t_face
        t1 = time.perf_counter()
        u, d, ok[i] = face.bounds(D[i], cost[i], target, warm=True)
        t_face += time.perf_counter() - t1
        dfail[i], extra = not face.dstar_ok, extra + face.n_lps
        if ok[i]:  # failed face LPs fall back to the solver LMP for both, so one nan / inf can't poison a mean
            up[i], dn[i] = u, d

    t0 = time.perf_counter()
    if mon is None:
        lmp, shed, cost = np.empty((n, len(cols))), np.empty(n), np.empty(n)
        gated = np.zeros(n, bool)
        if face is not None:
            up, dn = np.empty(n), np.empty(n)
        for i in range(n):  # one LP per sample: no vectorised form
            r = net.solve(D[i])
            lmp[i], shed[i], cost[i] = r.lmp[cols], r.shed.sum(), r.cost
            if face is not None:
                up[i] = dn[i] = lmp[i, j]
                gated[i] = shed[i] > SHED_TOL
                if gated[i]:
                    faces(i)
        st = dict(t=time.perf_counter() - t0 - t_face, lp=n, resolves=0, lines=0, basis=0, t_warm=0.0)
    else:
        r = mon.solve_batch(D, lmp_cols=cols)
        lmp, shed, cost = r["lmp"], r["shed"], r["cost"]
        st = dict(t=time.perf_counter() - t0, lp=r["solves"] + r["resolves"], resolves=r["resolves"],
                  lines=r["monitored"], basis=0, t_warm=0.0, spill=r["spill"])  # spill (n,) MW, monitored path only
        if face is not None:
            up, dn = lmp[:, j].copy(), lmp[:, j].copy()
            gated = shed > SHED_TOL
            for i in np.flatnonzero(gated):
                t1 = time.perf_counter()
                net.solve(D[i])  # a direct solve only for D*'s warm basis (texas2k: 0.34 s per sample vs 1.7 s cold)
                st["basis"] += 1
                st["t_warm"] += time.perf_counter() - t1
                faces(i)
    if target is None:
        return lmp, shed, st
    return lmp, shed, st, dict(up=up, dn=dn, gated=gated, ok=ok, dfail=dfail, solves=extra, t_face=t_face)


# samples per pool task; each chunk starts from a cold basis (texas2k: ~0.7 s for the first Network.solve, then
# ~20 ms), so chunks are long against that but short enough to balance across workers; IS samples also need face LPs
IS_CHUNK, PLAIN_CHUNK = 250, 1000
BLOCK = 5000  # samples drawn, solved and reduced at a time (peak memory ~ independent of n); a multiple of IS_CHUNK, PLAIN_CHUNK
PILOT_N, PILOT_SEED_OFFSET = 200, 1000  # monitored-set pilot: PILOT_N nominal draws, seed = case seed + offset
MON_RESET = 2  # a worker's monitored set is rebuilt from the seeded set once it exceeds MON_RESET times its size (see _solve_chunk)
_W = {}  # per-process solver state: net, face, pd, mon (MonitoredOPF or None)


def seed_monitored(net, pd0, loaded, x_pilot, P=None):
    """A MonitoredOPF of net whose set holds the lines constraint generation adds on the forecast load pd0 (N,) MW
    and on pd0 + the pilot errors x_pilot (m, k) MW at the loaded buses. P: its PTDF (L, N), if already built."""
    mon = MonitoredOPF(net, P=P)
    mon.solve_batch(pd0[None].astype(float))
    D = np.repeat(pd0.astype(float)[None], len(x_pilot), 0)
    D[:, loaded] += x_pilot
    mon.solve_batch(D)
    return mon


def start_solver(net, pd0, m, solver, seed):
    """The sampling solver for model m: (None, pilot) for solver 'direct'; for 'monitored', (MonitoredOPF seeded by
    seed_monitored from PILOT_N draws of sample(m) with seed + PILOT_SEED_OFFSET, pilot) with pilot: lines (the
    seeded set, a list; None for direct), seed, n, t (s, PTDF build + pilot solves)."""
    if solver == "direct":
        return None, dict(lines=None, seed=None, n=0, t=0.0)
    t0 = time.perf_counter()
    ps = seed + PILOT_SEED_OFFSET
    mon = seed_monitored(net, pd0, m["loaded"], sample(np.random.default_rng(ps), m, PILOT_N)[0])
    return mon, dict(lines=list(mon.mon), seed=ps, n=PILOT_N, t=time.perf_counter() - t0)


def solver_text(solver, st, pilot):
    """Summary sentence on the OPF solver and its counters (solve_times st, start_solver pilot)."""
    if solver == "direct":
        return f"OPF: one direct Network.solve (B-theta form) per sample, {st['lp']} LP solves."
    return (f"OPF: lmpsens.monitored.MonitoredOPF (PTDF form, constraint generation over monitored lines; exact for "
            f"the full network, flow check 1e-6 MW), set seeded from the forecast load and a {pilot['n']}-draw pilot "
            f"(seed {pilot['seed']}): {len(pilot['lines'])} lines, growing per worker to at most {st['lines']}; "
            f"{st['lp']} LP solves of which {st['resolves']} re-solves (pilot {pilot['t']:.1f} s, not counted); "
            f"plus {st['basis']} direct Network.solve calls only to warm-start the dual-face LPs of gated samples.")


def _pool_init(case, barrier=None, monitored=None):
    """Pool initializer: this process's own Network and DualFace, built once, and with monitored (a list of line
    indices) a MonitoredOPF starting from that set (else direct solves). case: a case name (load_network), or a pair
    (pd0 (N,) MW, picklable no-argument Network factory), e.g. for tests. barrier: if given, waited on when the build
    is done (make_pool uses it so the caller can wait for every worker)."""
    try:
        if isinstance(case, str):
            c, net, _ = load_network(case)
            pd0 = c.pd
        else:
            pd0, net = case[0], case[1]()
        mon = None if monitored is None else MonitoredOPF(net, monitored=monitored)
        _W.update(net=net, face=DualFace(net), pd=pd0, mon=mon, init=None if monitored is None else list(monitored))
    except BaseException:
        _W.clear()
        if barrier is not None:
            barrier.abort()  # make_pool's wait raises BrokenBarrierError now, not after its 1800 s timeout
        raise
    if barrier is not None:
        barrier.wait()


def _solve_chunk(task):
    """solve_samples on one chunk (x (m, k), loaded, cols, target) with this process's solver. The Gurobi models are
    reset first, so each chunk starts from a cold basis; the monitored set (if any) is kept, so it grows over the
    worker's chunks until it exceeds MON_RESET times the seeded set, when it is rebuilt from the seeded set (only degenerate-dual
    LMPs can depend on which worker solved which chunk)."""
    x, loaded, cols, target = task
    mon = _W.get("mon")
    if mon is not None and _W.get("init") is not None and len(mon.mon) > MON_RESET * max(len(_W["init"]), 1):
        # Every row of the monitored set costs time in every later solve (the scan's extreme points grow it from ~14 to ~100 lines:
        # plain samples then solve 3-10x slower), so a set that has grown well past the seeded one is rebuilt from the seed.
        mon._model.dispose()
        mon = _W["mon"] = MonitoredOPF(_W["net"], monitored=_W["init"], P=mon.P)
    (_W["net"] if mon is None else mon)._model.reset()
    _W["face"]._model.reset()
    return solve_samples(_W["net"], _W["pd"], loaded, x, cols, target=target, face=_W["face"], mon=mon)


def make_pool(case, workers, monitored=None):
    """Process pool of `workers` (spawn, so no Gurobi env is inherited) whose processes run _pool_init(case, ,
    monitored), or None for workers <= 1. Returns only after every worker has finished _pool_init, so start-up is not
    in later timings. Close it with terminate() (or use it as a context manager)."""
    if workers <= 1:
        return None
    import multiprocessing

    ctx = multiprocessing.get_context("spawn")
    barrier = ctx.Barrier(workers + 1)
    pool = ctx.Pool(workers, initializer=_pool_init, initargs=(case, barrier, monitored))
    try:
        barrier.wait(timeout=1800)
    except BaseException:
        pool.terminate()
        raise
    return pool


def solve_times(st, n):
    """Batch solve summary from solve_chunks' counters st over n samples: t_solve (s, OPF time summed over chunks),
    ms (per sample), t_chunk_max (s, slowest chunk), lp (sampling LP solves), resolves, lines (largest monitored
    set), basis (direct solves for face-LP warm starts), t_warm (s, their time), ms_warm (per sample, OPF + warm-start solves)."""
    t = np.asarray(st["t"])
    return dict(t_solve=t.sum(), ms=1e3 * t.sum() / max(n, 1), t_chunk_max=t.max(initial=0.0), lp=int(st["lp"]),
                resolves=int(st["resolves"]), lines=int(st["lines"]), basis=int(st["basis"]),
                ms_warm=1e3 * (t.sum() + st.get("t_warm", 0.0)) / max(n, 1), t_warm=float(st.get("t_warm", 0.0)))


def solve_chunks(pool, chunks, loaded, cols, target):
    """solve_samples over an iterable of x chunks (m_j, k), in a process pool (pool.imap, chunk order kept) or, with
    pool None, in this process (_W set by the caller); outputs concatenated in sample order; counters: t (per-chunk
    OPF times, s), lp and resolves summed, lines the max; face solves and t_face summed."""
    tasks = ((x, loaded, cols, target) for x in chunks)
    outs = list(pool.imap(_solve_chunk, tasks) if pool is not None else map(_solve_chunk, tasks))
    if not outs:  # no samples
        z, b = np.empty(0), np.zeros(0, bool)
        return (np.empty((0, len(cols))), z, dict(t=z, lp=0, resolves=0, lines=0, basis=0, t_warm=0.0),
                dict(up=z, dn=z, gated=b, ok=b, dfail=b, solves=0, t_face=0.0))
    lmp, shed = (np.concatenate([o[j] for o in outs]) for j in range(2))
    st = dict(t=np.array([o[2]["t"] for o in outs]), lp=sum(o[2]["lp"] for o in outs),
              resolves=sum(o[2]["resolves"] for o in outs), lines=max(o[2]["lines"] for o in outs),
              basis=sum(o[2]["basis"] for o in outs), t_warm=sum(o[2]["t_warm"] for o in outs))
    bd = {k_: (sum(o[3][k_] for o in outs) if k_ in ("solves", "t_face") else np.concatenate([o[3][k_] for o in outs]))
          for k_ in outs[0][3]}
    return lmp, shed, st, bd


def solve_blocks(pool, blocks, loaded, cols, target, size, on_block=None):
    """solve_chunks over an iterable of x blocks (b, k), each cut into chunks of `size` rows, one block at a time (the
    pool's task feeder would otherwise queue every chunk of a lazy iterable at once). Same outputs as solve_chunks
    on the concatenated blocks when every block but the last is a multiple of `size`. on_block(outs): called after each
    block with the list of per-block outputs so far (for progress lines and partial saves)."""
    outs = []
    for xb in blocks:
        outs.append(solve_chunks(pool, (xb[lo:lo + size] for lo in range(0, len(xb), size)), loaded, cols, target))
        if on_block is not None:
            on_block(outs)
    return cat_solves(outs)


def block_progress(label, n, every=None, save=None):
    """on_block callback for solve_blocks: one line per block (samples done of n, gated samples, elapsed, ETA, face LP
    time summed over workers); every `every` blocks (default: about 20 saves per run) and at the end, save(outs)."""
    t0, every_ = time.perf_counter(), every

    def cb(outs):
        nonlocal every_
        done, el = sum(len(o[1]) for o in outs), time.perf_counter() - t0
        gated = sum(int((o[1] > SHED_TOL).sum()) for o in outs)
        print(f"{label}: {done}/{n} samples, {gated} shed, {el:.0f} s, ETA {el * (n - done) / done:.0f} s, "
              f"face LPs + warm starts {sum(o[3]['t_face'] + o[2]['t_warm'] for o in outs):.0f} s", flush=True)
        if save is not None:
            every_ = every_ or max(1, round(n / len(outs[0][1]) / 20))
            if len(outs) % every_ == 0 or done >= n:
                save(outs)
    return cb


def save_is_partial(out, samp, res):
    """After each finished stage of is_main: the sample rows so far (same columns as samples.parquet) and the estimates
    so far (one row per run, the fields of the summary), so a run killed in a later stage keeps them."""
    write_atomic(pd.concat(samp, ignore_index=True), out / "samples_partial.parquet")
    pd.DataFrame.from_dict(res, orient="index").to_csv(out / "estimates_partial.csv")


def write_atomic(df, path):
    """df.to_parquet(path) through a temporary file and a rename, so a kill mid-write leaves the previous version."""
    tmp = path.with_suffix(".tmp")
    df.to_parquet(tmp, index=False)
    tmp.replace(path)


def cat_solves(outs):
    """Concatenate (lmp, shed, st, bd) outputs of solve_chunks / solve_blocks in order (counters summed, lines max)."""
    cat = np.concatenate
    lmp, shed = cat([o[0] for o in outs]), cat([o[1] for o in outs])
    sts = [o[2] for o in outs]
    st = dict(t=cat([s_["t"] for s_ in sts]), lp=sum(s_["lp"] for s_ in sts), resolves=sum(s_["resolves"] for s_ in sts),
              lines=max(s_["lines"] for s_ in sts), basis=sum(s_["basis"] for s_ in sts),
              t_warm=sum(s_["t_warm"] for s_ in sts))
    bd = {k_: (sum(o[3][k_] for o in outs) if k_ in ("solves", "t_face") else cat([o[3][k_] for o in outs]))
          for k_ in outs[0][3]}
    return lmp, shed, st, bd


def sheds(net, pd0, loaded, x):
    """(n,) bool: shedding > SHED_TOL MW for each row of x (n, k)."""
    return solve_samples(net, pd0, loaded, x, np.array([0]))[1] > SHED_TOL


def scan_thresholds(net, pd0, loaded, sd, buses=None, cmax=SCAN_MAX, iters=SCAN_ITERS):
    """Forecast-based single-bus scan (no sampled data): with every other error 0 (the forecast), the smallest c in
    sd_j units with shedding when x_j = c sd_j, by one solve at cmax per bus then bisection (iters steps, upper end
    returned; assumes shedding is monotone in x_j). Returns thresholds (k,) (inf: none up to cmax), solve count."""
    k = len(sd)
    buses = np.arange(k) if buses is None else np.asarray(buses)
    E = np.zeros((len(buses), k))
    E[np.arange(len(buses)), buses] = cmax * sd[buses]
    hit = sheds(net, pd0, loaded, E)
    solves = len(buses)
    th = np.full(k, np.inf)
    lo, hi = np.zeros(hit.sum()), np.full(hit.sum(), cmax)
    jb = buses[hit]
    for _ in range(iters):
        mid = (lo + hi) / 2
        E = np.zeros((len(jb), k))
        E[np.arange(len(jb)), jb] = mid * sd[jb]
        h = sheds(net, pd0, loaded, E)
        solves += len(jb)
        hi, lo = np.where(h, mid, hi), np.where(h, lo, mid)
    th[jb] = hi
    return th, solves


def scan_common(net, pd0, loaded, sd, cmax=SCAN_MAX, iters=12):
    """Smallest common shift c (sd units, x = c sd at every bus, from the forecast) with shedding, by bisection;
    inf if none at cmax. Returns c, solves."""
    if not sheds(net, pd0, loaded, (cmax * sd)[None])[0]:
        return np.inf, 1
    lo, hi = 0.0, cmax
    for _ in range(iters):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if sheds(net, pd0, loaded, (mid * sd)[None])[0] else (mid, hi)
    return hi, iters + 1


def common_direction(sd, R):
    """Common-mode (total-load) direction in normal-score space: v = sd / sqrt(sd^T R sd) (k,), so s = z v ~ N(0, 1)
    under p (the linearised total error sum_i sd_i z_i, standardised), and a = R v (k,), the regression E[z | s] = a s.
    z_perp = z - a s is independent of s (Cov(z_perp, s) = R v - a v^T R v = 0)."""
    v = sd / np.sqrt(sd @ R @ sd)
    return v, R @ v


def common_threshold(m, c_sys, v):
    """s at the scan's common shift x = c_sys sd (all buses, from the forecast): normal scores of e = c_sys - b under
    the target marginals, projected on v. inf if c_sys is inf."""
    if not np.isfinite(c_sys):
        return np.inf
    return float(ip.jf_parts((c_sys - m["b"])[None], m["nu"], m["g"])[1][0] @ v)


def z_to_x(m, z):
    """Errors x (n, k) MW from normal scores z (n, k) under the target marginals: x = b sd + sd (T(z) - mean) / sd_T."""
    T = cn.shape_table(m["nu"], m["g"]).T(z)
    mj, st, _, _ = cn.jf_moments(*cn._jf_ab(m["nu"], m["g"])[:2])
    return m["b"] * m["sd"] + m["sd"] * (T - mj) / st


def x_to_s(m, x, v):
    """Common-mode score s = z v (n,) from errors x (n, k) MW (z: normal scores under the target marginals)."""
    return ip.jf_parts((x - m["b"] * m["sd"]) / m["sd"], m["nu"], m["g"])[1] @ v


def common_scan(net, pd0, loaded, m, va, rng, grid=COND_GRID, n_per=COND_M, mw=False):
    """Forecast-based conditional scan along the common mode: n_per draws z_perp = z - a (z v), z ~ N(0, R) (shared
    across the grid), set z = z_perp + a s for each s in grid (G,), map to x and solve. Returns the shed outcomes
    (G, n_per) bool and the solve count G n_per; with mw, also the shed MW (G, n_per) as a third value."""
    v, a = va
    z = rng.standard_normal((n_per, len(v))) @ np.linalg.cholesky(m["R"]).T
    zperp = z - np.outer(z @ v, a)
    Z = (zperp[None] + grid[:, None, None] * a).reshape(-1, len(v))
    if mw:
        shed = solve_samples(net, pd0, loaded, z_to_x(m, Z), np.array([0]))[1].reshape(len(grid), n_per)
        return shed > SHED_TOL, shed.size, shed
    hit = sheds(net, pd0, loaded, z_to_x(m, Z)).reshape(len(grid), n_per)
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


def common_scan_main(case, n_per=COND_M, out=None):
    """Rerun only the conditional common-mode scan at theta0 (skewt model, seed CASES[case]['seed'] + 5, grid COND_GRID, n_per
    z_perp draws per grid point) and save results/<case>_is_prod/common_scan.parquet (s, draw, shed bool, shed_mw MW) and
    common_scan.md (probit a, b with se, solve count). Production outputs are untouched. Returns hit (G, n_per), a, b."""
    spec = CASES[case]
    out = Path(out) if out else ROOT / "results" / f"{case}_is_prod"
    out.mkdir(parents=True, exist_ok=True)
    c, net, zone_all = load_network(case)
    m = build_model(case, "skewt", c, zone_all)
    t0 = time.perf_counter()
    hit, n, mw = common_scan(net, c.pd, m["loaded"], m, common_direction(m["sd"], m["R"]),
                             np.random.default_rng(spec["seed"] + 5), n_per=n_per, mw=True)
    t = time.perf_counter() - t0
    s = np.repeat(COND_GRID, n_per)
    a, b, ok = probit_fit(s, hit.ravel())
    sa, sb = probit_se(s, hit.ravel(), a, b) if np.isfinite(a) else (np.nan, np.nan)
    pd.DataFrame(dict(s=s, draw=np.tile(np.arange(n_per), len(COND_GRID)), shed=hit.ravel(), shed_mw=mw.ravel())
                 ).to_parquet(out / "common_scan.parquet")
    (out / "common_scan.md").write_text(
        f"Conditional common-mode scan, {case}, skewt model at theta0 (raw ISO forecast error), seed {spec['seed'] + 5}, "
        f"s on {COND_GRID[0]:g}..{COND_GRID[-1]:g} step {COND_GRID[1] - COND_GRID[0]:g}, {n_per} z_perp draws per s shared "
        f"across s, {n} OPF solves, {t:.0f} s. Shed event: > {SHED_TOL:g} MW.\n\n"
        f"Probit ML fit P(shed | s) = Phi(a + b s): a = {a:.2f} +- {sa:.2f}, b = {b:.3f} +- {sb:.3f} (converged: {ok}).\n\n"
        f"P(shed | s): " + ", ".join(f"{g:g}: {h:.2f}" for g, h in zip(COND_GRID, hit.mean(1))) + "\n")
    print(f"{case} n_per {n_per}: {n} solves, {t:.0f} s, a {a:.2f} +- {sa:.2f}, b {b:.3f} +- {sb:.3f}", flush=True)
    return hit, a, b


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


def sample_common_mix_blocks(rng, n, m, S, nu_q, loc, scale, alpha, va, nu_c=NU_C, delta=DELTA_D, block=BLOCK):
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
    nu_q_v, g_q_v = ip.proposal_shape(m["nu"], m["g"], S, nu_q) if len(S) else (m["nu"], m["g"])
    one = n <= block
    if not one:
        state = rng.bit_generator.state
        for lo in range(0, n, block):
            rng.standard_normal((min(block, n - lo), k))  # skipped: advance the stream to tq
    tq = None
    if not one:
        tq = scipy.stats.t.rvs(nu_c, size=n, random_state=rng)
        end, rng.bit_generator.state = rng.bit_generator.state, state
    tab = cn.shape_table(nu_q_v, g_q_v)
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
        x[i0], zp[i0], _ = cn.copula_sample(eps[i0], m["b"], 1.0, m["sd"], m["R"], tab)
        z1 = eps[i1] @ Lc.T
        z1 += np.outer(loc + scale * tqb[i1] - z1 @ v, a) if i1.any() else 0.0
        x[i1], zp[i1] = z_to_x(m, z1), z1
        zp[i2] = eps[i2] @ Lc.T
        x[i2] = z_to_x(m, zp[i2])
        if len(S):
            e = (x[:, S] - m["b"][S] * m["sd"][S]) / m["sd"][S]
            zS = ip.jf_parts(e, m["nu"][S], m["g"][S])[1]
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
        nu_q_v, g_q_v = ip.proposal_shape(m["nu"], m["g"], S, nu_q)
        Rinv = m["Rinv"] if "Rinv" in m else np.linalg.inv(m["R"])
        e = (x[:, S] - m["b"][S] * m["sd"][S]) / m["sd"][S]
        L_prod = -ip.copula_log_ratio(e, z_p, Rinv, S, (m["nu"][S], m["g"][S]), (nu_q_v[S], g_q_v[S]))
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


def sample_zone_mix_blocks(rng, n, m, S, nu_q, D, omega, nu_c=NU_C, delta=DELTA_D, block=BLOCK):
    """Draws from q = delta p + (1 - delta) sum_j omega_j q_j (prod, then the directions of D; see zone_mix_log_parts), in
    blocks of `block` rows. Stream: comp (n) from rng.choice, t_nu_c draws (n), then eps (n, k) rows in order, so the
    draws do not depend on block. Direction j: z = z_p + a_j (loc_j + scale_j t - z_p v_j) with z_p ~ N(0, R), i.e. s_j
    replaced, z - E[z | s_j] kept; prod: cn.copula_sample with the q shapes at S. Yields (x (b, k) MW, L (b, K) = log q_j / p,
    z_p (b, k) normal scores under p, comp (b,)): comp j < K the component, K the defensive nominal p."""
    k, K = len(m["sd"]), len(omega)
    S = np.asarray(S, int)
    comp = rng.choice(K + 1, n, p=np.r_[(1 - delta) * np.asarray(omega), delta])
    tq = rng.standard_t(nu_c, n)
    nu_q_v, g_q_v = ip.proposal_shape(m["nu"], m["g"], S, nu_q) if len(S) else (m["nu"], m["g"])
    tab = cn.shape_table(nu_q_v, g_q_v)
    Lc = np.linalg.cholesky(m["R"])
    for lo in range(0, n, block):
        nb = min(block, n - lo)
        eps = rng.standard_normal((nb, k))
        cb, tb = comp[lo:lo + nb], tq[lo:lo + nb]
        x, zp = np.empty((nb, k)), eps @ Lc.T
        i0 = cb == 0
        x[i0], zq, _ = cn.copula_sample(eps[i0], m["b"], 1.0, m["sd"], m["R"], tab)
        idir = (cb >= 1) & (cb < K)
        jd = cb[idir] - 1
        zd = zp[idir]
        zp[idir] = zd + D["A"][:, jd].T * (D["loc"][jd] + D["scale"][jd] * tb[idir] - np.einsum("ik,ki->i", zd, D["V"][:, jd]))[:, None]
        x[~i0] = z_to_x(m, zp[~i0])
        zp[i0] = zq
        if len(S) and i0.any():  # normal scores under p at S (zq holds them under the q shapes)
            zp[np.ix_(np.flatnonzero(i0), S)] = ip.jf_parts((x[i0][:, S] - m["b"][S] * m["sd"][S]) / m["sd"][S],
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
    o1 = solve_blocks(pool, blocks(sample_zone_mix_blocks(rng, n1, m, S, nu_q, D, omega1, block=block)), loaded, col, col[0], IS_CHUNK)
    L1 = np.concatenate(keep["L"])
    omega2 = pilot_weights(L1, mix_log_w(L1, omega1), o1[1] > SHED_TOL, omega1, floor)
    o2 = solve_blocks(pool, blocks(sample_zone_mix_blocks(rng, n - n1, m, S, nu_q, D, omega2, block=block)), loaded, col, col[0], IS_CHUNK)
    t_wall = time.perf_counter() - t0
    lmp, shed, st, bd = cat_solves([o1, o2])
    L = np.concatenate(keep["L"])
    return dict(lmp=lmp, shed=shed, st=st, bd=bd, L=L, comp=np.concatenate(keep["comp"]), s=np.concatenate(keep["s"]),
                omega1=np.asarray(omega1), omega2=omega2, n1=n1, t_sample=ts[0], t_wall=t_wall,
                **combine_stages(L, n1, omega1, omega2))


def log_p_exact(x, m, b, s, nu, g):
    """Exact log density (n,) of the copula model x = b sd + s sd e of model m (its own sd (k,) and R (k, k); drawn rho / nug
    give each draw its own): li.copula_logdens plus the dropped -log|R| / 2. x (n, k) MW; b, s, nu, g as theta_model. Returns log p, z."""
    lp, z = li.copula_logdens(x, b, s, m["sd"], nu, g, np.linalg.inv(m["R"]))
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
        z = np.clip(ip.jf_parts((rows.astype(float) - m["b"] * m["sd"]) / m["sd"], m["nu"], m["g"])[1], -38.5, 38.5)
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
    x = cn.copula_sample(wt, b, s, mi["sd"], mi["R"], tab)[0]
    lr = tail_log_ratio(wt, prop)
    return x, np.exp(li.defensive_log_weight(lr, alpha)), np.concatenate([np.zeros(npth, int), np.ones(R - npth, int)])


# scan-placed multi-direction mixture for the tail mean (--is-target mix): pilot size, total floor mass of omega, component scale
# (x the draw's own sd of y), scan range (in sd of y) and bisection steps, single-bus components kept
MIX_PILOT, MIX_FLOOR, MIX_SC, MIX_CMAX, MIX_ITERS, MIX_NBUS = 2000, 0.16, 0.5, 5.0, 12, 10
# latent scores are clipped at +-MIX_ZMAX before the MW map: heavy-tailed T(z) overflows near z = 38 (T(20) ~ 1e20 for nu ~ 5), and a t_4 component
# reaches such z; the clip is part of the map x(z) under both p and q, so the weights stay exact (it changes the target only where |z| > 8, P ~ 1e-15)
MIX_ZMAX = 8.0


def x_from_z(z, b, s, sd, tab):
    """Errors (n, k) MW from latent normal scores z (n, k) of the copula (z ~ N(0, R)): x = b sd + s sd (T(clip(z, +-MIX_ZMAX)) - m) / st, tab the shape_table."""
    m_, st, _, _ = cn.jf_moments(tab.a, tab.b)
    return b * sd + s * sd * (tab.T(np.clip(z, -MIX_ZMAX, MIX_ZMAX)) - m_) / st


def z_from_x(x, b, s, sd, nu, g):
    """Latent normal scores (n, k) of errors x (n, k) MW under the marginals (b, s, sd, nu, g) (the inverse of x_from_z), clipped at +-38.5."""
    return np.clip(ip.jf_parts((x - b * sd) / (s * sd), nu, g)[1], -38.5, 38.5)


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
    loc = (z_from_x(prop["xs"], b, s, mi["sd"], nu, g) * U).sum(1) - prop.get("margin", 0.0) * sig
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
    return x_from_z(z, b, s, mi["sd"], tab), np.exp(lw), np.minimum(comp, 1)


def mix_event(lam, shed, thr, bus=None, shed_event=False, lam_shed=3000.0):
    """Event (n,) bool of the scan and the pilot, from lam (n, len(cols)) $/MWh and shed (n,) MW. Default: lam > thr at any test bus (all
    columns), or at column bus only. shed_event: shed > SHED_TOL or lam > lam_shed at the same column(s) (the rare shedding tier only)."""
    if shed_event:
        high = (lam > lam_shed).any(1) if bus is None else lam[:, bus] > lam_shed
        return (shed > SHED_TOL) | high
    return (lam > np.asarray(thr)).any(1) if bus is None else lam[:, bus] > np.asarray(thr)[bus]


def solve_lam(pool, m, cols, x):
    """lam (n, len(cols)) $/MWh and shed (n,) MW at the MW points x (n, k); target None (no dual face), so _solve_chunk directly
    (solve_chunks expects the face output)."""
    tasks = ((x[lo:lo + IS_CHUNK], m["loaded"], cols, None) for lo in range(0, len(x), IS_CHUNK))
    outs = list(pool.imap(_solve_chunk, tasks) if pool is not None else map(_solve_chunk, tasks))
    return np.concatenate([o[0] for o in outs]), np.concatenate([o[1] for o in outs])


def cmax_scan(pool, m, P, lines, cols, cmax=MIX_CMAX):
    """scan_directions and one solve per direction at t = cmax sd (all test buses at once). Returns U (K, k), names, lam_c (K, len(cols))."""
    U, names = scan_directions(m, P, lines)
    tab0 = cn.shape_table(m["nu"], m["g"])
    sig = np.sqrt(((U @ m["R"]) * U).sum(1))
    lam_c, _ = solve_lam(pool, m, cols, mix_points(U, cmax * sig, m["R"], lambda z: x_from_z(z, m["b"], 1.0, m["sd"], tab0)))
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
    tab0 = cn.shape_table(m["nu"], m["g"])
    xz = lambda z: x_from_z(z, m["b"], 1.0, m["sd"], tab0)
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
    return x_from_z(z, b, s, mi["sd"], tab), np.exp(lw), strat


def strat_mean_var(F, strat):
    """Variance (..., Q) of the mean over axis -2 of F (..., N, Q) under fixed per-stratum counts, strat (N,) labels (each stratum >= 2 rows):
    sum_s (n_s / N)^2 s_s^2 / n_s, s_s^2 the within-stratum sample variance (ddof 1). (The iid formula var(F) / N adds the spread of the
    stratum means and is biased high.)"""
    N = F.shape[-2]
    v = 0.0
    for s_ in np.unique(strat):  # strata (1 + price buses), not samples
        Fs = F[..., strat == s_, :]
        v = v + (Fs.shape[-2] / N) ** 2 * Fs.var(-2, ddof=1) / Fs.shape[-2]
    return v


def strat_tail_mean(W, lam, c, strat):
    """Ratio estimate T = c + sum w (lam - c)+ / sum w 1{lam > c} per draw and bus from W (g, N) weights, lam (g, N, L) $/MWh, c (L,), and
    its delta-method variance under the stratified design: strat_mean_var of u = w ((lam - c)+ - (T - c) 1{lam > c}) / Pbar, Pbar = mean(w 1).
    Returns T, var(T) (g, L) (NaN without an exceeder), k (g, L) raw exceeder count."""
    ex = lam > c
    E, P = W[..., None] * np.maximum(lam - c, 0.0), W[..., None] * ex
    with np.errstate(divide="ignore", invalid="ignore"):
        d = E.sum(1) / P.sum(1)
        v = strat_mean_var((E - d[:, None] * P) / P.mean(1)[:, None], strat)
    k = ex.sum(1)
    return np.where(k > 0, c + d, np.nan), np.where(k > 0, v, np.nan), k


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
    xp = draw_errors(rng, mi, b, s, tab, Lc if (mi is m or tab is not None) else np.linalg.cholesky(mi["R"]), npth)
    xg, _, _, cg = sample_common_mix(rng, R - npth, m, prop["S"], nu_q, prop["loc"], prop["scale"], ALPHA_C, prop["va0"])
    x = np.concatenate([xp, xg])
    comp = np.concatenate([np.zeros(npth, int), 1 + cg])
    Rinv = m["Rinv"] if "Rinv" in m else np.linalg.inv(m["R"])
    lp0, z0 = li.copula_logdens(x, m["b"], 1.0, m["sd"], m["nu"], m["g"], Rinv)
    with np.errstate(invalid="ignore"):
        lpt, _ = li.copula_logdens(x, b, s, mi["sd"], nu, g, Rinv if mi is m else np.linalg.inv(mi["R"]))
    if mi is not m:  # the dropped -log|R| / 2 differs between the draw's R and theta0's
        lpt = lpt - 0.5 * (np.linalg.slogdet(mi["R"])[1] - np.linalg.slogdet(m["R"])[1])
    lpt = np.where(np.isnan(lpt), -np.inf, lpt)  # a normal score of +-inf (e beyond the double-precision tail of p_thetab): p_thetab = 0, w = 0
    lg_p0 = -common_mix_log_w(x, z0, m, prop["S"], nu_q, prop["loc"], prop["scale"], ALPHA_C, prop["va0"])
    return x, np.exp(li.defensive_log_weight(lg_p0 + lp0 - lpt, alpha)), comp


# ---- runs -----------------------------------------------------------------------------------------------------------

def fmt(v, s=None, d=3):
    return f"{v:.{d}g}" if s is None else f"{v:.{d}g} ± {s:.2g}"


def fmt_band(r):
    """Interval cell: B ± se and B² ± se; when B² < 0 (noise exceeds the signal) B² ± se and the bound
    B < sqrt(max(B² + 2 se_B², 0))."""
    if r.B2 > 0:
        return f"{fmt(r.B, r.se_B)} (B² {fmt(r.B2, r.se_B2)})"
    return f"B² {fmt(r.B2, r.se_B2)}, B < {np.sqrt(max(r.B2 + 2 * r.se_B2, 0.0)):.3g}"


def statistic_matrix(lmp, shed, up, dn, thr, excess=False):
    """(n, 2 L + 4) per-sample statistics: lmp (n, L) $/MWh, 1{lmp > thr} (thr (L,)), 1{shed > SHED_TOL}, lmp_up, lmp_dn,
    up - dn ($/MWh, (n,) at the first bus). excess=True appends (lmp - thr)^+ (n, L) $/MWh as the last L columns, so the
    tail mean is E[lmp | lmp > thr] = thr + E[(lmp - thr)^+] / P(lmp > thr)."""
    F = np.column_stack([lmp, lmp > thr, shed > SHED_TOL, up, dn, up - dn]).astype(float)
    return np.column_stack([F, np.maximum(lmp - thr, 0.0)]) if excess else F


NESTED_GROUPS = ("bias", "spread", "tail", "skew", "rho", "nug")  # groups with a nested (theta draw) run


VARIANT_IDS = ("bias", "spread", "tail", "skew", "all", "rho", "nug")  # a variant's seed index is its position here (not in --nested-variants); 'all' stays at 4


def nested_groups(variant, available):
    """Groups perturbed by a nested variant name: 'all' = every group of NESTED_GROUPS in `available` (the family's
    delta-interval groups, delta.group: no tail for gauss, no skew for gauss / t), else the one group (which must be available)."""
    assert variant in VARIANT_IDS, f"nested variant {variant!r} not in {VARIANT_IDS}"
    ok = tuple(g for g in NESTED_GROUPS if g in set(available))
    assert variant == "all" or variant in ok, f"variant {variant!r} has no delta interval for this family (groups {ok})"
    return ok if variant == "all" else (variant,)


def latent_dim(m, groups):
    """Length D of the latent standard-normal vector of one zone_theta draw: Z per group of bias, spread, tail, skew in
    `groups` (a joint corr_pairs block uses its groups' Z each too), plus 1 for rho (nug is uniform, not latent)."""
    return m["Z"] * len({"bias", "spread", "tail", "skew"} & set(groups)) + int("rho" in groups)


def zone_theta(rng, m, rc, groups, n_draw, latent=None):
    """n_draw parameter sets around theta0, only `groups` perturbed (the model of the delta interval, per zone):
    dict b_zone (n_draw, Z) zone-sd units = theta0 + Delta_b L e (L L^T = C, e ~ N(0, I): Cov Delta_b^2 C), log_s,
    inv_nu, g (n_draw, Z) = theta0 + Delta L_r e, L_r L_r^T = (1 - r) I + r 11^T, for spread (log s), tail (1/nu), skew (g)
    (a Cholesky factor, since the tracked r of tail is negative; needs r > -1/(Z-1)); shapes clipped by cn.clip_shape.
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
    if m["family"] != "gauss":
        out["inv_nu"], out["g"], _ = cn.clip_shape(out["inv_nu"], out["g"])
    if {"rho", "nug"} & set(groups):  # drawn after the loop, so the other groups' draws are those of a run without them
        out.update(theta_corr_draws(rng, m, rc, groups, n_draw, None if latent is None or "rho" not in groups else latent[:, -1]))
    return out


def theta_corr_draws(rng, m, rc, groups, n_draw, z_rho=None):
    """Bus-correlation draws of zone_theta (stream: rho (n_draw,), then nug (n_draw,), each if in groups): rho, the
    zone-mean Fisher z change dz ~ N(0, rc["rho_sd"]^2), mapped to the common logit-beta shift t = zbar_shift of the draw's own
    model (at its nug, ell, beta); nug ~ U(rc["nug_range"]) with ell, beta on the equal-fit curve (cp_at_nug of nug_grid, linear
    interpolation of refits), then beta shifted by t. zbar(t) is bounded, so a tail dz can be unattainable; such a draw gets
    t = +/-tmax (beta at 1 or 0 to within e^-30) and rho_clip True. Returns dz (target), t, nug, ell (n_draw,), share (n_draw, Z),
    rho_clip (n_draw,) bool."""
    assert np.ndim(m["cp"]["share"]) == 1, "rho / nug draws need the per-zone beta (CORR_VARIANT '')"
    dz = rc["rho_sd"] * (rng.standard_normal(n_draw) if z_rho is None else z_rho) if "rho" in groups else np.zeros(n_draw)
    if "nug" in groups:
        nug = rng.uniform(*rc["nug_range"], n_draw)
        ell, share = cp_at_nug(nug_grid(m["case"]), nug, m["zones"])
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
    A dz beyond zbar(+/-tmax) - zbar(0) (the bound, to within e^-tmax in beta) is unattainable: t is clipped to +/-tmax."""
    import scipy.optimize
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
    """(R, k) MW errors at one theta draw: x = b sd + s sd (T(z) - m) / st (copula families, z = w Lc^T, tab the
    shape_table of the draw's shapes), or b sd + s sd z (gauss). s multiplies the deviation at fixed b."""
    w = rng.standard_normal((R, len(m["sd"])))
    if tab is None:
        return b * m["sd"] + s * m["sd"] * (w @ Lc.T)
    return cn.copula_sample(w, b, s, m["sd"], m["R"], tab)[0]


def exceeder_variance(F, L):
    """(g, L) sample variance (ddof 1) of lambda among the k exceeders of each draw, from F (g, R, Q) whose columns L:2L are
    1{lambda > c} and last L are (lambda - c)+: (sum e^2 - (sum e)^2 / k) / (k - 1), e = (lambda - c) of the exceeders;
    NaN where k < 2."""
    P, E = F[..., L:2 * L], F[..., -L:]
    k, e1, e2 = P.sum(1), E.sum(1), (E**2).sum(1)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(k >= 2, (e2 - e1**2 / k) / (k - 1), np.nan)


def tail_mean_draws(Ebar, Pbar, sk2, R, c):
    """Per draw tail mean T = c + Ebar / Pbar of lambda given lambda > c ($/MWh); Ebar, Pbar (B, L) the inner means of
    (lambda - c)+ and 1{lambda > c}, sk2 (B, L) the exceeders' sample variance (exceeder_variance), c (L,). With k = R Pbar
    exceeders, T_b - c is the mean of their k excesses: exactly unbiased given k > 0, variance sk2 / k. Returns s2T = R sk2 / k
    (per sample: s2T / R is the variance of T_b). Draws with k = 1 have no sk2: they get the pooled within-draw exceeder
    variance of the draws with k >= 2 (weights k - 1) over 1. Draws with k = 0 give NaN (dropping them conditions on k > 0).
    Returns T, s2T (B, L)."""
    k = np.rint(R * Pbar)
    ok2 = k >= 2
    pooled = np.nansum(np.where(ok2, (k - 1) * sk2, 0.0), 0) / np.maximum(np.where(ok2, k - 1, 0.0).sum(0), 1e-300)
    sk = np.where(ok2, sk2, pooled)
    with np.errstate(divide="ignore", invalid="ignore"):
        T = c + Ebar / Pbar
        s2T = R * sk / k
    return np.where(k >= 1, T, np.nan), np.where(k >= 1, s2T, np.nan)


def nested_inner(pool, m, th, groups, seed_inner, R, thr, loaded, cols, group_size, cov=False, ist=None, keep=None, samples=None,
                 on_group=None, label=None):
    """Solve R errors at each of the draws of th (one worker chunk per draw, group_size draws in flight), reduce each to
    statistic means and variances. Returns Qbar (B, Q), s2 (B, Q) (variance of the R samples, ddof 1), n_solves;
    only the per-draw reductions are kept. Draw i uses np.random.default_rng([*seed_inner, i]). cov=True also returns the
    exceeders' variance sk2 (B, L) (exceeder_variance, NaN if fewer than 2 exceeders) as a fourth value.
    ist = dict(prop=shed_proposal dict, alpha=defensive weight of p_thetab, nu_q=proposal tail index at S (default 4), ref=(Q,) constant to centre the statistics at, default 0; nested_main
    passes the theta0 means Q0): inner samples from q_b = alpha p_thetab +
    (1 - alpha) g_shed (inner_is_draw), statistics weighted by w = p_thetab / q_b (unbiased: Qbar = mean(w F), s2 = var(w F, ddof 1),
    so s2 / R is its variance, F centred at ref: Qbar = ref + mean(w (F - ref))); the fourth value is then a dict with T, s2T, k (B, L) (li.weighted_tail_mean, raw exceeder count
    k) and per draw ess_frac, max_w, frac (B, 4) (share of samples from p_thetab, g's prod, common, nominal parts; mix_bus: (B, 1 + n buses), share
    of the base and of each bus's group, N = n0 + sum n_j samples per draw, the solves counted are B N).
    samples: a list to which (draw indices (g,), lmp (g, R, L) $/MWh, up, dn (g, R) $/MWh at the first bus, shed (g, R) MW is appended per group
    and log w (g, R) with ist (None without); no effect on the draws or statistics.
    keep: a list to which (draw indices (g,), lmp first bus (g, R) $/MWh, shed (g, R) MW, log w (g, R); zeros without ist) is appended per group.
    on_group: called after each group of draws with the outputs so far (the same tuple as the return value, over the first hi draws), so a
    caller can save partial results; label: if given, one progress line per group (draws done, solves, OPF / face time, elapsed, ETA)."""
    Bn, Lc = len(th["b_zone"]), np.linalg.cholesky(m["R"])
    shapes = bool({"tail", "skew"} & set(groups)) and m["family"] != "gauss"
    tab0 = None if m["family"] == "gauss" else cn.shape_table(m["nu"], m["g"])
    Qb, S2, SEP, solves, EX = [], [], [], 0, []
    L = len(thr)
    t_start, t_opf, t_face, n_gated = time.perf_counter(), 0.0, 0.0, 0

    def result():
        out = np.concatenate(Qb), np.concatenate(S2), solves
        if ist is not None:
            return out + ({k_: np.concatenate([e[k_] for e in EX]) for k_ in EX[0]},)
        return out + (np.concatenate(SEP),) if cov else out

    for lo in range(0, Bn, group_size):
        xs, ws, comps = [], [], []
        for i in range(lo, min(lo + group_size, Bn)):
            mi = theta_corr(m, th, i)  # per-draw sd, R, bias scale when rho / nug are drawn
            mod = theta_model(mi, th, i)
            tab = tab0 if (tab0 is None or not shapes) else cn.shape_table(mod[2], mod[3])
            rng_i = np.random.default_rng([*seed_inner, i])
            if ist is None:
                Li = Lc if mi is m or tab is not None else np.linalg.cholesky(mi["R"])
                xs.append(draw_errors(rng_i, mi, mod[0], mod[1], tab, Li, R))
            else:
                x_, w_, c_ = inner_is_draw(rng_i, m, mod, tab, Lc, R, ist["prop"], ist["alpha"], ist.get("nu_q", 4.0), mi)
                xs.append(x_), ws.append(w_), comps.append(c_)
        Rn = len(xs[0])  # samples per draw: R, or N = n0 + sum n_j with the shared design (mix_bus)
        strat = comps[0] if ist is not None and ist["prop"].get("kind") == "mix_bus" else None  # fixed counts: same strata for every draw
        lmp, shed, st, lb = solve_chunks(pool, iter(xs), loaded, cols, cols[0])
        F = statistic_matrix(lmp, shed, lb["up"], lb["dn"], thr, excess=True).reshape(len(xs), Rn, -1)
        if samples is not None:
            g_ = len(xs)
            samples.append((np.arange(lo, lo + g_), lmp.reshape(g_, Rn, -1), lb["up"].reshape(g_, Rn), lb["dn"].reshape(g_, Rn), shed.reshape(g_, Rn),
                            np.log(np.array(ws)) if ist is not None else None))
        if keep is not None:
            keep.append((np.arange(lo, lo + len(xs)), lmp[:, 0].reshape(len(xs), Rn), shed.reshape(len(xs), Rn),
                         (np.log(np.array(ws)) if ist is not None else np.zeros((len(xs), Rn)))))
        if ist is not None:
            W = np.array(ws)  # (g, N)
            if strat is None:
                tm = li.weighted_tail_mean(W.T[..., None], np.moveaxis(F[..., :L], 1, 0), thr)  # (R, g, .) in, (g, L) out; lmp = first L columns of F
            else:  # stratified delta-method variance (unbiased under fixed counts), stored as R var(T) so that s2 / R stays var(T_b)
                tm = strat_tail_mean(W, F[..., :L], thr, strat)
                tm = (tm[0], R * tm[1], tm[2])
            exc = F[..., :L] > thr  # (g, N, L)
            with np.errstate(divide="ignore", invalid="ignore"):  # Kish effective count of the exceeders: (sum w 1)^2 / sum w^2 1
                k_eff = np.where(tm[2] > 0, (W[..., None] * exc).sum(1) ** 2 / (W[..., None] ** 2 * exc).sum(1), 0.0)
            p_zero = (W[..., None] * exc).sum(1) == 0  # (g, L): weighted P_b = 0, T_b = nan (counted, not dropped silently)
            nf = 4 if strat is None else int(strat.max()) + 1  # mix_bus: shares of the base and each bus's group (m + 1 strata)
            EX.append(dict(T=tm[0], s2T=tm[1], k=tm[2], k_eff=k_eff, p_zero=p_zero, ess_frac=W.sum(1) ** 2 / (W**2).sum(1) / Rn, max_w=W.max(1),
                           frac=np.stack([np.bincount(c_, minlength=nf)[:nf] / Rn for c_ in comps])))
            ref = ist.get("ref", 0.0)  # E_q[w] = 1, so centring F at a constant keeps Qbar unbiased and removes the weights' spread from near-constant statistics
            F = (F - ref) * W[..., None]
        Qb.append(F.mean(1) + (ist.get("ref", 0.0) if ist is not None else 0.0))
        S2.append(F.var(1, ddof=1) if strat is None else R * strat_mean_var(F, strat))  # s2 / R = variance of Qbar in both cases
        if cov:
            SEP.append(exceeder_variance(F, L))
        solves += len(xs) * Rn
        t_opf, t_face, n_gated = t_opf + float(np.sum(st["t"])), t_face + lb["t_face"] + st["t_warm"], n_gated + int(lb["gated"].sum())
        if on_group is not None:
            on_group(result())
        if label is not None:
            hi, el = lo + len(xs), time.perf_counter() - t_start
            print(f"{label}: draws {hi}/{Bn}, {solves} solves, {el:.0f} s, ETA {el * (Bn - hi) / hi:.0f} s; OPF {t_opf:.0f} s, "
                  f"{n_gated} gated, face LPs + warm starts {t_face:.0f} s (summed over workers)", flush=True)
    return result()


def nested_stats(Qbar, s2, R, delta, names, groups, cross=None):
    """Per statistic: between-draw sd net of inner noise (cn.nested_variance: sigma_I, se), the delta-method B of the same
    groups (quadrature sum of the group B2, from the delta table; nan if the sum is not positive), 5 / 95% quantiles and
    mean of the per-draw statistic. cross (len(names),) = B2_corr - B2_ind of the correlated pairs drawn jointly
    (cross_group_effect.cross_b2; nan where unavailable): adds delta_B_corr = sqrt(B2_ind + cross). Returns a DataFrame, one row
    per statistic."""
    v, se, sig, se_sig = cn.nested_variance(Qbar, s2, R)
    dg = delta[delta.group.isin(groups)].assign(v2=lambda x: x.se_B2**2)
    d = dg.groupby("q", sort=False)[["B2", "v2"]].sum().reindex(names)
    B = np.sqrt(d.B2.where(d.B2 > 0)).to_numpy()
    se_B = np.sqrt(d.v2.to_numpy()) / (2 * B)  # se of sum B2 (groups' se_B2 in quadrature) over 2 B
    q05, q95 = np.quantile(Qbar, [0.05, 0.95], axis=0)
    out = pd.DataFrame(dict(q=names, nested_sd=sig, nested_se=se_sig, nested_v=v, nested_v_se=se, delta_B=B, delta_B_se=se_B,
                            q05=q05, q95=q95, mean=Qbar.mean(0), inner_sd=np.sqrt(s2.mean(0) / R)))
    if cross is not None:
        b2c = d.B2.to_numpy() + cross
        out["delta_B_corr"] = np.sqrt(np.where(b2c > 0, b2c, np.nan))
        out["delta_B_corr_se"] = np.sqrt(d.v2.to_numpy()) / (2 * out["delta_B_corr"].to_numpy())  # cross term's se not included
    return out


def nested_runs(args, pool, m, rc, delta, names, thr, loaded, cols, seed, variants, ist=None):
    """Nested runs of nested_main: for each variant, B draws (zone_theta, seed [seed, 11, v]) with R samples each (draw i
    seed [seed, 12, v, i]); returns {variant: (stats DataFrame, per-draw long DataFrame, solves)}. ist (nested_inner): importance-sampled
    inner draws; the per-draw table then has ess_frac, max_w, frac_p, frac_prod, frac_common, frac_nominal (mix_bus: frac_p, frac_bus{j} per test bus, and n_inner = N samples per
    draw), and (with tail_mean) the T rows' k is the raw exceeder count, sk2 NaN."""
    res = {}
    for var in variants:
        groups, vi = nested_groups(var, delta.group.unique()), VARIANT_IDS.index(var)
        th = zone_theta(np.random.default_rng([seed, 11, vi]), m, rc, groups, args.B)
        if "rho_clip" in th and th["rho_clip"].any():  # tail dz beyond the bound of zbar(t): recorded in summary.md
            ic = np.flatnonzero(th["rho_clip"])
            args.rho_clip = dict(getattr(args, "rho_clip", {}), **{var: [(int(i), float(th["dz"][i]), float(th["nug"][i])) for i in ic]})
            print(f"{var}: rho draws clipped at the zbar bound: {args.rho_clip[var]}", flush=True)
        tm = getattr(args, "tail_mean", False)
        keep = [] if getattr(args, "save_inner", False) else None
        smp = [] if getattr(args, "save_nested_samples", False) else None
        z = m["zone"]
        first = np.array([np.flatnonzero(z == k_)[0] for k_ in range(m["Z"])])
        dmu = (th["b_zone"] - m["b_zone"]) @ (m["bias_scale"] * np.bincount(z, m["sd"], minlength=m["Z"]))

        def per_table(got):  # per-draw long table over the draws in got (all B, or the first nb of a partial run)
            Qb, S2, solves = got[:3]
            nb = len(Qb)

            def frame(qn, Q, S, sep=None):
                k = len(qn)
                d = dict(variant=var, draw=np.repeat(np.arange(nb), k), q=np.tile(qn, nb),
                         Qbar=Q.ravel(), s2=S.ravel(), R=args.R,
                         dbias_total_mw=np.repeat(dmu[:nb], k),
                         dbias_zmean=np.repeat((th["b_zone"][:nb] - m["b_zone"]).mean(1), k),
                         dlog_s_zmean=np.repeat(th["log_s"][:nb].mean(1), k),
                         dinv_nu_zmean=np.repeat((th["inv_nu"][:nb] - 1 / m["nu"][first]).mean(1), k),
                         dg_zmean=np.repeat((th["g"][:nb] - m["g"][first]).mean(1), k),
                         dzbar_rho=np.repeat(th.get("dz", np.zeros(args.B))[:nb], k), t_rho=np.repeat(th.get("t", np.zeros(args.B))[:nb], k),
                         nug=np.repeat(th.get("nug", np.full(args.B, m["nug"]))[:nb], k))
                if tm:
                    d["k"] = np.full(Q.size, np.nan) if sep is None else np.rint(args.R * sep[0]).ravel()
                    d["sk2"] = np.full(Q.size, np.nan) if sep is None else sep[1].ravel()
                if ist is not None:
                    ex = got[3]
                    fr = ex["frac"]
                    fnames = (["frac_p"] + [f"frac_bus{j}" for j in range(fr.shape[1] - 1)] if ist["prop"].get("kind") == "mix_bus"
                              else ["frac_p", "frac_prod", "frac_common", "frac_nominal"])
                    for nm, col in [("ess_frac", ex["ess_frac"]), ("max_w", ex["max_w"])] + list(zip(fnames, fr.T)):
                        d[nm] = np.repeat(col, k)
                    if ist["prop"].get("kind") == "mix_bus":  # samples solved per draw (N = n0 + sum n_j); R stays the nominal R of s2 / R
                        d["n_inner"] = solves // nb
                return pd.DataFrame(d)
            per = frame(names, Qb, S2)
            if tm:  # T rows: Qbar = T_b, s2 = per-sample ratio variance (s2 / R = variance of T_b), k = exceeders per draw, sk2 = their variance (NaN if k < 2)
                L = len(thr)
                if ist is None:
                    T, s2T = tail_mean_draws(Qb[:, -L:], Qb[:, L:2 * L], got[3], args.R, thr)
                    per = pd.concat([per, frame(tail_names(names, L), T, s2T, (Qb[:, L:2 * L], got[3]))], ignore_index=True)
                else:  # ratio estimate and delta-method variance with the weights (li.weighted_tail_mean); k raw exceeder counts
                    ex = got[3]
                    sep = (ex["k"] / args.R, np.full(ex["k"].shape, np.nan))
                    fT = frame(tail_names(names, L), ex["T"], ex["s2T"], sep).assign(k_eff=ex["k_eff"].ravel(), p_zero=ex["p_zero"].ravel())
                    per = pd.concat([per, fT], ignore_index=True)
            return per

        got = nested_inner(pool, m, th, groups, [seed, 12, vi], args.R, thr, loaded, cols,
                           max(2 * getattr(args, "workers", 1), 1), cov=tm and ist is None, ist=ist, keep=keep, samples=smp,
                           label=f"nested {var}", on_group=save_partial(args, [r[1] for r in res.values()], per_table))
        if smp is not None:  # tidy table, one row per nested sample; lmp<j> = j-th test bus ($/MWh), up / dn at the first bus
            Lb, Rn = smp[0][1].shape[2], smp[0][1].shape[1]
            d_ = np.concatenate([k_[0] for k_ in smp])
            cols_ = {f"lmp{j}": np.concatenate([k_[1][..., j] for k_ in smp]).ravel() for j in range(Lb)}  # float64: prices sit on atoms, so a float32 rounding can flip 1{lmp > c}
            args.sample_rows = getattr(args, "sample_rows", []) + [pd.DataFrame(dict(
                variant=pd.Categorical([var] * (len(d_) * Rn)), draw=np.repeat(d_, Rn).astype(np.int16),
                sample=np.tile(np.arange(Rn), len(d_)).astype(np.int32), **cols_,
                lmp_up=np.concatenate([k_[2] for k_ in smp]).ravel().astype(np.float32),
                lmp_dn=np.concatenate([k_[3] for k_ in smp]).ravel().astype(np.float32),
                shed_mw=np.concatenate([k_[4] for k_ in smp]).ravel().astype(np.float32),
                **({"logw": np.concatenate([k_[5] for k_ in smp]).ravel()} if ist is not None else {})))]  # logw = log (p_thetab / q_b)
        if keep is not None:  # long table: one row per inner sample (draw, sample), first bus only
            args.inner_rows = getattr(args, "inner_rows", []) + [pd.DataFrame(dict(
                variant=var, draw=np.repeat(np.concatenate([k_[0] for k_ in keep]), keep[0][1].shape[1]),
                sample=np.tile(np.arange(keep[0][1].shape[1]), args.B),
                lmp=np.concatenate([k_[1] for k_ in keep]).ravel(), shed_mw=np.concatenate([k_[2] for k_ in keep]).ravel(),
                logw=np.concatenate([k_[3] for k_ in keep]).ravel()))]
        Qb, S2, solves = got[:3]
        cross = None
        if rc.get("corr_pairs"):  # linear B of the groups drawn jointly with the draws' correlations (0 solves)
            from experiments import cross_group_effect
            cross = cross_group_effect.cross_b2(m["case"], names, args.corr_r, groups)
        st = nested_stats(Qb, S2, args.R, delta, names, groups, cross)
        per = per_table(got)
        res[var] = (st, per, solves)
        if ist is not None and ist["prop"].get("kind") == "mix_bus":
            args.n_inner = solves // args.B
        print(f"nested {var}: B {args.B} x " + (f"N {solves // args.B} (= n0 + sum n_j, R = {args.R} nominal)" if ist is not None and ist["prop"].get("kind") == "mix_bus"
              else f"R {args.R}") + f" = {solves} solves", flush=True)
    return res


def save_partial(args, done, per_table):
    """on_group callback of nested_inner: if args.partial_path is set, write the per-draw tables of the finished variants
    (done) plus the draws finished so far of the current one to it (same schema as nested.parquet), via a temporary file
    and a rename so that a kill mid-write leaves the previous version. Draw i of a variant depends only on its seeds
    ([seed, 11, v] for theta, [seed, 12, v, i] inside), so the partial rows equal the first rows of a full run."""
    path = getattr(args, "partial_path", None)
    if path is None:
        return None

    def save(got):
        write_atomic(pd.concat(done + [per_table(got)], ignore_index=True), path)
    return save


def tail_names(names, L):
    """T statistic names 'T(λ<bus>><c>)' from the P names (columns L:2L) of `names`."""
    return ["T" + n[1:] for n in names[L:2 * L]]


def tail_text(res, tail0):
    """summary.md lines for the T = E[lambda | lambda > c] rows of nested.parquet (tail_mean runs): per variant and bus,
    T0 from the theta0 run, the between-draw sd net of inner noise (cn.nested_variance over the draws with P_b > 0), 5 / 95%
    quantiles and mean of T_b, and the number of draws with P_b = 0 (dropped, T NaN). $/MWh."""
    L = ["", "## Tail mean T = E[λ | λ > c] (nested)", "",
         "T_b = c + Ebar_b / Pbar_b per draw (Ebar: mean of (λ - c)+, Pbar: mean of 1{λ > c}, c the theta0 0.9-quantile "
         "threshold). With k = R Pbar_b exceeders, T_b - c is the mean of their k excesses, exactly unbiased given k > 0 (no "
         "ratio bias); its inner variance is s_k² / k, s_k² the sample variance of λ among the exceeders (stored s2_b = R s_k² / k, "
         "variance of T_b = s2_b / R). Draws with k = 1 use the pooled s_k² of the draws with k >= 2; draws with k = 0 have "
         "T NaN and are dropped, which conditions the statistics on k > 0. Both counts are in the table. Units $/MWh.", ""]
    for var, (st, per, solves) in res.items():
        L += [f"### variant {var}", "", "| statistic | T0 | nested sd ± se | q05 | q95 | mean | inner sd (sd/√R) | draws with k = 1 | draws with k = 0 |",
              "|---|---|---|---|---|---|---|---|---|"]
        for q, d in per[per.q.str.startswith("T(")].groupby("q", sort=False):
            ok = d.Qbar.notna().to_numpy()
            v, se, sig, se_sig = cn.nested_variance(d.Qbar.to_numpy()[ok, None], d.s2.to_numpy()[ok, None], int(d.R.iloc[0]))
            q05, q95 = np.quantile(d.Qbar[ok], [0.05, 0.95])
            L.append(f"| {q} | {fmt(tail0[q])} | {fmt(sig[0], se_sig[0])} | {fmt(q05)} | {fmt(q95)} | {fmt(d.Qbar[ok].mean())} | "
                     f"{fmt(np.sqrt(d.s2[ok].mean() / d.R.iloc[0]))} | {int((d.k == 1).sum())} | {int((~ok).sum())} of {len(ok)} |")
        L.append("")
    return L


def inner_is_text(res, ist, args):
    """summary.md lines on the importance-sampled inner draws (--inner-is): the proposal, and per variant the mean / min ESS fraction,
    max weight, component shares over the outer draws and, with tail_mean, the min / median over draws of the effective exceeder count."""
    P, a = ist["prop"], ist["alpha"]
    L = ["", "## Inner importance sampling", ""]
    common = (f"Weights w = p_thetab / q_b <= {1 / a:g} with p_thetab the draw's own density (its own R when rho / nug are drawn, "
              f"-log|R| / 2 included); Qbar_b = Q0 + mean(w (F - Q0)), s2_b = var(w (F - Q0)) (unbiased since E_q w = 1; centring at the theta0 means Q0 removes the weights' spread from near-constant statistics such as E[lambda]); "
              "T_b = c + E_b / P_b, E_b = mean(w (lambda - c)+), P_b = mean(w 1{lambda > c}); s2 its delta-method variance per sample, var(w [(lambda - c)+ - (T_b - c) 1{lambda > c}], ddof 1) / P_b^2 "
              "(li.weighted_tail_mean; variance of T_b = s2 / R); k the raw exceeder count, sk2 NaN, no draw dropped. "
              "ESS fraction = (sum w)^2 / (R sum w^2) over the R samples of a draw; effective exceeder count = (sum w 1{lambda > c})^2 / sum w^2 1{lambda > c}.")
    if P.get("kind") == "tail":
        L.append(f"Inner samples (R = {args.R} per outer draw) from q_b = alpha p_thetab + (1 - alpha) g_c, alpha = {a:g}, g_c = 1-D tilt of theta0 in the whitened "
                 f"normal-score space (tail_proposal): {len(P['loc'])} direction(s) u (mean of the whitened scores of the {P['n_exc'].tolist()} theta0 errors (of {args.n or args.B * args.R}, kept in memory from the theta0 run) "
                 f"with LMP > c, union over the test buses; one tilt per bus, equal mixture, if the cosine with the union direction is below 0.8, or one per k-means cluster if --tail-clusters K; cosines {np.round(P['cos'], 3).tolist()}), "
                 f"s = u.w ~ t_{P['nu']:g} with location {np.round(P['loc'], 3).tolist()}, scale {np.round(P['scale'], 3).tolist()} (fitted sd x 1.2), orthogonal part N(0, I); "
                 f"applied to the draw's own p_thetab (own whitening, shapes, bias, scale; no chain through theta0): log g_b / p_thetab = log t - log phi exactly. No extra solves for the proposal. " + common)
    elif P.get("kind") == "mix_bus":
        n0, ns = mix_bus_counts(args.R, a, len(P["props"]), P.get("fracs"))
        per_bus = "; ".join(f"test bus {j}: K {len(p_['names'])}, scan {p_['n_scan']}, pilot {p_['n_pilot']} ({p_['pilot_hits']} hits)"
                            for j, p_ in enumerate(P["props"]))
        L.append(f"Inner samples per outer draw from the shared design (mix_bus_is_draw): n0 = {n0} from p_thetab (round(alpha R), alpha = {a:g}, R = {args.R}) shared by every test bus, "
                 f"and n_j = {ns.tolist()} from bus j's own mixture G_jb = sum_k omega_jk g_jkb (mix_proposal(bus=j), event lambda_j > c_j only, "
                 f"symmetric t_{P['props'][0]['nu']:g} components at scale {P['sc']:g} sd_b(y), {P['scan_iters']} bisection steps; g_jkb as for mix), fixed counts per draw, no draw dropped. "
                 f"Every bus uses all N = {n0 + ns.sum()} samples with the deterministic-mixture weights w = p_thetab / Q_b, Q_b = (n0 p_thetab + sum_j n_j G_jb) / N, so w <= N / n0 = {(n0 + ns.sum()) / n0:g}. "
                 f"Inner noise by the stratified formula (strata: the p_thetab samples and each bus's group): var(mean) = sum_s (n_s / N)^2 s_s^2 / n_s, "
                 f"stored as s2_b = R var(mean) so that s2 / R is the variance of Qbar_b; T_b = c + E_b / P_b with the same weights, its variance the stratified variance of "
                 f"w [(lambda - c)+ - (T_b - c) 1{{lambda > c}}] / P_b (strat_tail_mean). Qbar_b = Q0 + mean(w (F - Q0)). "
                 f"Scan and pilot per bus (theta0, not in the per-draw solves below; total {P['n_scan']} scan + {P['n_pilot']} pilot solves, {P['t_scan'] + P['t_pilot']:.0f} s; "
                 f"the cmax solve of every direction is shared by the buses and counted once in the total, not in the per-bus scan counts): {per_bus}. "
                 f"Shares in the table below: 'p_thetab' = base, then each test bus's group. ESS fraction over the N samples.")
    elif P.get("kind") == "mix":
        top =", ".join(f"{P['names'][j]} {P['omega'][j]:.3f}" for j in np.argsort(-P["omega"])[:8])
        L.append(f"Inner samples (R = {args.R} per outer draw) from q_b = alpha p_thetab + (1 - alpha) sum_k omega_k g_kb, alpha = {a:g} (mix_proposal): g_kb replaces "
                 f"y = u_k.z (z the draw's latent normal scores, N(0, R_b)) by loc_kb + {P['sc']:g} sd_b(y) t_{P['nu']:g} and keeps z given y, so g_kb / p_thetab = t / N(y; 0, u'R_b u) exactly. "
                 f"Candidate directions ({P['n_cand']}): every single bus, the total (prop. sd), each zone (indicator), both signs of each line monitored at the start (prop. -/+ sd_i PTDF). "
                 f"Theta0 scan: bisection along the conditional-mean path z = R u y / (u'R u), y up to {MIX_CMAX:g} sd, for the first y with LMP > c at a test bus, {P['n_scan']} solves ({P['t_scan']:.0f} s); "
                 f"kept: the {MIX_NBUS} single buses with the lowest thresholds and every other direction with a finite threshold, {len(P['names'])} components. "
                 f"Per draw loc_kb = u_k . z_b(x*_k), the draw's normal scores of the theta0 MW scan point. omega from one theta0 pilot of {P['n_pilot']} solves ({P['pilot_hits']} hits, {P['t_pilot']:.0f} s; "
                 f"responsibility-attributed weighted hits, floor {MIX_FLOOR:g} / K), the same for every draw; top omega: {top}. Scan and pilot solves are not in the per-draw solves below. " + common)
    else:
        L.append(f"Inner samples (R = {args.R} per outer draw) from q_b = alpha p_thetab + (1 - alpha) g_shed, alpha = {a:g}, g_shed the theta0 "
                 f"shed proposal of is_main (shed_proposal: set S of {len(P['S'])} buses, q_prod 1/nu = max(1/nu_i, 1/{ist['nu_q']:g}) at S, common-mode q_c at loc {P['loc']:.3g}, scale "
                 f"{P['scale']:.3g}; g_shed = {DELTA_D:g} p + {1 - DELTA_D:g} ((1 - {ALPHA_C:g}) q_prod + {ALPHA_C:g} q_c)). " + common
                 + f" The scan is one-off: {P['n_scan'] + P['n_sys'] + P['n_cond']} solves ({P['t_scan']:.0f} s), not in the per-draw solves below.")
    fcols = ["frac_p"] + ([f"frac_bus{j}" for j in range(len(P["props"]))] if P.get("kind") == "mix_bus" else ["frac_prod", "frac_common", "frac_nominal"])
    fhead = ["share p_thetab"] + ([f"share bus {j} group" for j in range(len(P["props"]))] if P.get("kind") == "mix_bus" else ["share g prod", "share g common", "share g nominal"])
    L += ["", "| variant | ESS frac mean (min) | max w (max over draws) | " + " | ".join(fhead) + " | effective exceeders min / median per bus |",
          "|" + "---|" * (len(fcols) + 4)]
    for var, (st, per, solves) in res.items():
        d = per[per.q == per.q.iloc[0]]
        ke = per[per.q.str.startswith("T(")] if "k_eff" in per else None
        kes = "; ".join(f"{q[2:]}: {g_.k_eff.min():.3g} / {g_.k_eff.median():.3g} (P_b = 0 in {int(g_.p_zero.sum())} draws)" for q, g_ in ke.groupby("q", sort=False)) if ke is not None and len(ke) else "n/a"
        L.append(f"| {var} | {d.ess_frac.mean():.3g} ({d.ess_frac.min():.3g}) | {d.max_w.max():.3g} | " + " | ".join(f"{d[c_].mean():.3g}" for c_ in fcols) + f" | {kes} |")
    return L + [""]


def nested_text(res, args, seed, Q0, se_Q, names):
    """summary.md lines for the nested runs: per variant and statistic the nested sd and 5-95% range beside the linear B
    and Q0 -/+ 1.645 B (the linear 5-95% range)."""
    nn = getattr(args, "n_inner", None)  # mix_bus: N = n0 + sum n_j samples per draw
    ptxt = f"N = {nn} samples (n0 + sum n_j of the shared design; R = {args.R} is nominal; {args.B * nn} solves per variant)" if nn else f"R = {args.R} samples"
    L = ["", "## Nested runs (true theta draws)", "",
         f"B = {args.B} parameter draws x {ptxt}, one OPF solve per sample; theta0 run: Q0 above. Draws: "
         f"zone_theta, bias b_z = theta0 + Delta_b L e (Cov Delta_b^2 C, C measured zone correlation), spread / tail / skew "
         f"per zone with the delta interval's (Delta, r), shapes clipped as case118_nested.clip_shape; rho: zone-mean Fisher z "
         f"change dz ~ N(0, Δz_mean²) mapped to the common logit-beta shift t with zbar(t) - zbar(0) = dz on the draw's own model (at its nug; zbar(t) is bounded, by zbar(beta = 1) above and 0 below, and a dz beyond the bound gets t = ±30, "
         f"beta at 1 or 0, recorded below); nug "
         f"uniform on the equal-fit range with ell and beta interpolated between equal-fit refits (nug_grid.parquet), then beta "
         f"shifted by t; each draw rebuilds the bus sd, correlation and bias scale (Network unchanged). 'all' = bias + spread + "
         f"tail + skew + rho + nug (the groups the family has). Seeds (np.random.default_rng): theta draws [{seed}, 11, v] "
         f"(rho and nug drawn after the other groups, so their draws equal those of a run without rho and nug), "
         f"errors of draw i [{seed}, 12, v, i], v the variant's index in VARIANT_IDS "
         f"{VARIANT_IDS} (run: {args.nested_variants}). "
         + (f"Same-zone errors drawn jointly (--corr-pairs {args.corr_pairs}) with r = "
            f"{ {k_: round(v_, 3) for k_, v_ in args.corr_r.items()} } (cross-tracking corr.parquet, primary, target ii), marginals "
            "unchanged, other pairs independent. Draws changed relative to independent runs: only variants containing at least two paired groups are drawn jointly "
            "(variant all: 1/nu changes; log s only if bias|log_s were correlated, not supported; bias and log s draws are identical, skew unchanged); "
            "single-group variants are unchanged. Correlated pairs are the default for ny "
            "(--corr-pairs none gives independent draws); texas2k defaults to independent. "
            if getattr(args, "corr_r", None) is not None else "Groups drawn independently (--corr-pairs none or the case default). ") + f"Spread at fixed b (s multiplies the deviation). The P thresholds are the theta0 "
         "0.9 quantiles, fixed across draws. Statistics are the same as the delta table.",
         "Nested sd = sqrt(max(Var_b(Qbar_b) - mean(s2_b) / R, 0)) (cn.nested_variance, se by the delta method on its "
         "se); nested 5-95%: quantiles q05, q95 of the per-draw mean Qbar_b over the B draws (they include the inner noise, "
         "sd about the inner sd column). Linear B = sqrt(sum of the groups' signed B²) of the same groups from the table above "
         "(rho and nug enter with no cross terms; nug from the paired-sample slope, row nug, when the run has it); ± se: the "
         "groups' se(B²) in quadrature over 2B (cross terms' se not included)"
         + ("; with the pairs drawn jointly, B = sqrt(B² (independent) + cross terms), the quadratic form g^T D C D g with the "
            "draws' r (cross_group_effect.cross_b2, debiased like B²; λ_up, λ_dn use the E[λ] gradient, as their B equals it; "
            "falls back to B (independent) where the cross term is n/a, e.g. λ_up−λ_dn)" if any("delta_B_corr" in r_[0] for r_ in res.values()) else "")
         + ". Linear 5-95%: Q0 ± 1.645 B (normal). mean - Q0 is the shift of the draw mean from the "
         "theta0 value (se about sd(Qbar_b) / sqrt(B); a nonlinear response shows as q05 / q95 asymmetric about "
         "Q0 or a shifted mean). Units: E[λ] $/MWh, P unitless."
         + (" The nug draws are uniform on [{1[0]:g}, {1[1]:g}], not centred on nug0 = {0:g} (midpoint {2:g}), so mean - Q0 of "
            "variants with nug includes the shift of the mean nug, which the linear B (a sd about Q0) does not."
            .format(*nug_cfg(args.case), sum(nug_cfg(args.case)[1]) / 2) if any("nug" in v_ for v_ in res) or "all" in res else "")
         + "".join(f" Variant {v_}: {len(c_)} of {args.B} rho draws beyond the zbar bound, clipped to beta = 1 or 0 (draw, dz, nug: "
                   + ", ".join(f"({i_}, {dz_:.4f}, {nu_:.3f})" for i_, dz_, nu_ in c_) + "); their realised dz is the bound, not the draw."
                   for v_, c_ in getattr(args, "rho_clip", {}).items()), ""]
    for var, (st, per, solves) in res.items():
        if "delta_B_corr" in st:
            ok = st.delta_B_corr > 0
            Bl, Bse = st.delta_B_corr.where(ok, st.delta_B), st.delta_B_corr_se.where(ok, st.delta_B_se)
        else:
            Bl, Bse = st.delta_B, st.delta_B_se
        L += [f"### variant {var} ({solves} solves)", "",
              "| statistic | Q0 ± se | nested sd ± se | linear B ± se | nested 5-95% | linear 5-95% (Q0 ± 1.645 B) | mean - Q0 | inner sd (sd/√R) |",
              "|---|---|---|---|---|---|---|---|"]
        for j, (r, B, Bs) in enumerate(zip(st.itertuples(), Bl, Bse)):
            lin = f"{fmt(Q0[j] - 1.645 * B)} – {fmt(Q0[j] + 1.645 * B)}" if B > 0 else "n/a"
            L.append(f"| {r.q} | {fmt(Q0[j], se_Q[j])} | {fmt(r.nested_sd, r.nested_se)} | {fmt(B, Bs) if B > 0 else 'nan'} | "
                     f"{fmt(r.q05)} – {fmt(r.q95)} | {lin} | {fmt(r.mean - Q0[j])} | {fmt(r.inner_sd)} |")
        L.append("")
    return L


def band_setup(case, family, c, zone_all):
    """Model and reference changes of a delta-interval run: (m, rc with C and the scalar steps, ks the rho step, dirs the
    rho / nug score directions), as nested_main."""
    m = build_model(case, family, c, zone_all)
    rc = reference_changes(CASES[case]["dataset"], case)
    P = m["Z"] * (m["Z"] - 1) // 2
    ks = beta_step(m, rc["delta"]["rho"] * np.sqrt(rc["r"]["rho"] + (1 - rc["r"]["rho"]) / P))
    ks.update(P=P, dz_pair=rc["delta"]["rho"], r_pair=rc["r"]["rho"], dz_mean=ks["dt"] * ks["slope"])
    rc["C"] = zone_corr(case, m["zones"])
    rc["rho_sd"] = ks["dz_mean"]  # sd of the zone-mean Fisher z change of the nested rho draws
    rc["step"] = {"rho": ks["dt"], "rho_up": ks["t_up"], "rho_dn": ks["t_dn"],
                  "nug": rc["delta"]["nug"], "nug_up": 1.0, "nug_dn": 1.0}
    dirs = {"rho": beta_derivs(m), **nug_dirs(m)}  # rho: d / d(common logit beta shift)
    return m, rc, ks, dirs


def nested_main(args):
    """Delta-method interval run (theta0, n = args.n or B R samples, one solve each) for args.case; writes
    results/<case>_nested[/<tag>]/: summary.md, samples.parquet (sample, lmp_<bus>..., shed_mw), delta.parquet, and with args.nested_variants nested.parquet
    (variant, draw, q, Qbar, s2, R, theta summaries; one row per draw and statistic). samples.parquet and delta.parquet
    are written before the nested stage, and nested_partial.parquet (the nested.parquet rows of the draws done so far)
    after each group of draws; it is removed once nested.parquet is written."""
    case, family = args.case, args.family
    spec = CASES[case]
    if getattr(args, "price_buses", None):  # test buses other than the case default (e.g. the four TX buses for mix_bus)
        spec = dict(spec, buses=tuple(int(b) for b in args.price_buses.split(",")))
    seed = spec["seed"] if args.seed is None else args.seed
    out = ROOT / "results" / f"{case}_nested" / args.tag if args.tag else ROOT / "results" / f"{case}_nested"
    out.mkdir(parents=True, exist_ok=True)
    n = args.n or args.B * args.R
    T = {}
    t0 = time.perf_counter()
    c, net, zone_all = load_network(case)
    m, rc, ks, dirs = band_setup(case, family, c, zone_all)
    cps = getattr(args, "corr_pairs", None)
    if cps is None:  # per-case default (CASES[..]["corr_pairs"], ny: correlated; texas2k: independent)
        cps = spec.get("corr_pairs", "")
    args.corr_pairs = cps = "" if cps == "none" else cps
    if cps:  # 'log_s:inv_nu,bias:inv_nu': same-zone r of results/<iso>_cross_tracking/corr.parquet (cross_group_effect.measured_r)
        from experiments import cross_group_effect
        mr = cross_group_effect.measured_r(spec["dataset"])
        gname = dict(log_s="spread", inv_nu="tail", bias="bias")
        rc["corr_pairs"], args.corr_r = {}, {}
        for pr in cps.split(","):
            a_, b_ = pr.split(":")
            assert pr in ("log_s:inv_nu", "bias:inv_nu"), "--corr-pairs: log_s:inv_nu and bias:inv_nu are supported"
            rc["corr_pairs"][(gname[a_], gname[b_])] = args.corr_r[f"{a_}|{b_}"] = mr[f"{a_}|{b_}"][0]
        print(f"corr pairs r = {args.corr_r}", flush=True)
    T["setup"] = time.perf_counter() - t0
    cols = np.array([int(np.flatnonzero(c.bus_ids == b)[0]) for b in spec["buses"]])

    T["sample"] = 0.0
    workers = getattr(args, "workers", 1)
    solver = getattr(args, "solver", "monitored")
    mon, pilot = start_solver(net, c.pd, m, solver, seed)
    T["pilot"] = pilot["t"]
    t0 = time.perf_counter()
    pool = make_pool(case, workers, pilot["lines"])  # returns once every worker is built: start-up not in solve time
    if pool is None:
        _W.update(net=net, face=DualFace(net), pd=c.pd, mon=mon, init=None)
    block = getattr(args, "block", None) or BLOCK
    assert block % PLAIN_CHUNK == 0, "--block must be a multiple of PLAIN_CHUNK (else chunk boundaries, and so degenerate duals, change)"
    rng, S_blocks = np.random.default_rng(seed), []
    is_tgt = None  # inner IS target: 'shed' (shed_proposal) or 'tail' (t fitted to the theta0 x with lambda > c at any test bus)
    if getattr(args, "inner_is", False):
        is_tgt = getattr(args, "is_target", None) or ("tail" if getattr(args, "tail_mean", False) else "shed")
        assert is_tgt not in ("tail", "mix", "mix_bus") or getattr(args, "tail_mean", False), f"--is-target {is_tgt} needs --tail-mean"
    xkeep = np.empty((n, len(m["sd"])), np.float32) if is_tgt == "tail" and getattr(args, "nested_variants", "") else None  # theta0 errors, MW, kept in memory for the fit

    def blocks():  # rows of one standard_normal((n, k)) stream in order, so draws match an unchunked run; only the
        for lo in range(0, n, block):  # per-group scores (n, P) are kept, not the (n, k) errors and score parts
            t2 = time.perf_counter()
            x, parts = sample(rng, m, min(block, n - lo))
            S_blocks.append(group_scores(m, parts, dirs))
            T["sample"] += time.perf_counter() - t2
            if xkeep is not None:
                xkeep[lo:lo + len(x)] = x
            yield x
    variants = [v for v in (getattr(args, "nested_variants", "") or "").split(",") if v]
    ist = None
    try:
        lmp, shed, st, lb = solve_blocks(pool, blocks(), m["loaded"], cols, cols[0], PLAIN_CHUNK)
        n_p = getattr(args, "nug_pairs", None)
        n_p = n // 20 if n_p is None else n_p
        arms, nugp = None, None
        if n_p:  # paired nug slope: the same normals (seed [seed, 13]) through the nug0 -/+ h models
            t2 = time.perf_counter()
            h_nug, mods = nug_arms(m, rc)
            tab = None if m["family"] == "gauss" else cn.shape_table(m["nu"], m["g"])
            arms = []
            for ma in mods:
                rng_p = np.random.default_rng([seed, 13])
                arm_blocks = (arm_errors(rng_p.standard_normal((min(block, n_p - lo), len(m["sd"]))), ma, tab)
                              for lo in range(0, n_p, block))
                arms.append(solve_blocks(pool, arm_blocks, m["loaded"], cols, cols[0], PLAIN_CHUNK))
            T["nug_pairs"] = time.perf_counter() - t2
            nugp = dict(n=n_p, h=h_nug, nugs=(mods[0]["nug"], mods[1]["nug"]), solves=2 * n_p, t=T["nug_pairs"])
            print(f"nug pairs: 2 x {n_p} solves at nug {mods[0]['nug']:.4g} / {mods[1]['nug']:.4g}, {T['nug_pairs']:.0f} s", flush=True)
        if not variants and pool is not None:  # keep the workers' memory out of the band computation
            pool.terminate()
            pool = None
        S = {g: np.concatenate([b_[g] for b_ in S_blocks]) for g in S_blocks[0]}
        del S_blocks
        sts = solve_times(st, n)
        T["solve"], T["face"], T["solves"] = sts["t_solve"], lb["t_face"], n  # OPF time only; face LPs apart
        T["solve_loop"] = time.perf_counter() - t0
        print(f"{case} {family} ({solver}): {n} samples, {sts['lp']} LP solves, {T['solve']:.0f} s ({sts['ms']:.2f} ms "
              f"per sample, {sts['ms_warm']:.2f} incl. {sts['basis']} warm-start solves); {int(lb['gated'].sum())} gated, {lb['solves']} face LPs, {T['face']:.0f} s", flush=True)

        base = net.solve(c.pd)
        thr = np.quantile(lmp, 0.9, axis=0)  # unrounded: LMPs sit on atoms, a rounded threshold can fall below one
        names = ([f"E[λ{b}]" for b in spec["buses"]] + [f"P(λ{b}>{t:.2f})" for b, t in zip(spec["buses"], thr)]
                 + ["P(shed)"]
                 + [f"E[λ_up {spec['buses'][0]}]", f"E[λ_dn {spec['buses'][0]}]", f"E[λ_up−λ_dn {spec['buses'][0]}]"]
                 + [f"E[(λ{b}−{t:.2f})+]" for b, t in zip(spec["buses"], thr)])  # tail-mean numerators, last
        F = statistic_matrix(lmp, shed, lb["up"], lb["dn"], thr, excess=True)
        Q0, se_Q = F.mean(0), F.std(0, ddof=1) / np.sqrt(n)
        fc = (F - Q0) * n / (n - 1)
        iu = 2 * len(spec["buses"]) + 1  # the three statistics after lmp, P, shed: up, dn, up - dn
        lb_res = {"theta0": dict(lam=Q0[0], lam_se=se_Q[0], **bound_stats(lb, Q0[iu:iu + 3], se_Q[iu:iu + 3], lmp[:, 0]))}
        Lb = len(spec["buses"])
        tail = getattr(args, "tail_mean", False)
        if tail:  # T = c + E / P rows: the ratio's influence as the centred statistic (delta method)
            Q0d, Id = with_tail(F, thr, Lb)
            fcd, names_d, se_Qd = Id * n / (n - 1), names + tail_names(names, Lb), Id.std(0, ddof=1) / np.sqrt(n)
        else:
            Q0d, fcd, names_d, se_Qd = Q0, fc, names, se_Q
        t0 = time.perf_counter()
        bd = bands(S, m, rc, fcd, args.batch)
        T["band"] = time.perf_counter() - t0
        tmax = {g: float(np.max(np.abs(Sg.mean(0) / (Sg.std(0, ddof=1) / np.sqrt(n))))) for g, Sg in S.items()}
        # delta column: rho rows the logit-beta shift; nug rows the nug change (secant scores are per unit secant, step 1)
        dstep = {"rho": ks["dt"], "rho_up": ks["t_up"], "rho_dn": ks["t_dn"], "nug": rc["delta"]["nug"],
                 "nug_up": nug_cfg(m["case"])[1][1] - nug_cfg(m["case"])[0], "nug_dn": nug_cfg(m["case"])[1][0] - nug_cfg(m["case"])[0]}
        if arms is not None:  # row nug: the paired slope; the score estimate kept as nug_score
            Fa = [statistic_matrix(a[0], a[1], a[3]["up"], a[3]["dn"], thr, excess=True) for a in arms]
            bd["nug_score"] = bd["nug"]
            bd["nug"] = crn_band(*Fa, h_nug, rc["delta"]["nug"], *((thr, Lb) if tail else ()))
            dstep["nug_score"] = dstep["nug"]
        # r: what bands uses (0 for the scalar step rows, nan for bias, whose covariance is Delta_b^2 C)
        rows = [dict(q=q, group=g, r=0.0 if g in rc["step"] else rc["r"].get(g, 0.0), delta=dstep.get(g, rc["delta"].get(g)), B=b_["B"][qi],
                     se_B=b_["se_B"][qi], B2=b_["B2"][qi], se_B2=b_["se_B2"][qi], noise=b_["noise"][qi], G=b_["G"][qi],
                     se_G=b_["se_G"][qi], Q0=Q0d[qi], se_Q=se_Qd[qi]) for qi, q in enumerate(names_d) for g, b_ in bd.items()]
        delta = pd.DataFrame(rows)
        delta.to_parquet(out / "delta.parquet", index=False)
        b0 = spec["buses"][0]  # theta0 samples saved now, so a run killed in the nested stage keeps them
        pd.DataFrame({"sample": np.arange(n), **{f"lmp_{b}": lmp[:, j] for j, b in enumerate(spec["buses"])},
                      f"lmp_up_{b0}": lb["up"], f"lmp_dn_{b0}": lb["dn"],
                      "shed_mw": shed}).to_parquet(out / "samples.parquet", index=False)
        nested = {}
        if variants:
            t0 = time.perf_counter()
            if getattr(args, "inner_is", False):
                assert m["family"] != "gauss", "--inner-is needs a copula family (skewt or t)"
                if is_tgt == "tail":  # no extra solves: the fit reuses the theta0 run
                    prop = tail_proposal(xkeep, lmp > thr, m, getattr(args, "nu_q", 4.0), clusters=getattr(args, "tail_clusters", 0), seed=seed + 7)
                    xkeep = None
                    print(f"inner IS: tail tilt t_{prop['nu']:g}, {len(prop['loc'])} direction(s), from {prop['n_exc'].tolist()} of {n} theta0 exceeders, cos {np.round(prop['cos'], 3).tolist()}, alpha {args.is_alpha:g}", flush=True)
                elif is_tgt == "mix":  # scan + pilot at theta0 (solves counted apart from the sampling solves)
                    import lmpsens.monitored as lmon

                    prop = mix_proposal(pool, m, mon.P if mon is not None else lmon.ptdf(net), pilot["lines"] or [], cols, thr, seed, args.is_alpha,
                                        getattr(args, "nu_q", 4.0))
                    T["scan"] = prop["t_scan"] + prop["t_pilot"]
                    print(f"inner IS: mixture, scan {prop['n_scan']} solves ({prop['t_scan']:.0f} s), {len(prop['names'])} of {prop['n_cand']} "
                          f"directions kept, pilot {prop['n_pilot']} solves ({prop['pilot_hits']} hits, {prop['t_pilot']:.0f} s), top omega "
                          + ", ".join(f"{prop['names'][j]} {prop['omega'][j]:.3f}" for j in np.argsort(-prop['omega'])[:5]) + f", alpha {args.is_alpha:g}", flush=True)
                elif is_tgt == "mix_bus":  # one scan + pilot per test bus at theta0 (solves counted apart from the sampling solves)
                    import lmpsens.monitored as lmon

                    fr = getattr(args, "is_bus_frac", None)
                    prop = mix_bus_proposal(pool, m, mon.P if mon is not None else lmon.ptdf(net), pilot["lines"] or [], cols, thr, seed, args.is_alpha,
                                            getattr(args, "nu_q", 4.0), sc=getattr(args, "mix_sc", None) or MIXB_SC,
                                            scan_iters=getattr(args, "mix_scan_iters", None) or MIXB_ITERS,
                                            fracs=None if not fr else [float(f_) for f_ in str(fr).split(",")])
                    T["scan"] = prop["t_scan"] + prop["t_pilot"]
                    n0_, ns_ = mix_bus_counts(args.R, args.is_alpha, len(cols), prop["fracs"])
                    print(f"inner IS: per-bus mixtures, shared base n0 {n0_}, n_j {ns_.tolist()}; scan {prop['n_scan']} solves ({prop['t_scan']:.0f} s), "
                          f"pilot {prop['n_pilot']} solves ({prop['t_pilot']:.0f} s), K per bus {[len(p_['names']) for p_ in prop['props']]}", flush=True)
                else:
                    prop = shed_proposal(net, c.pd, m["loaded"], m, seed)
                    T["scan"] = prop["t_scan"]
                    print(f"inner IS: scan {prop['n_scan'] + prop['n_sys'] + prop['n_cond']} solves, {prop['t_scan']:.0f} s, loc {prop['loc']:.3g} "
                          f"scale {prop['scale']:.3g}, alpha {args.is_alpha:g}", flush=True)
                ist = dict(prop=prop, alpha=args.is_alpha, nu_q=getattr(args, "nu_q", 4.0), ref=Q0)
            args.partial_path = out / "nested_partial.parquet"  # per-draw rows so far, rewritten after each group of draws
            nested = nested_runs(args, pool, m, rc, delta, names, thr, m["loaded"], cols, seed, variants, ist=ist)
            T["nested"] = time.perf_counter() - t0
            T["nested_solves"] = sum(r[2] for r in nested.values())
            pd.concat([r[1] for r in nested.values()], ignore_index=True).to_parquet(out / "nested.parquet", index=False)
            args.partial_path.unlink(missing_ok=True)
            if getattr(args, "save_nested_samples", False):
                pd.concat(args.sample_rows, ignore_index=True).to_parquet(out / "nested_samples.parquet", index=False)
            if getattr(args, "save_inner", False):  # theta0 plain samples are draw -1 with logw 0
                th0 = pd.DataFrame(dict(variant="theta0", draw=-1, sample=np.arange(n), lmp=lmp[:, 0], shed_mw=shed, logw=0.0))
                pd.concat([th0] + args.inner_rows, ignore_index=True).to_parquet(out / "inner.parquet", index=False)
    finally:
        if pool is not None:
            pool.terminate()
    tail0 = None
    if getattr(args, "tail_mean", False):  # T at theta0: c + E / P
        with np.errstate(divide="ignore", invalid="ignore"):
            tail0 = dict(zip(tail_names(names, Lb), np.where(Q0[Lb:2 * Lb] > 0, thr + Q0[-Lb:] / Q0[Lb:2 * Lb], np.nan)))
    info = dict(buses=tuple(spec["buses"]), inner_is=ist, tail0=tail0, n=n, seed=seed, base_lmp=base.lmp[cols], base_shed=base.shed.sum(), med=np.median(lmp, 0),
                ks=ks, tmax=tmax, T=T, ms=sts["ms"], names=names, bounds=lb_res, nested=nested, Q0=Q0, se_Q=se_Q, workers=workers, solver=solver,
                st=sts, pilot=pilot, nug_pairs=nugp)
    write_nested_summary(out, args, m, rc, delta, info)
    return m, rc, delta, info


def write_nested_summary(out, args, m, rc, delta, info):
    """summary.md of nested_main."""
    ks, T = info["ks"], info["T"]
    w = info.get("workers", 1)
    T = {k_: v for k_, v in T.items() if k_ != "solve_loop"}
    L = [f"# LMP sensitivity interval, {m['case']} ({CASES[m['case']]['dataset']} fits, raw ISO forecast errors)", "",
         f"Family {m['family']}; theta0 run: n = {info['n']} samples ({info['ms']:.2f} ms OPF time per sample, {info["st"]['ms_warm']:.2f} ms incl. the {info["st"]['basis']} warm-start Network.solve calls of the dual-face LPs; plus {info['bounds']['theta0']['face_solves']} dual-face LP "
         f"solves for lambda_up / lambda_dn, {info['bounds']['theta0']['n_face_fail']} failed samples), seed {info['seed']} (np.random.default_rng); Hutchinson "
         f"probes seed 0. Quantile method {args.quantile}.",
         solver_text(info.get("solver", "direct"), info["st"], info["pilot"]),
         f"Base model: {len(m['sd'])} loaded buses, {m['Z']} zones; summer x 16-19 cell b and sd fraction per zone; "
         f"fractional-nugget bus correlation {m['cp']['variant']} (ell {m['cp']['ell']:.1f} km, {share_text(m['cp']['share'])}, "
         f"nug {m['nug']:.2f} (a choice), refitted at fixed nug, results/{m['case']}_buscorr_frac{CORR_SUFFIX}/adopted.parquet). "
         f"Errors: actual - raw ISO forecast (MW).",
         f"Forecast (zero error) LMP at test buses: "
         + ", ".join(f"{b} {v:.2f} $/MWh" for b, v in zip(info['buses'], info['base_lmp']))
         + f"; shed {info['base_shed']:.3g} MW.",
         "Sample median LMP: " + ", ".join(f"{b} {v:.2f} $/MWh" for b, v in zip(info['buses'], info['med']))
         + ".", "",
         "Reference changes (results/" + CASES[m['case']]['dataset'] + "_param_table/uncertainty.parquet; bias "
         "from tracking.parquet; C from results/" + m['case'] + "_buscorr_frac/pairs.parquet, observed; nug a "
         "choice):", "",
         "| group | parameter | Delta | r | source |", "|---|---|---|---|---|"]
    par = {"bias": "b_z per zone (zone sd units), spread over buses as θ0, Cov Δ²C (C measured zone corr.)",
           "spread": "log s per zone", "rho": "common shift of logit beta at fixed ell, nug, from Fisher z",
           "nug": "nug along the equal-fit curve (ell, beta, s refitted)", "tail": "1/ν per zone",
           "skew": "g per zone"}
    for g in par:
        if g not in rc["delta"] or g not in set(delta.group):
            continue
        d_ = f"{rc['delta'][g]:.4g}" + (f" per pair; mean {ks['dz_mean']:.4g} (dt = {ks['dt']:.3f} linear, "
                                        f"{ks['t_up']:.3f} / {ks['t_dn']:.3f} exact)" if g == "rho" else "")
        r_ = "scalar" if g in ("rho", "nug") else ("C" if g == "bias" else f"{rc['r'][g]:.3g}")
        L.append(f"| {g} | {par[g]} | {d_} | {r_} | {rc['source'][g]} |")
    if np.ndim(m["cp"]["share"]) == 2:
        L += ["", "Variant higham: t is a common shift of arctanh B_AB of the Higham-projected zone factor B (dB/dt = 1 - B^2; PSD "
              "is not enforced at the shifted B), not of logit beta; nug range from buscorr --higham (higham_range.parquet)."]
    L += ["", f"rho via a common shift t of logit beta (ell, nug fixed): mean zone-pair Fisher z {ks['z0']:.4f} at "
          f"theta0, slope {ks['slope']:.3g} per unit t (analytic). Target: the sd of the mean over P = {ks['P']} "
          f"pairs, Δz_mean = Δz sqrt(r + (1 - r) / P) = {ks['dz_pair']:.4g} × sqrt({ks['r_pair']:.3g} + "
          f"{1 - ks['r_pair']:.3g} / {ks['P']}) = {ks['dz_mean']:.4g}; linear dt = {ks['dt']:.3f}; "
          f"exact shifts for +Δz_mean / -Δz_mean: t = {ks['t_up']:.3f} / "
          f"{ks['t_dn']:.3f} (largest reachable change {ks['zmax_up']:+.4f} as beta -> 1, {ks['zmax_dn']:+.4f} as "
          "beta -> 0); columns rho_up / rho_dn are the interval with these exact (secant) steps in place of the linear "
          "one, on the same scores.",
          (f"nug along the equal-fit curve (zone fit chi2 flat in nug): column nug is the paired-sample secant slope (h is about one uniform sd, so a wide secant, not a tangent), "
           f"(Qbar(nug0 + h) - Qbar(nug0 - h)) / (2h) times the step {rc['delta']['nug']:.4g}, on {info['nug_pairs']['n']} common normals "
           f"(seed [{info['seed']}, 13]) through the models at nug {info['nug_pairs']['nugs'][0]:.4g} / {info['nug_pairs']['nugs'][1]:.4g} "
           f"(h = {info['nug_pairs']['h']:.4g}, ell and beta interpolated in nug_grid.parquet); {info['nug_pairs']['solves']} extra OPF solves "
           f"({info['nug_pairs']['t']:.0f} s wall clock), se from the paired differences, B² = slope² - se² (debiased). Column nug_score is the "
           "score (likelihood-ratio) estimate on the theta0 samples, kept for comparison; it has no common random numbers and is noise "
           "dominated in this many dimensions. " if info.get("nug_pairs") else "")
          + f"The nug score estimate (column nug_score with paired samples, else nug) is the tangent score (central "
          f"difference of the {nug_cfg(m['case'])[0] - NUG_H:g} / {nug_cfg(m['case'])[0] + NUG_H:g} refits) with step {rc['delta']['nug']:.4g}, the sd (hi - lo) / sqrt(12) of nug uniform on [{nug_cfg(m['case'])[1][0]:g}, {nug_cfg(m['case'])[1][1]:g}]; columns "
          f"nug_up / nug_dn are the directional scores along the secants to the nug = {nug_cfg(m['case'])[1][1]:g} / "
          f"{nug_cfg(m['case'])[1][0]:g} refits in (log sd, mean, R) coordinates, step 1 (delta column: the nug change).",
          "E[score] check, max |t| over parameters: " + ", ".join(f"{g} {v:.2f}" for g, v in info["tmax"].items()), "",
          "| statistic | Q0 ± se | " + " | ".join(f"B {g} ± se" for g in delta.group.unique()) + " |",
          "|---|---|" + "---|" * delta.group.nunique()]
    for q in info["names"]:
        d = delta[delta.q == q]
        L.append(f"| {q} | {fmt(d.Q0.iloc[0], d.se_Q.iloc[0])} | "
                 + " | ".join(fmt_band(r) for r in d.itertuples()) + " |")
    L += ["", "Units: E[λ], E[λ_up], E[λ_dn] in $/MWh (λ_up / λ_dn: upper / lower LMP, see below), P unitless; B is the delta-method sd of the statistic under the parameter "
          "changes (fixed scale for spread: s multiplies the deviation at fixed b). P thresholds: 0.9 sample quantile.",
          "", "Timing (s): " + ", ".join(f"{k_} {v:.1f}" for k_, v in T.items() if isinstance(v, float)),
         f"Workers: {w}. 'solve' is the OPF time of each chunk of {PLAIN_CHUNK} samples (timed as a batch, face LPs "
         "apart), summed over chunks" + (" (CPU-summed over workers, not wall-clock)" if w > 1 else "")
         + f"; 'pilot' the monitored-set seeding; wall-clock solve loop {info['T']['solve_loop']:.1f} s (incl. "
         "worker start-up, face LPs and block sampling). " + ("Each worker chunk starts from a cold basis." if w > 1 else
            f"The serial path resets to a cold basis every {PLAIN_CHUNK} samples.")]
    L += ["", "Reproducibility: with more than one worker the monitored line set (and so which of several tied Gurobi duals is returned at "
          "degenerate, shedding samples) depends on which chunks a worker gets, so E[λ Gurobi], thr and P(λ>thr) are not exactly reproducible "
          "(the vertex can differ, e.g. 9143 vs 5000 $/MWh, both inside [λ_dn, λ_up]). The statistics built from λ_up and λ_dn (E[λ_up], E[λ_dn], "
          "their difference; table below) are reproducible to solver tolerance."]
    L += bound_table(info["bounds"], info["buses"][0])
    if info.get("nested"):
        L += nested_text(info["nested"], args, info["seed"], info["Q0"], info["se_Q"], info["names"])
        if info.get("inner_is"):
            L += inner_is_text(info["nested"], info["inner_is"], args)
        if getattr(args, "tail_mean", False):
            L += tail_text(info["nested"], info["tail0"])
    (out / "summary.md").write_text("\n".join(L) + "\n")


def bound_stats(bd, est, se, lam):
    """Summary entries for solve_samples' up/dn dict bd: est, se (3,) of E[lambda_up], E[lambda_dn], E[up - dn];
    lam (n,) the Gurobi LMP, for the violation max(dn - lam, lam - up, 0)."""
    return dict(up=est[0], up_se=se[0], dn=est[1], dn_se=se[1], gap=est[2], gap_se=se[2],
                gap_max=float((bd["up"] - bd["dn"]).max(initial=0.0)), frac_face=bd["gated"].mean(),
                n_face=int(bd["gated"].sum()), face_solves=bd["solves"], n_face_fail=int((~bd["ok"]).sum()),
                n_dstar_fail=int(bd["dfail"].sum()),
                viol=float(np.nanmax(np.r_[0.0, bd["dn"] - lam, lam - bd["up"]])))


def bound_table(res, bus):
    """Markdown lines: the upper / lower LMP at the target bus for each run in res (entries from bound_stats)."""
    L = ["", f"Upper and lower LMP at bus {bus} ($/MWh). Where shed > {SHED_TOL:g} MW (the gate; spill alone does not gate) the dual can be non-unique: "
         "lambda_up = max and lambda_dn = min of the bus LMP over the optimal dual face (dual LP of the same DC-OPF, "
         "shed bounds at the sample load, dual objective >= D* - 1e-9 max(1, |C*|), D* the dual LP optimum; lmpsens.dcopf.DualFace, a separate "
         "model), i.e. the right / left derivative of the cost in the bus withdrawal (+1 MW battery charging, not "
         "sheddable; -1 MW discharging). Elsewhere both are the Gurobi LMP (without shedding the gap is only chord-slope tolerance). Face LP solves (up to 3 per such sample: D*, max, min) are "
         "extra to the sampling solves. Failed samples (any face LP not optimal, or |D* - C*| > 1e-6 max(1, |C*|)) "
         "use the Gurobi LMP for both up and dn; |D* - C*| failures are also counted on their own. Violation: max over samples of max(dn - λ, λ - up, 0), λ the Gurobi LMP.", "",
         "| run | E[λ_up] ± se | E[λ_dn] ± se | E[λ Gurobi] ± se | E[λ_up − λ_dn] ± se | max(λ_up − λ_dn) | "
         "frac. needing face LPs | samples | face LP solves | failed | of which D* ≠ C* | max violation |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for k_, r in res.items():
        L.append(f"| {k_} | {fmt(r['up'], r['up_se'])} | {fmt(r['dn'], r['dn_se'])} | {fmt(r['lam'], r['lam_se'])} | "
                 f"{fmt(r['gap'], r['gap_se'])} | {r['gap_max']:.4g} | {r['frac_face']:.3g} | {r['n_face']} | "
                 f"{r['face_solves']} | {r['n_face_fail']} | {r['n_dstar_fail']} | {r['viol']:.3g} |")
    return L


def shed_proposal(net, pd0, loaded, m, seed):
    """Forecast-based scan and common-mode placement of the shed proposal at theta0 (model m, scan seeds from `seed`): single-bus
    scan (set S, the S_MAX lowest thresholds), common shift, conditional common-mode scan (seed + 5) and probit fit, giving the
    q_c location and scale for sample_common_mix. Returns dict th, c_sys, n_scan, n_sys, va0, hit_c, pi_c, n_cond, pa, pb, p_ok,
    loc, sd_c, scale, t_scan, t_cond (s), fin, S."""
    import scipy.stats

    t0 = time.perf_counter()
    th, n_scan = scan_thresholds(net, pd0, loaded, m["sd"])
    c_sys, n_sys = scan_common(net, pd0, loaded, m["sd"])
    va0 = common_direction(m["sd"], m["R"])
    t1 = time.perf_counter()
    hit_c, n_cond = common_scan(net, pd0, loaded, m, va0, np.random.default_rng(seed + 5))
    pi_c = hit_c.mean(1)
    pa, pb, p_ok = probit_fit(np.repeat(COND_GRID, COND_M), hit_c.ravel())
    if np.isfinite(pa) and not p_ok:
        print("WARNING: probit fit did not converge", flush=True)
    loc, sd_c = (common_proposal(FINE_GRID, scipy.stats.norm.cdf(pa + pb * FINE_GRID), floor=0.05) if np.isfinite(pa)
                 else (np.nan, np.nan))
    scale = SCALE_C * sd_c
    t_cond = time.perf_counter() - t1
    t_scan = time.perf_counter() - t0
    fin = np.flatnonzero(np.isfinite(th))
    S = fin[np.argsort(th[fin])][:S_MAX]
    return dict(th=th, c_sys=c_sys, n_scan=n_scan, n_sys=n_sys, va0=va0, hit_c=hit_c, pi_c=pi_c, n_cond=n_cond, pa=pa, pb=pb,
                p_ok=p_ok, loc=loc, sd_c=sd_c, scale=scale, t_scan=t_scan, t_cond=t_cond, fin=fin, S=S)


def zone_family_run(pool, rng, n, m, S, nu_q, D, v, loaded, col, block, bus, low_s, zopt):
    """One family of is_main --proposal zone: zone_is from seed_weights(D, zopt['seed_weights']), then the estimates.
    v (k,): common direction (score s). Returns the res entry (est, se, lam, stage-2 est2 / se2, pilot hits, low-s share
    low / low_se of P(shed) with s < low_s (delta method), weight and bound diagnostics, hits_c = shed hits drawn from the
    common component, 0 if it is absent), the samples DataFrame (without run) and the weights dict for zone_summary."""
    Z_ = zone_is(pool, rng, n, m, S, nu_q, D, seed_weights(D, zopt["seed_weights"]), v, loaded, col, block,
                 zopt["pilot_frac"], zopt["floor"])
    lmp, shed, bd, lw, comp, n1 = (Z_[k_] for k_ in ("lmp", "shed", "bd", "lw", "comp", "n1"))
    f = shed > SHED_TOL
    e_, s_ = ip.is_est(np.exp(lw), np.c_[f, lmp[:, 0], bd["up"], bd["dn"], bd["up"] - bd["dn"]])
    e2, s2 = ip.is_est(np.exp(Z_["lw2"]), f[n1:, None])
    h = np.exp(lw) * f
    lo_ = Z_["s"] < low_s
    share = (h * lo_).sum() / h.sum() if h.sum() > 0 else np.nan
    share_se = (h * (lo_ - share)).std(ddof=1) / np.sqrt(n) / e_[0] if h.sum() > 0 else np.nan
    names = ["prod"] + list(D["names"])
    K = len(names)
    hc = np.bincount(comp[f], minlength=K + 1)  # comp: 0 prod, 1 + j direction j, K nominal
    i_c = names.index("common") if "common" in names else None
    r = dict(est=e_[0], se=s_[0], lam=e_[1], lam_se=s_[1], solves=n, t_sample=Z_["t_sample"], **solve_times(Z_["st"], n),
             t_face=bd["t_face"], t_wall=Z_["t_wall"], hits_c=int(hc[i_c]) if i_c is not None else 0, **ip.weight_diag(lw, f),
             **bound_stats(bd, e_[2:], s_[2:], lmp[:, 0]), est2=e2[0], se2=s2[0], n1=n1, pilot_hits=int(f[:n1].sum()),
             low=share, low_se=share_se)
    z = dict(names=names, loc=np.r_[np.nan, D["loc"]], scale=np.r_[np.nan, D["scale"]], mass=np.r_[np.nan, D["mass"]],
             omega1=Z_["omega1"], omega2=Z_["omega2"], omega_bar=Z_["omega_bar"], hits=hc[:K], hits_nom=int(hc[K]))
    df = pd.DataFrame(dict(sample=np.arange(n), stage=Z_["stage"], comp=comp, s=Z_["s"], log_w=lw, shed_mw=shed,
                           **{f"lmp_{bus}": lmp[:, 0], f"lmp_up_{bus}": bd["up"], f"lmp_dn_{bus}": bd["dn"]},
                           **{f"logq_{nm}": Z_["L"][:, j] for j, nm in enumerate(names)}))
    return r, df, z


PILOT_HITS_MIN = 20  # fewer shed hits in the pilot: the weight update is noisy, flagged in the summary


def zone_summary(zs, zw, res, low_s, n_prod_scan, n_zone, t_zone, n, seed, seed_weights, pilot_frac, floor):
    """summary.md lines of is_main --proposal zone: zone scans, the mixture and its weights, and per family the combined
    and stage-2 estimates (warning if the pilot has < PILOT_HITS_MIN hits or they differ by > 2 se), the low-s share and
    the total solve count."""
    L = ["", f"## Zone mixture (seeds: IS t {seed + 7}, IS skewt {seed + 8}; zone scans default_rng([{seed + 6}, j]))", "",
         f"Proposal q = {DELTA_D:g} p + {1 - DELTA_D:g} sum_j omega_j q_j, j over prod (as above), the common direction, and one "
         f"zone-total direction per zone v_j = sd 1_zone / sqrt(.. R ..): s_j = z v_j replaced by loc_j + scale_j t_{NU_C:g}, "
         f"z - E[z | s_j] kept. Zone loc / scale: forecast-based scan along v_j (s on {ZONE_GRID[0]:g}..{ZONE_GRID[-1]:g} step "
         f"{ZONE_GRID[1] - ZONE_GRID[0]:g}, {ZONE_M} z_perp draws), probit fit, mode and {SCALE_C:g} sd of phi(s) Phi(a + b s); "
         f"zones with no hit dropped. Zone scans: {n_zone} solves, {t_zone:.0f} s.",
         f"Weights: seed '{seed_weights}'; pilot of {pilot_frac:g} n draws; "
         f"omega2 proportional to the pilot's weighted shed mass attributed by responsibility, floor "
         f"{floor:g}. Estimator: all n samples weighted by the balance heuristic, "
         "P = (1/n) sum f p / q(omega_bar), omega_bar = (n1 omega1 + n2 omega2) / n; stage-2 only: (1/n2) sum f p / q(omega2). "
         "se: the iid formula over all n terms. It is valid conditional on the pilot weights (omega2 fixed) and conservative "
         "for the deterministic mixture (stratified by stage, whose variance is at most the iid one). omega2 is adaptive "
         "(it depends on the pilot draws); the stage-2 estimate, unbiased given omega2, checks the resulting bias.",
         "", "| zone | scan hits | loc | scale | probit a, b |", "|---|---|---|---|---|"]
    L += [f"| {r.zone} | {r.hits} | {r.loc:.3g} | {r.scale:.3g} | {r.pa:.3g}, {r.pb:.3g} |" for r in zs.itertuples()]
    for fam, z in zw.items():
        r = res[f"IS {fam}"]
        warn = ([f"WARNING: the pilot has only {r['pilot_hits']} shed hits (< {PILOT_HITS_MIN}); omega2 is noisy."]
                if r["pilot_hits"] < PILOT_HITS_MIN else [])
        warn += ([f"WARNING: combined and stage-2 estimates differ by {abs(r['est'] - r['est2']) / r['se']:.2g} se (> 2): "
                  "possible adaptive bias."] if abs(r["est"] - r["est2"]) > 2 * r["se"] else [])
        L += ["", *warn, f"IS {fam}: P(shed) {fmt(r['est'], r['se'])} (stage 2 only: {fmt(r['est2'], r['se2'])}); pilot shed hits "
              f"{r['pilot_hits']} of {r['n1']}; share of P(shed) with "
              f"common score s < {low_s:g}: {fmt(r['low'], r['low_se'])}; shed samples from nominal p: {z['hits_nom']}. "
              f"Total solves {n + n_prod_scan + n_zone} = {n} sampling ({r['n1']} pilot) + {n_prod_scan} prod scans "
              f"+ {n_zone} zone scans.", "", "| component | loc | scale | omega1 | omega2 | omega_bar | shed hits |",
              "|---|---|---|---|---|---|---|"]
        L += [f"| {nm} | {lo:.3g} | {sc:.3g} | {o1:.3f} | {o2:.3f} | {ob:.3f} | {h} |" for nm, lo, sc, o1, o2, ob, h in
              zip(z["names"], z["loc"], z["scale"], z["omega1"], z["omega2"], z["omega_bar"], z["hits"])]
    return L


def is_main(args):
    """Shedding IS for args.case: forecast-based scan for the set S and the thresholds, then theta0 IS (args.families,
    default t and skewt, n each) against plain skewt MC (args.n_plain, in batches of PLAIN_BATCH; 0 skips it). The common
    component is placed by a conditional scan (common_scan: P(shed | s) on a grid from z_perp draws of the forecast
    error model only, no IS or plain samples).
    args.proposal "zone" (default): zone_family_run, the pilot-weighted mixture of prod, common and per-zone directions
    (zone_scans, seeds SEED + 6 / + 7 / + 8). Writes results/<case>_is_zone[/<tag>]/: summary.md (with the zone_summary
    section), scan.parquet (bus, threshold_sd), zone_scan.parquet, samples.parquet (run, sample, stage, comp, s, log_w,
    shed_mw, lmp_<bus>, lmp_up_<bus>, lmp_dn_<bus> $/MWh at the first case bus, logq_<component>).
    While running: samples_partial.parquet and estimates_partial.csv after each finished IS family, plain_partial.parquet
    (plain rows so far) about 20 times in the plain stage; removed once samples.parquet is written.
    args.proposal "prod": the production prod + common-mode mixture (sample_common_mix, seeds SEED + 1 / + 2), written to
    results/<case>_is_prod[/<tag>]/ with the same files minus the zone ones. After regenerating
    results/<case>_is_prod/summary.md, rerun `uv run python experiments/is_ratio.py --case <case>`: it appends the IS
    variance-ratio section, which is_main does not write (is_ratio.py reads the _is_prod directory only)."""
    case = args.case
    if args.n < 2 or args.n_plain == 1 or args.n_plain < 0:  # standard errors (ddof = 1), weights and bound maxima need samples
        raise ValueError(f"is_main needs n >= 2 and n_plain >= 2 (or 0: no plain run), got {args.n}, {args.n_plain}")
    spec = CASES[case]
    seed = spec["seed"]
    proposal = getattr(args, "proposal", "zone")
    zopt = dict(seed_weights=getattr(args, "seed_weights", "equal"), pilot_frac=getattr(args, "pilot_frac", PILOT_FRAC),
                floor=getattr(args, "floor", W_FLOOR))
    families = tuple(getattr(args, "families", None) or ("t", "skewt"))
    base = f"{case}_is_zone" if proposal == "zone" else f"{case}_is_prod"
    out = (Path(args.out) if getattr(args, "out", None) else
           ROOT / "results" / base / args.tag if args.tag else ROOT / "results" / base)
    out.mkdir(parents=True, exist_ok=True)
    c, net, zone_all = load_network(case)
    models = {f: build_model(case, f, c, zone_all) for f in ("t", "skewt")}
    m0 = models["skewt"]
    loaded = m0["loaded"]
    bus = spec["buses"][0]
    col = np.array([int(np.flatnonzero(c.bus_ids == bus)[0])])
    workers = getattr(args, "workers", 1)
    P = shed_proposal(net, c.pd, loaded, m0, seed)
    th, c_sys, n_scan, n_sys, va0, hit_c, pi_c, n_cond = (P[k_] for k_ in ("th", "c_sys", "n_scan", "n_sys", "va0", "hit_c", "pi_c", "n_cond"))
    pa, pb, p_ok, loc, sd_c, scale, t_scan, t_cond, fin, S = (P[k_] for k_ in ("pa", "pb", "p_ok", "loc", "sd_c", "scale", "t_scan", "t_cond", "fin", "S"))
    pd.DataFrame(dict(bus=m0["bus_ids"], threshold_sd=th)).to_parquet(out / "scan.parquet", index=False)
    print(f"scan: {n_scan + n_sys} solves, {t_scan:.0f} s; {len(fin)} buses shed below {SCAN_MAX:g} sd; "
          f"common shift {c_sys:.3g} sd; conditional scan {n_cond} solves, loc {loc:.3g} scale {scale:.3g}", flush=True)
    zs, n_zone, t_zone = None, 0, 0.0
    if proposal == "zone":
        t0 = time.perf_counter()
        zs = zone_scans(net, c.pd, loaded, m0, seed)
        t_zone, n_zone = time.perf_counter() - t0, int(zs["solves"].sum())
        zs.to_parquet(out / "zone_scan.parquet", index=False)
        print(f"zone scans: {n_zone} solves, {t_zone:.0f} s; " + ", ".join(
            f"{r.zone} {r.loc:.2f}" for r in zs.itertuples()), flush=True)
    res, samp, cm = {}, [], {}
    solver = getattr(args, "solver", "monitored")
    mon, pilot = start_solver(net, c.pd, m0, solver, seed)  # pilot from the nominal (skewt) model
    pool = make_pool(case, workers, pilot["lines"])  # after the scan, so worker start-up doesn't count in the scan time
    if pool is None:
        _W.update(net=net, face=DualFace(net), pd=c.pd, mon=mon, init=None)
    try:
        alpha = ALPHA_C if np.isfinite(loc) else 0.0
        block = getattr(args, "block", None) or BLOCK
        assert block % IS_CHUNK == 0 and block % PLAIN_CHUNK == 0, "--block must be a multiple of IS_CHUNK and PLAIN_CHUNK"
        zw = {}
        for fam in families:
            fi = ("t", "skewt").index(fam)
            m = models[fam]
            rng = np.random.default_rng(seed + (7 if proposal == "zone" else 1) + fi)
            t0 = time.perf_counter()
            va = common_direction(m["sd"], m["R"])
            cm[fam] = dict(s_thr=common_threshold(m, c_sys, va[0]), alpha=alpha)
            if proposal == "zone":
                res[f"IS {fam}"], df, zw[fam] = zone_family_run(pool, rng, args.n, m, S, args.nu_q, mix_directions(m, P, zs), va[0],
                                                                loaded, col, block, bus, spec["low_s"], zopt)
                res[f"IS {fam}"]["seed"] = seed + 7 + fi
                samp.append(df.assign(run=f"IS {fam}"))
                save_is_partial(out, samp, res)
                print(f"IS {fam}: {args.n} solves, P(shed) {res[f'IS {fam}']['est']:.4g} +- {res[f'IS {fam}']['se']:.2g}, "
                      f"ESS frac {res[f'IS {fam}']['ess_frac']:.3f}, omega2 " + " ".join(f"{o:.3f}" for o in zw[fam]["omega2"]), flush=True)
                continue
            lw_b, comp_b, s_b = [], [], []
            ts = 0.0

            def is_blocks():  # one block at a time; only log w, comp, s are kept besides the solves' outputs
                nonlocal ts
                gen = sample_common_mix_blocks(rng, args.n, m, S, args.nu_q, loc, scale, alpha, va, block=block)
                while True:
                    t2 = time.perf_counter()
                    try:
                        x, lw_, zp_, comp_ = next(gen)
                    except StopIteration:
                        return
                    lw_b.append(lw_), comp_b.append(comp_), s_b.append(zp_ @ va[0])
                    ts += time.perf_counter() - t2
                    yield x
            t0 = time.perf_counter()
            lmp, shed, st, bd = solve_blocks(pool, is_blocks(), loaded, col, col[0], IS_CHUNK, on_block=block_progress(f"IS {fam}", args.n))
            t_wall = time.perf_counter() - t0
            lw, comp, s_is = np.concatenate(lw_b), np.concatenate(comp_b), np.concatenate(s_b)
            f = shed > SHED_TOL
            e_, s_ = ip.is_est(np.exp(lw), np.c_[f, lmp[:, 0], bd["up"], bd["dn"], bd["up"] - bd["dn"]])
            res[f"IS {fam}"] = dict(est=e_[0], se=s_[0], lam=e_[1], lam_se=s_[1], solves=args.n, seed=seed + 1 + fi, t_sample=ts,
                                    **solve_times(st, args.n), t_face=bd["t_face"], t_wall=t_wall, hits_c=int(f[comp == 1].sum()), **ip.weight_diag(lw, f),
                                    **bound_stats(bd, e_[2:], s_[2:], lmp[:, 0]))
            samp.append(pd.DataFrame(dict(run=f"IS {fam}", sample=np.arange(args.n), comp=comp, s=s_is, log_w=lw,
                                          shed_mw=shed, **{f"lmp_{bus}": lmp[:, 0], f"lmp_up_{bus}": bd["up"],
                                                           f"lmp_dn_{bus}": bd["dn"]})))
            print(f"IS {fam}: {args.n} solves, ESS frac {res[f'IS {fam}']['ess_frac']:.3f}", flush=True)
            save_is_partial(out, samp, res)
        # batched: rows of one standard_normal((n, k)) stream in order, so draws match an unbatched run
        rng = np.random.default_rng(seed + 4)
        if args.n_plain > 0:
            tab0 = cn.shape_table(m0["nu"], m0["g"])
            s_p, t_samp = [], []

            def plain_blocks():  # one PLAIN_BATCH (or block) at a time; solve_blocks queues only that block's chunks
                for lo in range(0, args.n_plain, min(PLAIN_BATCH, block)):
                    t2 = time.perf_counter()
                    xb = cn.copula_sample(rng.standard_normal((min(PLAIN_BATCH, block, args.n_plain - lo), len(m0["sd"]))), m0["b"],
                                          1.0, m0["sd"], m0["R"], tab0)[0]
                    s_p.append(x_to_s(m0, xb, va0[0]))
                    t_samp.append(time.perf_counter() - t2)
                    yield xb

            t0 = time.perf_counter()
            def save_plain(outs):  # plain rows so far, same columns as the 'plain skewt' rows of samples.parquet
                lm, sh, _, b_ = cat_solves(outs)
                write_atomic(pd.DataFrame(dict(run="plain skewt", sample=np.arange(len(sh)), comp=-1, s=np.concatenate(s_p)[:len(sh)],
                                               log_w=0.0, shed_mw=sh, **{f"lmp_{bus}": lm[:, 0], f"lmp_up_{bus}": b_["up"],
                                                                         f"lmp_dn_{bus}": b_["dn"]})), out / "plain_partial.parquet")

            lmp, shed, st, bd = solve_blocks(pool, plain_blocks(), loaded, col, col[0], PLAIN_CHUNK,
                                             on_block=block_progress("plain skewt", args.n_plain, save=save_plain))
            t_wall, lam = time.perf_counter() - t0, lmp[:, 0]
            B = np.c_[bd["up"], bd["dn"], bd["up"] - bd["dn"]]
            f = shed > SHED_TOL
            p = f.mean()
            res["plain skewt"] = dict(est=p, se=np.sqrt(p * (1 - p) / args.n_plain), lam=lam.mean(),
                                      lam_se=lam.std(ddof=1) / np.sqrt(args.n_plain), solves=args.n_plain, seed=seed + 4,
                                      t_sample=sum(t_samp), **solve_times(st, args.n_plain), t_face=bd["t_face"], t_wall=t_wall, hits=int(f.sum()),
                                      **bound_stats(bd, B.mean(0), B.std(0, ddof=1) / np.sqrt(args.n_plain), lam))
            samp.append(pd.DataFrame(dict(run="plain skewt", sample=np.arange(args.n_plain), comp=-1, s=np.concatenate(s_p),
                                          log_w=0.0, shed_mw=shed, **{f"lmp_{bus}": lam, f"lmp_up_{bus}": bd["up"],
                                                                      f"lmp_dn_{bus}": bd["dn"]})))
    finally:
        if pool is not None:
            pool.terminate()
    pd.concat(samp, ignore_index=True).to_parquet(out / "samples.parquet", index=False)
    for f_ in ("samples_partial.parquet", "estimates_partial.csv", "plain_partial.parquet"):
        (out / f_).unlink(missing_ok=True)
    L = [f"# Shedding importance sampling, {case} ({spec['dataset']} fits, raw ISO forecast errors)", "",
         f"Scan (forecast-based; forecast error model draws only, no IS or plain samples): single-bus x_j = c sd_j from the forecast, bisection to "
         f"{SCAN_MAX:g}/2^{SCAN_ITERS} sd: {n_scan} solves; {len(fin)} of {len(th)} loaded buses shed below "
         f"{SCAN_MAX:g} sd. Common shift x = c sd at all buses: shedding from c = {c_sys:.3g} sd ({n_sys} solves). "
         f"Conditional common-mode scan (seed {seed + 5}): s on {COND_GRID[0]:g}..{COND_GRID[-1]:g} step "
         f"{COND_GRID[1] - COND_GRID[0]:g}, {COND_M} z_perp draws from p (skewt) shared across s, {n_cond} solves; "
         f"P(shed | s) = " + ", ".join(f"{g:g}: {p_:.2f}" for g, p_ in zip(COND_GRID, pi_c)) + ". "
         f"Probit ML fit to the {n_cond} outcomes: P(shed | s) = Phi({pa:.3g} + {pb:.3g} s)"
         + ("" if p_ok or not np.isfinite(pa) else " (WARNING: the probit fit did not converge)") + ". Ideal s-marginal "
         f"phi(s) Phi(a + b s) on {FINE_GRID[0]:g}..{FINE_GRID[-1]:g} step 0.01: mode {loc:.3g}, sd {sd_c:.3g} "
         f"(floor 0.05). Scan time {t_scan:.0f} s "
         f"(conditional {t_cond:.0f} s). Scan solves total {n_scan + n_sys + n_cond}.",
         f"IS set S (lowest thresholds, at most {S_MAX}): " + (", ".join(f"{b} ({t:.2f} sd)" for b, t in
                                                                zip(m0['bus_ids'][S], th[S])) or "empty (plain MC)"),
         f"Proposal: mixture {DELTA_D:g} p + {1 - DELTA_D:g} ((1 - alpha) q_prod + alpha q_c) (defensive nominal p: "
         f"w <= {1 / DELTA_D:g}). q_prod: 1/nu = max(1/nu_i, 1/{args.nu_q:g}) at S. "
         f"q_c (common mode): the score s = z v along v = sd / sqrt(sd^T R sd) (standardised linearised total error) "
         f"replaced by loc + scale t_{NU_C:g} with loc {loc:.3g} = mode, scale {scale:.3g} = {SCALE_C:g} sd "
         f"(both families), z - E[z | s] kept, so the shift pattern is E[z | s] = R v s. For reference, s at the "
         f"deterministic common shift (z_perp = 0): " + ", ".join(f"{f_} {c_['s_thr']:.3g} (alpha {c_['alpha']:g})"
                                                                 for f_, c_ in cm.items())
         + f". alpha = {ALPHA_C:g} when the conditional scan has a hit, else 0 (q_prod alone). log w uses the full "
         f"mixture density. Event: total shed > {SHED_TOL:g} MW. One OPF per sample (sampling solves below; LP solves "
         "in the timing table). " + solver_text(solver, dict(lines=max(r_["lines"] for r_ in res.values()),
                                                             lp=sum(r_["lp"] for r_ in res.values()),
                                                             resolves=sum(r_["resolves"] for r_ in res.values()),
                                                             basis=sum(r_["basis"] for r_ in res.values())), pilot),
         "", f"| run | P(shed) ± se | E[λ{bus}] ± se ($/MWh) | sampling solves | seed | ESS frac | hits (common comp.) | "
         "event ESS | max w | top-1 share |", "|---|---|---|---|---|---|---|---|---|---|"]
    for k_, r in res.items():
        L.append(f"| {k_} | {fmt(r['est'], r['se'])} | {fmt(r['lam'], r['lam_se'])} | {r['solves']} | {r['seed']} | "
                 f"{r.get('ess_frac', 1.0):.3g} | {r['hits']}" + (f" ({r['hits_c']})" if "hits_c" in r else "")
                 + f" | {r.get('event_ess', r['hits']):.3g} | {r.get('max_w', 1.0):.3g} | "
                 f"{r.get('top1', 1 / max(r['hits'], 1)):.3g} |")
    L += bound_table(res, bus)
    if proposal == "zone":
        L += zone_summary(zs, zw, res, spec["low_s"], n_scan + n_sys + n_cond, n_zone, t_zone, args.n, seed, **zopt)
    par = workers > 1
    L += ["", f"Timing ({workers} worker process{'es' if par else ''}; chunks of {IS_CHUNK} IS / {PLAIN_CHUNK} plain "
          "samples, each chunk starting from a cold Gurobi basis and timed as one batch). "
          "Sampling: IS draws all its samples before the solves; plain draws them one batch of "
          f"{PLAIN_BATCH} at a time in the pool's feeder thread while the workers solve, so its solve-phase wall time "
          "includes whatever sampling the solves did not hide. "
          + ("OPF and face LP times are measured inside the workers while all of them run: they are wall-clock "
             "in parallel, inflated by contention, not the serial cost, and summed over workers." if par else "Serial, one process."), "",
          "| run | sampling (s) | solve phase wall (s) | samples / s (solve phase) | OPF time per sample (ms"
          + (", in parallel" if par else "") + ") | slowest chunk (s) | LP solves | re-solves | lines monitored "
          "(max) | face LP time" + (", summed over workers" if par else "") + " (s) |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for k_, r in res.items():
        L.append(f"| {k_} | {r['t_sample']:.1f} | {r['t_wall']:.1f} | {r['solves'] / r['t_wall']:.3g} | "
                 f"{r['ms']:.3g} | {r['t_chunk_max']:.3g} | {r['lp']} | {r['resolves']} | {r['lines']} | {r['t_face']:.1f} |")
    L += ["", "OPF time per sample excludes the warm-start Network.solve calls of the dual-face LPs (monitored path): " + "; ".join(
              f"{k_} {r['ms_warm']:.3g} ms incl. {r['basis']} such solves" for k_, r in res.items()) + ".",
          "Reproducibility: with more than one worker the monitored line set (hence the Gurobi dual vertex at degenerate, shedding samples) depends on "
          "which chunks a worker gets, so E[λ Gurobi] is not exactly reproducible; the statistics built from λ_up and λ_dn are, to solver tolerance."]
    (out / "summary.md").write_text("\n".join(L) + "\n")
    return dict(th=th, S=S, c_sys=c_sys, cm=cm, loc=loc, scale=scale, probit=(pa, pb, p_ok), pi_c=pi_c, n_cond=n_cond, n_scan=n_scan + n_sys, t_scan=t_scan, res=res)


def resummarize_nested(case, tag):
    """Rewrite the 'Nested runs' section of results/<case>_nested/<tag>/summary.md from the saved delta.parquet and
    nested.parquet (no OPF solves): recomputes nested_stats (with the correlated linear B of cross_group_effect.cross_b2
    if the case draws groups jointly) and nested_text. Only the plain-statistic tables are rebuilt (T rows and the sections
    after the nested one are kept). Seed, B, R, variants and the solve counts are read back from the old text and tables."""
    import re
    from types import SimpleNamespace
    from experiments import cross_group_effect
    d = ROOT / "results" / f"{case}_nested" / tag
    old = (d / "summary.md").read_text()
    delta, nest = pd.read_parquet(d / "delta.parquet"), pd.read_parquet(d / "nested.parquet")
    names = list(dict.fromkeys(delta.q))
    b0 = delta[delta.group == delta.group.iloc[0]].set_index("q").loc[names]
    Q0, se_Q = b0.Q0.to_numpy(), b0.se_Q.to_numpy()
    cps = CASES[case].get("corr_pairs", "")
    args = SimpleNamespace(B=nest.draw.nunique(), R=int(nest.R.iloc[0]), corr_pairs=cps,
                           nested_variants=re.search(r"\(run: ([^)]*)\)", old).group(1),
                           corr_r=cross_group_effect.draw_r(case) if cps else None)
    seed = int(re.search(r"seed (\d+) \(np.random.default_rng\)", old).group(1))
    res = {}
    for var, nv in nest[nest.q.isin(names)].groupby("variant", sort=False):
        groups = nested_groups(var, delta.group.unique())
        Qb = nv.pivot(index="draw", columns="q", values="Qbar")[names].to_numpy()
        S2 = nv.pivot(index="draw", columns="q", values="s2")[names].to_numpy()
        cross = cross_group_effect.cross_b2(case, names, args.corr_r, groups) if cps else None
        solves = int(re.search(rf"### variant {var} \((\d+) solves\)", old).group(1))
        res[var] = (nested_stats(Qb, S2, args.R, delta, names, groups, cross), None, solves)
    new = "\n".join(nested_text(res, args, seed, Q0, se_Q, names))
    i = old.index("\n## Nested runs (true theta draws)")
    j = old.find("\n## ", i + 5)
    (d / "summary.md").write_text(old[:i] + new + (old[j:] if j >= 0 else "\n"))


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description="Rerun only the conditional common-mode scan; writes common_scan.parquet / .md")
    ap.add_argument("--case", choices=["ny", "texas2k"], required=True)
    ap.add_argument("--n-per", type=int, default=COND_M)
    ap.add_argument("--out", default=None, help="output directory (default results/<case>_is_prod)")
    a_ = ap.parse_args()
    common_scan_main(a_.case, a_.n_per, a_.out)
