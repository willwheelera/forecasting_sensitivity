"""Case inputs for the NY (NYISO fits) and Texas2k (ERCOT fits) cases (CASES, network loading, base model and parameter
changes), used by the nested delta-method run (experiments/nested.py --case ny|texas2k) and the shedding importance
sampling (experiments/is_prod.py --case ny|texas2k), with one direct OPF solve per sample (lmpsens.dcopf.Network; the
region cache is infeasible at this size).

Errors are raw ISO day-ahead forecast errors (actual - raw ISO forecast, MW). Base model theta0, per loaded bus i in
zone z (all per-zone values from the summer x 16-19 season cell of results/<iso>_params/variation.parquet, column
mean, unless stated):
  x_i = b_i sd_i + sd_i (loc_i + s_i scale_i (T_i(z_i) - m_i) / st_i), z ~ N(0, R), b_i = b_z c_z and loc_i = loc_z c_z
        with c_z = zone sd / sum_{j in z} sd_j (so the zone-total mean is (b_z + loc_z) zone sds), scale_i = scale_z;
        T_i Jones-Faddy (nu_z, g_z); (loc_z, scale_z, nu_z, g_z) the zone's own joint ML fit of the family
        (results/tailfront_fits/zone_fits.parquet, experiments/zone_fits.py: family skewt the skew-t fit, family t the
        Student-t fit, g = 0); scale_z is the fit's sd, which can exceed the sample sd 1 (tail fit). gauss: x_i = b_i sd_i
        + sd_i z_i (moment-matched);
  sd_i, R: lmpsens.buscorr.bus_model of the fractional-nugget model, e_i = s_z L_i (sqrt(1 - nug) u_i + sqrt(nug) eps_i),
        u a unit-variance field with Corr C_ij = r(d_ij / ell) sqrt(beta_A beta_B)^{1{A != B}}: the adopted variant
        experiments.buscorr.ADOPTED[case] (shape, scalar ell, per-zone beta) refitted at nug0 = nug_cfg(case)[0]
        (results/<case>_buscorr_frac_s1619/adopted.parquet, the default fit to the summer 16-19 zone correlations, _w1619 the winter (Dec-Feb) one under set_season("winter"); env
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
from pathlib import Path

import numpy as np
import pandas as pd

from experiments import buscorr as bcx
from lmpsens import buscorr as bc
from lmpsens import matpower as mp
from lmpsens import copula as cop
from lmpsens import zone_theta as zth

ROOT = Path(__file__).resolve().parents[1]
RESERVE_CENTRE_TAG = "strata_A_ml_inner_tracker"  # the reserve-curve nested runs (--scarcity iso) are this tag + suffix
CENTRE_TAG = "mixbus_T_B2000_ml"  # the ML centre run of experiments/nested.py: its 0.9 quantiles are the exceedance thresholds c everywhere


def centre_c(samples, buses, voll):
    """(L,) $/MWh thresholds c: the 0.9 quantile of the capped prices min(lmp_<bus>, voll) of a centre run's theta0
    samples (DataFrame with lmp_<bus> columns), unrounded as in experiments/nested.py (LMPs sit on atoms)."""
    from lmpsens import dcopf
    return np.quantile(dcopf.capped_lmp(samples[[f"lmp_{b}" for b in buses]].to_numpy(), voll), 0.9, axis=0)


def centre_thresholds(case, buses, voll):
    """(L,) c of CENTRE_TAG of `case` ($/MWh), read from results/<case>_nested/CENTRE_TAG/samples.parquet."""
    return centre_c(pd.read_parquet(ROOT / "results" / f"{case}_nested" / CENTRE_TAG / "samples.parquet"), buses, voll)
CASES = {"ny": dict(dataset="nyiso", buses=(1486, 1493), zones=ROOT / "data" / "UW_PERFORM_NY" / "bus_zones.csv",
                    seed=20261900, low_s=2.75, corr_pairs="log_s:inv_nu,bias:inv_nu"),
         "texas2k": dict(dataset="ercot", buses=(7293, 7049),
                         zones=ROOT / "data" / "Texas2k_series2025" / "bus_zones.csv", seed=20261950, low_s=1.75,
                         shape_groups="zone", corr_pairs="log_s:inv_nu,bias:inv_nu")}   # shape_groups: None = shared ALL fit; "zone" = per-zone fits
# seeds: nested delta run SEED; IS theta0 t / skewt SEED + 1 / + 2, plain skewt SEED + 4, conditional common-mode
# scan SEED + 5; zone scans (is_main --proposal zone) default_rng([SEED + 6, j]); Hutchinson probes seed 0
# low_s: common-direction score below which a shed sample counts as "low s" in the zone-mixture summary
CELL = dict(grouping="season", period="summer", block="16-19")
# Season of the hourly battery runs (default summer = every earlier result). set_season("winter") switches the error-model cell (CELL period),
# the zone fits file, the months of the hourly load ratio and the ERCOT wind/solar capacity-factor file; the env var LMPSENS_SEASON carries it to
# worker processes. The tracker ranges (param_table, bias_tracking), tracker shifts, outer-law correlations, bus correlation and nug (buscorr
# _s1619 / _w1619) and the charging hours are fitted per season (corr, track keys); LMPSENS_CORR_SUFFIX overrides the bus-correlation fit.
SEASONS = dict(summer=dict(period="summer", months=dict(ny=(6, 7, 8), texas2k=(7, 8)), suffix="", tx_sheets=("Jul", "Aug"), corr="_s1619", track=""),
               winter=dict(period="winter", months=dict(ny=(12, 1, 2), texas2k=(12, 1, 2)), suffix="_winter", tx_sheets=("Dec", "Jan", "Feb"), corr="_w1619", track="winter"))
SEASON = "summer"


# ---- inputs ---------------------------------------------------------------------------------------------------------

def zone_cell(dataset):
    """Per-zone b (sd units) and log_s of the CELL (default summer x 16-19; the season set by set_season): DataFrame indexed by zone."""
    v = pd.read_parquet(ROOT / "results" / f"{dataset}_params" / "variation.parquet")
    c = v[(v.grouping == CELL["grouping"]) & (v.period == CELL["period"]) & (v.block == CELL["block"])
          & ~v.zone.str.contains("|", regex=False)]
    return c.pivot_table(index="zone", columns="parameter", values="mean")[["b", "log_s"]]


ZONE_FITS = ROOT / "results" / "tailfront_fits" / "zone_fits.parquet"  # experiments/zone_fits.py (winter: zone_fits_winter.parquet, set_season)


def zone_fit_marginals(dataset, zones, fits=None, fam="skewt"):
    """Per-zone maximum-likelihood marginal of family fam (skewt, or t: Student-t with th3 = 0; plain ML rows of
    zone_fits.parquet), DataFrame indexed by zones with nu = exp th2 + 2, g = th3, mean = th0 and sd = exp th1
    (standardised units): lmpsens SkewT(th0, exp th1, exp th2 + 2, th3), same (nu, g) convention as lmpsens.copula."""
    f = pd.read_parquet(ZONE_FITS if fits is None else fits)
    th = f[(f.dataset == dataset) & (f.fam == fam)].set_index("zone").loc[list(zones)]
    return pd.DataFrame({"nu": np.exp(th.th2) + 2, "g": th.th3, "mean": th.th0, "sd": np.exp(th.th1)}, index=list(zones))


ZONE_FITS_RAW = ROOT / "results" / "tailfront_fits" / "zone_fits_raw.parquet"  # experiments/zone_fits.py --raw


def raw_pool_fit(dataset, zones, fits=ZONE_FITS_RAW):
    """Per-zone skew-t fit to the raw 16-19 errors of the season pooled over season-years (zone_fits --raw), DataFrame indexed by
    zones: nu, g, mean and sd (MW, actual - ISO forecast) and mean_actual (MW, mean actual load of the same hours)."""
    f = pd.read_parquet(fits)
    th = f[f.dataset == dataset].set_index("zone").loc[list(zones)]
    return pd.DataFrame({"nu": np.exp(th.th2) + 2, "g": th.th3, "mean": th.th0, "sd": np.exp(th.th1),
                         "mean_actual": th.mean_actual}, index=list(zones))


def zone_shapes(dataset, source="cells", groups=None):
    """Per-zone skew-t nu and g, DataFrame indexed by zone. source "cells" (default): the CELL (season x 16-19, default summer) cell of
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


# "_s1619" / "_w1619" = the season's 16-19 fit (default); "" = pooled-target fit (env LMPSENS_CORR_SUFFIX='')
CORR_SUFFIX = os.environ.get("LMPSENS_CORR_SUFFIX", "_s1619")  # set_season: the season's 16-19 fit (_w1619 in winter)
CORR_VARIANT = os.environ.get("LMPSENS_CORR_VARIANT", "")  # "" = adopted per-zone beta; "pairz" = free per-pair B; "higham" = Higham-projected pairz B (ny only)


def _track_sfx():
    """"" (summer) or "_winter": suffix of the tracker-range result directories of the season."""
    t = SEASONS[SEASON]["track"]
    return f"_{t}" if t else ""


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
    if CORR_VARIANT == "" and CORR_SUFFIX == SEASONS[SEASON]["corr"]:
        rc["nug_grid"] = nug_grid(case)  # zone_theta.theta_corr_draws reads the equal-fit curve from rc
    rc["source"]["nug"] = (f"nug uniform on [{band[0]:g}, {band[1]:g}] (season 16-19 zone fit: chi2/dof-scaled dchi2 <= 1 range; pooled fit: a choice), "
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


# ---- scarcity pricing (lmpsens.dcopf.Scarcity) -------------------
# reserve_curve: stepped shortage curve (width MW of shortfall below reserve_req, price $/MWh; the last width may be inf); line_penalty: stepped
# transmission-limit penalty (width MW of overload, price $/MWh), one curve for all limited lines, last width may be inf.
SCARCITY = {
    "iso": {  # values from notes/scarcity_values.md (TX: ERCOT ORDC steps, single DC-model line penalty; NY: NYISO curves)
        "texas2k": dict(reserve_req=7000.0,
                        reserve_curve=((500.0, 20.0), (2000.0, 100.0), (1500.0, 1000.0), (np.inf, 4952.0)),  # top step <= VOLL 5000 - max cost 46.657 - 1 (Scarcity validation)
                        
                        line_penalty=((np.inf, 5251.0),)),
        "ny": dict(reserve_req=2620.0,
                   reserve_curve=((200.0, 40.0), (125.0, 100.0), (220.0, 270.0), (110.0, 560.0), (np.inf, 750.0)),
                   line_penalty=((4.0, 200.0), (4.0, 350.0), (4.0, 600.0), (4.0, 1500.0), (4.0, 2500.0), (np.inf, 4000.0))),
    },
}


FAST_START_TOP_STEP = 4900.0  # $/MWh; Scarcity validation needs top step <= VOLL - max marginal cost - 1 (flat fast-start costs reach ~61)


def scarcity_config(case, name, fast_start_mw=None):
    """lmpsens.dcopf.Scarcity of the case under the named setting (SCARCITY), or None for name falsy.
    fast_start_mw: with it set, the last reserve step is lowered to FAST_START_TOP_STEP if higher (Scarcity validation, see SCARCITY)."""
    if not name:
        return None
    from lmpsens import dcopf

    kw = dict(SCARCITY[name][case])
    if fast_start_mw:
        kw["reserve_curve"] = tuple((w, min(p, FAST_START_TOP_STEP)) for w, p in kw["reserve_curve"])
    return dcopf.Scarcity(**kw)


def tagged(tag, scarcity=None, fast_start_mw=None):
    """Output / run tag with the price-model suffixes of experiments/nested.py: <tag>_scarcity_<name> then <tag>_fs<Q MW> (no leading underscore on an empty tag)."""
    if scarcity:
        tag = f"{tag}_scarcity_{scarcity}" if tag else f"scarcity_{scarcity}"
    if fast_start_mw:
        tag = f"{tag}_fs{fast_start_mw:g}" if tag else f"fs{fast_start_mw:g}"
    return tag


def centre_tag(scarcity=None, fast_start_mw=None):
    """Nested run (results/<case>_nested/<tag>) whose theta0 samples give the thresholds c and the parametric reference: CENTRE_TAG for the plain
    model, the stratified inner-IS tracker run of the same price model (RESERVE_CENTRE_TAG + suffixes) with scarcity pricing."""
    return tagged(RESERVE_CENTRE_TAG, scarcity, fast_start_mw) if scarcity else CENTRE_TAG


def add_price_model_args(ap):
    """--scarcity and --fast-start-mw on an argparse parser (the price model of experiments/nested.py; default: the plain model)."""
    ap.add_argument("--scarcity", default="", choices=("", "iso"), help="ISO-style scarcity pricing (SCARCITY: reserve shortage curve and line-limit penalty); output dir gets the suffix _scarcity_<name>")
    ap.add_argument("--fast-start-mw", type=float, default=None, help="quick-start capacity Q (MW) joining the Network; output dir suffix _fs<Q>")


def check_resume_meta(d, meta, resume):
    """Part-file directory d of a run described by meta (JSON-able dict of seed and sizes). resume=True with an existing d/meta.json
    asserts it equals meta; otherwise the parts of an earlier run are dropped and meta is written. """
    import json
    d = Path(d)
    d.mkdir(parents=True, exist_ok=True)
    mp = d / "meta.json"
    meta = json.loads(json.dumps(meta))
    if resume and mp.exists():
        assert json.loads(mp.read_text()) == meta, f"--resume: {mp} differs from this run: {json.loads(mp.read_text())} vs {meta}"
    else:
        for f_ in d.iterdir():
            f_.unlink()
        mp.write_text(json.dumps(meta))


def set_season(season):
    """Switch the module to a season of SEASONS ("summer" = the default, unchanged): CELL period, ZONE_FITS, HOURLY months, CF_FILE; also sets
    LMPSENS_SEASON so spawned workers pick it up."""
    global SEASON, ZONE_FITS, CORR_SUFFIX
    sp = SEASONS[season]
    SEASON = season
    CORR_SUFFIX = os.environ.get("LMPSENS_CORR_SUFFIX", sp["corr"])
    os.environ["LMPSENS_SEASON"] = season
    CELL["period"] = sp["period"]
    ZONE_FITS = ROOT / "results" / "tailfront_fits" / f"zone_fits{sp['suffix']}.parquet"
    for case, mo in sp["months"].items():
        HOURLY[case]["months"] = mo
    global CF_FILE
    CF_FILE = ROOT / "data" / "ERCOT_history" / ("wind_solar_cf_julaug2025.parquet" if season == "summer" else f"wind_solar_cf{sp['suffix']}2025.parquet")


EVENING = (16, 17, 18, 19)  # hour-starting hours of the evening block (HE17-20); the snapshot's load and renewables are their average
HOURLY = dict(ny=dict(file="nyiso_errors.parquet", years=(2021, 2022, 2023, 2024, 2025), months=(6, 7, 8)),
              texas2k=dict(file="ercot_errors_inuse.parquet", years=(2025,), months=(7, 8)))  # forecast data behind the hourly load scaling
CF_FILE = ROOT / "data" / "ERCOT_history" / "wind_solar_cf_julaug2025.parquet"  # data_prep/ercot_wind_solar_cf.py [--season winter]
PRICE_FILE = ROOT / "data" / "ERCOT_history" / "prices_2025.parquet"


def _zone_hour_means(case, months):
    """(Z, 24) DataFrame: mean day-ahead forecast load (MW) of each forecast zone by hour-starting hour, over the days of HOURLY[case]'s years in `months`."""
    h = HOURLY[case]
    d = pd.read_parquet(ROOT / "data" / h["file"], columns=["t", "zone", "forecast"])
    d = d[d.t.dt.year.isin(h["years"]) & d.t.dt.month.isin(months) & (d.zone != "ERCOT")]
    return d.groupby([d.zone, d.t.dt.hour]).forecast.mean().unstack()


def evening_factor(case):
    """(Z,) Series: the zone's mean evening (EVENING) forecast load in the season's months over that in the summer months of the same data
    (HOURLY years). The snapshot networks hold the summer evening average, so a winter run multiplies every zone's load by this factor.
    None in summer (factor 1)."""
    if SEASON == "summer":
        return None
    ev = lambda months: _zone_hour_means(case, months)[list(EVENING)].mean(axis=1)
    return ev(HOURLY[case]["months"]) / ev(SEASONS["summer"]["months"][case])


def zone_load_ratio(case, hours):
    """(Z zones, len(hours)) DataFrame: mean day-ahead forecast load (MW) of each zone at the hour-starting `hours`, over the season's days
    (summer: Jul-Aug 2025 texas2k, Jun-Aug 2021-25 ny; winter: Dec-Feb) of HOURLY[case], divided by the mean of that zone over the EVENING
    hours; in winter additionally times evening_factor(case), so the zone's evening average is its summer snapshot load times the factor.
    The case's zone load at hour h is its snapshot zone load times this ratio."""
    f = _zone_hour_means(case, HOURLY[case]["months"])  # (Z, 24)
    r = f[list(hours)].div(f[list(EVENING)].mean(axis=1), axis=0)
    fac = evening_factor(case)
    return r if fac is None else r.mul(fac, axis=0)


def snapshot_scale(case, bus_ids):
    """(N,) load factor of the season's snapshot network on the file's (summer evening) snapshot at buses `bus_ids`: evening_factor of the bus's zone (1 outside
    the forecast zones; all ones in summer)."""
    fac = evening_factor(case)
    if fac is None:
        return np.ones(len(bus_ids))
    return pd.read_csv(CASES[case]["zones"]).set_index("bus").zone.reindex(bus_ids).map(fac).fillna(1.0).to_numpy()


def error_scale(case, hour, bus_ids):
    """(N,) factor on the snapshot-sd errors at the hour-starting `hour`: the hour's load relative to the season's snapshot (hour_inputs' load
    scale over snapshot_scale; the same as hour_inputs' in summer). The error sd is a fraction of the forecast load."""
    return hour_inputs(case, hour, bus_ids)[0] / snapshot_scale(case, bus_ids)


def hour_inputs(case, hour, bus_ids):
    """(load_scale (N,), cf) of the hour-starting `hour` for the case's buses `bus_ids` (N,) MATPOWER numbers: each bus's load factor is
    its zone's zone_load_ratio (1 outside the forecast zones); cf = (wind, solar) ERCOT 2025 mean capacity factors of that hour in the season's months
    for texas2k (CF_FILE), None for ny (the file's renewables are kept)."""
    z = pd.read_csv(CASES[case]["zones"]).set_index("bus").zone.reindex(bus_ids)
    scale = z.map(zone_load_ratio(case, [hour])[hour]).fillna(1.0).to_numpy()
    if case == "ny":
        return scale, None
    r = pd.read_parquet(CF_FILE).set_index("hour").loc[hour]
    return scale, (float(r.wind_cf), float(r.solar_cf))


def charging_hours(first=10, last=15, n=2):
    """The n consecutive hour-starting hours in [first, last] with the lowest mean 2025 ERCOT real-time hub-average price
    (HB_BUSAVG, local time) over the season's months (summer Jul-Aug; winter Dec, Jan, Feb of the file, i.e. Jan-Feb and Dec 2025),
    as a tuple. The same hours are used for both grids."""
    p = pd.read_parquet(PRICE_FILE)
    p = p[(p.market == "RT") & (p.price_type == "SPP") & (p.location == "HB_BUSAVG")]
    t = p.time.dt.tz_convert("America/Chicago")
    m = p.price.groupby([t.dt.month.rename("m"), t.dt.hour.rename("h")]).mean().loc[list(SEASONS[SEASON]["months"]["texas2k"])].groupby("h").mean().loc[first:last]
    s = m.rolling(n).sum().dropna()
    return tuple(range(int(s.idxmin()) - n + 1, int(s.idxmin()) + 1))


_PEAK_COMMIT = {}


def ny_peak_commitment():
    """(G,) bool winter NY commitment, made once: mp.ny_commit_merit (online Pmax >= 1.148 x load) at the EVENING hour with the largest total
    load (hour_inputs' per-zone scaling of the file's load). Cached per season; the snapshot and every hour use this same set, so spare capacity
    does not step with each operating point's load."""
    if SEASON not in _PEAK_COMMIT:
        ids, base = _bus_ids("ny"), mp.read_matpower(mp.NY_ONPEAK)
        cases = {h: mp.scale_load(base, hour_inputs("ny", h, ids)[0]) for h in EVENING}
        hpk = max(cases, key=lambda h: cases[h].pd.sum())
        _PEAK_COMMIT[SEASON] = (hpk, mp.ny_commit_merit(cases[hpk]))
    return _PEAK_COMMIT[SEASON][1]


def ny_peak_commitment_hour():
    """Hour-starting hour of the evening-peak load at which ny_peak_commitment commits (for summaries)."""
    ny_peak_commitment()
    return _PEAK_COMMIT[SEASON][0]


def load_network(case, scarcity=None, fast_start_mw=None, hour=None):
    """(MatpowerCase, Network, zone names per bus (N,)) of the case; Texas2k at mp.texas2k_operating_point().
    scarcity: name in SCARCITY (e.g. "iso") to price reserve shortage and line-limit overload; None = the plain model.
    fast_start_mw: quick-start capacity Q in MW, offline gas units joining the Network as quick-start energy and reserve (mp.texas2k_operating_point, mp.ny_case).
    hour: None = the snapshot (the evening-average operating point, nothing else changes); an hour-starting hour = that hour's
    expected load (zone_load_ratio) and, for texas2k, renewables and merit-order commitment (hour_inputs)."""
    kw = {}
    if hour is None and evening_factor(case) is not None:  # winter snapshot: the summer evening load times the zone's winter/summer evening factor
        kw = dict(load_scale=snapshot_scale(case, _bus_ids(case)))
        if case == "texas2k":  # and the season's evening-average wind and solar capacity factors instead of the summer base "B"
            r = pd.read_parquet(CF_FILE).set_index("hour").loc[list(EVENING)]
            kw["cf"] = (float(r.wind_cf.mean()), float(r.solar_cf.mean()))
    if hour is not None:
        ids = _bus_ids(case)
        scale, cf = hour_inputs(case, hour, ids)
        kw = dict(load_scale=scale, **({} if cf is None else dict(cf=cf)))
    if case == "ny":
        # outside summer the units keep the file's (season-neutral nameplate) Pmax and are committed once in merit order at the evening-peak hour's load (ny_peak_commitment), the same set at the snapshot and every hour, not at the On-Peak file status
        c, net = mp.ny_case(fast_start_mw=fast_start_mw, merit_commit=ny_peak_commitment() if SEASON != "summer" else False, **kw)
    else:
        op = mp.texas2k_operating_point(fast_start_mw=fast_start_mw, **kw)
        c, net = op["case"], op["network"]
    z = pd.read_csv(CASES[case]["zones"]).set_index("bus").zone.reindex(c.bus_ids).to_numpy()
    if scarcity:
        net = net.with_scarcity(scarcity_config(case, scarcity, fast_start_mw))
    return c, net, z


def _bus_ids(case):
    """(N,) MATPOWER bus numbers of the case's file (same order as the Network's buses)."""
    return mp.read_matpower(mp.NY_ONPEAK if case == "ny" else mp.TEXAS2K).bus_ids


def network_source(case, scarcity=None, fast_start_mw=None, hours=None):
    """(pd0 (N,) MW forecast load, Network) of the case, the source lmpsens.opfpool._pool_init builds in each worker; with hours (a
    tuple of hour-starting hours) a third element {hour: (pd_h, Network_h)} of the hourly operating points (load_network(hour=h))."""
    c, net, _ = load_network(case, scarcity, fast_start_mw)
    if hours is None:
        return c.pd, net
    hn = {h: load_network(case, scarcity, fast_start_mw, h)[:2] for h in hours}
    return c.pd, net, {h: (c_.pd, n_) for h, (c_, n_) in hn.items()}


def pool_source(case, scarcity=None, fast_start_mw=None, hours=None):
    """Picklable no-argument source for lmpsens.opfpool.make_pool(source, ...): network_source(case, scarcity, fast_start_mw, hours) in each worker."""
    import functools

    return functools.partial(network_source, case, scarcity, fast_start_mw, hours)


# ---- base model -----------------------------------------------------------------------------------------------------


def afternoon_model(m, case, cell="12_15"):
    """Model m of the evening (16-19) with its centre theta0 replaced by the fitted 12-15 cell of the set season (summer or winter, CELL period): m with b_zone (Z,) sd units, nu, g (k,)
    the cell's own raw per-zone fits (results/tracker_range/<dir>/shifts_<cell>.parquet, column raw: the fit the tracker law's
    shifts are measured from, e.g. TX mean bias -0.64 sd, 1/nu 0.173) and sd_frac (Z,) = exp(log_s) of the 12-15 cell of results/<ds>_params/variation.parquet
    (fraction of the zone load, the convention of build_model; the raw log_sd of the shifts file is in MW and is not used), then the bus
    quantities (sd, R, G, ..., b, fit_mean) recomputed by zth.bus_params. The sd stays a fraction of the snapshot load: apply the
    hour's load ratio to the errors once (joint_hours.solve_h), never to sd_frac as well. Marginal location/scale of the skew-t
    (fit_mean_zone, fit_sd) have no per-cell fit and stay those of the zone fit."""
    spec = CASES[m["case"]]
    key = zth.TRACKER_CASES[m["case"]][0]
    raw = pd.read_parquet(ROOT / "results" / "tracker_range" / key / f"shifts{_track_sfx()}_{cell}.parquet").pivot(index="zone", columns="parameter", values="raw")
    raw = raw.loc[m["zones"]]
    v = pd.read_parquet(ROOT / "results" / f"{spec['dataset']}_params" / "variation.parquet")
    v = v[(v.grouping == CELL["grouping"]) & (v.period == CELL["period"]) & (v.block == cell.replace("_", "-")) & ~v.zone.str.contains("|", regex=False)]
    sd_frac = np.exp(v.pivot_table(index="zone", columns="parameter", values="mean").log_s.reindex(m["zones"]).to_numpy())
    b_zone = raw.b.to_numpy()
    u, g, _ = cop.clip_shape(raw.inv_nu.to_numpy(), raw.g.to_numpy())
    bp = zth.bus_params(m["km"], m["load"], m["zone"], m["Z"], m["cp"], sd_frac, b_zone, m.get("fit_mean_zone"))
    mm = {k_: v_ for k_, v_ in m.items() if k_ != "Rinv"}
    mm.update(sd_frac=sd_frac, b_zone=b_zone, nu=(1 / u)[m["zone"]], g=g[m["zone"]],
              **{k_: bp[k_] for k_ in ("sd", "R", "a", "G", "Q", "H", "b", "bias_scale", "mu", "fit_mean") if k_ in bp})
    return mm


def build_model(case, family="skewt", c=None, zone_all=None, nug=None, raw_pool=False):
    """Base model dict of the case: loaded (k,) bus indices, bus_ids, load, zone (k,) ints, zones (names), Z, km,
    cp (corr_params at nug, default nug_cfg(case)[0]), nug, sd_frac (Z,), sd (k,) MW, R (k, k), Rinv (k, k), a, G, Q (Z, Z), H (Z,), b (k,) sd units,
    b_zone, bias_scale (Z,), mu = b sd (MW), nu, g (k,), family. Marginals: each family its own joint ML fit per zone
    (zone_fit_marginals: skewt the skew-t fit, t the Student-t fit with g = 0), with fit_mean_zone (Z,) the fit's own mean
    in zone sds (like b_zone), fit_mean = fit_mean_zone_z bias_scale_z (k,) (zone_theta.bus_params: zone-total mean shift
    (b_z + loc_z) zone sd) and fit_sd (k,) the fit's own sd, so x_i = b_i sd_i + sd_i (fit_mean_i + s_i fit_sd_i r_i)
    (lmpsens.copula.copula_sample). The marginal sd is the ML-fit sd sd_i fit_sd (it can exceed the sample sd, 1 in these
    units, because of the tail fit, e.g. TX COAST 1.216); log_s and Delta_s scale it multiplicatively. gauss: moment-matched
    (no fit_*).
    raw_pool (skewt only): the zone marginals are the raw pooled fits (raw_pool_fit) instead of the standardised cell fits:
    b_zone = 0, sd_frac_z = fit sd / mean actual load (the log_s convention, a fraction of the zone's load, so the MW fit
    scales to the grid's zone load), fit_mean = fit mean / fit sd and fit_sd = 1 (zone-total mean shift = fit mean / mean
    actual x zone load, zone sd = fit sd / mean actual x zone load); nu, g from the raw fit; correlation structure as theta0."""
    spec = CASES[case]
    if c is None:
        c, _, zone_all = load_network(case)
    bus = pd.read_csv(spec["zones"]).set_index("bus").loc[c.bus_ids]
    loaded = np.flatnonzero(c.pd > 0)
    cell = zone_cell(spec["dataset"])
    zones = sorted(set(zone_all[loaded]))
    shp = zone_fit_marginals(spec["dataset"], zones, fam="t" if family == "t" else "skewt")
    assert set(zones) == set(cell.index), (zones, cell.index)
    cp = corr_params(case, zones, nug)
    zi = {n: j for j, n in enumerate(zones)}
    zone = np.array([zi[n] for n in zone_all[loaded]])
    Z, load = len(zones), c.pd[loaded]
    lat, lon = bus.lat.to_numpy()[loaded], bus.lon.to_numpy()[loaded]
    km = bc.chord_km(lat, lon)
    sd_frac = np.exp(cell.log_s.reindex(zones).to_numpy())
    b_zone = cell.b.reindex(zones).to_numpy()  # units of the zone-total sd
    loc_zone = None if family == "gauss" else shp["mean"].reindex(zones).to_numpy()
    if raw_pool:
        assert family == "skewt", "raw_pool is a skewt option"
        rp = raw_pool_fit(spec["dataset"], zones)
        sd_frac, b_zone, loc_zone = (rp.sd / rp.mean_actual).to_numpy(), np.zeros(len(zones)), (rp["mean"] / rp.sd).to_numpy()
        shp = rp.assign(sd=1.0)
    bp = zth.bus_params(km, load, zone, Z, cp, sd_frac, b_zone, loc_zone)
    nu = shp.nu.reindex(zones).to_numpy()[zone]
    g = shp.g.reindex(zones).to_numpy()[zone] if family == "skewt" else np.zeros(len(load))
    if family != "gauss":
        u, g, _ = cop.clip_shape(1 / nu, g)
        nu = 1 / u
    fit = {} if family == "gauss" else dict(fit_mean_zone=loc_zone, fit_mean=bp["fit_mean"],
                                            fit_sd=shp["sd"].reindex(zones).to_numpy()[zone])
    return dict(**fit, case=case, loaded=loaded, bus_ids=c.bus_ids[loaded].astype(int), load=load, zone=zone, zones=zones,
                Z=Z, km=km, cp=cp, nug=cp["nug"], sd_frac=sd_frac, b_zone=b_zone, nu=nu, g=g, family=family,
                Rinv=np.linalg.inv(bp["R"]), **{k_: bp[k_] for k_ in ("sd", "R", "a", "G", "Q", "H", "b", "bias_scale", "mu")})


def nug_grid(case):
    """Equal-fit refits on a nug grid (results/<case>_buscorr_frac<suffix>/nug_grid.parquet, buscorr --nug-grid,
    non-check rows): nug (G,), ell (G,) km, share (G, Z) per-zone beta, columns in the order of nug_grid's zones list."""
    assert CORR_VARIANT == "" and CORR_SUFFIX == SEASONS[SEASON]["corr"], "nug draws use the adopted per-zone beta, season's 16-19 fit"
    g = pd.read_parquet(ROOT / "results" / f"{case}_buscorr_frac{CORR_SUFFIX}" / "nug_grid.parquet")
    g = g[~g.check].sort_values("nug")
    sc = [c_ for c_ in g.columns if c_.startswith("share[")]
    return dict(nug=g.nug.to_numpy(), ell=g.ell.to_numpy(), share=g[sc].to_numpy(), zones=[c_[6:-1] for c_ in sc])


set_season(os.environ.get("LMPSENS_SEASON", "summer"))
