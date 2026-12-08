"""Parameter uncertainty of 118-bus price statistics: delta-method interval against nested sampling.

Case: PGLib IEEE 118-bus, linear costs, VOLL and spill 1000 $/MWh (lmpsens.matpower.pglib_case); forecast = case
Pd; all k = 99 loaded buses uncertain. Price regions (LP bases) stored as in experiments/case118_sampling and looked
up by walking the region graph from the forecast (Walk; --lookup cache for the count-ordered Cache); the samples of
consecutive theta draws are gathered into look-up calls of at least --call-size samples (default 10,000).

Base error model (Gaussian, from results/nyiso_distance and results/nyiso_errors), loads L_i = Pd_i (MW):
  bias 0;  sd_i = s0 L_i sqrt(1 + kappa / L_i) (MW);  rho_ij = exp(-d_ij / ell) a_i a_j, a_i^2 = 1 / (1 + kappa / L_i),
  exponential/size1 fit (ell km, kappa MW), d = Thevenin distance scaled so the largest load-bus distance = NYISO span;
  s0 = median over NYISO zones of (zone sd / zone load) / sqrt(1 + kappa / L_zone).

Parameters theta (5049): b_i (mean = b_i sd_i), s_i (sd multiplier, base 1), rho_ij (i < j). Year-to-year
uncertainty Sigma_theta: b and s equicorrelated across buses (Delta_b, r_b; Delta_s, r_s), rho_ij independent with
sd Delta_rho a_i a_j. Delta from results/nyiso_params/step_sizes.parquet (season, all, pooled); r from
departure_corr.parquet (kind 'zones').

(a) Delta method: g_j = dQ/dtheta_j Delta_j by likelihood ratio (scores `scores`), B^2 = sum_groups
    (1 - r) sum_j g_j^2 + r (sum_j g_j)^2, naive and with the noise of g subtracted (`interval`).
(b) Nested: theta_b ~ N(theta0, Sigma_theta) (rejected if s <= 0 or the correlation matrix is not positive definite),
    R samples each; sigma_I^2 = Var_b(Qbar_b) - E[s_b^2] / R.
(t) Toy: f = 1{w.x > c}, closed-form Q(theta) and gradient, to check the noise correction and the nested estimator.

Default parameter model (as the NY/Texas grid cases, experiments/grid_cases.py): tracking errors, not one-year changes.
Bias Delta_b (hour's sd units) = row 'b, zones pooled' of results/nyiso_param_table/tracking.parquet, read at run time
(apply_grid_model); spread Delta_s, r_s = single-hour block ewma 60 (nyiso_spread_tracking hour_pooled); rho Fisher z
from rho_delta curve+ewma 90. Options: --bias-model equi (one-year bias change), --no-tracked-rest (one-year spread
and rho), --day-spread (whole-day ewma 60 spread), --delta-b.

--bias-model tracked: bias changes Cov(b) = Delta_t^2 C (C the base correlation matrix, so Cov(mu) = Delta_t^2 D C D),
Delta_t is --delta-b, else the tracking.parquet row above (apply_grid_model). reference_changes() alone defaults to
delta_tracked() (nyiso_bias_tracking, curve+ewma 30, NYCA whole-day), which main() overrides; the bias
interval is then B^2 = g^T Cov g (`band_cov`). The spread interval with Cov(s) = Delta_s^2 C is reported for comparison.
Control variate (both models): nested sigma_I also from the regression of Qbar_b on the draw's total bias
t_b = sum_i b_i sd_i (MW), whose variance is known exactly (`nested_cv`).

Writes results/case118_nested/[<tag>/]: summary.md, base.parquet (per bus), draws.parquet (theta draws: b, s,
summaries), nested.parquet (per theta draw and Q: Qbar, s2, R), nested_samples.parquet, delta_samples.parquet (per
sample of the delta run: region, lmps), delta.parquet (per Q and group: B_naive, B, se), compare.parquet, toy.parquet,
solve_log.parquet (per OPF solve: run, sample index).

Run:  uv run python experiments/case118_nested.py [--B 100] [--R 1000] [--n 100000]
      uv run python experiments/case118_nested.py --bias-model equi --no-tracked-rest --tag equi --stats short
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")  # serial timing, before numpy loads

import argparse
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats

from experiments.case118_sampling import Cache, Regions, Walk, solve_log
from experiments.dataset import season_steps
from lmpsens.distributions import SkewT, _jf_ab, _jf_cdf_ab, _jf_from_score, _jf_logpdf, jf_moments
from lmpsens.matpower import PGLIB_TAG, pglib_case
from lmpsens.quantile import NAMES as QUANTILE_NAMES, ZGRID, QuantileTable, quantile_method  # noqa: F401 (re-exported)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "case118_nested"
SEED = 20261140  # delta run SEED; toy SEED + 10..13, toy control-variate bootstrap SEED + 14; nested variant v:
#                  theta SEED + 100 + v, inner SEED + 200 + v, control-variate bootstrap SEED + 300 + v
BUSES = (49, 10)
GROUPS = ("bias", "spread", "rho")


# ---- base model -----------------------------------------------------------------------------------------------

def nyiso_inputs():
    """Fit and zone data from results/nyiso_distance and nyiso_errors: dict ell (km), kappa (MW), span (km),
    zone (names), zone_load (MW), zone_sd_frac (sd / mean load), thevenin (99, 99) p.u., pd (99,) MW, bus_ids."""
    d = ROOT / "results" / "nyiso_distance"
    shp = pd.read_parquet(d / "shapes.parquet")
    fit = shp[(shp["shape"] == "exponential") & (shp.variant == "size1")].iloc[0]
    mat = pd.read_parquet(d / "case118_matrix.parquet")
    span = float(mat.scale_km.iloc[1])  # the NYISO-span row (502 km)
    zl = pd.read_parquet(d / "zone_load.parquet").set_index("zone").load_mw
    st = pd.read_parquet(ROOT / "results" / "nyiso_errors" / "stats.parquet")
    sd = st[(st.statistic == "sd_pct") & (st.group == "all") & (st.zone != "all")].set_index("zone").value / 100
    z = np.load(d / "case118.npz")
    return dict(ell=float(fit.L), kappa=float(fit.kappa), span=span, zone=list(zl.index), zone_load=zl.to_numpy(),
                zone_sd_frac=sd.reindex(zl.index).to_numpy(), thevenin=z["thevenin"], pd=z["pd"], bus_ids=z["bus_ids"])


def base_model(inp):
    """Base Gaussian model: sd (k,) MW, a (k,), R (k, k) correlation, s0, km (k, k) distances.
    sd_i = s0 L_i sqrt(1 + kappa/L_i); R_ij = exp(-d_ij/ell) a_i a_j (i != j), a_i^2 = 1/(1 + kappa/L_i)."""
    kappa, L = inp["kappa"], inp["pd"]
    s0 = float(np.median(inp["zone_sd_frac"] / np.sqrt(1 + kappa / inp["zone_load"])))
    th = inp["thevenin"]
    iu = np.triu_indices(len(L), 1)
    km = th * inp["span"] / th[iu].max()
    a = 1 / np.sqrt(1 + kappa / L)
    R = np.exp(-km / inp["ell"]) * np.outer(a, a)
    np.fill_diagonal(R, 1.0)
    sd = s0 * L * np.sqrt(1 + kappa / L)
    return dict(sd=sd, a=a, R=R, s0=s0, km=km)


def _need(f, script):
    if not f.exists():
        raise FileNotFoundError(f"{f} missing: run experiments/{script} first")
    return pd.read_parquet(f)


def _row(df, query, f):
    r = df.query(query)
    if r.empty:
        raise ValueError(f"{f}: no row for {query}; rerun the script that writes it")
    return r.iloc[0]


def delta_tracked(name="nyiso"):
    """(Delta_b, se) of the bias tracked by curve + 30-day EWMA, target i, region total at the month's sd (fixed scale),
    from results/<name>_bias_tracking/delta.parquet (name: dataset, nyiso or ercot)."""
    f = ROOT / "results" / f"{name}_bias_tracking" / "delta.parquet"
    r = _row(_need(f, "bias_tracking.py"), "estimator == 'curve+ewma 30' and target == 'i' and series == 'total'", f)
    return float(r.delta), float(r.se_delta)


def hour_bias_tracking(name="nyiso"):
    """(zones, total) single-hour bias tracking Delta of the recommended estimator (h) hour curve+kernel e30 b=1,
    pooled over 24 h, in the hour's sd units: results/<name>_bias_hour/hour_delta.parquet (rms of delta2)."""
    f = ROOT / "results" / f"{name}_bias_hour" / "hour_delta.parquet"
    h = _need(f, "bias_hour.py")
    e = h[h.estimator == "(h) hour curve+kernel e30 b=1"]
    if e.empty:
        raise ValueError(f"{f}: estimator '(h) hour curve+kernel e30 b=1' missing; rerun bias_hour.py")
    return (float(np.sqrt(e[e.series != "total"].delta2.mean())), float(np.sqrt(e[e.series == "total"].delta2.mean())))


def tracked_rest_rows(name="nyiso"):
    """Rows (spread, rho) of results/<name>_spread_tracking delta.parquet (ewma 60, target i, zones pooled) and
    rho_delta.parquet (curve+ewma 90, target i): the default tracked spread and correlation steps."""
    p = ROOT / "results" / f"{name}_spread_tracking"
    d = _row(_need(p / "delta.parquet", "spread_tracking.py"),
             "estimator == 'ewma 60' and target == 'i' and series == 'zones'", p / "delta.parquet")
    z = _row(_need(p / "rho_delta.parquet", "spread_tracking.py"),
             "estimator == 'curve+ewma 90' and target == 'i'", p / "rho_delta.parquet")
    return d, z


def shape_tracking_row(grp, name="nyiso"):
    """Row of results/<name>_shape_tracking/delta.parquet (noise 'local 61', target ii, zones pooled) for the tracker
    named in the NYISO summary as best: curve+ewma 365 for 1/nu (grp 'tail'), ewma 365 for g (grp 'skew')."""
    f = ROOT / "results" / f"{name}_shape_tracking" / "delta.parquet"
    est, par = ("curve+ewma 365", "inv_nu") if grp == "tail" else ("ewma 365", "g")
    q = f"param == '{par}' and noise_method == 'local 61' and estimator == '{est}' and target == 'ii' and series == 'zones'"
    return est, _row(_need(f, "shape_tracking.py"), q, f)


def departure_value(kind, parameter, parameter2=""):
    """Estimate in results/nyiso_params/departure_corr.parquet for (kind, parameter, parameter2)."""
    f = ROOT / "results" / "nyiso_params" / "departure_corr.parquet"
    r = _row(_need(f, "params.py"), f"kind == '{kind}' and parameter == '{parameter}' and parameter2 == '{parameter2}'", f)
    return float(r.estimate)


def hour_spread_tracking(name="nyiso"):
    """Row of results/<name>_spread_tracking/hour_pooled.parquet for single-hour log s tracked by block ewma 60
    (zones Delta_s, rbar and their se), as quoted for the command-line spread override."""
    f = ROOT / "results" / f"{name}_spread_tracking" / "hour_pooled.parquet"
    return _row(_need(f, "spread_hour.py"), "resolution == 'hour' and estimator == 'block ewma 60'", f)


def grid_reference_changes(name="nyiso"):
    """rc of the parameter-error model shared by the NY/Texas grid cases and the plain case118_nested run: bias
    Delta_b = 'b, zones pooled' of tracking.parquet with Cov(b) = Delta_b^2 C, spread = single-hour block ewma 60,
    rho Fisher z curve+ewma 90 scaled by a_i a_j (apply_grid_model)."""
    return apply_grid_model(reference_changes("tracked", None, True, "scaled", name, bias_from_grid=True), True, True, name)


def sweep_reference_changes(name="nyiso"):
    """rc of the all-bus parameter-error model of case118_span_sweep.py, case118_cost_compare.py and case118_is_prod.py:
    grid_reference_changes() (bias 'b, zones pooled' with Cov(b) = Delta_b^2 C, single-hour block ewma 60 spread, rho
    Fisher z scaled). name: dataset of the result folders (nyiso, ercot)."""
    return grid_reference_changes(name)


def sweep_model_text(rc):
    """One-sentence model description generated from the values of rc (units: sd of the hour for b, log s unitless)."""
    return (f"tracked bias Delta_b {rc['delta']['bias']:.3f} (zones pooled, single hour: Cov(b) = Delta_b^2 C), spread "
            f"Delta_s {rc['delta']['spread']:.3f} (per zone) with between-zone r {rc['r']['spread']:.3f}, rho Fisher z {rc['delta']['rho']:.3f} scaled")


def apply_shape_model(rc, delta_tail=None, r_tail=None, delta_skew=None, r_skew=None, name="nyiso"):
    """In place on rc: Delta and between-bus correlation r of 1/nu (tail) and g (skew) from shape_tracking_row()
    (zones pooled, target ii: curve+ewma 365 for 1/nu, ewma 365 for g); each keyword overrides one value (se -> nan).
    Returns rc."""
    for grp, d, r in (("tail", delta_tail, r_tail), ("skew", delta_skew, r_skew)):
        row = shape_tracking_row(grp, name)[1]
        rc["delta"][grp], rc["delta_se"][grp] = (float(row.delta), float(row.se_delta)) if d is None else (d, np.nan)
        rc["r"][grp], rc["r_se"][grp] = (float(row.rbar), float(row.rbar_se)) if r is None else (r, np.nan)
    return rc


def family_reference_changes(family="gauss", name="nyiso"):
    """grid_reference_changes() plus, for family 't' / 'skewt', apply_shape_model() (the defaults of the all-bus runs)."""
    rc = grid_reference_changes(name)
    return rc if family == "gauss" else apply_shape_model(rc, name=name)


RC_SCALARS = ("bias_cov", "spread_param", "rho_model")


def rc_record(rc, family):
    """Tidy table (one row per group) of the parameter model of a run: group, delta, delta_se, r, r_se, and on every
    row family, bias_cov, spread_param, rho_model. Written as rc.parquet to the run folder."""
    rows = [dict(group=g, delta=float(rc["delta"][g]), delta_se=float(rc["delta_se"].get(g, np.nan)),
                 r=float(rc["r"][g]), r_se=float(rc["r_se"].get(g, np.nan)), family=family,
                 **{k: rc[k] for k in RC_SCALARS}) for g in rc["delta"]]
    return pd.DataFrame(rows)


def load_run_rc(folder, family="gauss", name="nyiso"):
    """rc rebuilt from folder/rc.parquet (written by case118_nested.py). Raises if the file is missing or if delta, r, or
    the model strings differ from family_reference_changes(family) (the current helper), so a consumer never mixes
    draws of one parameter model with text or Vt of another. Rerun the nested run to refresh the record."""
    f = Path(folder) / "rc.parquet"
    if not f.exists():
        raise FileNotFoundError(f"{f} missing: rerun experiments/case118_nested.py for this run")
    df = pd.read_parquet(f).set_index("group")
    rc = dict(delta=df.delta.to_dict(), delta_se=df.delta_se.to_dict(), r=df.r.to_dict(), r_se=df.r_se.to_dict(),
              **{k: df[k].iloc[0] for k in RC_SCALARS})
    ref = family_reference_changes(family, name)
    bad = [f"{g}.{k}: record {rc[k][g]!r} vs current {ref[k][g]!r}" for k in ("delta", "r") for g in ref[k]
           if g not in rc[k] or not np.isclose(rc[k][g], ref[k][g], rtol=1e-9, atol=0, equal_nan=True)]
    bad += [f"{k}: record {rc[k]!r} vs current {ref[k]!r}" for k in RC_SCALARS if rc[k] != ref[k]]
    if df.family.iloc[0] != family:
        bad.append(f"family: record {df.family.iloc[0]!r} vs {family!r}")
    if bad:
        raise ValueError(f"{f} differs from the current parameter model (" + "; ".join(bad) + "): rerun case118_nested.py")
    return rc


def grid_tracking_rows(name="nyiso"):
    """(bias, spread) rows of the parameter model shared with the NY/Texas grid cases (experiments/grid_cases.py):
    bias = row 'b, zones pooled (hour's sd units)' of results/<name>_param_table/tracking.parquet (Delta_b = delta,
    se), spread = single-hour block ewma 60 zones Delta_s and rbar (hour_spread_tracking())."""
    f = ROOT / "results" / f"{name}_param_table" / "tracking.parquet"
    t = _need(f, "param_table.py").set_index("parameter")
    return t.loc["b, zones pooled (hour's sd units)"], hour_spread_tracking(name)


def apply_grid_model(rc, bias=True, hour_spread=True, name="nyiso"):
    """In place on rc: bias Delta_b (and se) from the tracking.parquet row when bias; spread Delta_s and r_s from the
    single-hour block ewma 60 row when hour_spread. Returns rc."""
    if not (bias or hour_spread):
        return rc
    tb, hp = grid_tracking_rows(name)
    if bias:
        rc["delta"]["bias"], rc["delta_se"]["bias"] = float(tb.delta), float(tb.se)
        rc["bias_source"] = (f"{name}_param_table/tracking.parquet ('b, zones pooled'), {tb.source}, se {float(tb.se):.4f}")
    if hour_spread:
        rc["delta"]["spread"], rc["delta_se"]["spread"] = float(hp.zones), float(hp.zones_se)
        rc["r"]["spread"], rc["r_se"]["spread"] = float(hp.rbar), float(hp.rbar_se)
    return rc


def reference_changes(bias_model="equi", delta_b=None, tracked_rest=False, rho_transfer="scaled", name="nyiso",
                      bias_from_grid=False):
    """Delta (one-year change sd, season cells, pooled over zones) for b, log s, rho and the between-zone
    correlation r of b and log s departures (same month-year, net of sampling noise), with se.
    bias_model 'tracked': Delta_b (delta_b, default delta_tracked()) with Cov(b) = Delta_b^2 C (r unused).
    tracked_rest: spread and rho as a tracking operator's errors (results/nyiso_spread_tracking): spread = log s
    (s = exp), Delta_s and equicorrelation r_s from ewma 60, target i, zones pooled (delta.parquet); rho on Fisher z,
    Delta_z and between-pair correlation c from curve+ewma 90, target i (rho_delta.parquet), delta rho = (1 - rho^2)
    delta z; rho_transfer 'same' (Delta_z per bus pair as per zone pair) or 'scaled' (times a_i a_j).
    bias_from_grid: leave Delta_b nan (apply_grid_model sets it), without reading nyiso_bias_tracking.
    name: dataset of the result folders (nyiso, ercot)."""
    rc = _reference_changes(name)
    rc["bias_cov"], rc["spread_param"], rc["rho_model"] = "equi", "s", "indep"
    if bias_model == "tracked":
        dt, dt_se = (np.nan, np.nan) if bias_from_grid and delta_b is None else delta_tracked(name) if delta_b is None else (delta_b, np.nan)
        rc["delta"]["bias"], rc["delta_se"]["bias"] = dt, dt_se
        rc["r"]["bias"], rc["r_se"]["bias"] = np.nan, np.nan
        rc["bias_cov"] = "C"
    if tracked_rest:
        d, z = tracked_rest_rows(name)
        rc["delta"]["spread"], rc["delta_se"]["spread"] = float(d.delta), float(d.se_delta)
        rc["r"]["spread"], rc["r_se"]["spread"] = float(d.rbar), float(d.rbar_se)
        rc["delta"]["rho"], rc["delta_se"]["rho"] = float(z.delta_z), float(z.se_z)
        rc["r"]["rho"], rc["r_se"]["rho"] = float(z.rbar), float(z.rbar_se)
        rc["delta_rho_corr_units"] = float(z.delta_rho)
        rc["spread_param"], rc["rho_model"] = "log", f"fisher_{rho_transfer}"
    return rc


def _separability_text():
    """Sentence fragment stating, from step_sizes.parquet, which season steps are separable from sampling noise
    (sigma, se) and which only have an upper bound."""
    st = season_steps(ROOT / "results" / "nyiso_params" / "step_sizes.parquet")
    parts = [f"{n}: " + (f"separable (sigma {st.sigma[p]:.3f}, se {st.se[p]:.3f})" if bool(st.separable[p])
                         else f"not separable (sigma {st.sigma[p]:.3f}, se {st.se[p]:.3f}, upper bound {st.upper[p]:.3f})")
             for n, p in (("b", "b"), ("log s", "log_s"), ("rho", "rho"), ("1/nu (inv_nu_k)", "inv_nu_k"))]
    return "Separability of the season steps from sampling noise: " + "; ".join(parts)


def rho_delta_vector(m, rc, model=None):
    """sd (P,) of the change in each rho_ij, correlation units. indep: Delta_rho a_i a_j; fisher_same:
    Delta_z (1 - rho_ij^2); fisher_scaled: Delta_z a_i a_j (1 - rho_ij^2)."""
    model = model or rc["rho_model"]
    i, j = np.triu_indices(len(m["sd"]), 1)
    aa = m["a"][i] * m["a"][j]
    if model == "indep":
        return rc["delta"]["rho"] * aa
    jac = 1 - m["R"][i, j] ** 2
    return rc["delta"]["rho"] * jac * (aa if model == "fisher_scaled" else 1.0)


def total_bias_var(m, rc):
    """Exact variance (MW^2) of the total bias t = sum_i b_i sd_i under the bias model."""
    sd, d = m["sd"], rc["delta"]["bias"]
    if rc["bias_cov"] == "C":
        return d**2 * sd @ m["R"] @ sd
    r = rc["r"]["bias"]
    return d**2 * ((1 - r) * (sd**2).sum() + r * sd.sum() ** 2)


def _reference_changes(name="nyiso"):
    p = ROOT / "results" / f"{name}_params"
    st = season_steps(p / "step_sizes.parquet")
    dc = pd.read_parquet(p / "departure_corr.parquet")
    dc = dc[dc.kind == "zones"].set_index("parameter")
    return dict(delta={"bias": st.sigma["b"], "spread": st.sigma["log_s"], "rho": st.sigma["rho"]},
                delta_se={"bias": st.se["b"], "spread": st.se["log_s"], "rho": st.se["rho"]},
                r={"bias": dc.estimate["b"], "spread": dc.estimate["log_s"], "rho": 0.0},
                r_se={"bias": dc.se["b"], "spread": dc.se["log_s"], "rho": 0.0})


# ---- scores -----------------------------------------------------------------------------------------------------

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


def group_band(g, xs, n, fc, m, rc, Sinv, dvecs, batch=4000, scorer=None, return_infl=False):
    """Interval of group g on samples xs (n, k) at theta0: `interval` with Cov = Delta_b^2 C for a tracked bias, else
    equicorrelated or independent changes. scorer(group, lo, hi) overrides the Gaussian scores."""
    def sc(lo, hi):
        if scorer is not None:
            return scorer(g, lo, hi)
        return scores(g, xs[lo:hi], 0.0, m["sd"], Sinv)
    if g == "bias" and rc["bias_cov"] == "C":
        return band_cov(sc, n, fc, rc["delta"]["bias"] ** 2 * m["R"], batch, return_infl)
    return band(sc, n, fc, dvecs[g], rc["r"][g], batch, return_infl)


def all_band(xs, n, fc, m, rc, Sinv, dvecs, batch=4000, scorer=None, return_infl=False, groups=None, **kw):
    """Interval of all `groups` (default GROUPS) pooled in one `interval` call with block-diagonal covariance of the changes (a
    tracked bias is a full-covariance block): B^2 and noise are the sums of the groups', and se_B2 keeps the
    cross-group influence covariance and the cross-group chi-square terms."""
    groups = GROUPS if groups is None else groups

    def sc(lo, hi):
        return np.concatenate([scorer(g, lo, hi) if scorer is not None else scores(g, xs[lo:hi], 0.0, m["sd"], Sinv)
                               for g in groups], 1)
    sizes = [len(dvecs[g]) for g in groups]
    ends = np.cumsum(sizes)
    blocks, dvec = [], []
    for g, e, sz in zip(groups, ends, sizes):
        idx = np.arange(e - sz, e)
        if g == "bias" and rc["bias_cov"] == "C":
            blocks.append((idx, 0.0, rc["delta"]["bias"] ** 2 * m["R"]))
            dvec.append(np.ones(sz))
        else:
            blocks.append((idx, rc["r"][g], None))
            dvec.append(dvecs[g])
    return band(sc, n, fc, np.concatenate(dvec), None, batch, return_infl, blocks=blocks, **kw)


# ---- parameter draws --------------------------------------------------------------------------------------------

def draw_theta(rng, m, rc, groups, n_draw, info=None):
    """n_draw accepted theta ~ N(theta0, Sigma_theta), only `groups` perturbed. b = Delta_b (sqrt(1-r) z_i + sqrt(r) z_0)
    (tracked bias: b = Delta_b L z, L L^T = C),
    s = 1 + Delta_s (same form; log s for spread_param 'log': s = exp(...)), rho_ij = R0_ij + Delta_rho a_i a_j z_ij
    (Fisher models: z_ij = atanh R0_ij + Delta_z,ij (sqrt(1-c) e_ij + sqrt(c) f), rho = tanh z). Rejected (redrawn) if any s_i <= 0 or the
    correlation matrix is not positive definite (Cholesky fails). Copula families: 1/nu_i = 1/nu0 + Delta_tail (same
    equicorrelated form), g_i = g0 + Delta_skew (same), clipped by `clip_shape` (count in info['clipped'], bus-values).
    Returns list of (b (k,), s (k,), R (k, k), nu (k,) or None, g (k,) or None), rejected."""
    k = len(m["sd"])
    iu = np.triu_indices(k, 1)
    rho_model = rc.get("rho_model", "indep")
    dr = rho_delta_vector(m, rc) if rho_model == "indep" else rho_delta_vector(m, rc) / (1 - m["R"][iu] ** 2)
    c_rho = rc["r"]["rho"]
    out, rejected = [], 0
    Lc = np.linalg.cholesky(m["R"]) if rc.get("bias_cov") == "C" else None
    while len(out) < n_draw:
        b, s, R = np.zeros(k), np.ones(k), m["R"].copy()
        for g in ("bias", "spread"):
            if g in groups:
                if g == "bias" and Lc is not None:  # tracked bias: b ~ N(0, Delta_b^2 C)
                    b = rc["delta"]["bias"] * (Lc @ rng.standard_normal(k))
                    continue
                r = rc["r"][g]
                v = rc["delta"][g] * (np.sqrt(1 - r) * rng.standard_normal(k) + np.sqrt(r) * rng.standard_normal())
                if g == "bias":
                    b = v
                else:
                    s = np.exp(v) if rc.get("spread_param") == "log" else 1 + v
        nu_d = g_d = None
        if m.get("family", "gauss") != "gauss":
            u_, gg = 1 / m["nu"].copy(), m["g"].copy()
            for grp in ("tail", "skew"):
                if grp in groups:
                    r = rc["r"][grp]
                    v = rc["delta"][grp] * (np.sqrt(1 - r) * rng.standard_normal(k) + np.sqrt(r) * rng.standard_normal())
                    if grp == "tail":
                        u_ = u_ + v
                    else:
                        gg = gg + v
            u_, gg, cl = clip_shape(u_, gg)
            if info is not None:
                info["clipped"] = info.get("clipped", 0) + int(cl.sum())
            nu_d, g_d = 1 / u_, gg
        if "rho" in groups:
            if rho_model == "indep":
                R[iu] += dr * rng.standard_normal(len(dr))
            else:  # Fisher z: shared factor plus independent part, between-pair correlation c_rho; rho = tanh(z)
                e = np.sqrt(1 - c_rho) * rng.standard_normal(len(dr)) + np.sqrt(c_rho) * rng.standard_normal()
                R[iu] = np.tanh(np.arctanh(m["R"][iu]) + dr * e)
            R[iu[1], iu[0]] = R[iu]
        try:
            np.linalg.cholesky(R)
            ok = (s > 0).all()
        except np.linalg.LinAlgError:
            ok = False
        if ok:
            out.append((b, s, R, nu_d, g_d))
        else:
            rejected += 1
            if rejected > 100 * (n_draw + 10):
                raise RuntimeError(f"draw_theta: {rejected} rejections for {len(out)} accepted draws")
    return out, rejected


def nested_variance(Qbar, s2, R):
    """sigma_I^2 = Var_b(Qbar_b) - mean_b(s2_b) / R from Qbar, s2 (B, Q); se from the per-draw terms
    psi_b = (Qbar_b - mean)^2 B / (B - 1) - s2_b / R (sd / sqrt(B)). Returns sigma_I^2, se, sigma_I, se(sigma_I)."""
    Bn = len(Qbar)
    psi = (Qbar - Qbar.mean(0)) ** 2 * Bn / (Bn - 1) - s2 / R
    v, se = psi.mean(0), psi.std(0, ddof=1) / np.sqrt(Bn)
    sig = np.sqrt(np.maximum(v, 0.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        se_sig = np.where(sig > 0, se / (2 * sig), np.nan)
    return v, se, sig, se_sig


def nested_cv(Qbar, s2, R, t, Vt, rng, n_boot=2000):
    """sigma_I^2 with the total bias t (B,) MW as control variate, Var(t) = Vt known exactly:
    Qbar_b = alpha + beta t_b + e_b (OLS), sigma_I^2 = s_e^2 + (beta^2 - se_beta^2) Vt - mean(s2) / R, s_e^2 with
    B - 2 degrees of freedom, se_beta^2 = s_e^2 / sum (t - tbar)^2 (removes the bias of beta_hat^2).
    se by bootstrap over draws (n_boot, rng). Returns sigma_I^2, se, sigma_I, se(sigma_I), beta (Q,), corr(Qbar, t)."""
    def est(Qb, s2b, tb):
        tc = tb - tb.mean()
        Qc = Qb - Qb.mean(0)
        stt = tc @ tc
        beta = tc @ Qc / stt
        res = Qc - np.outer(tc, beta)
        se2 = (res**2).sum(0) / (len(tb) - 2)
        return se2 + (beta**2 - se2 / stt) * Vt - s2b.mean(0) / R, beta
    v, beta = est(Qbar, s2, t)
    Bn = len(t)
    boot = np.array([est(Qbar[i], s2[i], t[i])[0] for i in (rng.integers(0, Bn, Bn) for _ in range(n_boot))])
    se = boot.std(0, ddof=1)
    sig = np.sqrt(np.maximum(v, 0.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        se_sig = np.where(sig > 0, se / (2 * sig), np.nan)
        corr = np.array([np.corrcoef(Qbar[:, q], t)[0, 1] for q in range(Qbar.shape[1])])
    return v, se, sig, se_sig, beta, corr


# ---- toy with closed forms --------------------------------------------------------------------------------------

def toy_exact(w, c, sd, R, b=None, s=None):
    """P(w.x > c) for x ~ N(b sd, diag(s sd) R diag(s sd)) and its gradient at (b, s, R) in b (k,), s (k,), rho_ij
    (i < j, (k(k-1)/2,)). m = w.mu, v = w.Sigma.w, z = (c - m)/sqrt(v): dP/dm = phi(z)/sqrt(v), dP/dv = phi(z) z / (2v);
    dm/db_i = w_i sd_i; dv/ds_i = 2 u_i (R u)_i / s_i, u = w s sd; dv/drho_ij = 2 u_i u_j."""
    k = len(sd)
    b = np.zeros(k) if b is None else b
    s = np.ones(k) if s is None else s
    u = w * s * sd
    m, v = w @ (b * sd), u @ R @ u
    z = (c - m) / np.sqrt(v)
    P = scipy.stats.norm.sf(z)
    dm, dv = scipy.stats.norm.pdf(z) / np.sqrt(v), scipy.stats.norm.pdf(z) * z / (2 * v)
    i, j = np.triu_indices(k, 1)
    return P, {"bias": dm * w * sd, "spread": dv * 2 * u * (R @ u) / s, "rho": dv * 2 * u[i] * u[j]}


def exact_band(grad, dvec, r):
    """B for one group from exact gradients: (1 - r) sum (grad dvec)^2 + r (sum grad dvec)^2, square-rooted."""
    g = {k_: grad[k_] * dvec[k_] for k_ in grad}
    return {k_: np.sqrt((1 - r[k_]) * (g[k_] ** 2).sum() + r[k_] * g[k_].sum() ** 2) for k_ in g}


# ---- statistics -------------------------------------------------------------------------------------------------

ALL_Q = ["E[λ49]", "P(λ49>35)", "E[(λ49-35)+]", "E[(λ10-30)+]"]
QNAMES = list(ALL_Q)  # --stats short keeps the first two (the tail statistics are one event here)
BUS_Q = None  # --buses: [(bus, c)], statistics E[lambda_bus] and P(lambda_bus > c) per bus
STATS = None  # [(name, column in the LMP array, 'E' or 'P', c)], set with --buses
EVENTS = None  # --buses all: one row per distinct P event (the buses sharing it)


def price_threshold(levels_p, target=0.04):
    """Midpoint c between consecutive price levels with min(P, 1 - P) closest to target (the rare side, up or down).
    levels_p: (levels (L,) sorted, probabilities (L,)). Returns c, P(lambda > c)."""
    lv, pr = levels_p
    if len(lv) < 2:
        return np.nan, 0.0
    up = 1 - np.cumsum(pr)[:-1]  # P(lambda > mid_j)
    j = int(np.argmin(np.abs(np.minimum(up, 1 - up) - target)))
    return float((lv[j] + lv[j + 1]) / 2), float(up[j])


def all_bus_stats(lmp0, reg0, bus_ids, fixed):
    """Statistics for every bus whose price moves at theta0 (sd > 1e-6 $/MWh): E[lambda_i], and P(lambda_i > c_i) with
    c_i from `price_threshold` (or `fixed` {bus: c}); P rows deduplicated by event: the set of visited regions with
    lambda_i > c_i, taken up to complement (P(lambda > c) and P(lambda < c) share one interval). Returns STATS, events
    DataFrame (q, rep bus, c, buses, n_buses, P0)."""
    regs, first, inv = np.unique(reg0, return_index=True, return_inverse=True)
    w = np.bincount(inv) / len(reg0)
    stats, ev, bus_rows = [], {}, []
    moving = [j for j in range(lmp0.shape[1]) if lmp0[:, j].std() > 1e-6]
    for j in moving:
        stats.append((f"E[λ{int(bus_ids[j])}]", j, "E", None))
    fx = list(fixed)
    order = sorted(moving, key=lambda j: (fx.index(int(bus_ids[j])) if int(bus_ids[j]) in fixed else len(fx), j))
    # fixed buses first, in the given order: they name their event
    for j in order:
        b = int(bus_ids[j])
        lam_r = lmp0[first, j]  # each region has one price at bus j
        lv = np.unique(np.round(lam_r, 9))
        pr = np.array([w[np.isclose(lam_r, v_, atol=1e-9)].sum() for v_ in lv])
        if b in fixed:
            c = fixed[b]
            P = float(w[lam_r > c].sum())
        else:
            c, P = price_threshold((lv, pr))
        hi = frozenset(regs[lam_r > c].tolist())
        key = hi if P <= 0.5 else frozenset(regs.tolist()) - hi
        if key in ev:
            ev[key]["buses"].append(b)
        else:
            ev[key] = dict(rep=b, j=j, c=c, P0=P, buses=[b])
        bus_rows.append(dict(bus=b, c=c, P0=P, key=key))
    rows, qkey = [], {}
    for key, e in ev.items():
        q = f"P(λ{e['rep']}>{e['c']:g})"
        qkey[key] = q
        stats.append((q, e["j"], "P", e["c"]))
        rows.append(dict(q=q, rep_bus=e["rep"], c=e["c"], P0=e["P0"], n_buses=len(e["buses"]),
                         buses=",".join(str(b_) for b_ in sorted(e["buses"]))))
    thr = pd.DataFrame([dict(bus=r_["bus"], c=r_["c"], P0=r_["P0"], event=qkey[r_["key"]]) for r_ in bus_rows])
    return stats, pd.DataFrame(rows), thr


def statistics(lmp_b):
    """(n, len(QNAMES)) statistics of LMPs (n, 2) $/MWh at buses (49, 10), from lambda49, 1{lambda49 > 35},
    (lambda49 - 35)+, (lambda10 - 30)+."""
    if STATS is not None:
        return np.column_stack([lmp_b[:, j] if kind == "E" else (lmp_b[:, j] > c).astype(float)
                                for _, j, kind, c in STATS])
    l49, l10 = lmp_b[:, 0], lmp_b[:, 1]
    full = np.column_stack([l49, (l49 > 35).astype(float), np.maximum(l49 - 35, 0.0), np.maximum(l10 - 30, 0.0)])
    return full[:, [ALL_Q.index(q) for q in QNAMES]]


# ---- runs -------------------------------------------------------------------------------------------------------

def run_toy(m, rc, n, n_draw, Bn, Rn, out_rows):
    """Toy check without OPF: f = 1{x_49 > 1.75 sd_49} (marginal: zero gradient in rho and in other buses' b, s) and
    f = 1{sum x > 1.75 sd_total}. Delta interval (exact gradient / LR naive / LR corrected) and sigma_I (closed form over
    n_draw theta draws / nested B x R)."""
    sd, R0 = m["sd"], m["R"]
    k = len(sd)
    C = np.outer(sd, sd) * R0
    Sinv = np.linalg.inv(C)
    j49 = m["j49"]
    w1 = np.eye(k)[j49]
    w2 = np.ones(k)
    toys = [("1{x49 > 1.75 sd49}", w1, 1.75 * sd[j49]), ("1{Σx > 1.75 sd_T}", w2, 1.75 * np.sqrt(w2 @ C @ w2))]
    dvecs = delta_vectors(m, rc)
    rng = np.random.default_rng(SEED + 10)
    x = rng.standard_normal((n, k)) @ np.linalg.cholesky(C).T
    f = np.column_stack([(x @ w > c).astype(float) for _, w, c in toys])
    fc = (f - f.mean(0)) * n / (n - 1)
    res = {}
    for g in GROUPS:
        res[g] = group_band(g, x, n, fc, m, rc, Sinv, dvecs)
    pool = all_band(x, n, fc, m, rc, Sinv, dvecs)
    # closed-form sigma_I over theta draws
    draws, rej = draw_theta(np.random.default_rng(SEED + 11), m, rc, GROUPS, n_draw)
    Qd = np.array([[toy_exact(w, c, sd, R, b, s)[0] for _, w, c in toys] for b, s, R, *_ in draws])
    v = Qd.var(0, ddof=1)
    se_v = ((Qd - Qd.mean(0)) ** 2).std(0, ddof=1) / np.sqrt(n_draw)
    # nested B x R
    rng_t, rng_x = np.random.default_rng(SEED + 12), np.random.default_rng(SEED + 13)
    dr, rej2 = draw_theta(rng_t, m, rc, GROUPS, Bn)
    Qbar, s2 = np.empty((Bn, 2)), np.empty((Bn, 2))
    tb = np.array([(b * sd).sum() for b, *_ in dr])
    for bi, (b, s, R, *_) in enumerate(dr):
        ss = s * sd
        xb = b * sd + rng_x.standard_normal((Rn, k)) @ np.linalg.cholesky(np.outer(ss, ss) * R).T
        fb = np.column_stack([(xb @ w > c).astype(float) for _, w, c in toys])
        Qbar[bi], s2[bi] = fb.mean(0), fb.var(0, ddof=1)
    nv, nse, nsig, nsig_se = nested_variance(Qbar, s2, Rn)
    cv = nested_cv(Qbar, s2, Rn, tb, total_bias_var(m, rc), np.random.default_rng(SEED + 14))
    for qi, (name, w, c) in enumerate(toys):
        P0, grad = toy_exact(w, c, sd, R0)
        Bx = exact_band(grad, dvecs, rc["r"])
        if rc["bias_cov"] == "C":
            Bx["bias"] = rc["delta"]["bias"] * np.sqrt(grad["bias"] @ R0 @ grad["bias"])
        for g in GROUPS:
            r_ = res[g]
            out_rows.append(dict(stat=name, group=g, Q_exact=P0, Q_lr=f[:, qi].mean(), B_exact=Bx[g],
                                 B_naive=r_["B_naive"][qi], B=r_["B"][qi], se_B2=r_["se_B2"][qi],
                                 B2=r_["B2"][qi], noise=r_["noise"][qi]))
        Bx2 = sum(Bx[g] ** 2 for g in GROUPS)
        B2, B2n, se2 = pool["B2"][qi], pool["B2_naive"][qi], pool["se_B2"][qi]
        out_rows.append(dict(stat=name, group="all", Q_exact=P0, Q_lr=f[:, qi].mean(), B_exact=np.sqrt(Bx2),
                             B_naive=np.sqrt(B2n), B=np.sqrt(max(B2, 0)), se_B2=se2, B2=B2,
                             noise=pool["noise"][qi],
                             sigI_closed=np.sqrt(v[qi]), sigI_closed_se=se_v[qi] / (2 * np.sqrt(v[qi])),
                             EQ_closed=Qd[:, qi].mean(), sigI_nested=nsig[qi], sigI_nested_se=nsig_se[qi],
                             sigI2_nested=nv[qi], sigI2_nested_se=nse[qi], sigI_cv=cv[2][qi],
                             sigI_cv_se=cv[3][qi], corr_t=cv[5][qi]))
    return dict(rejected_closed=rej, rejected_nested=rej2, n_draw=n_draw)


def delta_vectors(m, rc):
    """Reference change per parameter (P,) for each group; rho_ij: Delta_rho a_i a_j (assumed to attenuate like rho)."""
    k = len(m["sd"])
    i, j = np.triu_indices(k, 1)
    out = {"bias": np.full(k, rc["delta"]["bias"]), "spread": np.full(k, rc["delta"]["spread"]),
           "rho": rho_delta_vector(m, rc)}
    for grp in ("tail", "skew"):
        if grp in rc["delta"]:
            out[grp] = np.full(k, rc["delta"][grp])
    return out


def implied_logsd(m, rc, rc_alt, n_draw):
    """Uncertainty of the total-load log sd, log sqrt(1^T Sigma 1), from the spread and rho changes (no cross term).
    Linearised (exact under Sigma_theta): d log sd_T = sum_i w_i dlog s_i + sum_(i<j) v_ij d rho_ij,
    w = Sigma0 1 / Var_T, v_ij = sd_i sd_j / Var_T; var = (1 - r) sum (coef Delta)^2 + r (sum coef Delta)^2.
    From draws: sd over n_draw theta draws (seed SEED + 400 + part) of log sd_T(theta) - log sd_T(theta0), positive
    definiteness not required (fraction PD reported). Rows: transfer, part, linear, draws, frac_pd."""
    sd, R0 = m["sd"], m["R"]
    k = len(sd)
    iu = np.triu_indices(k, 1)
    C0 = np.outer(sd, sd) * R0
    VT = C0.sum()
    w, v = C0.sum(1) / VT, sd[iu[0]] * sd[iu[1]] / VT
    rows = []
    for rc_ in (rc, rc_alt):
        tr = rc_["rho_model"]
        gs = rc_["delta"]["spread"] * w
        gr = rho_delta_vector(m, rc_) * v
        rs, rr = rc_["r"]["spread"], rc_["r"]["rho"]
        lin = {"spread": (1 - rs) * (gs**2).sum() + rs * gs.sum() ** 2, "rho": (1 - rr) * (gr**2).sum() + rr * gr.sum() ** 2}
        lin["spread+rho"] = lin["spread"] + lin["rho"]
        dz = rho_delta_vector(m, rc_) / (1 - R0[iu] ** 2)
        for pi, part in enumerate(("spread", "rho", "spread+rho")):
            rng = np.random.default_rng(SEED + 400 + pi)
            vals, pd_ok = np.empty(n_draw), 0
            for d_ in range(n_draw):
                s, R = np.ones(k), R0.copy()
                if "spread" in part:
                    s = np.exp(rc_["delta"]["spread"] * (np.sqrt(1 - rs) * rng.standard_normal(k)
                                                         + np.sqrt(rs) * rng.standard_normal()))
                if "rho" in part:
                    e = np.sqrt(1 - rr) * rng.standard_normal(len(dz)) + np.sqrt(rr) * rng.standard_normal()
                    R[iu] = np.tanh(np.arctanh(R0[iu]) + dz * e)
                    R[iu[1], iu[0]] = R[iu]
                    pd_ok += np.linalg.eigvalsh(R).min() > 0
                else:
                    pd_ok += 1
                ss = s * sd
                vals[d_] = 0.5 * np.log(ss @ R @ ss / VT)
            rows.append(dict(transfer=tr, part=part, linear=np.sqrt(lin[part]), draws=vals.std(ddof=1),
                             draws_se=vals.std(ddof=1) / np.sqrt(2 * (n_draw - 1)), frac_pd=pd_ok / n_draw,
                             n_draw=n_draw))
    return pd.DataFrame(rows)


def curvature_table(cmp, nested, dtab, variants, Vt, beta_delta, delta):
    """Linear and quadratic OLS of Qbar_b on the draw's total bias t_b for the variants that move the bias.
    Gaussian t: the t^2 term adds 2 c^2 Var(t)^2 to Var(Qbar) and c Var(t) to the mean."""
    rows = []
    for var in variants:
        if var not in ("all", "bias"):
            continue
        t_ = dtab[dtab.variant == var].sort_values("draw").total_bias.to_numpy()
        Bn = len(t_)
        X1 = np.column_stack([np.ones(Bn), t_])
        X2 = np.column_stack([np.ones(Bn), t_, t_**2])
        for qi, q in enumerate(QNAMES):
            y = nested[(nested.variant == var) & (nested.q == q)].sort_values("draw").Qbar.to_numpy()
            fits = []
            for X in (X1, X2):
                coef, *_ = np.linalg.lstsq(X, y, rcond=None)
                res = y - X @ coef
                s2 = res @ res / (Bn - X.shape[1])
                fits.append((coef, np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X))), res @ res))
            (c1, se1, ssr1), (c2, se2, ssr2) = fits
            c, se_c = c2[2], se2[2]
            cm = cmp[(cmp.variant == var) & (cmp.q == q)].iloc[0]
            d_ = delta[(delta.q == q) & (delta.group == var)].iloc[0]
            rows.append(dict(
                variant=var, q=q, beta_lin=c1[1], se_beta_lin=se1[1], beta_quad=c2[1], se_beta_quad=se2[1],
                beta_delta=beta_delta[qi], c=c, se_c=se_c, added_var=(ssr1 - ssr2) / (Bn - 1),
                added_share=(ssr1 - ssr2) / ((y - y.mean()) @ (y - y.mean())), Vt=Vt,
                pred_var=2 * c**2 * Vt**2, se_pred_var=4 * abs(c) * Vt**2 * se_c,
                gap=cm.sigI2_cv - d_.B2, se_gap=np.hypot(cm.se_sigI2_cv, d_.se_B2),
                mshift=cm.EQ - cm.Q0, se_mshift=np.hypot(cm.se_EQ, cm.se_Q0), pred_shift=c * Vt, se_pred_shift=se_c * Vt,
                slope_term=(c2[1] ** 2 - beta_delta[qi] ** 2) * Vt, se_slope_term=2 * abs(c2[1]) * se2[1] * Vt))
    return pd.DataFrame(rows)


# ---- Student-t / skew-t marginals with a Gaussian copula ------------------------------------------------------
# x_i = b_i sd_i + s_i sd_i (T_i - m_i) / st_i, T_i = F_i^-1(Phi(z_i)) Jones-Faddy (nu_i, g_i) with mean m_i and sd
# st_i, z ~ N(0, R) (R the base correlation C). This is lmpsens.distributions.GaussianCopulaSkewT with
# mu = b sd and cov = diag(s sd) R diag(s sd); g = 0 is the Student-t.

def shape_from_fits():
    """Per-zone skew-t fits (results/nyiso_params/fits_families.parquet, family skewt, whole record) with zone mean
    loads, and the medians of nu and g over the 11 zones."""
    d = pd.read_parquet(ROOT / "results" / "nyiso_params" / "fits_families.parquet")
    d = d[d.family == "skewt"].set_index("zone")
    zl = pd.read_parquet(ROOT / "results" / "nyiso_distance" / "zone_load.parquet").set_index("zone").load_mw
    d = d.join(zl)
    return d[["load_mw", "nu", "g", "inv_nu_L", "inv_nu_R", "skewness"]], float(d.nu.median()), float(d.g.median())


def shape_steps():
    """Placeholder one-year change sd of 1/nu and g: results/nyiso_params/skew_steps.parquet, grouping year, unit
    pooled; sigma if separable, else the one-sided upper bound. Returns dict tail/skew -> (value, kind)."""
    s = pd.read_parquet(ROOT / "results" / "nyiso_params" / "skew_steps.parquet")
    s = s[(s.grouping == "year") & (s.unit == "pooled")].set_index("parameter")
    out = {}
    for grp, par in (("tail", "inv_nu_jf"), ("skew", "g")):
        r_ = s.loc[par]
        out[grp] = (float(r_.sigma), "sigma_D") if bool(r_.separable) else (float(r_.upper), "upper bound")
    return out


def clip_shape(inv_nu, g, lo=0.002, hi=0.45):
    """Clip so that 1/nu_L = 1/nu - g/2 and 1/nu_R = 1/nu + g/2 lie in [lo, hi] (finite variance, nu_L,R <= 500):
    g first to |g| <= 2 (hi - lo) ... then 1/nu into [lo + |g|/2, hi - |g|/2]. Returns inv_nu, g, clipped (bool)."""
    g2 = np.clip(g, -(hi - lo), hi - lo)
    u2 = np.clip(inv_nu, lo + np.abs(g2) / 2, hi - np.abs(g2) / 2)
    return u2, g2, (u2 != inv_nu) | (g2 != g)


# Quantile method for T_i(z) (lmpsens.quantile: 'direct', 'table', 'grid' or 'grid-v1'), chosen once per run with
# --quantile; every per-shape evaluator in this module and its importers comes from shape_table. Default 'grid' (since
# 2026-11-16; 'table' before, which reproduces earlier runs; the grid's shape range grew to the whole clip box on
# 2026-11-17, and 'grid-v1' is the grid of 2026-11-16), built on first use so importing this module stays cheap.
QUANTILE_DEFAULT = "grid"
QUANTILE = None


def set_quantile(name, **kw):
    """Select the quantile method used by shape_table (built once here; the grid takes ~1.6 s)."""
    global QUANTILE
    QUANTILE = quantile_method(name, **kw)


def shape_table(nu, g, gradients=False):
    """Evaluator of T_i(z) = F_i^-1(Phi(z)) for shapes nu, g (k,) or (1,), by the selected method: .a, .b, .T(z)
    (n, k), and .dF_over_phi(z) when gradients=True (one shape)."""
    if QUANTILE is None:
        set_quantile(QUANTILE_DEFAULT)
    return QUANTILE.for_shapes(nu, g, gradients)


def copula_sample(w, b, s, sd, R, table):
    """Errors (n, k) MW from standard normals w (n, k): z = w L^T (L L^T = R), x = b sd + s sd (T(z) - m) / st.
    Returns x, z, T."""
    z = w @ np.linalg.cholesky(R).T
    T = table.T(z)
    m_, st, _, _ = jf_moments(table.a, table.b)
    return b * sd + s * sd * (T - m_) / st, z, T


def copula_score_parts(z, T, R, nu, g, qab=None):
    """Per-bus scores (n, k) at theta0 (b = 0, s = 1) of the copula model with marginal shapes nu, g (k,), from the
    normal scores z and Jones-Faddy values T (n, k). h = d log p / d T = u f / phi + d_T log f, u = z - R^-1 z;
    bias b_i: -st h;  log s_i: -st r h - 1 (r = (T - m) / st);  rho_ij: (R^-1 z)_i (R^-1 z)_j - (R^-1)_ij (not here);
    1/nu_i and g_i: h dT + u (dF/da da + dF/db db) / phi + d_a log f da + d_b log f db + dst / st, with
    da, db = J (dnu, dg), dnu = -nu^2 d(1/nu), dT = dm + dst r. qab = (dF/da / phi, dF/db / phi) or None (exact).
    Returns dict bias, spread, tail, skew (n, k) and Rz (n, k)."""
    a, b, ja, jb = _jf_ab(np.asarray(nu, float), np.asarray(g, float))
    m_, st, dm, ds = jf_moments(a, b)
    Rinv = np.linalg.inv(R)
    Rz = z @ Rinv
    u = z - Rz
    logf, ft, fa, fb = _jf_logpdf(T, a, b)
    logphi = -0.5 * z**2 - 0.5 * np.log(2 * np.pi)
    h = u * np.exp(logf - logphi) + ft
    r = (T - m_) / st
    if qab is None:
        dFa, dFb = _jf_cdf_ab(T, a, b)
        qab = (dFa * np.exp(-logphi), dFb * np.exp(-logphi))
    out = {"bias": -st * h, "spread": -st * r * h - 1, "Rz": Rz}
    for name, (dab_a, dab_b) in (("tail", (ja[0] * -np.asarray(nu, float) ** 2, jb[0] * -np.asarray(nu, float) ** 2)),
                                 ("skew", (ja[1], jb[1]))):
        dmt, dst = dm[0] * dab_a + dm[1] * dab_b, ds[0] * dab_a + ds[1] * dab_b
        out[name] = (h * (dmt + dst * r) + u * (qab[0] * dab_a + qab[1] * dab_b) + fa * dab_a + fb * dab_b
                     + dst / st)
    return out


def make_scorer(m, x, Sinv, parts=None):
    """group, lo, hi -> (hi - lo, P) scores at theta0 for the model family (Gaussian: `scores`; copula: cached parts)."""
    if m.get("family", "gauss") == "gauss":
        return lambda g, lo, hi: scores(g, x[lo:hi], 0.0, m["sd"], Sinv)
    Rinv = np.linalg.inv(m["R"])
    i, j = np.triu_indices(len(m["sd"]), 1)

    def sc(g, lo, hi):
        if g == "rho":
            Rz = parts["Rz"][lo:hi]
            return Rz[:, i] * Rz[:, j] - Rinv[i, j]
        return parts[g][lo:hi]
    return sc


def toy_exact_marginal(c, sd_j, b=0.0, s=1.0, nu=8.0, g=0.0):
    """P(x_j > c) for x_j = b sd_j + s sd_j eps, eps standardised skew-t (nu, g), and its gradient in
    (b_j, log s_j, 1/nu_j, g_j) at the given point: from SkewT.cdf_grad (mu, sigma, nu, g), mu = b sd, sigma = s sd."""
    d = SkewT(b * sd_j, s * sd_j, nu, g)
    F = float(d.cdf(np.array([c]))[0])
    G = d.cdf_grad(np.array([c]))[0]
    return 1 - F, np.array([-G[0] * sd_j, -G[1] * s * sd_j, G[2] * nu**2, -G[3]])


def run_toy_copula(m, rc, x49, scorer, Sinv, dvecs, n_draw, Bn, Rn, out_rows, batch=4000):
    """Toy check for the copula families on the delta run's samples: f = 1{x_49 > 1.75 sd_49}. Its marginal is a 1-D
    skew-t, so Q(theta) and its gradient are closed forms (`toy_exact_marginal`); the gradient in every rho_ij and in
    the other buses' parameters is 0. LR interval per group against the exact Delta |grad| (only bus 49 enters), and
    sigma_I: closed form over n_draw theta draws (seed SEED + 11) and nested B x R (seeds SEED + 12 / 13)."""
    j, sdj = m["j49"], m["sd"][m["j49"]]
    nu0, g0 = float(m["nu"][j]), float(m["g"][j])
    c = 1.75 * sdj
    n = len(x49)
    f = (x49 > c).astype(float)[:, None]
    fc = (f - f.mean(0)) * n / (n - 1)
    res = {g: group_band(g, None, n, fc, m, rc, Sinv, dvecs, batch, scorer) for g in GROUPS}
    pool = all_band(None, n, fc, m, rc, Sinv, dvecs, batch, scorer)
    P0, grad = toy_exact_marginal(c, sdj, 0.0, 1.0, nu0, g0)
    gi = {"bias": 0, "spread": 1, "tail": 2, "skew": 3}
    Bx = {g: (rc["delta"][g] * abs(grad[gi[g]]) if g in gi else 0.0) for g in GROUPS}
    shape_groups = tuple(g for g in GROUPS if g != "rho")  # rho does not move the marginal
    info = {}
    draws, rej = draw_theta(np.random.default_rng(SEED + 11), m, rc, shape_groups, n_draw, info)
    Qd = np.array([toy_exact_marginal(c, sdj, b[j], s[j], nu[j], gg[j])[0] for b, s, _, nu, gg in draws])
    v = Qd.var(ddof=1)
    se_v = ((Qd - Qd.mean()) ** 2).std(ddof=1) / np.sqrt(n_draw)
    rng_t, rng_x = np.random.default_rng(SEED + 12), np.random.default_rng(SEED + 13)
    dr, rej2 = draw_theta(rng_t, m, rc, shape_groups, Bn, info)
    Qbar, s2 = np.empty((Bn, 1)), np.empty((Bn, 1))
    for bi, (b, s, _, nu, gg) in enumerate(dr):
        xb = SkewT(b[j] * sdj, s[j] * sdj, nu[j], gg[j]).sample(Rn, rng_x)
        fb = (xb > c).astype(float)
        Qbar[bi], s2[bi] = fb.mean(), fb.var(ddof=1)
    tb = np.array([(b * m["sd"]).sum() for b, *_ in dr])
    nv, nse, nsig, nsig_se = nested_variance(Qbar, s2, Rn)
    cv = nested_cv(Qbar, s2, Rn, tb, total_bias_var(m, rc), np.random.default_rng(SEED + 14))
    name = f"1{{x49 > 1.75 sd49}} ({m['family']})"
    for g in GROUPS:
        r_ = res[g]
        out_rows.append(dict(stat=name, group=g, Q_exact=P0, Q_lr=f.mean(), B_exact=Bx[g], B_naive=r_["B_naive"][0],
                             B=r_["B"][0], se_B2=r_["se_B2"][0], B2=r_["B2"][0], noise=r_["noise"][0]))
    out_rows.append(dict(stat=name, group="all", Q_exact=P0, Q_lr=f.mean(),
                         B_exact=np.sqrt(sum(Bx[g] ** 2 for g in GROUPS)),
                         B_naive=pool["B_naive"][0], B=pool["B"][0], se_B2=pool["se_B2"][0], B2=pool["B2"][0],
                         noise=pool["noise"][0],
                         sigI_closed=np.sqrt(v), sigI_closed_se=se_v / (2 * np.sqrt(v)), EQ_closed=Qd.mean(),
                         sigI_nested=nsig[0], sigI_nested_se=nsig_se[0], sigI2_nested=nv[0], sigI2_nested_se=nse[0],
                         sigI_cv=cv[2][0], sigI_cv_se=cv[3][0], corr_t=cv[5][0]))
    return dict(rejected_closed=rej, rejected_nested=rej2, n_draw=n_draw, clipped=info.get("clipped", 0),
                note="shape groups only (rho does not move the marginal)")


def projected_curvature(cmp, nested, dtab, variants, bus_ids, sd, R0, rc, g_bias, g_spread, delta, local=None):
    """Curvature along the delta method's own direction. Per draw, the linear predictor
    l_b = sum_i g_i delta theta_i (g = dQ/dtheta at theta0 from the LR run; bias b_i and, for 'all', log s_i);
    Qbar_b regressed on [1, l] and [1, l, l^2]. Var(l) exact under Sigma_theta: bias Delta_b^2 g^T C g, spread
    Delta_s^2 ((1 - r) sum g^2 + r (sum g)^2). If the delta method were exact, the slope would be 1 and nothing else
    would remain. Decomposition of sigma_I^2 (plain nested): beta^2 Var(l) + 2 c^2 Var(l)^2 + residual, residual =
    s_e^2 (quadratic fit) - E[s2]/R: variance in directions the linear predictor misses. local: dict q -> list of
    bus ids; adds their biases (sd units) and all their squares and products to the quadratic fit (added variance
    reported). Rows per variant (all, bias) and Q."""
    rows = []
    k = len(sd)
    for var in variants:
        if var not in ("all", "bias"):
            continue
        dv = dtab[dtab.variant == var].sort_values("draw")
        b = dv[[f"b_{int(i)}" for i in bus_ids]].to_numpy()
        ls = np.log(dv[[f"s_{int(i)}" for i in bus_ids]].to_numpy())
        Bn = len(dv)
        for qi, q in enumerate(QNAMES):
            nq = nested[(nested.variant == var) & (nested.q == q)].sort_values("draw")
            y, s2 = nq.Qbar.to_numpy(), nq.s2.to_numpy()
            gb, gs = g_bias[:, qi], g_spread[:, qi]
            ell = b @ gb + (ls @ gs if var == "all" else 0.0)
            if rc["bias_cov"] == "C":
                v_l = rc["delta"]["bias"] ** 2 * gb @ R0 @ gb
            else:
                rb = rc["r"]["bias"]
                v_l = rc["delta"]["bias"] ** 2 * ((1 - rb) * gb @ gb + rb * gb.sum() ** 2)
            if var == "all":
                rs = rc["r"]["spread"]
                v_l += rc["delta"]["spread"] ** 2 * ((1 - rs) * gs @ gs + rs * gs.sum() ** 2)

            def fit(X):
                X = np.column_stack([np.ones(Bn), X])
                coef, *_ = np.linalg.lstsq(X, y, rcond=None)
                res = y - X @ coef
                s2r = res @ res / (Bn - X.shape[1])
                return coef, np.sqrt(np.diag(s2r * np.linalg.inv(X.T @ X))), res @ res, s2r
            (c1, se1, ssr1, _), (c2, se2, ssr2, s2q) = fit(ell[:, None]), fit(np.column_stack([ell, ell**2]))
            cm = cmp[(cmp.variant == var) & (cmp.q == q)].iloc[0]
            within = s2.mean() / nq.R.iloc[0]
            row = dict(variant=var, q=q, var_l=v_l, beta=c2[1], se_beta=se2[1], c=c2[2], se_c=se2[2],
                       slope_part=c2[1] ** 2 * v_l, quad_part=2 * c2[2] ** 2 * v_l**2, se_quad_part=4 * abs(c2[2]) * v_l**2 * se2[2],
                       quad_added=(ssr1 - ssr2) / (Bn - 1), resid=s2q - within, sigI2=cm.sigI2, se_sigI2=cm.se_sigI2,
                       B2=cm.B2, se_B2=cm.se_B2, local_added=np.nan, local_buses="")
            if local is not None and q in local:
                cols = [list(bus_ids).index(bb) for bb in local[q]]
                Z = b[:, cols]
                quad = [Z[:, i] * Z[:, j] for i in range(len(cols)) for j in range(i, len(cols))]
                (_, _, ssr3, s2l) = fit(np.column_stack([ell, ell**2, Z] + quad))
                row.update(local_added=(ssr2 - ssr3) / (Bn - 1), resid_local=s2l - within,
                           local_buses=",".join(str(bb) for bb in local[q]))
            rows.append(row)
    return pd.DataFrame(rows)


def compact_section(cmp, delta, proj, n, Bn, Rn, T, nest_info):
    """Summary lines for many statistics: distributions over buses / events of sigma_I / B and n* (variant all), the
    extremes, the share of B from each group, and the curvature split; full tables in the parquet files."""
    a = cmp[cmp.variant == "all"].copy()
    a["kind"] = np.where(a.q.str.startswith("E"), "E[λ_i]", "P event")
    a["ratio"] = a.sigI_cv / a.B
    a["se_ratio"] = a.ratio * np.hypot(a.se_sigI_cv / a.sigI_cv, a.se_B / a.B)
    a["z_ratio"] = (a.ratio - 1) / a.se_ratio
    ia = nest_info.get("all", {})
    L = ["\n## 4. Delta method against nested sampling, all buses (variant all)\n",
         f"Delta run {n:,} samples ({T['delta_solves']} OPF solves); nested {Bn} × {Rn:,} ({ia.get('solves', '-')} OPF "
         "solves). σ_I with the total-bias control variate; ratio = σ_I / B (B corrected), se by the delta method; "
         "n* = (σ_Q / B)². Per-statistic rows: compare.parquet, delta.parquet; events: events.parquet.\n",
         "| statistics | count | σ_I/B: 5% / 25% / 50% / 75% / 95% | median se of ratio | |z| > 2 / > 3 (ratio vs 1) | "
         "n*: min / 25% / 50% / 75% / max |", "|---|---|---|---|---|---|"]
    for kind, d in a.groupby("kind"):
        qr = np.nanpercentile(d.ratio, [5, 25, 50, 75, 95])
        qn = np.nanpercentile(d.nstar, [0, 25, 50, 75, 100])
        L.append(f"| {kind} | {len(d)} | " + " / ".join(f"{v:.3f}" for v in qr) + f" | {np.nanmedian(d.se_ratio):.3f} | "
                 f"{int((d.z_ratio.abs() > 2).sum())} / {int((d.z_ratio.abs() > 3).sum())} | "
                 + " / ".join(f"{v:.0f}" for v in qn) + " |")
    ext = pd.concat([a.nlargest(5, "z_ratio"), a.nsmallest(3, "z_ratio")])
    L += ["\nExtremes of σ_I/B (largest and smallest z):\n", "| Q | Q(θ0) | B | σ_I CV | σ_I/B | z | n* |",
          "|---|---|---|---|---|---|---|"]
    for _, r_ in ext.iterrows():
        L.append(f"| {r_.q} | {fmt(r_.Q0)} | {fmt(r_.B, r_.se_B)} | {fmt(r_.sigI_cv, r_.se_sigI_cv)} | "
                 f"{r_.ratio:.3f} ± {r_.se_ratio:.3f} | {r_.z_ratio:+.1f} | {r_.nstar:.0f} |")
    dg = delta[delta.group.isin(GROUPS + ("all",))].pivot_table(index="q", columns="group", values="B2")
    share = dg[list(GROUPS)].clip(lower=0).div(dg[list(GROUPS)].clip(lower=0).sum(1), axis=0)
    L += ["\nShare of B² by group over all statistics (median / max):\n", "| group | median | max |", "|---|---|---|"]
    for g in GROUPS:
        L.append(f"| {g} | {share[g].median():.3f} | {share[g].max():.3f} ({share[g].idxmax()}) |")
    if proj is not None and len(proj):
        pb = proj[proj.variant == "bias"].copy()
        pb["gap"] = pb.sigI2 - pb.B2
        pb["explained"] = (pb.beta**2 - 1) * pb.var_l + pb.quad_part
        L += ["\nCurvature split, bias-only draws (curvature_projected.parquet): for statistics with gap σ_I² − B² > 2 se, "
              "the gap against the slope term (β² − 1) Var(ℓ) plus the quadratic term 2c² Var(ℓ)²; 'local added' = "
              "variance the three local bus biases explain beyond ℓ, ℓ².\n"]
        sig = pb[pb.gap > 2 * np.hypot(pb.se_sigI2, pb.se_B2)]
        if len(sig):
            L.append(f"{len(sig)} of {len(pb)} statistics: explained / gap median {np.median(sig.explained / sig.gap):.2f} "
                     f"(range {np.min(sig.explained / sig.gap):.2f} to {np.max(sig.explained / sig.gap):.2f}); local added / "
                     f"gap median {np.nanmedian(sig.local_added / sig.gap):.3f}.")
        else:
            L.append("No statistic has a gap above 2 se.")
    return L


def setup():
    case, net = pglib_case()
    pd0 = case.pd
    loaded = np.flatnonzero(pd0 > 0)
    k = len(loaded)
    P = np.zeros((net.n_bus, k))
    P[loaded, np.arange(k)] = 1.0
    table = Regions(net, pd0, P, {})
    table.add(np.zeros(k))
    bidx = [int(np.flatnonzero(case.bus_ids == b)[0]) for b in BUSES]
    return case, table, bidx, loaded


def make_cache(table, kind):
    """Region look-up for one run: 'walk' (case118_sampling.Walk, default) or 'cache' (Cache, regions tested by count)."""
    return Walk(table) if kind == "walk" else Cache(table)


def lookup(cache, table, x, bidx, offset):
    """Region ids (n,) and LMPs (n, 2) $/MWh at BUSES for errors x (n, k)."""
    reg = cache.assign(x, offset, {})
    return reg, np.array(table.lmp)[reg][:, bidx]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--B", type=int, default=100, help="theta draws (nested)")
    ap.add_argument("--R", type=int, default=1000, help="samples per theta draw (nested)")
    ap.add_argument("--n", type=int, default=None, help="samples of the delta run (default B R)")
    ap.add_argument("--variants", default="all,bias,spread,rho", help="nested runs: groups perturbed")
    ap.add_argument("--nested-variants", default="", help="ny, texas2k: nested (theta draw) runs, comma list of "
                    "bias, spread, tail, skew, all (B draws x R samples each; default none: delta interval only)")
    ap.add_argument("--toy-draws", type=int, default=4000)
    ap.add_argument("--batch", type=int, default=4000)
    ap.add_argument("--bias-model", choices=("equi", "tracked"), default="tracked",
                    help="tracked (default, as the NY/Texas grid cases): Cov(b) = Delta_b^2 C; equi: one-year change")
    ap.add_argument("--tag", default="", help="write to results/case118_nested/<tag>/")
    ap.add_argument("--stats", choices=("full", "short"), default="full")
    ap.add_argument("--delta-b", type=float, default=None,
                    help="tracked bias Delta_b, units of the hour's sd (default: 'b, zones pooled' of nyiso_param_table/tracking.parquet)")
    ap.add_argument("--tracked-rest", action=argparse.BooleanOptionalAction, default=True,
                    help="spread and rho as tracking errors (default; --no-tracked-rest: one-year changes)")
    ap.add_argument("--day-spread", action="store_true",
                    help="with tracked-rest: spread from the whole-day ewma 60 row (delta.parquet), not the single-hour row of the grid cases")
    ap.add_argument("--rho-transfer", choices=("same", "scaled"), default="scaled",
                    help="Delta_z on bus pairs: same as zone pairs, or times a_i a_j (main run)")
    ap.add_argument("--check-draws", type=int, default=2000, help="theta draws for the total-load log-sd check")
    ap.add_argument("--seed", type=int, default=None, help="base seed (default 20261140); all seeds derive from it")
    ap.add_argument("--lookup", choices=("walk", "cache"), default="walk",
                    help="region look-up: walk from the forecast (default) or stored regions tested by count")
    ap.add_argument("--workers", type=int, default=1, help="ny, texas2k: processes for the OPF solves")
    ap.add_argument("--block", type=int, default=None, help="ny, texas2k: samples drawn, solved and reduced at a time (default grid_cases.BLOCK)")
    ap.add_argument("--tail-mean", action="store_true",
                    help="ny, texas2k: also save T = E[lambda | lambda > c] rows (and the inner cov of excess and P) in nested.parquet")
    ap.add_argument("--nug-pairs", type=int, default=None,
                    help="ny, texas2k: paired samples (common random numbers) for the nug slope at nug0 -/+ h, 2 solves each "
                         "(default n // 20; 0: the score estimate only)")
    ap.add_argument("--save-nested-samples", action="store_true",
                    help="ny, texas2k: also write nested_samples.parquet (variant, draw, sample, lmp0, lmp1 float64 $/MWh at the test buses, lmp_up, lmp_dn at "
                         "bus 0, shed_mw), one row per nested sample; no change to the draws or nested.parquet")
    ap.add_argument("--save-inner", action="store_true",
                    help="ny, texas2k: write inner.parquet (variant, draw, sample, lmp, shed_mw, logw = log p_theta/q) of the first bus; theta0 samples are draw -1, logw 0")
    ap.add_argument("--inner-is", action="store_true",
                    help="ny, texas2k nested: importance-sampled inner draws, q_b = alpha p_thetab + (1 - alpha) g_shed (shed proposal at theta0)")
    ap.add_argument("--nu-q", type=float, default=4.0, help="--inner-is: proposal tail index at S (as case118_is_prod --nu-q)")
    ap.add_argument("--is-target", choices=("shed", "tail", "mix", "mix_bus"), default=None,
                    help="--inner-is: proposal g: 'shed' (shed_proposal at theta0) or 'tail' (multivariate t, --nu-q d.o.f., fitted to the theta0 errors with "
                         "lambda > c at any test bus; needs --tail-mean, no extra solves). Default tail with --tail-mean, else shed")
    ap.add_argument("--price-buses", default=None, help="ny, texas2k nested: comma list of test (price) buses, e.g. 7293,7049,7337,6320 (default grid_cases.CASES[case]['buses'])")
    ap.add_argument("--mix-sc", type=float, default=None, help="--is-target mix_bus: component scale in sd of y (default grid_cases.MIXB_SC = 1)")
    ap.add_argument("--mix-scan-iters", type=int, default=None, help="--is-target mix_bus: bisection steps per scan direction (default grid_cases.MIXB_ITERS = 4)")
    ap.add_argument("--is-bus-frac", default=None, help="--is-target mix_bus: comma fractions of the component budget per test bus, e.g. 0.7,0.3 (default equal: "
                                                        "n_j = R - round(alpha R) each, n0 = round(alpha R) shared)")
    ap.add_argument("--tail-clusters", type=int, default=0, help="--is-target tail: K > 1 gives a mixture of K tilts, one per k-means cluster of the whitened theta0 exceeders (seeded by --seed)")
    ap.add_argument("--is-alpha", type=float, default=0.5, help="--inner-is: weight alpha of p_thetab in q_b (w <= 1 / alpha)")
    ap.add_argument("--call-size", type=int, default=10_000,
                    help="nested: samples of consecutive theta draws gathered into one look-up call (at least this many)")
    ap.add_argument("--family", choices=("gauss", "t", "skewt"), default="gauss",
                    help="marginals: Gaussian, or Student-t / Jones-Faddy skew-t joined by a Gaussian copula")
    ap.add_argument("--delta-tail", type=float, default=None, help="Delta of 1/nu (default: shape_tracking_row('tail'))")
    ap.add_argument("--delta-skew", type=float, default=None, help="Delta of g (default: shape_tracking_row('skew'))")
    ap.add_argument("--r-tail", type=float, default=None, help="between-bus correlation of 1/nu changes (default: tracked rbar)")
    ap.add_argument("--r-skew", type=float, default=None, help="between-bus correlation of g changes (default: tracked rbar)")
    ap.add_argument("--delta-s", type=float, default=None, help="spread Delta (log s), overrides the tracked value")
    ap.add_argument("--r-s", type=float, default=None, help="between-bus correlation of spread changes (override)")
    ap.add_argument("--buses", default=None, help="'bus:c,...': E[lambda_bus] and P(lambda_bus > c), $/MWh; or 'all'")
    ap.add_argument("--thresholds", default="", help="with --buses all: 'bus:c,...' fixed thresholds ($/MWh), or "
                    "an earlier run's thresholds.parquet")
    ap.add_argument("--quantile", choices=QUANTILE_NAMES, default=QUANTILE_DEFAULT,
                    help="copula families: method for T_i(z) = F_i^-1(Phi(z)) (lmpsens.quantile)")
    ap.add_argument("--case", choices=("case118", "ny", "texas2k"), default="case118",
                    help="network, dataset fits and bus correlation (ny, texas2k: experiments/grid_cases)")
    ap.add_argument("--corr-pairs", default=None, help="ny, texas2k nested: comma list of 'log_s:inv_nu', 'bias:inv_nu': draws the same-zone errors "
                    "jointly with the measured cross-tracking r (default: per case, CASES['corr_pairs']: ny both pairs, texas2k none; 'none' = independent groups)")
    ap.add_argument("--solver", choices=("monitored", "direct"), default="monitored",
                    help="ny, texas2k: OPF for the samples, lmpsens.monitored.MonitoredOPF (constraint generation) "
                    "or one direct Network.solve each")
    args = ap.parse_args()
    if not args.tracked_rest and (args.day_spread or args.delta_s is not None or args.r_s is not None):
        ap.error("--day-spread, --delta-s and --r-s need tracked-rest (they override the tracked spread)")
    if args.case == "case118" and args.workers > 1:
        ap.error("--workers > 1 is only used for ny and texas2k; case118 runs serially")
    if args.case != "case118":
        from experiments import grid_cases
        set_quantile(args.quantile)
        return grid_cases.nested_main(args)
    global OUT, QNAMES, SEED, GROUPS, BUS_Q, BUSES, STATS, EVENTS
    t0 = time.perf_counter()
    set_quantile(args.quantile)
    t_quantile_build = time.perf_counter() - t0
    if args.seed is not None:
        SEED = args.seed
    if args.tag:
        OUT = OUT / args.tag
    if args.stats == "short":
        QNAMES = ALL_Q[:2]
    all_buses = args.buses == "all"
    if args.buses and not all_buses:
        BUS_Q = [(int(b), float(c)) for b, c in (s.split(":") for s in args.buses.split(","))]
        BUSES = tuple(b for b, _ in BUS_Q)
        STATS = [s_ for j, (b, c) in enumerate(BUS_Q) for s_ in ((f"E[λ{b}]", j, "E", None), (f"P(λ{b}>{c:g})", j, "P", c))]
        QNAMES = [s_[0] for s_ in STATS]
    if all_buses:
        BUSES = tuple(int(b) for b in pglib_case()[0].bus_ids)
    Bn, Rn = args.B, args.R
    n = args.n or Bn * Rn
    variants = args.variants.split(",")
    OUT.mkdir(parents=True, exist_ok=True)
    T = {"quantile": args.quantile, "quantile_build": t_quantile_build}

    inp = nyiso_inputs()
    m = base_model(inp)
    grid_b = args.bias_model == "tracked" and args.delta_b is None
    rc = reference_changes(args.bias_model, args.delta_b, args.tracked_rest, args.rho_transfer, bias_from_grid=grid_b)
    rc_alt = None
    if args.tracked_rest:
        rc_alt = reference_changes(args.bias_model, args.delta_b, True,
                                   "same" if args.rho_transfer == "scaled" else "scaled", bias_from_grid=grid_b)
    for rc_ in [rc] + ([rc_alt] if rc_alt is not None else []):
        apply_grid_model(rc_, grid_b, args.tracked_rest and not args.day_spread)
        if args.delta_s is not None:
            rc_["delta"]["spread"], rc_["delta_se"]["spread"] = args.delta_s, np.nan
        if args.r_s is not None:
            rc_["r"]["spread"], rc_["r_se"]["spread"] = args.r_s, np.nan
    rc["spread_override"] = args.delta_s is not None or args.r_s is not None
    case, table, bidx, loaded = setup()
    assert np.array_equal(case.bus_ids[loaded], inp["bus_ids"])
    sd, R0, a = m["sd"], m["R"], m["a"]
    k = len(sd)
    m["j49"] = int(np.flatnonzero(inp["bus_ids"] == 49)[0])
    C0 = np.outer(sd, sd) * R0
    Sinv = np.linalg.inv(C0)
    m["family"] = args.family
    shape_info = None
    if args.family != "gauss":
        fits, nu_med, g_med = shape_from_fits()
        m["nu"] = np.full(k, nu_med)
        m["g"] = np.full(k, g_med if args.family == "skewt" else 0.0)
        GROUPS = ("bias", "spread", "rho", "tail") + (("skew",) if args.family == "skewt" else ())
        for rc_ in [rc] + ([rc_alt] if rc_alt is not None else []):
            apply_shape_model(rc_, args.delta_tail, args.r_tail, args.delta_skew, args.r_skew)
        shape_info = dict(fits=fits, nu=nu_med, g=float(m["g"][0]),
                          override={"tail": (args.delta_tail, args.r_tail), "skew": (args.delta_skew, args.r_skew)})
    dvecs = delta_vectors(m, rc)
    logsd = implied_logsd(m, rc, rc_alt, args.check_draws) if (args.tracked_rest and args.family == "gauss") else None

    # ---- toy
    t0 = time.perf_counter()
    toy_rows = []
    if args.family == "gauss":
        toy_info = run_toy(m, rc, n, args.toy_draws, Bn, Rn, toy_rows)
        toy = pd.DataFrame(toy_rows)
    T["toy"] = time.perf_counter() - t0
    print(f"toy {T['toy']:.1f} s", flush=True)

    # ---- delta run at theta0
    rng = np.random.default_rng(SEED)
    t0 = time.perf_counter()
    parts, tab0 = None, None
    if args.family == "gauss":
        x = rng.standard_normal((n, k)) @ np.linalg.cholesky(C0).T
    else:
        tab0 = shape_table(m["nu"][:1], m["g"][:1], gradients=True)
        x, z_, T_ = copula_sample(rng.standard_normal((n, k)), 0.0, 1.0, sd, R0, tab0)
        parts = copula_score_parts(z_, T_, R0, m["nu"], m["g"], tab0.dF_over_phi(z_))
        del z_, T_
    scorer = make_scorer(m, x, Sinv, parts)
    T["delta_sample"] = time.perf_counter() - t0
    cache = make_cache(table, args.lookup)
    regs, lmps = [], []
    chunk = args.call_size if args.lookup == "walk" else 20000
    for lo in range(0, n, chunk):
        r_, l_ = lookup(cache, table, x[lo:lo + chunk], bidx, lo)
        regs.append(r_), lmps.append(l_)
    reg0, lmp0 = np.concatenate(regs), np.vstack(lmps)
    T["lookup"], T["call_size"] = args.lookup, args.call_size
    T["delta_solves"], T["delta_t_solve"], T["delta_t_lookup"] = len(cache.t_solve), float(np.sum(cache.t_solve)), cache.t_lookup
    solve_logs = [solve_log(cache, "delta")]
    if all_buses:
        fixed = ({} if args.thresholds.endswith(".parquet") else
                 {int(b_): float(c_) for b_, c_ in (s_.split(":") for s_ in args.thresholds.split(",") if s_)})
        if args.thresholds.endswith(".parquet"):  # per-bus thresholds of an earlier run, in its event order
            th = pd.read_parquet(args.thresholds)
            fixed = dict(zip(th.bus.astype(int), th.c.astype(float)))
        STATS, EVENTS, THR = all_bus_stats(lmp0, reg0, np.array(BUSES), fixed)
        QNAMES = [s_[0] for s_ in STATS]
        EVENTS.to_parquet(OUT / "events.parquet", index=False)
        THR.to_parquet(OUT / "thresholds.parquet", index=False)
        print(f"all buses: {sum(s_[2] == 'E' for s_ in STATS)} moving buses, {len(EVENTS)} distinct P events", flush=True)
    f = statistics(lmp0)
    Qn = len(QNAMES)
    Q0, sigma_Q = f.mean(0), f.std(0, ddof=1)
    fc = (f - Q0) * n / (n - 1)
    t0 = time.perf_counter()
    bands = {g: group_band(g, x, n, fc, m, rc, Sinv, dvecs, args.batch, scorer) for g in GROUPS}
    # comparison only: spread changes with Cov(s) = Delta_s^2 C instead of equicorrelated
    bands_extra = {"spread_C": band_cov(lambda lo, hi: scorer("spread", lo, hi), n, fc,
                                        rc["delta"]["spread"] ** 2 * R0, args.batch)}
    if rc_alt is not None:  # rho under the other bus-pair transfer of Delta_z
        bands_extra["rho_alt"] = band(lambda lo, hi: scorer("rho", lo, hi), n, fc,
                                      rho_delta_vector(m, rc_alt), rc_alt["r"]["rho"], args.batch)
    pool = all_band(x, n, fc, m, rc, Sinv, dvecs, args.batch, scorer)
    T["delta_band"] = time.perf_counter() - t0
    print(f"delta run: {n} samples, {T['delta_solves']} solves, interval {T['delta_band']:.1f} s", flush=True)
    drows = []
    for qi, q in enumerate(QNAMES):
        for g in GROUPS:
            b_ = bands[g]
            drows.append(dict(q=q, group=g, r=rc["r"][g], B_naive=b_["B_naive"][qi], B=b_["B"][qi], B2=b_["B2"][qi],
                              se_B2=b_["se_B2"][qi], se_B=b_["se_B"][qi], noise=b_["noise"][qi], G=b_["G"][qi],
                              se_G=b_["se_G"][qi], Q0=Q0[qi], sigma_Q=sigma_Q[qi]))
        B2, B2n, se2 = pool["B2"][qi], pool["B2_naive"][qi], pool["se_B2"][qi]
        Bc = np.sqrt(max(B2, 0))
        for g, b_ in bands_extra.items():
            drows.append(dict(q=q, group=g, r=np.nan, B_naive=b_["B_naive"][qi], B=b_["B"][qi], B2=b_["B2"][qi],
                              se_B2=b_["se_B2"][qi], se_B=b_["se_B"][qi], noise=b_["noise"][qi], G=np.nan,
                              se_G=np.nan, Q0=Q0[qi], sigma_Q=sigma_Q[qi]))
        drows.append(dict(q=q, group="all", r=np.nan, B_naive=np.sqrt(B2n), B=Bc, B2=B2, se_B2=se2,
                          se_B=se2 / (2 * Bc) if Bc > 0 else np.nan, noise=pool["noise"][qi],
                          G=np.nan, se_G=np.nan, Q0=Q0[qi], sigma_Q=sigma_Q[qi]))
    delta = pd.DataFrame(drows)
    pd.DataFrame({"sample": np.arange(n), "region": reg0, **({f"lmp_{b}": lmp0[:, j] for j, b in enumerate(BUSES)}
                                                           if len(BUSES) <= 10 else {})}).to_parquet(
        OUT / "delta_samples.parquet", index=False)
    if args.family != "gauss":
        t0 = time.perf_counter()
        toy_info = run_toy_copula(m, rc, x[:, m["j49"]], scorer, Sinv, dvecs, args.toy_draws, Bn, Rn, toy_rows,
                                  args.batch)
        toy = pd.DataFrame(toy_rows)
        T["toy"] = time.perf_counter() - t0
        print(f"toy {T['toy']:.1f} s", flush=True)
    del x, parts, scorer

    # ---- nested
    nest_rows, samp_rows, draw_rows, nest_info = [], [], [], {}
    iu = np.triu_indices(k, 1)
    for v_i, var in enumerate(variants):
        groups = GROUPS if var == "all" else ("rho",) if var == "rho_alt" else (var,)
        t0 = time.perf_counter()
        dinfo = {}
        draws, rej = draw_theta(np.random.default_rng(SEED + 100 + v_i), m, rc_alt if var == "rho_alt" else rc,
                                groups, Bn, dinfo)
        shape_moves = any(g_ in groups for g_ in ("tail", "skew"))
        t_draw = time.perf_counter() - t0
        rng_x = np.random.default_rng(SEED + 200 + v_i)
        cache = make_cache(table, args.lookup)
        t_samp = 0.0
        Qbar, s2 = np.empty((Bn, Qn)), np.empty((Bn, Qn))
        pending = []  # (draw index, theta draw, errors) gathered until one look-up call holds >= call_size samples

        def flush():
            reg_all, lmp_all = lookup(cache, table, np.vstack([p_[2] for p_ in pending]), bidx, pending[0][0] * Rn)
            for pi_, (bi, (b, s, R, nu_d, g_d), _) in enumerate(pending):
                reg, lmp = reg_all[pi_ * Rn:(pi_ + 1) * Rn], lmp_all[pi_ * Rn:(pi_ + 1) * Rn]
                fb = statistics(lmp)
                Qbar[bi], s2[bi] = fb.mean(0), fb.var(0, ddof=1)
                for qi, q in enumerate(QNAMES):
                    nest_rows.append(dict(variant=var, draw=bi, q=q, Qbar=Qbar[bi, qi], s2=s2[bi, qi], R=Rn))
                samp_rows.append(pd.DataFrame({"variant": var, "draw": bi, "sample": np.arange(Rn), "region": reg,
                                               **({f"lmp_{b_}": lmp[:, j_] for j_, b_ in enumerate(BUSES)}
                                                  if len(BUSES) <= 10 else {})}))
                ss = s * sd
                dR = R[iu] - R0[iu]
                draw_rows.append(dict(variant=var, draw=bi, b_mean=b.mean(), s_mean=s.mean(), drho_rms=np.sqrt((dR**2).mean()),
                                      min_eig=float(np.linalg.eigvalsh(R).min()),
                                      total_sd=float(np.sqrt((np.outer(ss, ss) * R).sum())), total_bias=float((b * sd).sum()),
                                      inv_nu_mean=float(np.mean(1 / nu_d)) if nu_d is not None else np.nan,
                                      g_mean=float(np.mean(g_d)) if g_d is not None else np.nan,
                                      **{f"b_{int(inp['bus_ids'][i])}": b[i] for i in range(k)},
                                      **{f"s_{int(inp['bus_ids'][i])}": s[i] for i in range(k)}))
            done = pending[-1][0] + 1
            pending.clear()
            # rows so far (the first rows of nested.parquet), via a rename so a kill mid-write leaves the last version
            pd.DataFrame(nest_rows).to_parquet(OUT / "nested_partial.tmp", index=False)
            (OUT / "nested_partial.tmp").replace(OUT / "nested_partial.parquet")
            el = time.perf_counter() - t0
            print(f"nested {var}: draws {done}/{Bn}, {len(cache.t_solve)} solves, {el:.0f} s, ETA {el * (Bn - done) / done:.0f} s",
                  flush=True)

        for bi, (b, s, R, nu_d, g_d) in enumerate(draws):
            ts = time.perf_counter()
            ss = s * sd
            if args.family == "gauss":
                xb = b * sd + rng_x.standard_normal((Rn, k)) @ np.linalg.cholesky(np.outer(ss, ss) * R).T
            else:
                tab = shape_table(nu_d, g_d) if shape_moves else tab0
                xb = copula_sample(rng_x.standard_normal((Rn, k)), b, s, sd, R, tab)[0]
            t_samp += time.perf_counter() - ts
            pending.append((bi, (b, s, R, nu_d, g_d), xb))
            if len(pending) * Rn >= args.call_size or bi == len(draws) - 1:
                flush()
        solve_logs.append(solve_log(cache, f"nested {var}"))
        nest_info[var] = dict(rejected=rej, clipped=dinfo.get("clipped", 0), solves=len(cache.t_solve), t_solve=float(np.sum(cache.t_solve)),
                              t_lookup=cache.t_lookup, t_sample=t_samp, t_draw=t_draw,
                              t_total=time.perf_counter() - t0, seed_theta=SEED + 100 + v_i, seed_x=SEED + 200 + v_i,
                              lookup=args.lookup, call_size=args.call_size)
        print(f"nested {var}: {Bn} x {Rn}, rejected {rej}, {nest_info[var]['solves']} solves, "
              f"{nest_info[var]['t_total']:.1f} s", flush=True)
    nested = pd.DataFrame(nest_rows)
    nested.to_parquet(OUT / "nested.parquet", index=False)
    (OUT / "nested_partial.parquet").unlink(missing_ok=True)
    pd.concat(samp_rows, ignore_index=True).to_parquet(OUT / "nested_samples.parquet", index=False)
    pd.DataFrame(draw_rows).to_parquet(OUT / "draws.parquet", index=False)
    pd.concat(solve_logs, ignore_index=True).to_parquet(OUT / "solve_log.parquet", index=False)
    delta.to_parquet(OUT / "delta.parquet", index=False)
    rc_record(rc, args.family).to_parquet(OUT / "rc.parquet", index=False)
    toy.to_parquet(OUT / "toy.parquet", index=False)
    base = pd.DataFrame({"bus": inp["bus_ids"], "load_mw": inp["pd"], "sd_mw": sd, "sd_pct": 100 * sd / inp["pd"], "a": a})
    base.to_parquet(OUT / "base.parquet", index=False)

    # ---- comparison
    cmp_rows = []
    Vt = total_bias_var(m, rc)
    dtab = pd.DataFrame(draw_rows)
    for v_i, var in enumerate(variants):
        nv = nested[nested.variant == var]
        Qb = np.column_stack([nv[nv.q == q].sort_values("draw").Qbar.to_numpy() for q in QNAMES])
        S2 = np.column_stack([nv[nv.q == q].sort_values("draw").s2.to_numpy() for q in QNAMES])
        v, se_v, sig, se_sig = nested_variance(Qb, S2, Rn)
        EQ, se_EQ = Qb.mean(0), Qb.std(0, ddof=1) / np.sqrt(Bn)
        tb = dtab[dtab.variant == var].sort_values("draw").total_bias.to_numpy()
        if var in ("all", "bias"):
            cv = nested_cv(Qb, S2, Rn, tb, Vt, np.random.default_rng(SEED + 300 + v_i))
        else:
            cv = [np.full(len(QNAMES), np.nan)] * 6
        for qi, q in enumerate(QNAMES):
            d = delta[(delta.q == q) & (delta.group == var)].iloc[0]
            cmp_rows.append(dict(variant=var, q=q, Q0=Q0[qi], se_Q0=sigma_Q[qi] / np.sqrt(n), sigma_Q=sigma_Q[qi],
                                 B_naive=d.B_naive, B=d.B, se_B=d.se_B, B2=d.B2, se_B2=d.se_B2,
                                 sigI2=v[qi], se_sigI2=se_v[qi], sigI=sig[qi], se_sigI=se_sig[qi],
                                 EQ=EQ[qi], se_EQ=se_EQ[qi], within=S2[:, qi].mean() / Rn,
                                 sigI2_cv=cv[0][qi], se_sigI2_cv=cv[1][qi], sigI_cv=cv[2][qi], se_sigI_cv=cv[3][qi],
                                 beta_cv=cv[4][qi], corr_t=cv[5][qi], t_sd_sample=tb.std(ddof=1),
                                 t_sd_exact=np.sqrt(Vt)))
    cmp = pd.DataFrame(cmp_rows)
    with np.errstate(divide="ignore"):
        for col, src in (("nstar_naive", "B_naive"), ("nstar", "B"), ("nstar_nested", "sigI"),
                         ("nstar_cv", "sigI_cv")):
            cmp[col] = np.where(cmp[src] > 0, (cmp.sigma_Q / cmp[src]) ** 2, np.inf)
    cmp["z_B2"] = (cmp.B2 - cmp.sigI2) / np.sqrt(cmp.se_B2**2 + cmp.se_sigI2**2)
    cmp["z_B2_cv"] = (cmp.B2 - cmp.sigI2_cv) / np.sqrt(cmp.se_B2**2 + cmp.se_sigI2_cv**2)
    cmp.to_parquet(OUT / "compare.parquet", index=False)
    # curvature of Qbar_b in the total bias, against the delta method's slope on t
    sd_ = m["sd"]
    if rc["bias_cov"] == "C":
        covb = rc["delta"]["bias"] ** 2 * R0
    else:
        rb = rc["r"]["bias"]
        covb = rc["delta"]["bias"] ** 2 * ((1 - rb) * np.eye(k) + rb)
    g_b = bands["bias"]["g"] if rc["bias_cov"] == "C" else bands["bias"]["g"] / rc["delta"]["bias"]
    beta_delta = (g_b.T @ covb @ sd_) / Vt  # (Q,) slope of the linearised Q on t
    curv = curvature_table(cmp, nested, dtab, variants, Vt, beta_delta, delta)
    curv.to_parquet(OUT / "curvature.parquet", index=False)
    local = None
    selp = ROOT / "results" / "case118_buses" / "selection.parquet"
    if STATS is not None and selp.exists():
        sel = pd.read_parquet(selp).set_index("bus")
        local = {}
        for q, j, _, _ in STATS:
            b_ = BUSES[j]
            if b_ in sel.index and isinstance(sel.loc[b_, "best3"], str):
                local[q] = [int(v) for v in sel.loc[b_, "best3"].split(",")]
    g_sp = bands["spread"]["g"] / rc["delta"]["spread"]  # per unit log s (band scales by Delta)
    proj = projected_curvature(cmp, nested, dtab, variants, inp["bus_ids"], sd, R0, rc, g_b, g_sp, delta, local)
    proj.to_parquet(OUT / "curvature_projected.parquet", index=False)
    pd.DataFrame(g_b, columns=QNAMES).assign(bus=inp["bus_ids"]).to_parquet(OUT / "bias_gradient.parquet", index=False)
    if logsd is not None:
        logsd.to_parquet(OUT / "logsd_check.parquet", index=False)
    # region table: region id -> LMP at all buses ($/MWh); with the saved region ids it gives every price of every sample
    pd.DataFrame(np.array(table.lmp), columns=[f"lmp_{int(b_)}" for b_ in case.bus_ids]).assign(
        region=np.arange(len(table.lmp)), basis_rows=[i_["rows"] for i_ in table.info]).to_parquet(
        OUT / "regions.parquet", index=False)
    write_summary(inp, m, rc, n, Bn, Rn, variants, cmp, delta, toy, toy_info, nest_info, T, sigma_Q, Q0, logsd, rc_alt,
                  curv, shape_info, proj)


def fmt(v, s=None, d=3):
    if v is None or not np.isfinite(v):
        return "-"
    a_ = f"{v:.{d}g}" if (abs(v) < 1e-2 and v != 0) else f"{v:.{d + 1}g}" if abs(v) < 100 else f"{v:.1f}"
    return a_ if s is None or not np.isfinite(s) else f"{a_} ± {s:.2g}"


def nst(v):
    return "∞" if not np.isfinite(v) else f"{v:.2g}"


def write_summary(inp, m, rc, n, Bn, Rn, variants, cmp, delta, toy, toy_info, nest_info, T, sigma_Q, Q0, logsd=None,
                  rc_alt=None, curv=None, shape_info=None, proj=None):
    sd, L, R0, a = m["sd"], inp["pd"], m["R"], m["a"]
    k = len(sd)
    iu = np.triu_indices(k, 1)
    C0 = np.outer(sd, sd) * R0
    pct = 100 * sd / L
    ratio = inp["zone_sd_frac"] / np.sqrt(1 + inp["kappa"] / inp["zone_load"])
    ref = _reference_changes()
    td, tz = tracked_rest_rows() if rc["rho_model"] != "indep" else (None, None)
    dv = delta_vectors(m, rc)
    Lines = [
        "# Delta-method interval against nested sampling, PGLib IEEE 118-bus, Gaussian errors\n",
        f"Case: PGLib-OPF {PGLIB_TAG} pglib_opf_case118_ieee.m, linear costs, VOLL and spill 1000 $/MWh, forecast = case Pd "
        f"({L.sum():.0f} MW), all {k} loaded buses uncertain. Price regions (LP bases) cached as in case118_sampling; one OPF "
        "solve per cache miss. Prices in $/MWh, loads and errors in MW. Statistics Q: " + ", ".join(QNAMES) + ". "
        f"Bias model: {'tracked (Cov(b) = Δ_b² C), Δ_b = ' + format(rc['delta']['bias'], '.4f') + ' (' + rc.get('bias_source', 'given') + ')' if rc['bias_cov'] == 'C' else 'equicorrelated one-year change'}. "
        "Seeds (np.random.default_rng): delta run "
        f"{SEED}; toy {SEED + 10} (samples), {SEED + 11} (closed-form θ draws), {SEED + 12} / {SEED + 13} (toy nested θ / x), {SEED + 14} (toy control-variate bootstrap); "
        f"nested θ draws and inner samples per variant in the timing table; control-variate bootstrap {SEED + 300}+v "
        "(v = variant index, 2000 replicates). "
        f"Budgets: delta run n = {n:,} samples at θ0; nested B = {Bn} θ draws × R = {Rn:,} samples per variant.\n",
        "## 1. Base error model\n",
        "Bias 0. Correlation ρ_ij = exp(−d_ij/ℓ) a_i a_j, a_i² = 1/(1 + κ/L_i); exponential/size1 fit from "
        f"results/nyiso_distance (ℓ = {inp['ell']:.0f} km, κ = {inp['kappa']:.0f} MW); d = Thevenin distance scaled so the "
        f"largest load-bus distance is {inp['span']:.0f} km; L_i = bus Pd (MW). Per-bus sd_i = s0 L_i sqrt(1 + κ/L_i), "
        "s0 = median over the 11 NYISO zones of (zone sd / zone mean load) / sqrt(1 + κ/L_zone), zone sd whole-record "
        "(results/nyiso_errors stats.parquet, sd_pct), zone loads from results/nyiso_distance zone_load.parquet.\n",
        "| zone | load (MW) | sd / load | / sqrt(1 + κ/L) |", "|---|---|---|---|"]
    for z_, l_, s_, r_ in zip(inp["zone"], inp["zone_load"], inp["zone_sd_frac"], ratio):
        Lines.append(f"| {z_} | {l_:.0f} | {100 * s_:.2f}% | {100 * r_:.2f}% |")
    tot = np.sqrt(C0.sum())
    Vt = total_bias_var(m, rc)
    if rc["bias_cov"] == "C":
        hb = hour_bias_tracking()
        if "bias_source" in rc:
            src_b = ("single-hour tracking error of the bias, zones pooled, in the hour's sd (NY/Texas grid-case value): "
                     + rc["bias_source"])
        elif np.isnan(rc["delta_se"]["bias"]):
            src_b = (f"set by --delta-b (for reference, single-hour tracking, results/nyiso_bias_hour/hour_delta.parquet, (h) hour "
                     f"curve+kernel e30 b=1 pooled over 24 h: zones {hb[0]:.3f}, NYCA {hb[1]:.3f} in the hour's sd)")
        else:
            src_b = ("operator tracking the bias (curve + 30-day EWMA), NYCA own Δ at constant scale "
                     "(results/nyiso_bias_tracking/summary.md)")
        bias_row = (f"| bias b_i (μ_i = b_i sd_i, sd units) | {k} | {rc['delta']['bias']:.3f} ± {rc['delta_se']['bias']:.3f} | "
                    f"Cov(b) = Δ_b² C (base error correlation) | {src_b} | bias errors correlate like the hourly "
                    "errors (same source, per-pair ratio about 1.0–1.1) | Cov Δ² D C D |")
    else:
        bias_row = (f"| bias b_i (μ_i = b_i sd_i, sd units) | {k} | {rc['delta']['bias']:.3f} ± {rc['delta_se']['bias']:.3f} | "
                    f"{rc['r']['bias']:.3f} ± {rc['r_se']['bias']:.3f} | one-year change sd of b, season cells, pooled over "
                    "zones | between-zone corr of month-year departures of b | "
                    f"Δ {ref['delta']['bias']:.2f}, r {ref['r']['bias']:.2f} |")
    old_rows = [
            f"| spread s_i (multiplier on sd_i, base 1) | {k} | {rc['delta']['spread']:.3f} ± {rc['delta_se']['spread']:.3f} | "
            f"{rc['r']['spread']:.3f} ± {rc['r_se']['spread']:.3f} | one-year change sd of log s, same | same, log s | "
            f"Δ {ref['delta']['spread']:.2f}, r {ref['r']['spread']:.2f} |",
            f"| correlation ρ_ij (i < j) | {len(iu[0])} | {rc['delta']['rho']:.3f} ± {rc['delta_se']['rho']:.3f} × a_i a_j "
            f"({dv['rho'].min():.4f} to {dv['rho'].max():.4f}) | 0 (independent pairs) | one-year change sd of zone-pair ρ | "
            f"assumed | Δ {ref['delta']['rho']:.2f} a_i a_j, independent |",
            "\nΔ sources: results/nyiso_params/step_sizes.parquet (grouping season, block all, unit pooled); r: "
            "departure_corr.parquet (kind zones). case118_sensitivity.py reads the same season rows through season_steps(). "
            + _separability_text() + "; this script does not use the 1/ν step (tail and skew steps: nyiso_shape_tracking). Mismatches and assumptions:\n",
            f"- Δ_s: the source is the change in log s ({rc['delta']['spread']:.3f}); used as the sd of the multiplier s, equal to "
            "first order at s = 1.",
            f"- Δ_ρ: the season value is {rc['delta']['rho']:.2f} (correlation units, one-year change, pooled).",
            "- r for bias and spread: the source is the between-zone correlation of month-year *departures* from the seasonal "
            "curve, not of one-year *changes*, which params.py does not give (as case118_sensitivity already notes).",
            "- Δ_ρ: measured on NYISO zone pairs, whose own a_i a_j is 0.66 to 0.92; scaling it by the bus a_i a_j "
            f"({(a[iu[0]] * a[iu[1]]).min():.4f} to {(a[iu[0]] * a[iu[1]]).max():.3f}) assumes the change attenuates like the "
            "correlation itself (assumption, not measured).",
            "- ρ pair changes independent: an assumption. params.py reports "
            f"{departure_value('annual_units', 'rho'):.2f} for the annual-mean ρ departures (departure_corr.parquet, annual_units, rho), so NYISO ρ changes are far from independent "
            "between pairs; with r_ρ = that value the ρ group would add r_ρ (Σ g_j)² instead of ~0.",
    ]
    if rc["rho_model"] != "indep":
        same_alt = rc_alt is not None and rc_alt["rho_model"] == "fisher_same"
        hp = hour_spread_tracking() if rc.get("spread_override") else None
        tracked_rows = [
            f"| spread log s_i | {k} | {rc['delta']['spread']:.3f} ± {rc['delta_se']['spread']:.3f} | "
            f"{rc['r']['spread']:.3f} ± {rc['r_se']['spread']:.3f} (equicorrelated) | "
            + (f"command line: single-hour tracking error of log s (results/nyiso_spread_tracking/hour_pooled.parquet, hour "
               f"targets pooled over 24 h, block ewma 60: zones {hp.zones:.3f} ± {hp.zones_se:.3f}, rbar {hp.rbar:.3f} ± "
               f"{hp.rbar_se:.3f}; log s unitless) | "
               "same | " if rc.get("spread_override") else
               ("single-hour tracking error of log s, block ewma 60, zones pooled (results/nyiso_spread_tracking hour_pooled.parquet; "
                "grid-case value)" if rc["delta"]["spread"] != float(td.delta) else
                "tracking error of log s, ewma 60, target (i), zones pooled (results/nyiso_spread_tracking delta.parquet)")
               + " | pooled rbar, same; pair correlations show no distance or size dependence | ")
            + f"whole-day ewma 60 row: Δ_s {td.delta:.2f}, r {td.rbar:.2f} |",
            f"| correlation, Fisher z_ij (i < j) | {len(iu[0])} | Δ_z = {rc['delta']['rho']:.3f} ± {rc['delta_se']['rho']:.3f}"
            f" ({rc['rho_model'].split('_')[1]}: δρ sd {dv['rho'].min():.4f} to {dv['rho'].max():.4f}) | "
            f"{rc['r']['rho']:.3f} ± {rc['r_se']['rho']:.3f} between pairs (shared factor) | tracking error of zone-pair "
            "Fisher z, curve+ewma 90, target (i) (rho_delta.parquet; "
            f"{rc['delta_rho_corr_units']:.3f} in correlation units) | rbar, same | "
            f"Δ_z {tz.delta_z:.3f}, c {tz.rbar:.2f} |",
            "\nAssumptions and mismatches:\n",
            "- Spread is log s_i (draws s = exp(δ)); at θ0 its score equals that of the multiplier s.",
            "- ρ: δz_ij = Δ_z,ij (sqrt(1 − c) e_ij + sqrt(c) f), f shared by all pairs; draws ρ = tanh(atanh ρ0 + δz), "
            "the delta method uses δρ = (1 − ρ0²) δz.",
            "- Bus-pair transfer of Δ_z (zone pairs have ρ about 0.3–0.6, bus pairs about 0.03): 'scaled' multiplies Δ_z "
            "by a_i a_j (the change attenuates with bus size like ρ itself); 'same' keeps Δ_z on every bus pair. Main run: "
            f"{rc['rho_model'].split('_')[1]}; B under the other is the rho_alt row."
            + (" Under 'same' no draw is positive definite (the 4851 independent parts, sd about 0.1 each, alone give a "
               "random matrix with spectral radius near 2), so it cannot be nested and is reported by the delta method only."
               if same_alt else ""),
            "- Spread–ρ cross term: results/nyiso_spread_tracking keeps only its NYCA aggregate (gap_linear.parquet, 'cross'), "
            "not the per-pair covariances of the spread and Fisher-z tracking errors (the joint Σ is not saved), so the run "
            "has spread and ρ independent. In the NYCA linearisation the cross term is "
            "0.00255 of the 0.01157 total Δ² (22%; summary 'Closing the NYCA spread gap').",
        ]
    Lines += [
        f"\n**s0 = {100 * m['s0']:.3f}%** (median of the last column). Per-bus sd: {sd.min():.2f} to {sd.max():.2f} MW; "
        f"{pct.min():.1f}% to {pct.max():.1f}% of the bus load (median {np.median(pct):.1f}%; the smallest buses have the "
        f"largest relative sd). a_i {a.min():.2f} to {a.max():.2f}; off-diagonal ρ_ij mean {R0[iu].mean():.3f}, max "
        f"{R0[iu].max():.3f}; smallest eigenvalue of the correlation matrix {np.linalg.eigvalsh(R0).min():.3f}. "
        f"**Total-load sd {tot:.1f} MW** ({100 * tot / L.sum():.2f}% of {L.sum():.0f} MW; {np.sqrt((sd**2).sum()):.1f} MW "
        "if the buses were independent).\n",
        "## 2. Parameters θ and Σ_θ\n",
        "| group | parameters | Δ (used) | change correlation r | source of Δ | source of r | reference value |",
        "|---|---|---|---|---|---|---|",
        bias_row,
        *(old_rows if rc["rho_model"] == "indep" else tracked_rows),
        f"- Groups independent of each other (the NYISO b – log s correlation {departure_value('params_annual', 'b', 'log_s'):.2f} "
        "(departure_corr.parquet, params_annual) is ignored).",
        "- θ draws are Gaussian, rejected and redrawn if any s_i ≤ 0 or the correlation matrix is not positive definite.",
        f"\nTotal bias t = Σ_i b_i sd_i (MW): exact sd {np.sqrt(Vt):.2f} MW; over the total-load error sd {tot:.2f} MW that is "
        f"{np.sqrt(Vt) / tot:.4f}" + (f" (= Δ_b = {rc['delta']['bias']:.3f}, as it must be when Cov(b) = Δ_b² C)."
                                       if rc["bias_cov"] == "C" else ".") + "\n",
    ]

    if shape_info is not None:
        fam = "Student-t (g = 0)" if m["family"] == "t" else "Jones-Faddy skew-t"
        Lines += ["## 2c. Marginal shape and its parameters\n",
                  f"Family: {fam} marginals, Gaussian copula with correlation C (the base correlation above); each bus "
                  "error standardised to mean b_i sd_i and sd s_i sd_i (lmpsens.distributions.GaussianCopulaSkewT). "
                  "Per-zone skew-t fits, whole record (results/nyiso_params/fits_families.parquet, family skewt), by "
                  "zone mean load:\n",
                  "| zone | load (MW) | ν | g | 1/ν_L | 1/ν_R | skewness |", "|---|---|---|---|---|---|---|"]
        fz = shape_info["fits"].sort_values("load_mw")
        for zn, r_ in fz.iterrows():
            Lines.append(f"| {zn} | {r_.load_mw:.0f} | {r_.nu:.2f} | {r_.g:+.4f} | {r_.inv_nu_L:.3f} | {r_.inv_nu_R:.3f} | "
                         f"{r_.skewness:+.3f} |")
        rs_nu = scipy.stats.spearmanr(fz.load_mw, 1 / fz.nu)[0]
        rs_g = scipy.stats.spearmanr(fz.load_mw, fz.g)[0]
        Lines += [f"\nNo size dependence is evident (Spearman rank correlation with zone load: 1/ν {rs_nu:+.2f}, g "
                  f"{rs_g:+.2f}; 11 zones), so every bus takes the zone medians: **ν = {shape_info['nu']:.3f}"
                  + (f", g = {shape_info['g']:+.5f}**" if m["family"] == "skewt" else "**, g = 0 (Student-t)")
                  + " (the medians of ν and g come from different zones).\n",
                  "| group | parameters | Δ (used) | change correlation r | source |", "|---|---|---|---|---|"]
        for grp, lab in (("tail", "tail weight 1/ν_i"), ("skew", "skew g_i")):
            if grp not in GROUPS:
                continue
            est_, sr = shape_tracking_row(grp)
            ov = any(v is not None for v in shape_info["override"][grp])
            src = (f"results/nyiso_shape_tracking/delta.parquet, {est_}, target (ii), zones {sr.delta:.4f} ± "
                   f"{sr.se_delta:.4f}, rbar {sr.rbar:.2f} ± {sr.rbar_se:.2f}" + ("; **overridden on the command line**" if ov else ""))
            Lines.append(f"| {lab} | {k} | {rc['delta'][grp]:.4f} | {rc['r'][grp]:.2f} | {src} |")
        Lines += ["\nDraws: 1/ν_i and g_i Gaussian around the base, then clipped so 1/ν_L, 1/ν_R ∈ [0.002, 0.45] "
                  "(clipped bus-values counted in the timing table). Scores at θ0 in closed form "
                  "(`copula_score_parts`, checked against GaussianCopulaSkewT.scores and central differences in "
                  f"tests/test_case118_nested.py); quantiles T_i(z) by the '{QUANTILE.name}' method of lmpsens.quantile "
                  "(accuracy and timing of the methods in results/jf_quantile/summary.md), dF/d(a, b) from a cubic "
                  "spline in the normal score (`QuantileTable`). The total-load log-sd check (2b) is Gaussian-only and "
                  "is not run.\n"]
    if logsd is not None:
        Lines += ["## 2b. Implied uncertainty of the total-load log sd\n",
                  "δ log sd_T from the spread and ρ changes, linearised (exact under Σ_θ) and from θ draws "
                  "(sd of log sd_T(θ) − log sd_T(θ0), no positive-definiteness rejection; fraction PD shown). No spread–ρ "
                  "cross term. NYCA reference: own Δ_s and its linearised parts (spread, ρ, cross) are in "
                  "results/nyiso_spread_tracking/summary.md.\n",
                  "| ρ transfer | part | linearised | from draws | share of Δ² (linearised) | fraction PD |",
                  "|---|---|---|---|---|---|"]
        for tr_, d_ in logsd.groupby("transfer", sort=False):
            tot2 = d_[d_.part == "spread+rho"].linear.iloc[0] ** 2
            for _, r_ in d_.iterrows():
                Lines.append(f"| {tr_.split('_')[1]} | {r_.part} | {r_.linear:.4f} | {fmt(r_.draws, r_.draws_se)} | "
                             f"{r_.linear**2 / tot2:.2f} | {r_.frac_pd:.2f} |")
        Lines.append("")

    # toy
    Lines += ["## 3. Toy check (no OPF): noise correction and nested estimator against closed forms\n",
              (f"Same base model; f = 1{{w·x > c}} has closed-form Q(θ) and gradient (`toy_exact`, checked by finite "
               f"differences in tests/test_case118_nested.py). LR on n = {n:,} samples at θ0. "
               if m.get("family", "gauss") == "gauss" else
               f"Bus 49's marginal is a 1-D {m['family']}: Q(θ) = P(x49 > c) and its gradient in (b, log s, 1/ν, g) "
               "in closed form from SkewT.cdf / cdf_grad (`toy_exact_marginal`, finite-difference test), B exact = "
               f"Δ |∂Q/∂θ_49| per group. LR on the delta run's n = {n:,} samples at θ0; the θ draws for σ_I move "
               "only the shape groups (ρ does not move the marginal). ") +
              f"For the bus-49 marginal the true "
              "gradient is 0 in every ρ_ij and in b_i, s_i of the other 98 buses, so B_naive there is pure noise floor. "
              "z = (B² − B_exact²)/se(B²).\n",
              "| statistic | group | Q | B exact | B naive | B corrected | z |", "|---|---|---|---|---|---|---|"]
    for _, r_ in toy.iterrows():
        z = (r_.B2 - r_.B_exact**2) / r_.se_B2
        Lines.append(f"| {r_.stat} | {r_.group} | {r_.Q_exact:.4f} | {fmt(r_.B_exact)} | {fmt(r_.B_naive)} | "
                     f"{fmt(r_.B)} | {z:+.2f} |")
    Lines += [f"\nσ_I for the toy: closed form over {toy_info['n_draw']:,} θ draws (rejected {toy_info['rejected_closed']}), "
              f"nested estimate B = {Bn} × R = {Rn:,} (rejected {toy_info['rejected_nested']}), and the exact delta-method B.\n",
              "σ_I CV: control variate on the draw's total bias (exact variance), corr(Q̄_b, t_b) in the last column.\n",
              "| statistic | σ_I closed form | σ_I nested | σ_I nested CV | B exact (delta) | E_θ[Q] − Q(θ0) | corr(Q̄, t) |",
              "|---|---|---|---|---|---|---|"]
    for _, r_ in toy[toy.group == "all"].iterrows():
        Lines.append(f"| {r_.stat} | {fmt(r_.sigI_closed, r_.sigI_closed_se)} | {fmt(r_.sigI_nested, r_.sigI_nested_se)} | "
                     f"{fmt(r_.sigI_cv, r_.sigI_cv_se)} | {fmt(r_.B_exact)} | {r_.EQ_closed - r_.Q_exact:+.4f} | "
                     f"{r_.corr_t:.2f} |")

    compact = len(QNAMES) > 30
    if compact:
        Lines += compact_section(cmp, delta, proj, n, Bn, Rn, T, nest_info)
    else:
        # main
        ia = nest_info.get("all", {})
        Lines += ["\n## 4. Delta method against nested sampling (all parameters)\n",
                  f"Q, σ_Q (per-sample sd) at θ0 from the delta run ({n:,} samples, {T['delta_solves']} OPF solves). "
                  "B_naive = sqrt(Σ_groups ĝᵀ Cov_θ ĝ) ((1 − r) Σ ĝ_j² + r (Σ ĝ_j)² for equicorrelated changes); B corrected "
                  "subtracts the expected noise tr(Cov_θ V_ĝ) ((1 − r) Σ se_j² + r se(Σĝ)²) per group. "
                  "σ_I = sqrt(Var_b(Q̄_b) − E[s²_b]/R); σ_I CV: Q̄_b regressed on the draw's total bias t_b (MW), "
                  "σ_I² = s²_resid + (β̂² − se_β²) Var(t) − E[s²_b]/R with the exact Var(t), se by bootstrap over draws. "
                  f"Nested: {Bn} × {Rn:,} = {Bn * Rn:,} samples, {ia.get('solves', '-')} OPF solves. n* = (σ_Q / interval)². "
                  "± = se. z = (B² − σ_I²) / se.\n",
                  "| Q | Q(θ0) | σ_Q | B naive | B corrected | σ_I nested | σ_I nested CV | z / z CV | n* corrected | "
                  "n* nested | n* nested CV |",
                  "|---|---|---|---|---|---|---|---|---|---|---|"]
        for _, r_ in cmp[cmp.variant == "all"].iterrows():
            Lines.append(f"| {r_.q} | {fmt(r_.Q0, r_.se_Q0)} | {fmt(r_.sigma_Q)} | {fmt(r_.B_naive)} | {fmt(r_.B, r_.se_B)} | "
                         f"{fmt(r_.sigI, r_.se_sigI)} | {fmt(r_.sigI_cv, r_.se_sigI_cv)} | {r_.z_B2:+.1f} / {r_.z_B2_cv:+.1f} | "
                         f"{nst(r_.nstar)} | {nst(r_.nstar_nested)} | {nst(r_.nstar_cv)} |")
        ra = cmp[cmp.variant == "all"]
        Lines.append(f"\nTotal bias over the {Bn} 'all' draws: sample sd {ra.t_sd_sample.iloc[0]:.1f} MW against exact "
                     f"{ra.t_sd_exact.iloc[0]:.1f} MW; corr(Q̄_b, t_b): " +
                     ", ".join(f"{q} {c:.2f}" for q, c in zip(ra.q, ra.corr_t)) + ".")
        Lines += ["\n**By group** (nested runs with only that group perturbed). Noise share = subtracted noise / B_naive².\n",
                  "| Q | group | B naive | B corrected | noise share | σ_I nested | σ_I nested CV | z |",
                  "|---|---|---|---|---|---|---|---|"]
        for q in QNAMES:
            for var in variants:
                r_ = cmp[(cmp.variant == var) & (cmp.q == q)].iloc[0]
                d_ = delta[(delta.q == q) & (delta.group == var)].iloc[0]
                share = d_.noise / d_.B_naive**2 if d_.B_naive > 0 else np.nan
                Lines.append(f"| {q} | {var} | {fmt(r_.B_naive)} | {fmt(r_.B, r_.se_B)} | {share:.2f} | "
                             f"{fmt(r_.sigI, r_.se_sigI)} | {fmt(r_.sigI_cv, r_.se_sigI_cv)} | {r_.z_B2:+.1f} |")
            if "rho_alt" in set(delta.group) and "rho_alt" not in variants:
                d_ = delta[(delta.q == q) & (delta.group == "rho_alt")].iloc[0]
                Lines.append(f"| {q} | rho, other bus-pair transfer ({rc_alt['rho_model'].split('_')[1]}; delta only) | "
                             f"{fmt(d_.B_naive)} | {fmt(d_.B, d_.se_B)} | {d_.noise / d_.B_naive**2:.2f} | - | - | - |")
            d_ = delta[(delta.q == q) & (delta.group == "spread_C")].iloc[0]
            share = d_.noise / d_.B_naive**2 if d_.B_naive > 0 else np.nan
            Lines.append(f"| {q} | spread, Cov(s) = Δ_s² C (comparison) | {fmt(d_.B_naive)} | {fmt(d_.B, d_.se_B)} | "
                         f"{share:.2f} | - | - | - |")
        db = rc["delta"]["bias"]
        Lines += [f"\nBias B is linear in Δ_b; B corrected (± se) rescaled from Δ_b = {db:.3f} (covariance kept: {'Cov(b) = Δ_b² C' if rc['bias_cov'] == 'C' else 'equicorrelated r_b'}, only the scale Δ_b changes), and spread B as a share of bias B:\n",
                  "| Q | " + " | ".join(f"bias B at Δ_b = {x_:.3f}" for x_ in (0.146, db, 0.20)) +
                  " | spread / bias (equi) | spread / bias (C) |", "|---|---|---|---|---|---|"]
        for q in QNAMES:
            d_ = delta[delta.q == q].set_index("group")
            Lines.append(f"| {q} | " + " | ".join(fmt(d_.B["bias"] * x_ / db, d_.se_B["bias"] * x_ / db)
                                                   for x_ in (0.146, db, 0.20)) +
                         f" | {d_.B['spread'] / d_.B['bias']:.2f} | {d_.B['spread_C'] / d_.B['bias']:.2f} |")
        Lines += ["\n**Mean shift** E_θ[Q] (mean of Q̄_b) − Q(θ0) (second-order effect of θ, invisible to the linear interval), "
                  "and the within-draw noise E[s²_b]/R that the nested estimator subtracts from Var_b(Q̄_b):\n",
                  "| Q | variant | E_θ[Q] − Q(θ0) | Var_b(Q̄_b) | E[s²]/R |", "|---|---|---|---|---|"]
        for _, r_ in cmp.iterrows():
            Lines.append(f"| {r_.q} | {r_.variant} | {fmt(r_.EQ - r_.Q0, np.hypot(r_.se_EQ, r_.se_Q0))} | "
                         f"{fmt(r_.sigI2 + r_.within)} | {fmt(r_.within)} |")
        if curv is not None and len(curv):
            Lines += ["\n## 4b. Curvature in the total bias\n",
                      "Q̄_b regressed on the draw's total bias t_b (MW): linear Q̄ = a + β t, quadratic Q̄ = a + β t + c t² "
                      "(OLS, se from the residuals). β_δ: slope on t of the delta method's linearised Q, gᵀ Cov(b) sd / Var(t). "
                      "Added variance: (SSR_lin − SSR_quad)/(B − 1), as a share of Var_b(Q̄_b); Gaussian prediction 2 c² Var(t)². "
                      "Gap: σ_I² (nested CV) − B² of the same group(s) (delta). Mean shift: E_θ[Q] − Q(θ0) against c Var(t). "
                      "Var(t) exact.\n",
                      "| Q | variant | β linear | β quadratic | β_δ | c (per MW²) | added var (share) | 2c²Var(t)² | "
                      "gap σ_I² − B² | mean shift | c Var(t) |",
                      "|---|---|---|---|---|---|---|---|---|---|---|"]
            for _, r_ in curv.iterrows():
                Lines.append(f"| {r_.q} | {r_.variant} | {fmt(r_.beta_lin, r_.se_beta_lin)} | {fmt(r_.beta_quad, r_.se_beta_quad)} | "
                             f"{fmt(r_.beta_delta)} | {fmt(r_.c, r_.se_c)} | {fmt(r_.added_var)} ({r_.added_share:.3f}) | "
                             f"{fmt(r_.pred_var, r_.se_pred_var)} | {fmt(r_.gap, r_.se_gap)} | {fmt(r_.mshift, r_.se_mshift)} | "
                             f"{fmt(r_.pred_shift, r_.se_pred_shift)} |")
            Lines.append("\nLeft over: gap − 2c²Var(t)² and shift − c Var(t), ± se (the slope term (β² − β_δ²) Var(t) is the "
                         "other first-order source of a gap):\n")
            Lines += ["| Q | variant | gap − 2c²Var(t)² | (β_quad² − β_δ²) Var(t) | shift − c Var(t) |", "|---|---|---|---|---|"]
            for _, r_ in curv.iterrows():
                Lines.append(f"| {r_.q} | {r_.variant} | {fmt(r_.gap - r_.pred_var, np.hypot(r_.se_gap, r_.se_pred_var))} | "
                             f"{fmt(r_.slope_term, r_.se_slope_term)} | "
                             f"{fmt(r_.mshift - r_.pred_shift, np.hypot(r_.se_mshift, r_.se_pred_shift))} |")
        if proj is not None and len(proj):
            Lines += ["\n## 4c. Curvature along the delta method's direction\n",
                      "Per draw the delta method's linear predictor ℓ = Σ_i ∂Q/∂b_i · b_i (+ Σ_i ∂Q/∂log s_i · log s_i for "
                      "'all'); Q̄_b regressed on [1, ℓ, ℓ²]. Var(ℓ) exact under Σ_θ. If the delta method were exact: slope 1, "
                      "no quadratic or residual part. σ_I² (plain nested) ≈ slope part β² Var(ℓ) + quadratic part 2c² Var(ℓ)² "
                      "+ residual (variance the predictor misses, net of within-draw noise). Local: adding the biases (sd "
                      "units) of the price's three most predictive bus loads (case118_buses selection) with all their "
                      "squares and products; 'local added' is the further variance they explain.\n",
                      "| Q | variant | Var(ℓ) | β | c | slope part | quadratic part | residual | σ_I² | B² | local buses | "
                      "local added |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
            for _, r_ in proj.iterrows():
                Lines.append(f"| {r_.q} | {r_.variant} | {fmt(r_.var_l)} | {fmt(r_.beta, r_.se_beta)} | {fmt(r_.c, r_.se_c)} | "
                             f"{fmt(r_.slope_part)} | {fmt(r_.quad_part, r_.se_quad_part)} | {fmt(r_.resid)} | "
                             f"{fmt(r_.sigI2, r_.se_sigI2)} | {fmt(r_.B2, r_.se_B2)} | {r_.local_buses or '-'} | "
                             f"{fmt(r_.local_added)} |")
    Lines += ["\n## 5. Timing (serial, one thread)\n",
              f"Toy (no OPF): {T['toy']:.1f} s. Delta run: {T['delta_solves']} OPF solves ({T['delta_t_solve']:.1f} s), "
              f"region look-up {T['delta_t_lookup']:.1f} s, sampling {T['delta_sample']:.1f} s, scores and intervals "
              f"(5049 parameters) {T['delta_band']:.1f} s."
              + (f" Quantile method '{QUANTILE.name}' (build {T['quantile_build']:.1f} s)." if m.get("family", "gauss") != "gauss"
                 else "") + "\n",
              "Region look-up: "
              + ("walk from the forecast (case118_sampling.Walk; OPF solves = new neighbours and fallbacks)"
                 if T.get("lookup", "walk") == "walk" else "stored regions tested by count (case118_sampling.Cache)")
              + f"; nested samples of consecutive θ draws gathered into calls of at least {T.get('call_size', 0):,} "
              "samples (draws are split back afterwards; regions do not depend on θ).\n",
              "| nested variant | seeds θ / x | rejected draws | clipped shape values | OPF solves | solve time | look-up | "
              "sampling | total |",
              "|---|---|---|---|---|---|---|---|---|"]
    for var, i_ in nest_info.items():
        Lines.append(f"| {var} | {i_['seed_theta']} / {i_['seed_x']} | {i_['rejected']} | {i_.get('clipped', 0)} | {i_['solves']} | "
                     f"{i_['t_solve']:.1f} s | {i_['t_lookup']:.1f} s | {i_['t_sample']:.1f} s | {i_['t_total']:.1f} s |")
    Lines += ["\n## Files\n",
              "`base.parquet`: bus, load_mw, sd_mw, sd_pct, a. `delta_samples.parquet`: sample, region, lmp_49, lmp_10 "
              "(delta run; errors regenerate from the seed). `delta.parquet`: q, group, r, B_naive, B, B2, se_B2, se_B, noise, "
              "G (Σ ĝ_j), se_G, Q0, sigma_Q. `draws.parquet`: variant, draw, b_mean, s_mean, drho_rms, min_eig, total_sd, "
              "total_bias (MW), b_<bus>, s_<bus> (ρ draws regenerate from the seed). `nested.parquet`: variant, draw, q, Qbar, "
              "s2, R. `nested_samples.parquet`: variant, draw, sample, region, lmp_49, lmp_10. `compare.parquet`: per variant "
              "and Q, the delta and nested numbers above. `toy.parquet`: the toy tables. `solve_log.parquet`: one row "
              "per OPF solve of the region look-up: run ('delta' or 'nested <variant>'), solve (order within the run), "
              "sample (run-level index of the sample being looked up, draw R + position for nested runs; -1 = the walk's "
              "forecast solve), t_solve (s). Within a look-up call solves follow the walk's order, not the "
              "sample order, so for cumulative solves against samples count the solves with sample <= i.\n"]
    (OUT / "summary.md").write_text("\n".join(Lines) + "\n")
    print("\n".join(Lines))


if __name__ == "__main__":
    main()
