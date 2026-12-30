"""Forecast-error parameters and their uncertainty for one dataset, in one place (input to the LMP sensitivity runs).

Errors are raw ISO forecast errors (actual minus the ISO's day-ahead forecast, MW). The sensitivity runs take b = 0 and
s = 1 (sd units) as the base and the tracking Deltas as perturbations; the levels here are descriptive only. Writes:
  cells.parquet          season x 4-h block x zone values of the latest season-year (params.py), with se;
  tracked.parquet        the trackers' latest per-zone estimates (bias, spread: daily; 1/nu, g: one-step year);
  uncertainty.parquet    the Deltas production reads (NY_CHOICE estimators for every dataset); see uncertainty()
  tracking.parquet       tracking uncertainty: Delta (sd over the test years of tracker prediction minus the later
                         fitted value), its se, the between-zone correlation r of the errors, estimator, source;
  inv_nu.parquet         the three 1/nu change sizes in use (tracking, one-year step, case118_is_prod hardcoded);
  buscorr.parquet        estimation uncertainty of the adopted bus-correlation model ns_exp_size (pooled target):
                         kappa and per-zone ell with se_ls / se_jk;
  buscorr_pairs.parquet  zone rho implied by the bus model against the observed rho.
Estimators: each dataset's own tracking-summary pick where it names one (CHOICE), else NYISO's choice.
Usage: DATASET=ercot uv run python experiments/param_table.py   (or pass the name: ... param_table.py ercot)
"""
import sys

import numpy as np
import pandas as pd

import experiments.case118_nested as cn
from experiments.dataset import season_steps

ROOT = cn.ROOT
BUSCORR = {"nyiso": "ny", "ercot": "texas2k"}
CELL_PARAMS = ["b", "log_s", "inv_nu", "inv_nu_k", "skew", "rho"]
LABEL = "raw ISO forecast errors"
# estimator per tracked quantity, and whose pick it is (the NYISO ones are those case118_nested uses)
NY_CHOICE = {"bias_hour": "(h) hour curve+kernel e30 b=1", "spread_hour": "block ewma 60", "rho": "curve+ewma 90",
             "tail": "curve+ewma 365", "skew": "ewma 365", "bias_day": "curve+ewma 30", "spread_day": "ewma 60"}
CHOICE = {"nyiso": {k: (v, "NYISO's choice") for k, v in NY_CHOICE.items()},
          "ercot": {**{k: (v, "NYISO's choice") for k, v in NY_CHOICE.items()},
                    "bias_hour": ("(f) hour c+e 14", "ERCOT's pick (ercot_bias_hour/hour_summary.md)"),
                    "spread_hour": ("block ewma 90", "ERCOT's pick (ercot_spread_tracking/hour_summary.md)"),
                    "skew": ("curve", "ERCOT's pick (ercot_shape_tracking/summary.md)"),
                    "bias_day": ("kalman", "ERCOT's pick (ercot_bias_tracking/summary.md)")}}
IS_PROD_TAIL = 0.045   # case118_is_prod.family_model hardcoded tail Delta (r 0.24)
# frozen NYISO values of the sweep model (case118_span_sweep / sweep_reference_changes)
NY_FROZEN = {"b total": 0.2329, "log_s": 0.1793, "log_s r": 0.0738, "rho z": 0.1126, "inv_nu_k step": 0.017}


def cells(name):
    """(rows,) tidy table of season x block x zone values (and se) of the latest season-year, blocks 0-3 ... 20-23."""
    p = pd.read_parquet(ROOT / "results" / f"{name}_params" / "params.parquet")
    p = p[(p.grouping == "season") & (p.block != "all") & p.parameter.isin(CELL_PARAMS)]
    p = p[p.year == p.year.max()]
    return p[["period", "year", "block", "zone", "parameter", "value", "se", "days"]].assign(errors=LABEL)


def tracked(name):
    """Latest per-zone tracker estimates: daily bias and spread (target i; all-hours series in units of the month's
    trailing sd, so not per cell), and the one-step 1/nu and g of the latest year (shape_tracking)."""
    out = []
    for kind in ["bias", "spread"]:
        est = CHOICE[name][f"{kind}_day"][0]
        q = pd.read_parquet(ROOT / "results" / f"{name}_{kind}_tracking" / "predictions.parquet")
        q = q[(q.estimator == est) & (q.target == "i")]
        q = q[q.date == q.date.max()]
        out.append(pd.DataFrame({"parameter": kind, "estimator": est, "zone": q.series.values,
                                 "when": q.date.dt.strftime("%Y-%m-%d").values, "estimate": q.estimate.values}))
    o = pd.read_parquet(ROOT / "results" / f"{name}_shape_tracking" / "onestep.parquet")
    o = o[o.year == o.year.max()]
    out.append(pd.DataFrame({"parameter": o.param.values, "estimator": "onestep", "zone": o.zone.values,
                             "when": o.year.astype(str).values, "estimate": o.onestep.values}))
    return pd.concat(out, ignore_index=True).assign(errors=LABEL)


def buscorr(name):
    """(params, pairs, rms): ns_exp_size parameters with se_ls / se_jk, the implied vs observed zone rho, and the
    residual rms of observed minus implied over the zone pairs."""
    d = ROOT / "results" / f"{BUSCORR[name]}_buscorr_pooled"
    p = pd.read_parquet(d / "params.parquet").query("variant == 'ns_exp_size'")
    q = pd.read_parquet(d / "pairs.parquet").query("variant == 'ns_exp_size'")
    q = q[["pair", "km", "observed", "implied", "se_year"]].assign(resid=q.observed - q.implied)
    return p, q, float(np.sqrt(np.mean(q.resid ** 2)))


def bias_hour(name, est):
    """(zones, zones_se, total, total_se) single-hour bias tracking Delta pooled over 24 h (hour's sd units), as
    bias_hour.py: Delta = sqrt(rep 0 of pooled delta2), se = sd over reps >= 1 of sqrt(delta2) (hour_boot.parquet)."""
    h = pd.read_parquet(ROOT / "results" / f"{name}_bias_hour" / "hour_boot.parquet")
    h = h[h.estimator == est]
    if h.empty:
        raise ValueError(f"{name}_bias_hour: estimator '{est}' missing")
    x = np.sqrt(np.maximum(h[["zones", "total"]].to_numpy(), 0))
    rep = h.rep.to_numpy()
    se = np.std(x[rep >= 1], axis=0, ddof=1)
    z, t = x[rep == 0][0]
    return float(z), float(se[0]), float(t), float(se[1])


def tracking(name, c, choice=None):
    """(rows,) tracking uncertainty: parameter | level | Delta | se | r | r_se | estimator | pick | target | source.
    choice: estimator picks per quantity (default CHOICE[name])."""
    ch, med = choice or CHOICE[name], c.groupby("parameter").value.median()
    d = ROOT / "results"
    rows = []
    est, pick = ch["bias_hour"]
    bz, bz_se, bt, bt_se = bias_hour(name, est)
    src = f"{name}_bias_hour/hour_boot.parquet"
    rows.append(("b, region total (hour's sd units)", med["b"], bt, bt_se, np.nan, np.nan, est, pick, "i", src))
    rows.append(("b, zones pooled (hour's sd units)", med["b"], bz, bz_se, np.nan, np.nan, est, pick, "i", src))
    est, pick = ch["spread_hour"]
    h = pd.read_parquet(d / f"{name}_spread_tracking" / "hour_pooled.parquet")
    h = h[(h.resolution == "hour") & (h.estimator == est)].iloc[0]
    rows.append(("log_s, zones pooled", med["log_s"], h.zones, h.zones_se, h.rbar, h.rbar_se, est, pick, "i",
                 f"{name}_spread_tracking/hour_pooled.parquet"))
    est, pick = ch["rho"]
    z = pd.read_parquet(d / f"{name}_spread_tracking" / "rho_delta.parquet")
    z = z[(z.estimator == est) & (z.target == "i")].iloc[0]
    rows.append(("rho, Fisher z (level as z)", np.arctanh(med["rho"]), z.delta_z, z.se_z, z.rbar, z.rbar_se, est,
                 pick, "i", f"{name}_spread_tracking/rho_delta.parquet"))
    rows.append(("rho, correlation units (level as rho)", med["rho"], z.delta_rho, z.se_rho, z.rbar, z.rbar_se, est,
                 pick, "i", f"{name}_spread_tracking/rho_delta.parquet"))
    sh = pd.read_parquet(d / f"{name}_shape_tracking" / "delta.parquet")
    ff = pd.read_parquet(d / f"{name}_params" / "fits_families.parquet")
    g_med = float(ff[(ff.family == "skewt") & (ff.zone != "total")].g.median())
    for grp, par, lev, lab in [("tail", "inv_nu", med["inv_nu"], "1/nu, zones pooled"),
                               ("skew", "g", g_med, "JF g, zones pooled (level: whole record)")]:
        est, pick = ch[grp]
        r = sh[(sh.param == par) & (sh.noise_method == "local 61") & (sh.estimator == est) & (sh.target == "ii")
               & (sh.series == "zones")].iloc[0]
        rows.append((lab, lev, r.delta, r.se_delta, r.rbar, r.rbar_se, est, pick, "ii",
                     f"{name}_shape_tracking/delta.parquet"))
    rows.append(("moment skew", med["skew"], np.nan, np.nan, np.nan, np.nan, "none", "", "", "no tracking result"))
    return pd.DataFrame(rows, columns=["parameter", "level", "delta", "se", "r", "r_se", "estimator", "pick", "target",
                                       "source"])


def inv_nu_candidates(name, t):
    """(rows,) the three 1/nu change sizes in use, none preferred: tracking, one-year season step of inv_nu_k
    (season_steps: sigma, se, upper, separable), and the case118_is_prod hardcoded value."""
    s = season_steps(ROOT / "results" / f"{name}_params" / "step_sizes.parquet").loc["inv_nu_k"]
    tr = t[t.parameter.str.startswith("1/nu")].iloc[0]
    return pd.DataFrame([
        ("tracking error (shape_tracking)", tr.delta, tr.se, np.nan, None, f"{name}_shape_tracking {tr.estimator}, ii"),
        ("one-year step of inv_nu_k (not a tracking error)", s.sigma, s.se, s.upper, bool(s.separable),
         f"{name}_params/step_sizes.parquet"),
        ("case118_is_prod.py hardcoded (NYISO)", IS_PROD_TAIL, np.nan, np.nan, None, "case118_is_prod.family_model")],
        columns=["what", "delta", "se", "upper", "separable", "source"])


def uncertainty(name, c, bp):
    """(rows,) the file the production runs read (grid_cases.reference_changes, tracker_range, cluster inputs):
    parameter | typical | delta | se | r | r_se | source. Tracking Deltas with NY_CHOICE for every dataset, the one set of
    tracker half-lives the paper states for both grids; bias row = region total; plus the inv_nu_k step and kappa, ell."""
    ch = {k: (v, "NYISO's choice") for k, v in NY_CHOICE.items()}
    t = tracking(name, c, ch).set_index("parameter")
    nu = inv_nu_candidates(name, t.reset_index()).iloc[1]
    ds = f"{name}_"
    def row(par, key, lev, src):
        r = t.loc[key]
        return (par, lev, r.delta, r.se, r.r, r.r_se, src)
    b = "b, region total (hour's sd units)"
    k = bp[bp.param == "kappa"].iloc[0]
    ell = bp[bp.param.str.startswith("ell")]
    bz = BUSCORR[name] + "_buscorr_pooled"
    rows = [row("b", b, t.level[b], f"{ds}bias_hour {t.estimator[b]}, total; r: shared via C"),
            row("log_s", "log_s, zones pooled", t.level["log_s, zones pooled"],
                f"{ds}spread_tracking hour_pooled {t.estimator['log_s, zones pooled']}"),
            row("rho (Fisher z)", "rho, Fisher z (level as z)", t.level["rho, correlation units (level as rho)"],
                f"{ds}spread_tracking rho_delta {t.estimator['rho, Fisher z (level as z)']}"),
            row("inv_nu", "1/nu, zones pooled", t.level["1/nu, zones pooled"],
                f"{ds}shape_tracking {t.estimator['1/nu, zones pooled']} (target ii)"),
            row("g", "JF g, zones pooled (level: whole record)", t.level["JF g, zones pooled (level: whole record)"],
                f"{ds}shape_tracking {t.estimator['JF g, zones pooled (level: whole record)']} (target ii)"),
            ("inv_nu_k (one-year step, not tracking)", float(
                c[c.parameter == "inv_nu_k"].value.median()), nu.delta, nu.se, np.nan, np.nan,
             f"{ds}params step_sizes season pooled"),
            ("skew (moment)", t.level["moment skew"], np.nan, np.nan, np.nan, np.nan, "no tracking result"),
            ("kappa", k.value, k.se_jk, np.nan, np.nan, np.nan, f"{bz} jackknife se"),
            ("ell (km)", ell.value.median(), ell.se_ls.median(), np.nan, np.nan, np.nan,
             f"{bz} median se_ls (no jackknife se for ell)")]
    return pd.DataFrame(rows, columns=["parameter", "typical", "delta", "se", "r", "r_se", "source"])


def fmt(x, d=3):
    """Short number: integers for |x| >= 100, 1 decimal for |x| >= 10, else d decimals; blank for NaN."""
    return ("" if not np.isfinite(x) else f"{x:.0f}" if abs(x) >= 100 else f"{x:.1f}" if abs(x) >= 10
            else f"{x:.{d}f}")


def pm(x, s):
    return "" if not np.isfinite(x) else f"{fmt(x)} ({fmt(s)})" if np.isfinite(s) else fmt(x)


def main(name):
    out = ROOT / "results" / f"{name}_param_table"
    out.mkdir(parents=True, exist_ok=True)
    c, tr = cells(name), tracked(name)
    bp, pairs, rms = buscorr(name)
    t = tracking(name, c)
    nu = inv_nu_candidates(name, t)
    if name == "nyiso":   # the Deltas the sweeps use (frozen values)
        ti = t.set_index("parameter")
        got = {"b total": ti.delta["b, region total (hour's sd units)"], "log_s": ti.delta["log_s, zones pooled"],
               "log_s r": ti.r["log_s, zones pooled"], "rho z": ti.delta["rho, Fisher z (level as z)"],
               "inv_nu_k step": nu.delta.iloc[1]}
        for k, v in NY_FROZEN.items():
            assert abs(got[k] - v) < 1e-3, (k, got[k], v)
    u = uncertainty(name, c, bp)
    for df, f in [(u, "uncertainty"), (c, "cells"), (tr, "tracked"), (t, "tracking"), (nu, "inv_nu"), (bp, "buscorr"),
                  (pairs, "buscorr_pairs")]:
        df.to_parquet(out / f"{f}.parquet", index=False)

    year = int(c.year.iloc[0])
    zones = sorted(c[c.parameter == "b"].zone.unique())
    n_cell = c[c.parameter == "b"].groupby(["period", "block"]).size()
    miss = c[c.value.isna()].groupby("parameter").size()
    k = bp[bp.param == "kappa"].iloc[0]
    ell = bp[bp.param.str.startswith("ell")]
    L = [f"# Parameter table: {name}", "",
         f"Errors: {LABEL}. The sensitivity runs use b = 0 and s = 1 (sd units) as the base and the tracking Deltas as "
         f"perturbations; the level column is descriptive only: median over the season x 4-h block x zone cells of "
         f"season-year {year} ({len(zones)} zones: {', '.join(zones)}), unless marked.",
         "Units: b in the cell's sd (level) and the hour's sd (Delta); log_s = log(sd / mean load); ell in km; kappa in "
         "the fit's units (buscorr).", "",
         "## (a) Tracking uncertainty", "",
         "Delta = sd over the test years of (tracker prediction - later fitted value); se from the bootstrap; r = "
         "between-zone correlation of the tracking errors. b is applied as Cov(b) = Delta_b^2 C (region total row), "
         "so its r is the error correlation C. Shape trackers use target ii, the others target i.", "",
         "| parameter | level | Delta (se) | r (se) | estimator | target | pick |", "|---|---|---|---|---|---|---|"]
    for _, r in t.iterrows():
        L.append(f"| {r.parameter} | {fmt(r.level)} | {pm(r.delta, r.se) or 'none'} | {pm(r.r, r.r_se)} | "
                 f"{r.estimator} | {r.target} | {r.pick} |")
    L += ["", "### 1/nu: three change sizes in use (not chosen here)", "",
          "| what | Delta (se) | upper | separable | source |", "|---|---|---|---|---|"]
    for _, r in nu.iterrows():
        L.append(f"| {r.what} | {pm(r.delta, r.se)} | {fmt(r.upper)} | {'' if r.separable is None else 'yes' if r.separable else 'no'} | {r.source} |")
    L += ["", "## (b) Estimation uncertainty: bus-correlation model", "",
          f"Adopted model: ns_exp_size on the pooled target ({BUSCORR[name]}_buscorr_pooled). "
          f"kappa {fmt(k.value)}, se_jk {fmt(k.se_jk)}, se_ls {fmt(k.se_ls)}. The jackknife has only Z = {len(ell)} "
          "replicates (one per zone) and is noisy; se_ls treats the zone pairs as independent, so it understates the error.",
          f"Implied vs observed zone rho: {len(pairs)} pairs, residual rms {rms:.3f}.",
          "Note: case118_nested's base model still reads nyiso_distance exponential size1 (kappa 672, ell 326 km); "
          "not changed here.", "", "| zone | ell (km) | se_ls (km) |", "|---|---|---|"]
    for _, r in ell.iterrows():
        L.append(f"| {r.param[4:-1]} | {fmt(r.value)} | {fmt(r.se_ls)} |")
    L += ["", "## Gaps", "",
          f"- Cells per (season, block): {n_cell.min()}-{n_cell.max()} zones; {len(n_cell)} of 24 season x block cells present.",
          f"- Missing cell values by parameter: {miss.to_dict() if len(miss) else 'none'}.",
          "- Moment skew has no tracking result; the skew tracker is on the Jones-Faddy g, whose level is the per-zone "
          "median of the whole-record skew-t fits (fits_families), not per cell.",
          "- ell has no jackknife se (only se_ls).",
          "- Daily bias and spread trackers (tracked.parquet) give per-zone latest values in the month's trailing-sd "
          "units, not per cell."]
    L += ["", "Production runs (grid_cases.reference_changes, tracker_range, cluster inputs) read uncertainty.parquet, not "
          "tracking.parquet: the same Deltas with NY_CHOICE estimators for both grids (the paper states one set of "
          "tracker half-lives for NY and TX; bias comes from tracking.parquet)."]
    (out / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    from experiments.dataset import NAME
    main(sys.argv[1] if len(sys.argv) > 1 else NAME)
