"""Partial pooling of the cell parameters, scored by the rolling-origin hold-out of forecast_holdout.py.

Cell = zone, season, 4-h block; parameters b, log_s, inv_nu_k; estimate theta with sampling variance v = se^2 (`se` column of
params.parquet, no new bootstrap). For test year Y only years <= Y-1 are used, and the year-(Y-1) value is replaced by
  pool_zone    normal-normal shrinkage toward the zone mean of the same season/block (year Y-1):
               est = (theta/v + m_z/tau_z^2)/(1/v + 1/tau_z^2), tau_z^2 by method of moments (variance across zones - mean v, floor 0);
  pool_kalman  one-step prediction of mu_Y in theta_y = mu_y + eta_y + eps_y, mu a random walk (step var q), Var eta = h,
               Var eps = v; Kalman filter per cell, (q, h) pooled per parameter by ML on the filter likelihood;
  pool_reml    BLUP of mu + a_z + c_{Y-1} + d_{z,Y-1} in theta_{zy} = mu + a_z + c_y + d_{zy} + eps, Var eps = v,
               mu per (season, block), variance components pooled per parameter by REML.
Reference variants: default (theta alone), mem3 (3-year mean). Score = mean log predictive density per zone-hour, paired by
year, as in forecast_holdout.py. Deterministic (no resampling); SEED is recorded only.

Run:  OMP_NUM_THREADS=4 uv run python experiments/forecast_pooling.py [--years 2024 2025]
"""
import argparse

import numpy as np
import pandas as pd

from experiments.dataset import PARAMS_DIR, ZONES
from experiments import forecast_test as ft
from lmpsens import scoring
from lmpsens.shrinkage import (fit_local_level, fit_reml_two_way, local_level_filter, local_level_nll, moment_qh,
                               reml_blup_last, shrink, tau2_mom_safe)

OUT = ft.ROOT / f"{ft.NAME}_forecast_pooling"
SEED = 20261123
FIRST, LAST_Y = ft.FIRST, ft.LAST_Y
SHRUNK = ["b", "log_s", "inv_nu_k"]
INV_NU_FLOOR = 0.0   # 1/nu is a reciprocal degrees of freedom: predictions are clipped at this floor (all pooled variants)
VARIANTS = ["pool_zone", "pool_kalman", "pool_reml"]


def load_cubes():
    """Dicts by parameter of wide (cell, year) frames of estimates and sampling variances (season cells), plus the year axis."""
    p = pd.read_parquet(PARAMS_DIR / "params.parquet")
    p = p[(p.grouping == "season") & p.parameter.isin(SHRUNK) & ~p.zone.str.contains(r"\|")]
    years = np.sort(p.year.unique())
    th, var = {}, {}
    for name in SHRUNK:
        q = p[p.parameter == name].assign(v=lambda d: d.se ** 2)
        for tgt, col in ((th, "value"), (var, "v")):
            t = q.pivot_table(index=["period", "block", "zone"], columns="year", values=col)
            t = t.reindex(columns=years)
            tgt[name] = t
    return th, var, years


def to_cube(t):
    """Wide (cell, year) frame indexed (period, block, zone) -> (P*K, Z, Y) with zones in ZONES order."""
    t = t.reorder_levels(["period", "block", "zone"])
    keys = t.index.droplevel("zone").unique()
    t = t.reindex(pd.MultiIndex.from_product([keys.get_level_values(0).unique(), keys.get_level_values(1).unique(), ZONES],
                                             names=["period", "block", "zone"]))
    return t.to_numpy().reshape(-1, len(ZONES), t.shape[1]), t.index


def pooled_params(th, var, years, target, variants=None):
    """Year-(target-1) estimate of each variant after pooling, per parameter, as (C, Z) arrays (C = (period, block) cells),
    using years <= target-1 only (all slicing, including the fill of missing v, happens before any estimate).
    variants: optional subset of VARIANTS to compute (default all); with only pool_kalman the REML fit and the zone/REML
    diagnostics are skipped; n_clipped sums over the requested variants only.
    Returns out[(variant, p)], diag[p] (dict of scalars: weights, variance components, floor flags), index."""
    want = set(VARIANTS if variants is None else variants)
    assert want <= set(VARIANTS), f"unknown variants {want - set(VARIANTS)}"
    out, diag = {}, {}
    last = int(np.searchsorted(years, target - 1))
    for name in SHRUNK:
        x, idx = to_cube(th[name])
        v, _ = to_cube(var[name])
        x, v = x[..., :last + 1], v[..., :last + 1]
        v = np.where(np.isfinite(v), v, np.nanmedian(v))
        C, Z, T = x.shape
        th_l, v_l = x[..., -1], v[..., -1]
        est, dg = {}, {}
        if "pool_zone" in want:
            # pool_zone: shrink last year toward the zone mean of the same season/block (method of moments, as before)
            tau_z = tau2_mom_safe(x, v, axis=1)
            m_z = np.broadcast_to(np.nanmean(th_l, axis=1, keepdims=True), th_l.shape)
            est["pool_zone"], w_z = shrink(th_l, v_l, m_z[None], np.array([tau_z]))
            dg.update(w_zone=float(np.nanmedian(w_z)), tau2_zone=tau_z, zone_floor=tau_z == 0.0)
        # pool_kalman: local-level one-step prediction per cell, (q, h) pooled over cells by ML
        q, h, fl_k, ok_k = fit_local_level(x.reshape(-1, T), v.reshape(-1, T))
        est["pool_kalman"] = local_level_filter(x.reshape(-1, T), v.reshape(-1, T), q, h)[0].reshape(C, Z)
        dg.update(q=q, h=h, h_over_q=h / q, kalman_floor=fl_k, kalman_fail=not ok_k)
        if "pool_reml" in want:
            # pool_reml: BLUP of mu + a_z + c_{Y-1} + d_{z,Y-1}, variance components pooled over cells by REML
            s, fl_r, ok_r = fit_reml_two_way(x, v)
            mq, mh = moment_qh(x.reshape(-1, T), v.reshape(-1, T))
            ll_ml = -local_level_nll(x.reshape(-1, T), v.reshape(-1, T), q, h)
            ll_mom = -local_level_nll(x.reshape(-1, T), v.reshape(-1, T), max(mq, 1e-8), max(mh, 1e-8))
            est["pool_reml"] = reml_blup_last(x, v, s)
            dg.update(var_a=s[0], var_c=s[1], var_d=s[2], reml_floor=bool(fl_r.any()), reml_fail=not ok_r,
                      moment_q=mq, moment_h=mh, ll_ml=ll_ml, ll_moment=ll_mom)
        clipped = 0
        for k, e in est.items():
            e = np.where(np.isfinite(e), e, th_l)
            if name == "inv_nu_k":
                clipped += int((e < INV_NU_FLOOR).sum())
                e = np.maximum(e, INV_NU_FLOOR)
            out[(k, name)] = e
        diag[name] = dict(dg, n_clipped=clipped, mean_v=float(np.mean(v)))
    return out, diag, idx


def shrunk_wide(wide, th, var, years, target, variants=None):
    """Copies of the wide parameter table with year target-1 season rows replaced by each variant's pooled values: key 'v' has
    all three parameters swapped, key 'v:p' only parameter p (others stay at the last-year value).
    variants: optional list of keys to build (e.g. ["pool_kalman"]); default builds all, including the per-parameter ones.
    Returns {variant: wide}, diagnostics."""
    allowed = set(VARIANTS) | {f"{v}:{p}" for v in VARIANTS for p in SHRUNK}
    assert variants is None or set(variants) <= allowed, f"unknown variants {set(variants) - allowed}"
    out, diag, idx = pooled_params(th, var, years, target, None if variants is None else sorted({v.split(':')[0] for v in variants}))
    res = {}
    for vn, only in [(v, SHRUNK) for v in VARIANTS] + [(f"{v}:{p}", [p]) for v in VARIANTS for p in SHRUNK]:
        if variants is not None and vn not in variants:
            continue
        w = wide.copy()
        for name in only:
            key = pd.MultiIndex.from_arrays([["season"] * len(idx), idx.get_level_values(0), idx.get_level_values(1),
                                             idx.get_level_values(2), [target - 1] * len(idx)])
            ok = key.isin(w.index)
            w.loc[key[ok], name] = out[(vn.split(':')[0], name)].ravel()[ok]
        res[vn] = w
    return res, diag


def score_year(wide, target, th, var, years):
    """Tidy scores for test year `target`: variant, logscore pooled over zones; plus weights and taus."""
    rows = ft.target_rows(target)
    n_days, Z = rows.day.max() + 1, len(ZONES)
    x, day, zi = rows.error.to_numpy(), rows.day.to_numpy(), rows.zi.to_numpy()
    sw, diag = shrunk_wide(wide, th, var, years, target)
    cases = {"default": (wide, ft.DEFAULT), "mem3": (wide, {**ft.DEFAULT, "memory": "last3"})}
    cases.update({k: (w, ft.DEFAULT) for k, w in sw.items()})
    recs = []
    for name, (wd, s) in cases.items():
        b, ls, u = ft.prediction_params(wd, s, rows, target)
        sd = ft.base_sd(rows.forecast, b, ls)
        sums, cnt = scoring.day_sums(x, b * sd, sd, u, day, zi, n_days, Z)
        ll = float(scoring.metrics(sums.sum((-1, -2)), cnt.sum())[1])
        recs.append((target, name, ll))
    return pd.DataFrame(recs, columns=["year", "variant", "logscore"]), diag


def main(years):
    OUT.mkdir(parents=True, exist_ok=True)
    wide = ft.load_params()
    th, var, yrs = load_cubes()
    dfs, drec = [], []
    for y in years:
        d, diag = score_year(wide, y, th, var, yrs)
        dfs.append(d)
        drec += [dict(year=y, parameter=p, **dd) for p, dd in diag.items()]
    df = pd.concat(dfs, ignore_index=True)
    df.to_parquet(OUT / "scores.parquet")
    dg = pd.DataFrame(drec)
    dg.to_parquet(OUT / "diagnostics.parquet")
    a = df.pivot(index="year", columns="variant", values="logscore")
    sw_cols = [c for c in a.columns if ":" in c]
    d = a[sw_cols].sub(a["default"], axis=0)
    swap = pd.DataFrame({"mean_diff": d.mean(), "se_years": d.std(ddof=1) / np.sqrt(d.count()), "years_better": (d > 0).sum()})
    a = a.drop(columns=sw_cols)
    tabs = []
    for ref in ("default", "mem3"):
        d = a.sub(a[ref], axis=0)
        tabs.append(pd.DataFrame({"mean_diff": d.mean(), "se_years": d.std(ddof=1) / np.sqrt(d.count()),
                                  "years_better": (d > 0).sum()}).drop(ref).assign(vs=ref).set_index("vs", append=True))
    t = pd.concat(tabs).reorder_levels([1, 0]).sort_index()
    g = dg.groupby("parameter")
    comp = g[["q", "h", "h_over_q", "var_a", "var_c", "var_d", "mean_v", "w_zone", "tau2_zone"]].median()
    flo = g[["kalman_floor", "reml_floor", "zone_floor", "kalman_fail", "reml_fail", "n_clipped"]].sum().astype(int)
    mom = dg[dg.year == dg.year.max()].set_index("parameter")[["q", "h", "moment_q", "moment_h", "ll_ml", "ll_moment"]]
    mom_all = g[["moment_q", "moment_h"]].median()
    with open(OUT / "summary.md", "w") as f:
        f.write(f"# Partial pooling of cell parameters, rolling-origin hold-out ({ft.REGION})\n\nTest years {years[0]}..{years[-1]} "
                f"({len(a)} scored), seed {SEED} (deterministic; no resampling). Sampling variance v = se^2 from params.parquet "
                "(column `se`), no new bootstrap. Score = mean log predictive density per zone-hour, paired by year; "
                "positive mean_diff = better than the reference. OPF solves: 0. " + ft.fallback_line() + " (fallback cells use the raw earlier-year value, not a pooled one).\n\n" + t.round(4).to_markdown() +
                "\n\nMedian over test years of the estimated components (q, h: local-level step and one-year-shock variance; "
                "var_a, var_c, var_d: zone, year, zone-year variance in the REML model; mean_v: mean sampling variance; "
                "w_zone, tau2_zone: pool_zone weight on last year and its between-zone variance):\n\n" + comp.round(5).to_markdown() +
                f"\n\nCounts over the {len(years)} test years of components at the floor (not identified), optimiser non-convergence "
                f"(kalman_fail, reml_fail), and pooled 1/nu predictions clipped at {INV_NU_FLOOR} (n_clipped, summed over cells, "
                "variants and years):\n\n" + flo.to_markdown() +
                f"\n\nContribution of each parameter: only that parameter taken from the pooled variant, the others left at the last-year "
                "value (diff vs default):\n\n" + swap.round(4).to_markdown() +
                f"\n\nLocal-level (q, h) by ML next to the moment estimates (cov of successive changes = -(h + mean v), "
                f"var of changes = q + 2h + 2 mean v; moments floored at 1e-8), with the local-level log likelihood at each (ll_ml, ll_moment), last test year {int(dg.year.max())}:\n\n" + mom.round(5).to_markdown() +
                "\n\nMedian over test years of the moment estimates:\n\n" + mom_all.round(5).to_markdown() + "\n")
    print(t.round(4).to_string(), "\n", swap.round(4).to_string(), "\n", mom.round(5).to_string(), "\n", comp.round(5).to_string(), "\n", flo.to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", type=int, nargs="+", default=list(range(FIRST, LAST_Y + 1)))
    main(ap.parse_args().years)
