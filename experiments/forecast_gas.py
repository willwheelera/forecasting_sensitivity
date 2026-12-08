"""Score-driven (GAS, Creal-Koopman-Lucas 2013) update of forecast-error bias and scale, scored on the rolling-origin
hold-out of forecast_holdout.py (test season-year Y = FIRST..LAST_Y of forecast_test.py, parameters from years <= Y-1 only).

Baseline = default cell (zone, season, 4-h block; b, log_s, 1/nu from year Y'-1 for every day of season-year Y').
Per zone and day d, with sd0 = forecast_test.base_sd (exp(log_s) times the predicted actual load from the cell b, as in forecast_holdout;
the GAS state m_d does not feed back into it):
    mean_d = sd0 * (b + m_d),   sd_d = sd0 * exp(h_d),   nu fixed at the cell value;  m in baseline-sd units.
Updates (scaling: inverse Fisher information, S = I^-1, so alpha is an EWMA-like weight; Gaussian limit m += alpha*(x-mu)/sd0,
h += alpha*(z^2-1)/2), mean over the day's hours of the scaled score, with a 2-DAY LAG: the state used to predict day D
is  f_D = phi f_{D-1} + alpha * s_{D-2}  (s_{D-2} = scored at day D-2 under f_{D-2}); the day-ahead forecast for D is issued
on D-1, so it sees errors only through D-2 (period.DAYAHEAD_CUTOFF, the shared rule). Days without data give s = 0.
  gas_loc: h = 0;  gas_both: m and h.
  gas_both_mem3, gas_both_kalman: gas_both on top of another baseline cell in place of last year's: mem3 (3-year mean) or
  pool_kalman (local-level one-step prediction of forecast_pooling.py, fitted on years <= y-1 for each season-year y);
  phi and alpha are refitted on years <= Y-1 with that baseline. alpha = 0 reproduces the baseline's score exactly.
  gas_both_harm_blend, gas_both_harm_ewma: gas_both on top of the daily-cycle (Fourier) forecasts of forecast_harmonic
  (read from its baseline_pred.parquet if present, run forecast_harmonic first): sd0 = its sigma, b = mu / sigma, u = the
  same default-cell tail. The profile carries the within-day shape; GAS adds a day-level shift of level and scale. Each
  season-year y uses the hyperparameters forecast_harmonic selected for y on years FIRST_TRAIN..y-1, as pool_kalman is
  built from years <= y-1, so training years are out of sample too. FIRST_TRAIN has no prior years (its harmonic config
  is FIRST_TRAIN+1's, selected on FIRST_TRAIN itself): for these two variants it is BURN-IN, the filter runs through it but
  its log density is left out of the fit objective (data key "fit"), so (phi, alpha) for test year Y are fitted on
  FIRST_TRAIN+1..Y-1 (3 years for Y = FIRST, both datasets). Aligned by (zone, hour stamp); rows the harmonic run lacks
  keep the default cell (test-year count in the summary).
Static (phi_m, alpha_m, phi_h, alpha_h) are POOLED over zones (one set per fit): the filter is vectorised over the dataset's zones,
a per-zone fit has 11x the parameters on the same ~4-19 years, and zones share the same error-generating mechanism
(load-forecast misses), so pooling is the more stable choice. ML by scipy.optimize.minimize (L-BFGS-B, bounds
phi in [-0.5, 0.999], alpha in [0, 1]) on all days of season-years <= Y-1 (training baseline of year y from y-1;
first training year FIRST_TRAIN). The filter is then run continuously from FIRST_TRAIN through Y, so the state at the end of Y-1 carries over.
Compared with default, mem3 (mean of parameters over last 3 years), pool_kalman and gas_both with the same pooled per-zone-hour mean log density.
Fit start: best of the default START and the previous test year's estimate (warm start); a small ERCOT run showed a second, worse optimum.
No randomness (deterministic start values). OPF solves: 0.

Run order: experiments/forecast_harmonic.py first (writes baseline_pred.parquet), then this script; without that file
the harmonic variants are skipped.
Run:  OMP_NUM_THREADS=4 uv run python experiments/forecast_gas.py [--years 2024 2025] [--out DIR] [--harmonic DIR]
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from experiments.dataset import ZONES
from experiments import forecast_pooling as fp, forecast_test as ft
from lmpsens import gas, scoring

OUT = ft.ROOT / f"{ft.NAME}_forecast_gas"
HARM = ft.ROOT / f"{ft.NAME}_forecast_harmonic"   # forecast_harmonic output (baseline_pred.parquet, scores.parquet)
FIRST_TRAIN, FIRST, LAST_Y = ft.FIRST_TRAIN, ft.FIRST, ft.LAST_Y
BOUNDS = {"gas_loc": [(-0.5, 0.999), (0.0, 1.0)], "gas_both": [(-0.5, 0.999), (0.0, 1.0)] * 2}
START = [0.9, 0.05]


def load_all(wide, extra=None):
    """Rows of all season-years FIRST_TRAIN..LAST_Y sorted by (day, zone): dict of arrays (n,) x, zi, t, day, year, sd0, b, u and the mem3
    baseline (b3, sd03, u3); day = calendar day since the first day of FIRST_TRAIN.  extra: optional {name: f}, f(y) -> wide parameter table
    for season-year y (built from years <= y-1); adds baseline columns sd0_name, b_name, u_name under the default spec."""
    spec = {**ft.DEFAULT}
    spec3 = {**ft.DEFAULT, "memory": "last3"}
    parts = []
    for y in range(FIRST_TRAIN, LAST_Y + 1):
        r = ft.target_rows(y)
        b, ls, u = ft.prediction_params(wide, spec, r, y)
        b3, ls3, u3 = ft.prediction_params(wide, spec3, r, y)
        F = r.forecast.to_numpy()
        cols = dict(x=r.error.to_numpy(), zi=r.zi.to_numpy(), t=r.t.to_numpy(), date=r.t.dt.normalize(), year=y,
                    sd0=ft.base_sd(F, b, ls), b=b, u=u, sd03=ft.base_sd(F, b3, ls3), b3=b3, u3=u3)
        for name, f in (extra or {}).items():
            be, lse, ue = ft.prediction_params(f(y), spec, r, y)
            cols.update({f"sd0_{name}": ft.base_sd(F, be, lse), f"b_{name}": be, f"u_{name}": ue})
        parts.append(pd.DataFrame(cols))
    d = pd.concat(parts, ignore_index=True)
    d["day"] = (d.date - d.date.min()).dt.days
    d = d.sort_values(["day", "zi"], kind="stable").reset_index(drop=True)
    return {k: d[k].to_numpy() for k in d.columns if k != "date"}


def add_harmonic(data, path):
    """Add the daily-cycle baselines of forecast_harmonic (baseline_pred.parquet at `path`) to data as columns sd0_v = sd,
    b_v = mu / sd, u_v = u (v in its variants), aligned by (zone, hour stamp t). Rows the harmonic run lacks keep the
    default cell (sd0, b, u) (has_v marks the aligned rows); returns (data, {v: n rows filled from the default})."""
    hb = pd.read_parquet(path)
    left = pd.DataFrame(dict(zone=np.asarray(ZONES)[data["zi"]], t=data["t"]))
    out, nfill = dict(data), {}
    for v, g in hb.groupby("variant", observed=True):
        m = left.merge(g.assign(zone=g.zone.astype(str))[["zone", "t", "year", "mu", "sd", "u"]], on=["zone", "t"],
                       how="left", validate="one_to_one")
        has = m.sd.notna().to_numpy()
        assert (m.year.to_numpy()[has] == data["year"][has]).all(), "season-year mismatch"
        assert np.allclose(m.u.to_numpy()[has], data["u"][has], rtol=1e-12, atol=0), "tail u differs from the default cell"
        sd = np.where(has, m.sd.to_numpy(), data["sd0"])
        out.update({f"sd0_{v}": sd, f"b_{v}": np.where(has, m.mu.to_numpy() / sd, data["b"]), f"u_{v}": data["u"], f"has_{v}": has})
        nfill[v] = int((~has).sum())
    return out, nfill


def harmonic_check(data, harm_ll, nfill):
    """Max |per-year mean log density of each harmonic baseline here - forecast_harmonic's scores.parquet| over its test
    years (rows aligned to the harmonic run only); the two are the same predictive law, so this is ~1e-12."""
    sc = pd.read_parquet(HARM / "scores.parquet")
    diff = 0.0
    for v in nfill:
        for Y, ref in sc[sc.variant == v].set_index("year").logscore.items():
            s = (data["year"] == Y) & data[f"has_{v}"]
            diff = max(diff, abs(harm_ll[v][s].mean() - ref))
    assert diff < 1e-8, f"harmonic baseline log score differs from forecast_harmonic by {diff}"
    return diff


def with_baseline(data, sd0, b, u):
    """Shallow copy of `data` with the baseline columns (sd0, b, u) replaced by the given keys (the GAS state sits on top)."""
    return {**data, "sd0": data[sd0], "b": data[b], "u": data[u]}


def filter_ll(theta, data, last_day, both, n_zones=len(ZONES), full=False, paths=False):
    """Run the GAS filter over days 0..last_day for all zones at once; returns the summed log density (scalar) of hours up
    to last_day, or if full also the per-hour log density (n,). theta = (phi_m, alpha_m[, phi_h, alpha_h]).
    paths: return (tot, ll, mu, sd), with the per-hour predictive mean and sd (n,) (MW) as well (implies full).
    Optional data["fit"] (n,) bool: only those hours enter the summed log density (burn-in hours are filtered, not scored)."""
    pm, am = theta[:2]
    ph, ah = theta[2:] if both else (0.0, 0.0)
    day = data["day"]
    fit = data.get("fit")
    off = np.searchsorted(day, np.arange(last_day + 2))
    m = np.zeros(n_zones)
    h = np.zeros(n_zones)
    s_hist = [(np.zeros(n_zones), np.zeros(n_zones))] * 2   # scores of days D-2, D-1
    full = full or paths
    ll = np.zeros(off[-1] if full else 0)
    mu_all, sd_all = (np.zeros(off[-1]), np.zeros(off[-1])) if paths else (None, None)
    tot = 0.0
    for d in range(last_day + 1):
        sm_old, sh_old = s_hist[0]
        m = pm * m + am * sm_old
        h = ph * h + ah * sh_old
        i0, i1 = off[d], off[d + 1]
        sm = np.zeros(n_zones)
        sh = np.zeros(n_zones)
        if i1 > i0:
            zi = data["zi"][i0:i1]
            sd0, b, u, x = data["sd0"][i0:i1], data["b"][i0:i1], data["u"][i0:i1], data["x"][i0:i1]
            mz, hz = m[zi], h[zi]
            sd = sd0 * np.exp(hz)
            mu = sd0 * (b + mz)
            l = scoring.t_logpdf(x, mu, sd, u)
            tot += (l if fit is None else l[fit[i0:i1]]).sum()
            if full:
                ll[i0:i1] = l
            if paths:
                mu_all[i0:i1], sd_all[i0:i1] = mu, sd
            sc_y, sc_ls, iy, il = gas.t_scores((x - mu) / sd, u)
            cnt = np.maximum(np.bincount(zi, minlength=n_zones), 1)
            sm = np.bincount(zi, sc_y / iy * np.exp(hz), n_zones) / cnt
            sh = np.bincount(zi, sc_ls / il, n_zones) / cnt if both else sh
        s_hist = [s_hist[1], (sm, sh)]
    if paths:
        return tot, ll, mu_all, sd_all
    return (tot, ll) if full else tot


def fit(data, last_day, both, x0):
    """ML estimate of theta on days <= last_day (hours with data["fit"] only, if given): best of the default START and
    the warm start x0 (previous test year's estimate; the likelihood can have a second, worse optimum)."""
    k = 4 if both else 2
    n = ((data["day"] <= last_day) & data.get("fit", True)).sum()
    starts = [np.array(START * (k // 2))] + ([x0] if x0 is not None else [])
    fits = [minimize(lambda t: -filter_ll(t, data, last_day, both) / n, s, method="L-BFGS-B",
                     bounds=BOUNDS["gas_both" if both else "gas_loc"]) for s in starts]
    return min(fits, key=lambda f: f.fun).x


def paired(a, v, ref):
    """(mean, se over years, years better, n years) of the per-year logscore difference a[v] - a[ref]."""
    d = (a[v] - a[ref]).dropna()
    return d.mean(), d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else np.nan, int((d > 0).sum()), len(d)


def harmonic_section(a, pa, nfill, hcheck, hzones):
    """Summary section: GAS on top of the daily-cycle (Fourier) baselines of forecast_harmonic."""
    pairs = [(f"gas_both_{v}", v) for v in nfill] + [(f"gas_both_{v}", "gas_both_kalman") for v in nfill]
    t = pd.DataFrame([(v, ref, *paired(a, v, ref)) for v, ref in pairs if v in a and ref in a],
                     columns=["variant", "reference", "diff", "se_years", "years_better", "n_years"])
    rng = pa[pa.variant.isin([f"gas_both_{v}" for v in nfill])].groupby("variant")[["phi_m", "alpha_m", "phi_h", "alpha_h"]]
    rng = rng.agg(lambda x: f"{x.min():.3f}..{x.max():.3f}")
    return ("\n## GAS on top of the daily-cycle (Fourier) forecast\n\n"
            "Raw ISO forecast errors (actual - raw ISO day-ahead forecast, MW). Baseline = forecast_harmonic's harm_blend / "
            "harm_ewma predictive law (sd0 = its sigma, b = mu / sigma, same tail u as the default cell), each season-year y "
            f"with the hyperparameters selected for y on years {FIRST_TRAIN}..y-1; {FIRST_TRAIN} is burn-in (filtered, left out "
            "of the fit objective). The GAS state shifts the level (in baseline-sd units) and log-scales the sd once per day, 2-day lag; "
            "(phi, alpha) refitted per test year Y on years <= Y-1. diff = variant minus reference (positive = better), "
            "paired by year, se = sd over years / sqrt(n years).\n\n" + t.round(4).to_markdown(index=False) + "\n\n"
            "Fitted (phi, alpha) ranges over test years:\n\n" + rng.to_markdown() + "\n\n"
            + (f"**The harmonic run covered only {len(hzones)} of {len(ZONES)} zones ({', '.join(hzones)}), so the harmonic "
               "baselines are partly the default cell; these rows are not a comparison of the daily-cycle forecast.**\n\n"
               if len(hzones) < len(ZONES) else "")
            + f"Test-year rows without a harmonic prediction (default cell used): {nfill}. Check: the harmonic baseline built "
            f"here matches forecast_harmonic's scores.parquet, max |per-year logscore difference| = {hcheck:.1e} "
            "(asserted < 1e-8); the GAS filter with alpha = 0 reproduces that baseline (asserted).\n")


def main(years):
    OUT.mkdir(parents=True, exist_ok=True)
    wide = ft.load_params()
    th_c, var_c, yrs = fp.load_cubes()
    data = load_all(wide, {"kalman": lambda y: fp.shrunk_wide(wide, th_c, var_c, yrs, y, ["pool_kalman"])[0]["pool_kalman"]})
    bases = {"mem3": with_baseline(data, "sd03", "b3", "u3"), "kalman": with_baseline(data, "sd0_kalman", "b_kalman", "u_kalman")}
    hpath, harm_ll, nfill, hcheck, hzones = HARM / "baseline_pred.parquet", {}, {}, None, []
    if hpath.exists():
        data, _ = add_harmonic(data, hpath)
        hzones = sorted(pd.read_parquet(hpath, columns=["zone"]).zone.astype(str).unique())
        te = np.isin(data["year"], years)
        nfill = {v: int((~data[f"has_{v}"] & te).sum()) for v in _}
        for v in nfill:
            bases[v] = {**with_baseline(data, f"sd0_{v}", f"b_{v}", f"u_{v}"), "fit": data["year"] > FIRST_TRAIN}
            harm_ll[v] = scoring.t_logpdf(data["x"], data[f"sd0_{v}"] * data[f"b_{v}"], data[f"sd0_{v}"], data[f"u_{v}"])
        hcheck = harmonic_check(data, harm_ll, nfill)
        for v in nfill:   # alpha = 0 reproduces the baseline exactly
            l0 = filter_ll(np.array([0.9, 0.0, 0.9, 0.0]), bases[v], int(data["day"].max()), True, full=True)[1]
            assert np.array_equal(l0, harm_ll[v][:len(l0)]), f"alpha = 0 does not reproduce {v}"
        print("harmonic baselines", nfill, "max |logscore diff| vs forecast_harmonic", hcheck, flush=True)
    yr_last_day = {y: int(data["day"][data["year"] == y].max()) for y in range(FIRST_TRAIN, LAST_Y + 1)}
    recs, pars = [], []
    warm = {"gas_loc": None, "gas_both": None, **{f"gas_both_{k}": None for k in bases}}
    ll_base = {"default": scoring.t_logpdf(data["x"], data["sd0"] * data["b"], data["sd0"], data["u"]),
               "mem3": scoring.t_logpdf(data["x"], data["sd03"] * data["b3"], data["sd03"], data["u3"]),
               "pool_kalman": scoring.t_logpdf(data["x"], data["sd0_kalman"] * data["b_kalman"], data["sd0_kalman"],
                                               data["u_kalman"]), **harm_ll}
    for Y in years:
        t = data["year"] == Y
        ll = dict(ll_base)
        runs = [(False, "gas_loc", data), (True, "gas_both", data)] + [(True, f"gas_both_{k}", d) for k, d in bases.items()]
        for both, name, dd in runs:
            th = fit(dd, yr_last_day[Y - 1], both, warm[name])
            warm[name] = th
            ll[name] = filter_ll(th, dd, yr_last_day[Y], both, full=True)[1]
            pars.append((Y, name, *th, *([np.nan] * (4 - len(th)))))
        for k, v in ll.items():
            v = np.pad(v, (0, len(t) - len(v)))   # filter output stops at the last day of Y
            recs.append((Y, k, v[t].mean(), int(t.sum())))
        print(Y, {k: round(float(r[2]), 4) for r in recs[-len(ll):] for k in [r[1]]}, flush=True)
    sc = pd.DataFrame(recs, columns=["year", "variant", "logscore", "n_hours"])
    pa = pd.DataFrame(pars, columns=["year", "variant", "phi_m", "alpha_m", "phi_h", "alpha_h"])
    sc.to_parquet(OUT / "scores.parquet")
    pa.to_parquet(OUT / "fitted_params.parquet")
    a = sc.pivot(index="year", columns="variant", values="logscore")
    t = pd.DataFrame({"mean_logscore": a.mean()})
    for ref in ("default", "mem3", "gas_both"):
        d = a.sub(a[ref], axis=0)
        t[f"diff_vs_{ref}"] = d.mean()
        t[f"se_{ref}"] = d.std(ddof=1) / np.sqrt(d.count())
        t[f"years_better_{ref}"] = (d > 0).sum()
    t = t.sort_values("mean_logscore", ascending=False)
    with open(OUT / "summary.md", "w") as f:
        f.write(f"# Score-driven (GAS) bias/scale update vs yearly step ({ft.REGION})\n\nRaw ISO forecast errors (actual - raw ISO day-ahead forecast, MW). Test years {years[0]}..{years[-1]}; mean log predictive density per zone-hour, "
                "all zones pooled; diff = variant minus reference (positive = better), paired by year, se over years. "
                "Deterministic (no randomness). OPF solves: 0. " + ft.fallback_line() + " (fallback cells use the raw earlier-year value, not a pooled one). Model, 2-day lag and I^-1 scaling: see experiments/forecast_gas.py docstring.\n\n"
                + t.round(4).to_markdown() + "\n\nFitted static parameters (pooled over zones, ML on years <= Y-1):\n\n"
                + pa.groupby("variant")[["phi_m", "alpha_m", "phi_h", "alpha_h"]].agg(["mean", "min", "max"]).round(3).to_markdown()
                + "\n\nPer year:\n\n" + pa.round(3).to_markdown(index=False) + "\n\nPer-year logscore:\n\n" + a.round(4).to_markdown() + "\n")
        if nfill:
            f.write(harmonic_section(a, pa, nfill, hcheck, hzones))
    print(t.round(4).to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", type=int, nargs="+", default=list(range(FIRST, LAST_Y + 1)))
    ap.add_argument("--out", default=None, help="output directory (default results/<dataset>_forecast_gas)")
    ap.add_argument("--harmonic", default=None, help="forecast_harmonic output directory (default results/<dataset>_forecast_harmonic)")
    a = ap.parse_args()
    OUT = Path(a.out) if a.out else OUT
    HARM = Path(a.harmonic) if a.harmonic else HARM
    main(a.years)
