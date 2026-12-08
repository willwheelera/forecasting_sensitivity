"""Forecast skill of the error models: do they predict the raw ISO forecast error, or only shift the raw ISO
day-ahead forecast slightly? Selected dataset (DATASET env var), test season-years Y = FIRST..LAST_Y of forecast_test.

x (MW) = raw ISO forecast error = actual - raw ISO day-ahead forecast. Each model gives a Student-t predictive law per
zone-hour (mean mu, sd, tail u = the default cell's 1/nu); the modified error is x - mu (the raw forecast corrected by
the model mean). Models (all out of sample, inputs from years <= Y-1 and errors through day D-2):
  raw                  mu = 0: the raw ISO forecast as is (point accuracy only, no sd).
  static               mu = 0, one sd per zone = rms of x over all season-years FIRST_TRAIN..Y-1 (moment fit), tail u of the
                       default cell: a distribution with no tracking at all (log-score reference).
  block                forecast_test default cell (zone, season, 4-h block, season-year Y-1; b, log_s, 1/nu).
  harm_blend           forecast_harmonic daily-cycle forecast (baseline_pred.parquet).
  gas_both_kalman      forecast_gas GAS level/scale update on the pool_kalman cell.
  gas_both_harm_blend  forecast_gas GAS update on harm_blend: the REFERENCE model (adopted by the user).
GAS paths come from forecast_gas.filter_ll(paths=True) with the fitted (phi, alpha) of results/<name>_forecast_gas/
fitted_params.parquet; the per-year mean log density of block, harm_blend and the GAS variants is asserted equal to
forecast_gas's scores.parquet (to 1e-8), so the predictive laws here are those scored there.

Metrics per test year, all zones pooled; table entries = mean over test years, se = sd over years / sqrt(n years),
differences paired by year (the year is the nearly independent unit, as in forecast_gas):
  1. RMSE, MAE (MW) of x - mu; MSE reduction = 1 - MSE(x - mu) / MSE(x) (%).
  2. mean log predictive density per zone-hour (log per MW), diff vs static; coverage of the central 90% interval.
  3. Tracking, per zone-day with >= MIN_HOURS hours:
     day-to-day bias:  realized = mean of x over the day's hours, predicted = mean of mu;
     within-day shape: realized = x - its day mean, predicted = mu - its day mean, per hour;
     spread:           realized = log rms over the day of (x - mu) (daily rms, includes the day's mean miss) or of
                       (x - mu) minus its day mean (within-day rms), predicted = mean over the day of log sd; both
                       realized series depend on the model's mu.
  MSE split (1b): mean(e^2) = zone-year mean^2 + day deviations^2 + within-day deviations^2 (mse_split), e = x or x - mu.
     R^2 = 1 - SS(realized - predicted) / SS(realized) and correlation, both computed after demeaning each series within
     the zone (bias, spread: per zone over the year's days) or within the zone-day (shape), and pooled over zones by
     summing sums of squares (grouped_r2_corr). So between-zone differences in level do not count as tracking, and
     zones with larger MW errors weigh more. raw / static predict 0 bias and a constant sd: R^2 = 0, correlation n/a.
No randomness. OPF solves: 0.

Run order: forecast_harmonic.py, forecast_gas.py, then this script.
Run:  OMP_NUM_THREADS=4 uv run python experiments/forecast_skill.py
"""
import time

import numpy as np
import pandas as pd

from experiments import forecast_gas as fg, forecast_pooling as fp, forecast_test as ft
from lmpsens import scoring

OUT = ft.ROOT / f"{ft.NAME}_forecast_skill"
FIRST_TRAIN, FIRST, LAST_Y = ft.FIRST_TRAIN, ft.FIRST, ft.LAST_Y
MODELS = ["raw", "static", "block", "harm_blend", "gas_both_kalman", "gas_both_harm_blend"]
GAS = {"gas_both_kalman": ("sd0_kalman", "b_kalman", "u_kalman"),
       "gas_both_harm_blend": ("sd0_harm_blend", "b_harm_blend", "u_harm_blend")}
CHECK = {"block": "default", "harm_blend": "harm_blend", "gas_both_kalman": "gas_both_kalman",
         "gas_both_harm_blend": "gas_both_harm_blend"}   # model here -> variant in forecast_gas scores.parquet
REF = "gas_both_harm_blend"
MIN_HOURS = 20


def grouped_r2_corr(real, pred, g):
    """Within-group R^2 and correlation pooled over groups. real, pred, g (n,), g integer group labels.
    dr, dp = real, pred minus their group means; R^2 = 1 - sum (dr - dp)^2 / sum dr^2,
    corr = sum dr dp / sqrt(sum dr^2 sum dp^2) (nan if dp is identically 0)."""
    cnt = np.maximum(np.bincount(g), 1)
    dr = real - (np.bincount(g, real) / cnt)[g]
    dp = pred - (np.bincount(g, pred) / cnt)[g]
    ssr, ssp = (dr ** 2).sum(), (dp ** 2).sum()
    corr = (dr * dp).sum() / np.sqrt(ssr * ssp) if ssp > 1e-20 * ssr else np.nan
    return 1 - ((dr - dp) ** 2).sum() / ssr, corr


def load():
    """forecast_gas data (all season-years, sorted by (day, zone)) with the kalman and harmonic baselines."""
    wide = ft.load_params()
    th_c, var_c, yrs = fp.load_cubes()
    data = fg.load_all(wide, {"kalman": lambda y: fp.shrunk_wide(wide, th_c, var_c, yrs, y, ["pool_kalman"])[0]["pool_kalman"]})
    data, _ = fg.add_harmonic(data, fg.HARM / "baseline_pred.parquet")
    return data


def static_sd(data, Y):
    """(n,) sd of the static model for year Y: per zone rms of x over season-years FIRST_TRAIN..Y-1 (MW)."""
    p = data["year"] < Y
    nz = data["zi"].max() + 1
    ms = np.bincount(data["zi"][p], data["x"][p] ** 2, nz) / np.bincount(data["zi"][p], minlength=nz)
    return np.sqrt(ms)[data["zi"]]


def predictions(data, pa, Y):
    """{model: (mu, sd, u)} on the rows of season-year Y (arrays (n_Y,)); raw has sd = nan."""
    t = np.flatnonzero(data["year"] == Y)
    u = data["u"][t]
    out = {"raw": (np.zeros(len(t)), np.full(len(t), np.nan), u),
           "static": (np.zeros(len(t)), static_sd(data, Y)[t], u),
           "block": (data["sd0"][t] * data["b"][t], data["sd0"][t], u),
           "harm_blend": (data["sd0_harm_blend"][t] * data["b_harm_blend"][t], data["sd0_harm_blend"][t], data["u_harm_blend"][t])}
    last = int(data["day"][t].max())
    for name, cols in GAS.items():
        th = pa.loc[(Y, name), ["phi_m", "alpha_m", "phi_h", "alpha_h"]].to_numpy(float)
        _, _, mu, sd = fg.filter_ll(th, fg.with_baseline(data, *cols), last, True, paths=True)
        out[name] = (mu[t], sd[t], data[cols[2]][t])
    return t, out


def mse_split(e, zi, g):
    """Exact split (3,) of mean(e^2) (MW^2) into zone-year mean, day deviations and within-day deviations.
    e, zi, g (n,): error, zone index, zone-day index. With m_z the mean of e over the zone's rows and d the zone-day mean,
    e = m_z + (d - m_z) + (e - d); the three terms are orthogonal over the rows, so the mean squares add to mean(e^2)."""
    mz = (np.bincount(zi, e) / np.maximum(np.bincount(zi), 1))[zi]
    d = (np.bincount(g, e) / np.bincount(g))[g]
    return np.array([np.mean(mz ** 2), np.mean((d - mz) ** 2), np.mean((e - d) ** 2)])


def year_metrics(x, zi, day, mu, sd, u):
    """Scalar metrics of one model in one year (dict) and the zone-day table (DataFrame). All inputs (n,)."""
    e = x - mu
    m = dict(mse=np.mean(e ** 2), mae=np.mean(np.abs(e)))
    if np.isfinite(sd).all():
        lo, hi = scoring.t_ppf(0.05, mu, sd, u), scoring.t_ppf(0.95, mu, sd, u)
        m.update(logscore=scoring.t_logpdf(x, mu, sd, u).mean(), cover90=np.mean((x >= lo) & (x <= hi)))
    zd = zi * (day.max() + 1) + day
    _, g, cnt = np.unique(zd, return_inverse=True, return_counts=True)
    mean = lambda v: np.bincount(g, v) / cnt
    m.update(zip(["mse_zoneyear", "mse_day", "mse_within"], mse_split(e, zi, g)))
    ed = e - mean(e)[g]
    dd = pd.DataFrame(dict(zi=(np.bincount(g, zi) // cnt).astype(int), day=(np.bincount(g, day) // cnt).astype(int), n_hours=cnt,
                           bias_real=mean(x), bias_pred=mean(mu), logrms_real=0.5 * np.log(mean(e ** 2)),
                           logrms_within_real=0.5 * np.log(mean(ed ** 2)),
                           logsd_pred=mean(np.log(sd)) if np.isfinite(sd).all() else np.nan))
    full = cnt >= MIN_HOURS
    d = dd[full]
    m["bias_r2"], m["bias_corr"] = grouped_r2_corr(d.bias_real.to_numpy(), d.bias_pred.to_numpy(), d.zi.to_numpy())
    r = full[g]
    m["shape_r2"], m["shape_corr"] = grouped_r2_corr(x[r] - mean(x)[g][r], mu[r] - mean(mu)[g][r], g[r])
    has_sd = "logscore" in m
    for c, col in [("spread_corr", "logrms_real"), ("spread_within_corr", "logrms_within_real")]:
        m[c] = grouped_r2_corr(d[col].to_numpy(), d.logsd_pred.to_numpy(), d.zi.to_numpy())[1] if has_sd else np.nan
    return m, dd


def mean_se(v):
    """'mean ± se' over years of a per-year Series (se = sd / sqrt(n)); '-' if all nan."""
    v = v.dropna()
    if v.empty:
        return "-"
    return f"{v.mean():.3f} ± {v.std(ddof=1) / np.sqrt(len(v)):.3f}" if len(v) > 1 else f"{v.mean():.3f}"


def check_scores(met):
    """Max |per-year logscore here - forecast_gas scores.parquet| over CHECK models and test years; asserted < 1e-8."""
    sc = pd.read_parquet(fg.OUT / "scores.parquet").set_index(["year", "variant"]).logscore
    diff = max(abs(met.loc[(Y, k), "logscore"] - sc.loc[(Y, v)]) for k, v in CHECK.items() for Y in met.index.levels[0])
    assert diff < 1e-8, f"log score differs from forecast_gas scores.parquet by {diff}"
    return diff


def write_summary(met, years, diff, secs):
    """summary.md: plain reading, then one table per item."""
    a = met.reset_index()
    piv = lambda c: a.pivot(index="year", columns="model", values=c)
    mse, ls = piv("mse"), piv("logscore")
    red = 100 * (1 - mse.div(mse["raw"], axis=0))
    parts = ["mse_zoneyear", "mse_day", "mse_within"]
    red_part = {c: 100 * (piv(c)["raw"] - piv(c)[REF]) / (mse["raw"] - mse[REF]) for c in parts}
    rows1, rows2, rows3, rows4 = [], [], [], []
    for k in MODELS:
        rows4.append((k, "raw" if k in ("raw", "static") else "modified", mean_se(mse[k]), *(mean_se(piv(c)[k]) for c in parts)))
        rows1.append((k, "raw" if k in ("raw", "static") else "modified", mean_se(np.sqrt(piv("mse")[k])), mean_se(piv("mae")[k]),
                      "0" if k == "raw" else mean_se(red[k])))
        if k != "raw":
            d = ls[k] - ls["static"]
            rows2.append((k, mean_se(ls[k]), "0" if k == "static" else mean_se(d), int((d > 0).sum()), mean_se(piv("cover90")[k])))
        rows3.append((k, *(mean_se(piv(c)[k]) for c in ["bias_r2", "bias_corr", "shape_r2", "shape_corr", "spread_corr",
                                                     "spread_within_corr"])))
    f = lambda c: piv(c)[REF].mean()
    reading = (f"- The reference model ({REF}) removes {red[REF].mean():.0f}% of the raw ISO forecast's MSE "
               f"(RMSE {np.sqrt(mse['raw']).mean():.0f} -> {np.sqrt(mse[REF]).mean():.0f} MW, mean over years); "
               f"{red_part['mse_zoneyear'].mean():.0f}% of that reduction is the zone-year mean error, "
               f"{red_part['mse_day'].mean():.0f}% day deviations, {red_part['mse_within'].mean():.0f}% within-day deviations (table 1b).\n"
               f"- It captures R^2 {f('bias_r2'):.2f} of the day-to-day variation of the daily mean error around each zone's mean "
               f"for that year (corr {f('bias_corr'):.2f}; zone and year-to-year levels are not counted) "
               f"and R^2 {f('shape_r2'):.2f} of the hour-to-hour variation within a day (corr {f('shape_corr'):.2f}).\n"
               f"- Its predicted daily log sd correlates {f('spread_corr'):.2f} with the daily rms of the modified error "
               f"({f('spread_within_corr'):.2f} with its within-day rms); log score {(ls[REF] - ls['static']).mean():+.3f} "
               f"per zone-hour vs the static no-tracking model.\n")
    h4 = ["model", "error", "MSE (MW^2)", "zone-year mean", "day deviations", "within-day deviations"]
    h1 = ["model", "error", "RMSE (MW)", "MAE (MW)", "MSE reduction vs raw (%)"]
    h2 = ["model", "mean logscore", "diff vs static", "years better", "cover90"]
    h3 = ["model", "bias R^2", "bias corr", "shape R^2", "shape corr", "spread corr (daily rms)", "spread corr (within-day rms)"]
    tab = lambda rows, h: pd.DataFrame(rows, columns=h).to_markdown(index=False)
    txt = (f"# Forecast skill of the error models ({ft.REGION})\n\n{reading}\n"
           f"Test season-years {years[0]}..{years[-1]} ({len(years)}), all zones pooled; mean over years ± se (sd over years / "
           f"sqrt(n years)), differences paired by year. x = raw ISO forecast error (actual - raw ISO day-ahead forecast, MW); "
           f"modified error = x - mu (raw minus the model mean). Models and definitions: experiments/forecast_skill.py docstring. "
           f"Deterministic (no randomness). OPF solves: 0. Check: per-year log score of block, harm_blend and the GAS variants "
           f"matches forecast_gas scores.parquet, max |diff| = {diff:.1e} (asserted < 1e-8). Run time {secs:.0f} s. "
           f"The years are not fully independent (the GAS state and the rolling refits carry over from year to year), so the "
           f"se over years is somewhat optimistic.\n\n"
           f"## 1. Point accuracy (raw and static: mu = 0, raw ISO forecast error x; other rows: modified error x - mu)\n\n"
           f"{tab(rows1, h1)}\n\n"
           f"## 1b. MSE split (MW^2): zone-year mean of the error, day means around it, hours around the day mean "
           f"(all hours; the three parts add to the MSE)\n\n{tab(rows4, h4)}\n\n"
           f"## 2. Distribution (log density per zone-hour, log per MW; static = mu 0, one sd per zone from prior years)\n\n"
           f"{tab(rows2, h2)}\n\n"
           f"## 3. Tracking (zone-days with >= {MIN_HOURS} hours; R^2 and corr after removing the mean per zone-year, pooled "
           f"over zones: day-to-day variation around each zone's mean for that year; zone and year-to-year levels are not counted)\n\n"
           f"bias: daily mean of the raw ISO forecast error x vs daily mean of mu (day-to-day). shape: hourly x minus its "
           f"day mean vs mu minus its day mean (hour-to-hour within a day). spread: daily mean log sd vs (daily rms) log rms "
           f"of the modified error x - mu over the day, which includes the day's mean miss, or (within-day rms) log rms of "
           f"x - mu minus its day mean. Both realized spread series depend on the model's mu, so they differ between models.\n\n"
           f"{tab(rows3, h3)}\n")
    (OUT / "summary.md").write_text(txt)
    return reading


def main():
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    data = load()
    pa = pd.read_parquet(fg.OUT / "fitted_params.parquet").set_index(["year", "variant"])
    years = list(range(FIRST, LAST_Y + 1))
    recs, days = [], []
    for Y in years:
        t, pred = predictions(data, pa, Y)
        x, zi, day = data["x"][t], data["zi"][t], data["day"][t]
        for k in MODELS:
            m, dd = year_metrics(x, zi, day, *pred[k])
            recs.append(dict(year=Y, model=k, **m))
            days.append(dd.assign(year=Y, model=k))
        print(Y, f"{time.time() - t0:.0f} s", flush=True)
    met = pd.DataFrame(recs).set_index(["year", "model"])
    diff = check_scores(met)
    met.reset_index().to_parquet(OUT / "metrics.parquet")
    pd.concat(days, ignore_index=True).to_parquet(OUT / "daily.parquet")
    print(write_summary(met, years, diff, time.time() - t0))


if __name__ == "__main__":
    main()
