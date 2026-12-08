"""Xie et al. (2025) load-forecast correction on the selected dataset (DATASET env var; experiments.dataset), scored
against our day-ahead bias estimators on the same hours.

Errors before correction are raw ISO forecast errors e = actual - ISO day-ahead forecast F (MW); after correction they
are modified-forecast errors e - mu, mu the predicted error (MW). Per zone, for each target month M (paper Sec. 5):
  BC  e_t = f2(F_t) + xi_t, f2 XGBoost with 20 trees, depth 3, learning rate 0.1, other settings default (Sec. 6.1),
      input the forecast value F_t only; trained on the zone's errors in the 3 months before the cutoff, retrained monthly.
  EP  xi_t = rho xi_(t-1) + eps_t: rho by least squares (no intercept) over consecutive-hour pairs of the window's
      in-sample residuals xi = e - f2(F); forecast xi_hat_t = rho^(t - t0) xi_t0, t0 the newest known hour.
  mu_t = f2(F_t) + rho^(t - t0) xi_t0   ('xie'; 'xie_bc' is f2(F_t) alone).
Day-ahead cutoff (as forecast_test and bias_tracking): for target day D only errors through the end of D-2 are known.
The month-M model is trained on [M - 1 day - 3 months, M - 1 day), so it is fixed for the whole month (the window ends
at the cutoff of M's first day); t0 is the newest observed hour before D - 1 day (25 + h hours before hour h of D when
present).

Compared on the same rows (zone-hours with an observed error whose zone-day has a bias_tracking estimate):
  none          mu = 0 (the raw ISO forecast)
  bt <name>     bias_tracking day-t estimates (predictions.parquet, target i, sd units) times the series' trailing
                monthly sd (bias_tracking.load_daily), the same mu for all hours of the day
  ft_default, ft_dayahead   forecast_test's default bias and its dayahead variant (season-year TARGET only),
                recomputed with forecast_test's functions (its saved scores.parquet has no per-hour data)
Scores, zones pooled (all zone-hours) and per zone:
  rmse_MW         of the modified-forecast error e - mu;
  logscore, cover90   (TARGET only) with every mean placed in forecast_test's default_step interval (sd, 1/nu), so only
                  the mean differs between methods;
  mse_x           bias_tracking's target (i): squared error of the day-mean of mu / sd against the observed daily x
                  (sd units; its MSE column, not Delta^2).
se: TARGET as forecast_test (circular 4-day block bootstrap over days, error_autocorr.block_weights, 500 resamples, seed
SEED); all test years as bias_tracking (whole season-years resampled, 500 resamples, seed SEED + 1). Differences paired.

Writes results/<DATASET>_xie2025/: scores.parquet (per method, zone, date: sums sse, n, logpdf, cover, sqerr_x),
totals.parquet (period, method, zone, metric, value, se, diff vs none, se), rho.parquet (zone, month, rho, n_train),
summary.md.

Run:  OMP_NUM_THREADS=4 uv run python experiments/xie2025.py [--zones NYC] [--years 2025]
"""
import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

from experiments import bias_tracking as bt
from experiments import error_autocorr as autocorr
from experiments import forecast_test as ft
from experiments.dataset import NAME, YEAR_START, ZONES, load_errors
from experiments.period import TEST_YEARS, season_year
from lmpsens import scoring

OUT = Path(__file__).resolve().parents[1] / "results" / f"{NAME}_xie2025"
SEED = 20261125
N_BOOT = 500
FT_BOOT = 500                  # forecast_test's default --boot: its r_DA pooling rule depends on the bootstrap
WINDOW_MONTHS = 3
MIN_TRAIN = 24 * 30            # fewest training hours accepted for a month model
XGB = dict(n_estimators=20, max_depth=3, learning_rate=0.1)
REF = "bt kalman"              # bias_tracking's recommended estimator: second paired-difference reference
BT_EST = ["trail 30", "ewma 14", "curve+ewma 14", "curve+ewma 30", "shrink", "reg3", "blup", "kalman"]
HOUR = np.timedelta64(1, "h")
DAY = np.timedelta64(1, "D")


def train_window(t, month_start, months=WINDOW_MONTHS):
    """(n,) bool: hours t (n,) datetime64 in [month_start - 1 day - months, month_start - 1 day), i.e. errors known at
    the day-ahead cutoff (end of D-2) of the month's first day D = month_start."""
    end = np.datetime64(pd.Timestamp(month_start) - pd.Timedelta(days=1))
    start = np.datetime64(pd.Timestamp(month_start) - pd.Timedelta(days=1) - pd.DateOffset(months=months))
    return (t >= start) & (t < end)


def fit_ar1(t, xi):
    """AR(1) coefficient rho = sum xi_s xi_(s-1) / sum xi_(s-1)^2 over pairs of consecutive hours (t (n,) sorted
    datetime64, xi (n,) MW); least squares without intercept."""
    ok = np.diff(t) == HOUR
    a, b = xi[1:][ok], xi[:-1][ok]
    return float(a @ b / (b @ b))


def latest_index(t_obs, t):
    """Index (n,) into t_obs (m,) sorted of the newest observed hour before day(t) - 1 day (errors through the end of
    D-2), -1 if none; and the lag (n,) in hours from it to t."""
    cut = t.astype("datetime64[D]") - DAY
    j = np.searchsorted(t_obs, cut, side="left") - 1
    lag = np.where(j >= 0, (t - t_obs[np.maximum(j, 0)]) / HOUR, np.nan)
    return j, lag


def fit_bias_learner(F, e, seed=SEED):
    """XGBoost weak learner f2 (paper Sec. 6.1) of the raw error e (n,) MW on the forecast F (n,) MW."""
    import xgboost
    p = dict(objective="reg:squarederror", max_depth=XGB["max_depth"], eta=XGB["learning_rate"], seed=seed, nthread=4)
    return xgboost.train(p, xgboost.DMatrix(np.asarray(F, float)[:, None], label=e), num_boost_round=XGB["n_estimators"])


def predict_bias(f2, F):
    """f2(F) (n,) MW for forecasts F (n,) MW."""
    import xgboost
    return f2.predict(xgboost.DMatrix(np.asarray(F, float)[:, None]))


def zone_predict(t, F, e, months, seed=SEED):
    """Xie correction for one zone. t (n,) sorted datetime64 hours, F (n,) forecast MW, e (n,) raw error MW (NaN where
    unknown), months: month starts to predict. Returns bc (n,) = f2(F), ep (n,) = rho^lag xi_t0 (NaN outside `months`;
    ep 0 where no earlier error) and a DataFrame (month, rho, n_train) per month."""
    ok = np.isfinite(e) & np.isfinite(F)
    t_ok, F_ok, e_ok = t[ok], F[ok], e[ok]
    j, lag = latest_index(t_ok, t)
    mon = t.astype("datetime64[M]")
    bc, ep = np.full(len(t), np.nan), np.full(len(t), np.nan)
    recs = []
    for M in months:
        rows = mon == pd.Timestamp(M).to_datetime64().astype("datetime64[M]")
        if not rows.any():
            continue
        win = train_window(t_ok, M)
        if win.sum() < MIN_TRAIN:
            raise ValueError(f"only {win.sum()} training hours for month {M}")
        f2 = fit_bias_learner(F_ok[win], e_ok[win], seed)
        rho = fit_ar1(t_ok[win], e_ok[win] - predict_bias(f2, F_ok[win]))
        bc[rows] = predict_bias(f2, F[rows])
        jj = j[rows]
        xi0 = e_ok[np.maximum(jj, 0)] - predict_bias(f2, F_ok[np.maximum(jj, 0)])
        ep[rows] = np.where(jj >= 0, rho ** lag[rows] * xi0, 0.0)
        recs.append((pd.Timestamp(M), rho, int(win.sum())))
    return bc, ep, pd.DataFrame(recs, columns=["month", "rho", "n_train"])


def xie_all(e, zones, years):
    """Xie predictions for zones over season-years `years`: rows of e (t, zone, forecast, error) with columns xie_bc,
    xie (MW), and the rho table."""
    months = pd.date_range(f"{min(years)}-{YEAR_START:02d}-01", periods=12 * (max(years) - min(years) + 1), freq="MS")
    out, rh = [], []
    for z in zones:
        d = e[e.zone == z].sort_values("t").reset_index(drop=True)
        bc, ep, r = zone_predict(d.t.to_numpy(), d.forecast.to_numpy(), d.error.to_numpy(), months)
        out.append(d.assign(xie_bc=bc, xie=bc + ep))
        rh.append(r.assign(zone=z))
    return pd.concat(out, ignore_index=True), pd.concat(rh, ignore_index=True)


def bt_means(zones, years):
    """bias_tracking day-t estimates in MW: DataFrame (zone, date, x_obs, sd, <estimator>...) on its test days."""
    p = pd.read_parquet(bt.OUT / "predictions.parquet").query("target == 'i' and estimator in @BT_EST and series in @zones")
    p = p[np.isin(season_year(p.date), years)]
    w = p.pivot_table(index=["series", "date"], columns="estimator", values="estimate").reset_index()
    obs = p.drop_duplicates(["series", "date"]).set_index(["series", "date"]).observed
    w["x_obs"] = obs.reindex(pd.MultiIndex.from_frame(w[["series", "date"]])).to_numpy()
    _, _, names, sd_m = bt.load_daily(load_errors())
    sd = bt.sd_at(sd_m, w.date)                                              # (N, S)
    w["sd"] = sd[np.arange(len(w)), [names.index(z) for z in w.series]]
    return w.rename(columns={"series": "zone"})


def ft_means(rows):
    """forecast_test's default (mu0) and dayahead (mu0 + correction) means (n,) MW and default_step interval (sd, u) on its
    TARGET rows, recomputed with its functions (its seed and bootstrap size, so r_DA matches its run)."""
    ac = autocorr.estimate(load_errors(), ft.LAST, FT_BOOT)
    wide, step = ft.load_params(), ft.step_table()
    mu0, sd0, _ = ft.predict(wide, {}, rows, step)
    _, sd, u = ft.predict(wide, dict(step=True), rows, step)
    corr = ft.correction(rows, mu0, sd0, "da", ac["da"]["r"], ft.previous_tail(wide))
    return mu0, mu0 + corr, sd, u


def day_table(h, methods, band):
    """Per (method, zone, date) sums from hourly rows h: sse (MW^2), n, logpdf, cover (NaN without interval), and sqerr_x of
    the day-mean mu / sd against x_obs (sd units)."""
    out = []
    for m in methods:
        r = h.assign(se2=(h.error - h[m]) ** 2, mux=h[m] / h.sd)
        if band:
            mu = h[m].to_numpy()
            lo = scoring.t_ppf(0.05, mu, h.band_sd.to_numpy(), h.band_u.to_numpy())
            hi = scoring.t_ppf(0.95, mu, h.band_sd.to_numpy(), h.band_u.to_numpy())
            r["lp"] = scoring.t_logpdf(h.error.to_numpy(), mu, h.band_sd.to_numpy(), h.band_u.to_numpy())
            r["cv"] = ((h.error >= lo) & (h.error <= hi)).astype(float)
        else:
            r["lp"] = r["cv"] = np.nan
        g = r.groupby(["zone", "date"]).agg(sse=("se2", "sum"), n=("se2", "count"), logpdf=("lp", "sum"),
                                            cover=("cv", "sum"), mux=("mux", "mean"), x_obs=("x_obs", "first"))
        if not band:  # groupby sum turns all-NaN groups into 0
            g[["logpdf", "cover"]] = np.nan
        g["sqerr_x"] = (g.mux - g.x_obs) ** 2
        out.append(g.drop(columns=["mux", "x_obs"]).reset_index().assign(method=m))
    return pd.concat(out, ignore_index=True)


def totals(d, unit, wts, methods, period):
    """Pooled and per-zone scores of day table d over resampling units (column `unit`, values 0..U-1) with bootstrap
    counts wts (B, U): value, se, and paired differences (with se) vs 'none' and vs REF."""
    zones = sorted(d.zone.unique()) + ["ALL"]
    U = wts.shape[1]
    recs = []
    stats = {}
    for m in methods:
        dm = d[d.method == m]
        S = np.zeros((5, len(zones), U))                                     # sse, n, logpdf, cover, sqerr_x
        for i, z in enumerate(zones):
            dz = dm if z == "ALL" else dm[dm.zone == z]
            for k, c in enumerate(["sse", "n", "logpdf", "cover", "sqerr_x"]):
                S[k, i] = np.bincount(dz[unit], weights=dz[c], minlength=U)
        nd = np.stack([np.bincount(dm[unit][dm.zone == z] if z != "ALL" else dm[unit], minlength=U) for z in zones])

        def met(Sx, ndx):
            return dict(rmse_MW=np.sqrt(Sx[0] / Sx[1]), logscore=Sx[2] / Sx[1], cover90=Sx[3] / Sx[1], mse_x=Sx[4] / ndx)
        point = met(S.sum(-1), nd.sum(-1))
        boot = met(np.einsum("bu,kzu->kbz", wts, S), np.einsum("bu,zu->bz", wts, nd))
        stats[m] = (point, boot)
    for m in methods:
        point, boot = stats[m]
        for k in point:
            if np.all(np.isnan(point[k])):
                continue
            se = boot[k].std(0, ddof=1)
            dd = point[k] - stats["none"][0][k]
            dse = (boot[k] - stats["none"][1][k]).std(0, ddof=1)
            dk = point[k] - stats[REF][0][k]
            dkse = (boot[k] - stats[REF][1][k]).std(0, ddof=1)
            recs += [(period, m, z, k, point[k][i], se[i], dd[i], dse[i], dk[i], dkse[i]) for i, z in enumerate(zones)]
    return pd.DataFrame(recs, columns=["period", "method", "zone", "metric", "value", "se", "diff_none", "diff_se",
                                       "diff_ref", "diff_ref_se"])


def write_summary(tot, rho, h, years, info):
    """summary.md: settings, pooled score tables for the TARGET season-year and all test years, rho."""
    L = [f"# Xie et al. (2025) bias correction vs our day-ahead estimators, {NAME.upper()}", "",
         "Errors before correction: raw ISO forecast errors e = actual - day-ahead forecast (MW). After correction: "
         "modified-forecast errors e - mu. Day-ahead cutoff: errors through the end of D-2 only.",
         f"xie = XGBoost f2(F) ({XGB}, input the forecast F only, xgboost {info['xgb']}, base_score default) on a "
         f"{WINDOW_MONTHS}-month window ending at D-2 of the month's first day, retrained monthly, plus AR(1) "
         "rho^(t-t0) xi_t0 with t0 the newest known hour (lag 25 + h); xie_bc = f2(F) alone.",
         f"Seed {SEED}; {N_BOOT} bootstrap resamples; zones {', '.join(info['zones'])}; "
         f"{len(h)} zone-hours over season-years {min(years)}-{max(years)}. Runtime {info['secs']:.0f} s "
         f"({info['n_fits']} XGBoost fits, {info['fit_secs']:.0f} s).", ""]
    for period, head, se_txt in [("target", f"Season-year {ft.TARGET} (forecast_test's period)", "circular 4-day block bootstrap over days"),
                                 ("test_years", f"All test season-years {min(years)}-{max(years)} (bias_tracking's)", "whole season-years resampled")]:
        p = tot[(tot.period == period) & (tot.zone == "ALL")]
        if p.empty:
            continue
        mets = [m for m in ["rmse_MW", "logscore", "cover90", "mse_x"] if p[p.metric == m].value.notna().any()]
        L += [f"## {head}", "", f"Zones pooled; scores of the modified (corrected) forecast error, none = raw ISO forecast error; se by {se_txt}; d0 = method - none, dK = method - {REF}, paired se.", "",
              "| method | " + " | ".join(f"{m} (se) | d0 (se) | dK (se)" for m in mets) + " |",
              "|---|" + "---|---|---|" * len(mets)]
        for m in p.method.unique():
            q = p[p.method == m].set_index("metric")
            L.append(f"| {m} | " + " | ".join(
                f"{q.value[k]:.3f} ({q.se[k]:.3f}) | {q.diff_none[k]:+.3f} ({q.diff_se[k]:.3f}) | "
                f"{q.diff_ref[k]:+.3f} ({q.diff_ref_se[k]:.3f})" for k in mets) + " |")
        L.append("")
    L += ["## AR(1) coefficient rho (hourly, per zone-month)", "",
          f"median {rho.rho.median():.3f}, 5-95% {rho.rho.quantile(0.05):.3f}-{rho.rho.quantile(0.95):.3f}; "
          f"rho^25 at the median {rho.rho.median() ** 25:.3f}, rho^48 {rho.rho.median() ** 48:.3f} "
          "(day-ahead lags 25-48 h). Training hours per month model: median "
          f"{rho.n_train.median():.0f}.", "",
          "Choices the paper leaves open: inputs of f2 beyond the forecast (none used); retraining frequency of f2 "
          "(monthly, as the paper's base model); window end (the cutoff of the month's first day); rho from in-sample "
          "residuals of f2 over the same window; missing t0 hour: newest earlier known hour.", "",
          "Data: scores.parquet (method, zone, date day sums), totals.parquet, rho.parquet."]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")


def main(zones, years):
    t_start = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    e = load_errors()
    e = e[e.zone.isin(zones) & e.forecast.notna()][["t", "zone", "forecast", "error"]]
    t_fit = time.time()
    xp, rho = xie_all(e, zones, years)
    fit_secs = time.time() - t_fit
    rho.to_parquet(OUT / "rho.parquet")
    xp = xp[np.isin(season_year(xp.t), years) & xp.error.notna()].assign(date=lambda d: d.t.dt.normalize())
    w = bt_means(zones, years)
    h = xp.merge(w, on=["zone", "date"], how="inner").assign(none=0.0)
    for m in BT_EST:
        h[f"bt {m}"] = h[m] * h.sd
    methods = ["none", "xie_bc", "xie"] + [f"bt {m}" for m in BT_EST]
    d = day_table(h, methods, band=False)
    tot = []
    yi = pd.Series(season_year(d.date)).map({y: i for i, y in enumerate(years)}).to_numpy()
    wy = np.random.default_rng(SEED + 1).multinomial(len(years), np.full(len(years), 1 / len(years)), size=N_BOOT).astype(float)
    tot.append(totals(d.assign(u=yi), "u", wy, methods, "test_years"))
    if ft.TARGET in years:
        rows = ft.target_rows()                              # all zones: forecast_test's r is indexed by zone
        mu0, mu1, sd, u = ft_means(rows)
        f = pd.DataFrame({"zone": rows.zone, "t": rows.t, "ft_default": mu0, "ft_dayahead": mu1, "band_sd": sd, "band_u": u})
        f = f[f.zone.isin(zones)]
        ha = h[season_year(h.t) == ft.TARGET].merge(f, on=["zone", "t"], how="inner")
        ma = methods + ["ft_default", "ft_dayahead"]
        da = day_table(ha, ma, band=True)
        days = pd.date_range(ft.SPAN[0], ft.SPAN[-1])
        di = days.get_indexer(da.date)
        wd = autocorr.block_weights(np.random.default_rng(SEED), len(days), N_BOOT)
        tot.append(totals(da.assign(u=di), "u", wd, ma, "target"))
        d = pd.concat([d[season_year(d.date) != ft.TARGET], da], ignore_index=True)
    tot = pd.concat(tot, ignore_index=True)
    d.to_parquet(OUT / "scores.parquet")
    tot.to_parquet(OUT / "totals.parquet")
    import xgboost
    info = dict(zones=zones, secs=time.time() - t_start, fit_secs=fit_secs, n_fits=len(rho), xgb=xgboost.__version__)
    write_summary(tot, rho, h, years, info)
    p = tot[(tot.zone == "ALL") & (tot.metric == "rmse_MW")]
    print(p[["period", "method", "value", "se", "diff_none", "diff_se", "diff_ref", "diff_ref_se"]].to_string(index=False, float_format="%.3f"))
    print(f"rho median {rho.rho.median():.3f}; {len(rho)} fits in {fit_secs:.0f} s; total {info['secs']:.0f} s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--zones", nargs="*", default=ZONES)
    ap.add_argument("--years", nargs="*", type=int, default=TEST_YEARS)
    a = ap.parse_args()
    main(a.zones, a.years)
