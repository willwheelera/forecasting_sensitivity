"""Windowed statistics of the day-ahead load forecast errors of the selected dataset (DATASET=nyiso|ercot), for time-series figures.

Error = actual - forecast, MW, hourly (dataset.load_errors). For each zone and TOTAL, for all hours and for each 4-hour block of
local hour-beginning times (BLOCKS of bias_hourblock.py), and for windows of one day, one calendar month and one meteorological
season (Dec-Feb, ...; season windows start on the 1st of Dec/Mar/Jun/Sep):
  bias   mean of the hourly errors in the window (MW)
  sigma  sd of the hourly errors in the window (MW, ddof 1)
  tail   (q99 - q01) / (2 * 2.326 * sd) of the window's hourly errors: 1 for a Gaussian, > 1 for heavy tails (monthly, seasonal only)
  corr   mean over the zone pairs of the correlation of the hourly errors in the window (zone = 'pairs'; monthly, seasonal only;
         hours in which a zone is missing are dropped)
Writes results/<DATASET>_errors/series.parquet with columns zone, hours ('all' or the block), resolution, window_start, stat, value, n.
Also writes tracking.parquet (kind 'bias'|'spread', series 'zones'|TOTAL, date, sq = squared error of the best day-ahead tracker against
the day's observation, target (i) of bias_tracking / spread_tracking, in the tracking studies' units: bias/sd and log s; zones =
mean over zones of the squared errors) and tracking_year.parquet (per test season-year rms = sqrt(mean sq), with the study's whole-period noise sd, Delta and se; the
noise level is only estimated for the whole period, so per-year Delta = sqrt(rms^2 - noise^2 + cov) is not formed).
Run:  uv run python experiments/error_series.py
"""
import numpy as np
import pandas as pd
import scipy.stats

from experiments.dataset import NAME, ROOT, STATS_DIR as OUT, TOTAL, ZONES, load_errors
from experiments.period import BLOCKS, season_year

GAUSS_SPREAD = 2 * scipy.stats.norm.ppf(0.99)


def keys(t):
    """Window start (n,) datetime of each time t (n,) at each resolution."""
    t = pd.DatetimeIndex(t)
    return {"daily": t.floor("D"), "monthly": t.to_period("M").start_time,
            "seasonal": t.to_period("Q-NOV").start_time}   # quarters ending in Nov: Dec-Feb, Mar-May, ...


def window_stats(w, hours):
    """Rows (zone, hours, resolution, window_start, stat, value, n) of wide errors w (T, Z+1) over hours-beginning index w.index."""
    rows = []
    for res, k in keys(w.index).items():
        g = w.groupby(k)
        n = g.count()
        for stat, v in (("bias", g.mean()), ("sigma", g.std())):
            for z in w.columns:
                rows.append(pd.DataFrame(dict(zone=z, hours=hours, resolution=res, window_start=v.index, stat=stat,
                                              value=v[z].to_numpy(), n=n[z].to_numpy())))
        if res == "daily":
            continue
        tail, corr = [], []
        zs = w[ZONES]
        for s, x in w.groupby(k):
            c = (x - x.mean()) / x.std()
            q = c.quantile([0.01, 0.99])
            tail.append(((q.loc[0.99] - q.loc[0.01]) / GAUSS_SPREAD).rename(s))
            r = np.corrcoef(zs.loc[x.index].dropna().to_numpy().T)
            corr.append((s, r[np.triu_indices_from(r, 1)].mean(), len(zs.loc[x.index].dropna())))
        tail = pd.DataFrame(tail)
        for z in w.columns:
            rows.append(pd.DataFrame(dict(zone=z, hours=hours, resolution=res, window_start=tail.index, stat="tail",
                                          value=tail[z].to_numpy(), n=n[z].reindex(tail.index).to_numpy())))
        rows.append(pd.DataFrame(dict(zone="pairs", hours=hours, resolution=res, window_start=[c[0] for c in corr],
                                      stat="corr", value=[c[1] for c in corr], n=[c[2] for c in corr])))
    return pd.concat(rows, ignore_index=True)


TRACKERS = {"bias": "ewma 14", "spread": "ewma 60"}


def tracking():
    """(daily squared errors, per-year rms) tables of the best trackers, see the module docstring."""
    daily, years = [], []
    for kind, est in TRACKERS.items():
        d = ROOT / "results" / f"{NAME}_{kind}_tracking"
        p = pd.read_parquet(d / "predictions.parquet")
        p = p[(p.estimator == est) & (p.target == "i")].assign(sq=lambda x: (x.estimate - x.observed) ** 2)
        dl = pd.read_parquet(d / "delta.parquet").query("estimator == @est and target == 'i'").set_index("series")
        p = p[p.series.isin(ZONES)].groupby("date").sq.mean().to_frame().assign(series="zones").reset_index().pipe(
            lambda z: pd.concat([z, p[p.series == TOTAL][["date", "sq"]].assign(series=TOTAL)]))
        for ser, g in p.groupby("series"):
            r = dl.loc[ser]
            daily.append(g.assign(kind=kind, noise=r.noise))
            y = g.groupby(season_year(g.date)).sq.mean()
            years.append(pd.DataFrame(dict(kind=kind, series=ser, year=y.index, rms=np.sqrt(y.to_numpy()),
                                           delta_all=r.delta, se_all=r.se_delta, noise_sd=np.sqrt(r.noise))))
    pd.concat(daily, ignore_index=True).to_parquet(OUT / "tracking.parquet")
    pd.concat(years, ignore_index=True).to_parquet(OUT / "tracking_year.parquet")


def main():
    e = load_errors(exclude=False).pivot(index="t", columns="zone", values="error")[ZONES + [TOTAL]]
    parts = [window_stats(e, "all")]
    for b in BLOCKS:
        lo, hi = map(int, b.split("-"))
        parts.append(window_stats(e[(e.index.hour >= lo) & (e.index.hour <= hi)], b))
    out = pd.concat(parts, ignore_index=True)
    OUT.mkdir(parents=True, exist_ok=True)
    out.to_parquet(OUT / "series.parquet")
    print(f"wrote {OUT / 'series.parquet'}: {len(out)} rows")
    tracking()


if __name__ == "__main__":
    main()
