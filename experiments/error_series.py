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
Also writes tracking_year.parquet (tracking_years(): per test season-year rms tracking error of bias, log s, rho, 1/nu and g under the
trackers of tab:delta, with the pooled Delta, its se and the noise sd; needs bias_hour, spread_hour, spread_tracking and
shape_tracking results; per-year Delta is not formed because the noise level is only estimated for the whole period).
Run:  uv run python experiments/error_series.py
"""
import numpy as np
import pandas as pd
import scipy.stats

from experiments.dataset import NAME, ROOT, STATS_DIR as OUT, TOTAL, ZONES, load_errors
from experiments.period import BLOCKS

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


# Trackers and targets of tab:delta (notes/paper_outline.tex), per grid: parameter -> (study folder suffix, selection of the
# per-year file, source of the pooled Delta and se). Bias and spread are the single-hour studies (bias_hour.py, spread_hour.py).
TRACKERS = {
    "nyiso": {"bias": "(h) hour curve+kernel e30 b=1", "log s": "block ewma 60", "rho": "curve+ewma 90",
              "1/nu": "curve+ewma 365", "g": "ewma 365"},
    "ercot": {"bias": "(f) hour c+e 14", "log s": "block ewma 60", "rho": "curve+ewma 90",
              "1/nu": "curve+ewma 365", "g": "ewma 365"},
}
UNITS = {"bias": "zone sd units", "log s": "log s", "rho": "Fisher z", "1/nu": "1/nu", "g": "g"}


def pool_years(y, zones):
    """Per year: n cells (series x targets), rms = sqrt(mean mse) and noise_sd = sqrt(mean noise) over the zones (or pairs)
    of frame y (series, year, mse, n, noise, any target column), each cell weighted equally as in the pooled Delta^2."""
    y = y[y.series.isin(zones)]
    g = y.groupby("year")
    out = pd.DataFrame(dict(n=g.size(), n_days=g.n.mean(), rms=np.sqrt(g.mse.mean()), noise_sd=np.sqrt(y.noise.mean()),
                            delta2_year=g.delta2_year.mean()))
    return out.reset_index()


def tracking_years(name=NAME):
    """tidy table (grid, parameter, tracker, units, year, n, n_days, rms, noise_sd, delta2_year, delta, delta_se, delta2, delta2_se) of the per test season-year rms
    tracking error of the five parameters under the trackers of tab:delta, with the pooled Delta, its bootstrap se and the
    whole-period noise sd of the Delta correction (year-level noise is not available, so Delta is not formed per year).
    Zone model (zones only, no total); correlation over the zone pairs. Written to <STATS_DIR>/tracking_year.parquet."""
    R = ROOT / "results"
    tr = TRACKERS[name]
    parts = []

    def add(par, y, delta, se, d2=None, d2se=None):
        t = pool_years(y, ZONES if par != "rho" else y.series.unique())
        d2, d2se = (delta**2, 2 * delta * se) if d2 is None else (d2, d2se)      # delta method unless the bootstrap draws are at hand
        parts.append(t.assign(grid=name, parameter=par, tracker=tr[par], units=UNITS[par], delta=delta, delta_se=se,
                              delta2=d2, delta2_se=d2se))

    bh = pd.read_parquet(R / f"{name}_bias_hour" / "hour_year.parquet").query("estimator == @tr['bias']")
    boot = pd.read_parquet(R / f"{name}_bias_hour" / "hour_boot.parquet").query("estimator == @tr['bias']")
    x = np.sqrt(np.maximum(boot.zones.to_numpy(), 0))
    add("bias", bh, x[0], np.std(x[1:], ddof=1), boot.zones.iloc[0], np.std(boot.zones.to_numpy()[1:], ddof=1))

    sy = pd.read_parquet(R / f"{name}_spread_tracking" / "hour_year.parquet").query("resolution == 'hour' and estimator == @tr['log s']")
    sp = pd.read_parquet(R / f"{name}_spread_tracking" / "hour_pooled.parquet").query("resolution == 'hour' and estimator == @tr['log s']").iloc[0]
    add("log s", sy, sp.zones, sp.zones_se)

    ry = pd.read_parquet(R / f"{name}_spread_tracking" / "rho_year.parquet").query("estimator == @tr['rho'] and target == 'i'")
    rd = pd.read_parquet(R / f"{name}_spread_tracking" / "rho_delta.parquet").query("estimator == @tr['rho'] and target == 'i'").iloc[0]
    add("rho", ry, rd.delta_z, rd.se_z)

    sh = pd.read_parquet(R / f"{name}_shape_tracking" / "year.parquet")
    sd = pd.read_parquet(R / f"{name}_shape_tracking" / "delta.parquet")
    for par, key in (("1/nu", "inv_nu"), ("g", "g")):
        q = sh.query("param == @key and estimator == @tr[@par] and target == 'ii'")
        d = sd.query("param == @key and noise_method == 'local 61' and estimator == @tr[@par] and target == 'ii' and series == 'zones'").iloc[0]
        add(par, q, d.delta, d.se_delta)
    out = pd.concat(parts, ignore_index=True)
    OUT.mkdir(parents=True, exist_ok=True)
    out.to_parquet(OUT / "tracking_year.parquet")
    return out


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
    print(tracking_years().groupby(['grid', 'parameter']).agg(years=('year', 'size'), delta=('delta', 'first'), se=('delta_se', 'first')).to_string())


if __name__ == "__main__":
    main()
