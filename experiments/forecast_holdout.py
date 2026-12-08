"""Rolling-origin out-of-sample comparison of error-model groupings (replaces the hand-set pooling rule).

For each test season-year Y (FIRST .. LAST_Y of forecast_test.py) the predictive law of every hour of Y is built exactly as in forecast_test.py
from cell parameters of season-years <= Y-1 only (params.parquet holds one row per cell and year, each estimated from
that year's own days, so an origin is a lookup, not a refit) and the day-ahead forecast load of Y (known at issue; sd from forecast_test.base_sd). Nothing of Y's errors
enters, except the oracle (not run here).

Groupings, one factor changed from the default (zone-specific, season, 4-h blocks, last year, 1/nu from kurtosis):
  zones_nyca  mean of (b, log_s, 1/nu) over the dataset's zones;  month  calendar-month cells;  year  one all-year cell;
  allhours  'all' hour block;  mem3 / memall  mean of parameters over the last 3 / all years <= Y-1.
'year' is one all-year, all-hours cell per zone refitted from errors.parquet (year_cells, params.cell_stats on season-year
Y-1's days) with the same L.
Score: mean log predictive density per zone-hour (per MW, pooled over zones = all zone-hours of Y), paired difference to
default per year, se = sd over years / sqrt(number of non-NaN differences); the within-year se from a circular block bootstrap of consecutive days
(error_autocorr.block_weights, BLOCK_DAYS-day blocks; BOOT resamples, seed) is stored.

Run:  OMP_NUM_THREADS=4 uv run python experiments/forecast_holdout.py [--years 2024 2025] [--boot 200]
"""
import argparse

import numpy as np
import pandas as pd

from experiments.dataset import ZONES, load_errors
from experiments import error_autocorr as autocorr
from experiments import forecast_test as ft
from experiments import params
from experiments.period import season_year
from lmpsens import scoring

OUT = ft.ROOT / f"{ft.NAME}_forecast_holdout"
SEED = 20261123
FIRST, LAST_Y = ft.FIRST, ft.LAST_Y
GROUPINGS = {k: ft.VARIANTS[k] for k in ["default", "zones_nyca", "month", "allhours", "mem3", "memall"]}
GROUPINGS["year"] = dict(level="year", blocks="all")


def year_cells():
    """All-year, all-hours cell per season-year (grouping 'year', period/block 'all'), refitted from errors.parquet with
    params.cell_stats (b, log_s, inv_nu_k from the year's own moments, as for the other cells). Each year uses its own days
    only, so the origin lookup (year Y-1) is out of sample."""
    days, n, pw, A, C = params.daily_sums(load_errors())
    sy = season_year(days)
    recs = []
    for y in np.unique(sy):
        s = sy == y
        st = params.cell_stats(n[s].sum(), pw[:, s].sum((1, 2)), A[s].sum((0, 1)), C[s].sum((0, 1)))   # (Z,)
        recs += [("year", "all", "all", z, int(y), st["b"][i], st["log_s"][i], st["inv_nu_k"][i])
                 for i, z in enumerate(ZONES)]
    out = pd.DataFrame(recs, columns=["grouping", "period", "block", "zone", "year", "b", "log_s", "inv_nu_k"])
    return out.assign(inv_nu=out.inv_nu_k)   # placeholder so the missing-parameter check passes; tail_ml is not run here


def with_year_level(wide):
    """Add grouping 'year' to the wide parameter table."""
    w = wide.reset_index()
    return pd.concat([w, year_cells()]).set_index(["grouping", "period", "block", "zone", "year"])


def score_year(wide, target, n_boot, rng, groupings=None):
    """Rows of tidy scores for test year `target`: per variant and zone (+ 'ALL'), logscore, rmse, coverage90, n, and
    for ALL the block-bootstrap se of logscore and of the paired difference to default."""
    rows = ft.target_rows(target)
    n_days, Z = rows.day.max() + 1, len(ZONES)
    x, day, zi = rows.error.to_numpy(), rows.day.to_numpy(), rows.zi.to_numpy()
    wts = autocorr.block_weights(rng, n_days, n_boot)                # (B, D), 4-day blocks
    groupings = GROUPINGS if groupings is None else groupings
    recs, boot = [], {}
    for name, spec in groupings.items():
        s = {**ft.DEFAULT, **spec}
        b, ls, u = ft.prediction_params(wide, s, rows, target)
        sd = ft.base_sd(rows.forecast, b, ls)
        sums, cnt = scoring.day_sums(x, b * sd, sd, u, day, zi, n_days, Z)
        sz = np.concatenate([sums, sums.sum(1, keepdims=True)], axis=1)
        cz = np.concatenate([cnt, cnt.sum(0, keepdims=True)], axis=0)
        r, ll, cov = scoring.metrics(sz.sum(-1), cz.sum(-1))
        bl = scoring.metrics(np.einsum("bd,kzd->kbz", wts, sz), np.einsum("bd,zd->bz", wts, cz))[1][:, -1]
        boot[name] = bl
        for i, z in enumerate(ZONES + ["ALL"]):
            recs.append((target, name, z, ll[i], r[i], cov[i], cz.sum(-1)[i]))
    df = pd.DataFrame(recs, columns=["year", "variant", "zone", "logscore", "rmse", "coverage90", "n_hours"])
    df["boot_se"] = np.nan
    df["boot_se_diff"] = np.nan
    for name in groupings:
        m = (df.variant == name) & (df.zone == "ALL")
        df.loc[m, "boot_se"] = boot[name].std(ddof=1)
        df.loc[m, "boot_se_diff"] = (boot[name] - boot["default"]).std(ddof=1)
    return df


def summarise(df):
    """Table per grouping from the pooled ('ALL') rows: mean logscore, mean paired diff to default, se over years, wins."""
    a = df[df.zone == "ALL"].pivot(index="year", columns="variant", values="logscore")
    d = a.sub(a["default"], axis=0)
    t = pd.DataFrame({"mean_logscore": a.mean(), "mean_diff": d.mean(), "se_years": d.std(ddof=1) / np.sqrt(d.count()),
                      "wins_vs_default": (d > 0).sum(), "best_in_years": a.eq(a.max(axis=1), axis=0).sum()})
    bs = df[df.zone == "ALL"].groupby("variant").boot_se_diff.mean().rename("mean_day_boot_se_diff")
    return t.join(bs).sort_values("mean_logscore", ascending=False), d


def main(years, n_boot):
    OUT.mkdir(parents=True, exist_ok=True)
    wide = with_year_level(ft.load_params())
    rng = np.random.default_rng(SEED)
    df = pd.concat([score_year(wide, y, n_boot, rng) for y in years], ignore_index=True)
    df.to_parquet(OUT / "scores.parquet")
    t, d = summarise(df)
    n_scored = int(df[(df.zone == "ALL") & (df.variant == "default")].logscore.notna().sum())
    with open(OUT / "summary.md", "w") as f:
        f.write(f"# Rolling-origin hold-out of error-model groupings ({ft.REGION})\n\nTest years {years[0]}..{years[-1]} "
                f"({n_scored} scored, {len(years) - n_scored} dropped for NaN), seed {SEED}, circular {autocorr.BLOCK_DAYS}-day block-bootstrap resamples {n_boot}. Each year predicted from parameters of "
                "years <= Y-1 and the day-ahead load of Y. Score = mean log predictive density per zone-hour (per MW), "
                "all zones pooled; diff = grouping minus default (positive = better), paired by year; "
                "se_years = sd of the paired differences / sqrt(n years). OPF solves: 0. " + ft.fallback_line() + ".\n\n" + t.round(4).to_markdown() + "\n\n"
                "Per-year paired diff:\n\n" + d.round(4).to_markdown() + "\n")
    print(t.round(4).to_string())


LOYO_FIRST = ft.FIRST_TRAIN
LOYO = {"default": dict(memory="others"), "allhours": dict(memory="others", blocks="all"),
        "year": dict(level="year", blocks="all", memory="others"), "month": dict(level="month", memory="others"),
        "zones_nyca": dict(zones="nyca", memory="others"), "neighbours": dict(memory="neighbours")}


def main_loyo(years, n_boot):
    """Leave-one-year-out: year Y predicted from the cell parameters of all other season-years (mean of per-year cells,
    also for 'year'), or of Y-1 and Y+1 ('neighbours'). Not causal: a check of model quality. Writes loyo_*."""
    wide = with_year_level(ft.load_params())
    rng = np.random.default_rng(SEED + 1)
    df = pd.concat([score_year(wide, y, n_boot, rng, LOYO) for y in years], ignore_index=True)
    df.to_parquet(OUT / "loyo_scores.parquet")
    t, d = summarise(df)
    n_scored = int(df[(df.zone == "ALL") & (df.variant == "default")].logscore.notna().sum())
    roll = OUT / "scores.parquet"
    cmp = ""
    if roll.exists():
        r = pd.read_parquet(roll)
        r = r[r.zone == "ALL"].pivot(index="year", columns="variant", values="logscore")
        rd = r.sub(r["default"], axis=0)
        common = [y for y in d.index if y in rd.index]
        cmp = ("\nLoyo diff vs rolling diff (mean paired diff to default, same years "
               f"{common[0]}..{common[-1]}; default = {{loyo: others-memory, rolling: last-year}}):\n\n"
               + pd.DataFrame({"loyo": d.loc[common].mean(), "rolling": rd.loc[common].mean()}).dropna().round(4).to_markdown() + "\n")
    with open(OUT / "loyo_summary.md", "w") as f:
        f.write(f"# Leave-one-year-out hold-out of error-model groupings ({ft.REGION})\n\nTest years {years[0]}..{years[-1]} "
                f"({n_scored} scored), seed {SEED + 1}, circular {autocorr.BLOCK_DAYS}-day block-bootstrap resamples {n_boot}. Year Y predicted from parameters "
                "fitted on all other season-years (future included), not causal. 'default' = zone/season/4h with all-other-years "
                "memory; 'neighbours' = same with mean of Y-1 and Y+1. 'year' = mean of the other years' all-year cells. "
                "Score as in summary.md; diff = grouping minus loyo default.\n\n"
                + t.round(4).to_markdown() + "\n" + cmp + "\nPer-year paired diff:\n\n" + d.round(4).to_markdown() + "\n")
    print(t.round(4).to_string()); print(cmp)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", type=int, nargs="+", default=list(range(FIRST, LAST_Y + 1)))
    ap.add_argument("--boot", type=int, default=200)
    ap.add_argument("--scheme", choices=["rolling", "loyo"], default="rolling")
    a = ap.parse_args()
    if a.scheme == "loyo":
        main_loyo(a.years if "--years" in __import__("sys").argv else list(range(LOYO_FIRST, LAST_Y + 1)), a.boot)
    else:
        main(a.years, a.boot)
