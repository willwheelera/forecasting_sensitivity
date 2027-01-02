"""NY scarcity check against NYISO real-time reserve prices (paper appendix "Price Level Checks"). No OPF solves.
Model: share of theta0 samples with reserve price > 0 (binomial 95% Wilson interval) and mean reserve price (se = sd / sqrt(n)).
NYISO: statewide 30-min reserve price (data_prep/nyiso_rt_reserve_prices.py), hourly mean over hours ending 17-20 (interval-end stamps),
share of hours >= 40 $/MWh (first reserve step) and mean, per year (summer Jun-Sep labelled by year; winter Dec-Feb labelled by the January's year).
Usage: uv run python -m experiments.ny_scarcity_check [summer|winter]. Writes results/ny_scarcity_check/summary_<season>.md.
Model samples: summer = theta0 samples (draw -1) of results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso/inner.parquet;
winter = samples.parquet of results/ny_nested/scarcity_check_winter_scarcity_iso (the theta0 stage of the winter nested plain run, same seed 20261241
and flags, rerun with reserve_price saved; the plain run's own samples.parquet has no reserve prices)."""
import pathlib
import sys

import numpy as np
import pandas as pd
from scipy import stats

OUT = pathlib.Path("results/ny_scarcity_check")
MODEL = {"summer": ("results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso/inner.parquet", "variant == 'theta0'"),
         "winter": ("results/ny_nested/scarcity_check_winter_scarcity_iso/samples.parquet", None)}
NYISO = {"summer": "data/nyiso_rtasp_30min.parquet", "winter": "data/nyiso_rtasp_30min_winter.parquet"}
FIRST_STEP = 40.0  # $/MWh, first step of the NY reserve demand curve


def wilson(k, n, conf=0.95):
    """(lo, hi) Wilson score interval for a binomial share k / n."""
    z = stats.norm.isf((1 - conf) / 2); p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n); h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


def nyiso_hourly(path, season):
    """DataFrame (hour, year, price) of hourly mean statewide reserve price ($/MWh), hours ending 17-20, interval-end stamps (a 5-min stamp at HH:00 belongs to the hour ending HH:00)."""
    d = pd.read_parquet(path); t = d.time - pd.Timedelta(minutes=5); k = t.dt.hour.between(16, 19)
    h = d[k].groupby(t[k].dt.floor("h")).price_nyca.agg(["mean", "size"])
    h["year"] = h.index.year + (h.index.month == 12 if season == "winter" else 0)
    return h


def main(season):
    path, q = MODEL[season]
    d = pd.read_parquet(path); d = d.query(q) if q else d
    r = d.reserve_price.to_numpy(); n = len(r); k = int((r > 1e-9).sum())
    lo, hi = wilson(k, n)
    L = [f"# NY scarcity check, {season}", "", f"Model ({path}): {n} theta0 samples, hours 16-19 (0-indexed).",
         f"- share with reserve price > 0: {k / n:.4f} ({k} of {n}), 95% Wilson interval {lo:.4f} to {hi:.4f}",
         f"- mean reserve price {r.mean():.2f} +- {r.std(ddof=1) / np.sqrt(n):.2f} $/MWh (se)", "",
         f"NYISO statewide 30-min reserve price, hourly mean, hours ending 17-20, {NYISO[season]}: share of hours >= {FIRST_STEP:.0f} $/MWh and mean, per {'winter (Dec-Feb, labelled by January)' if season == 'winter' else 'year (Jun-Sep)'}", ""]
    h = nyiso_hourly(NYISO[season], season)
    for y, g in h.groupby("year"):
        months = sorted(set(g.index.month)); full = 4 * g.index.normalize().nunique()  # 4 hours per day with data
        L.append(f"- {y}: share >= {FIRST_STEP:.0f}: {np.mean(g['mean'] >= FIRST_STEP):.4f} ({int((g['mean'] >= FIRST_STEP).sum())} of {len(g)} hours); mean {g['mean'].mean():.2f} $/MWh; months {months}; hours {len(g)} of {full} (days with data x 4)")
    OUT.mkdir(parents=True, exist_ok=True); (OUT / f"summary_{season}.md").write_text("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "summer")
