"""Day-to-day correlation of the 16-19 day-ahead forecast errors within a season, NY and TX, to compare with the battery analysis' RHO
(0.455 NY, 0.485 TX: lag-24 autocorrelation of the standardized error in a year-round all-hours pool, forecast_lag.py).
Per (season-year, hour, zone) cell the errors are replaced by rank-based normal scores (so a year's mean shift is removed); the correlation of the
score on day d with day d + lag (same hour, consecutive calendar days) is averaged over the four hours and the zones; one value per season-year.
Raw ISO forecast errors (actual - forecast, MW). Usage: python -m experiments.daylag_corr
Output: results/joint_hours/daylag_<dataset>_<season>.parquet (season-year x zone) and results/joint_hours/daylag_summary.md (mean over season-years,
se = sd / sqrt(number of season-years); lags 1 and 2 days)."""
import numpy as np
import pandas as pd

from experiments import joint_hours as jhx

DATASETS = dict(ny="nyiso", texas2k="ercot")
RHO = dict(ny=0.455, texas2k=0.485)


def summarize(t):
    """t (season-years, zones) -> (mean over season-years of the zone mean, se over season-years, number of season-years)."""
    y = t.mean(axis=1)
    return float(y.mean()), float(y.std(ddof=1) / np.sqrt(len(y))), len(y)


def main():
    L = ["# Day-lag correlation of the 16-19 normal scores (raw ISO day-ahead errors), mean over hours, zones and season-years\n",
         "| case | season | lag (days) | corr +- se | season-years | battery_analysis RHO |", "|---|---|---|---|---|---|"]
    for case, ds in DATASETS.items():
        for season in ("summer", "winter"):
            for lag in (1, 2):
                t = jhx.daylag_table(ds, season=season, lag=lag)
                if lag == 1:
                    t.to_parquet(jhx.ROOT / "results" / "joint_hours" / f"daylag_{ds}_{season}.parquet")
                m, se, n = summarize(t)
                L.append(f"| {case} | {season} | {lag} | {m:.3f} +- {se:.3f} | {n} | {RHO[case]} |")
    (jhx.ROOT / "results" / "joint_hours" / "daylag_summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
