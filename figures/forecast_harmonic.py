"""Forecast-model results: harmonic (daily-cycle) forecasts and GAS on harmonic, vs the hour-block model.

Run:  uv run python figures/forecast_harmonic.py [--png]

Reads results/{nyiso,ercot}_forecast_harmonic (scores_hourly.parquet) and results/{nyiso,ercot}_forecast_gas (scores.parquet).
Panel titles: difference in score from the block model. Raw ISO forecast errors (actual - ISO forecast, MW); score = mean log predictive density (per MW) per zone-hour, zones pooled; differences are in nats per zone-hour.
Top row: per-test-year score minus the block model's (positive = better), gas_both_kalman and gas_both_harm_blend (the adopted
reference forecast). Bottom row: harm_blend minus block by hour of day, mean over test years +- 1 se over years.
Saved as PDF in results/forecast_harmonic/ (6.5 in wide, no scaling); --png also writes PNG. With MPLBACKEND=Agg nothing is shown.
"""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from figures import plots
from figures.style import C1, C2, C3, new_fig, paper_fonts

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / "forecast_harmonic"
DATASETS = {"nyiso": "NYISO", "ercot": "ERCOT"}
GAS_VARS = {"gas_both_kalman": C1, "gas_both_harm_blend": C2}
LABELS = {"gas_both_kalman": "GAS on block (gas_both_kalman)", "gas_both_harm_blend": "GAS on harmonic blend, reference"}


def year_diffs(ds):
    """(years (Y,), {variant: (Y,) score minus block}) from <ds>_forecast_gas/scores.parquet; 'default' there is the block model."""
    s = pd.read_parquet(ROOT / f"{ds}_forecast_gas" / "scores.parquet").pivot(index="year", columns="variant", values="logscore")
    return s.index.to_numpy(), {v: (s[v] - s["default"]).to_numpy() for v in GAS_VARS}


def hour_diff(ds, variant="harm_blend"):
    """(24,) mean over years and (24,) se over years of the per-hour score of `variant` minus block, from scores_hourly.parquet."""
    h = pd.read_parquet(ROOT / f"{ds}_forecast_harmonic" / "scores_hourly.parquet", columns=["variant", "year", "hour", "logscore"])
    m = h[h.variant.isin([variant, "block"])].groupby(["variant", "year", "hour"]).logscore.mean().unstack("variant")
    d = (m[variant] - m["block"]).unstack("hour")           # (years, 24)
    return d.mean(axis=0).to_numpy(), (d.std(axis=0, ddof=1) / np.sqrt(len(d))).to_numpy()


parser = argparse.ArgumentParser()
parser.add_argument("--png", action="store_true")
args = parser.parse_args()
paper_fonts()
OUT.mkdir(exist_ok=True)

fig, axes = new_fig(2, 2, figsize=(6.5, 5.0))
for j, (ds, name) in enumerate(DATASETS.items()):
    years, diffs = year_diffs(ds)
    plots.lines_with_bands(axes[0, j], years, [(LABELS[v], d, np.zeros_like(d)) for v, d in diffs.items()], colors=list(GAS_VARS.values()), ref=0.0)
    axes[0, j].set_title(f"{name}: GAS variants, by test year")
    axes[0, j].xaxis.set_major_locator(plt.MaxNLocator(integer=True))
    axes[0, j].set_xlabel("test year")
    axes[0, j].set_ylabel("nats per zone-hour")
    mean, se = hour_diff(ds)
    plots.lines_with_bands(axes[1, j], np.arange(24), [("harmonic blend, no GAS", mean, se)], colors=[C3], ref=0.0)
    axes[1, j].set_title(f"{name}: harmonic blend, no GAS, by hour")
    axes[1, j].set_xlabel("hour of day")
    axes[1, j].set_ylabel("nats per zone-hour")
axes[0, 1].legend(loc="lower right")
axes[1, 1].text(0.02, 0.05, "interval: ±1 se over years", transform=axes[1, 1].transAxes, fontsize=7)
fig.tight_layout()
fig.savefig(OUT / "forecast_harmonic.pdf")
if args.png:
    fig.savefig(OUT / "forecast_harmonic.png", dpi=150)
plt.show()
