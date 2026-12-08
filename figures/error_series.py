"""Time-series figures of the day-ahead load forecast errors (error = actual - forecast, MW) of the selected dataset
(DATASET=nyiso|ercot), from results/<DATASET>_errors/ (experiments/error_series.py): bias, sigma, between-zone correlation and
tails over time at daily / monthly / seasonal windows, for all hours and for one 4-hour block, and the tracking error over time.

Run:  MPLBACKEND=Agg uv run python figures/error_series.py [--png] [--block 16-19]
Each figure is its own PDF in results/<DATASET>_errors/ (error_series_<stat>_<hours>.pdf, tracking_year.pdf, tracking_day.pdf).
"""
import argparse

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from experiments.dataset import NAME, STATS_DIR as OUT, TOTAL, ZONES
from figures import plots
from figures.style import C1, C2, C3, INK, INK2, new_fig, paper_fonts

# events to mark: (start, end, label)
EVENTS = {"ercot": [("2021-02-13", "2021-02-19", "Feb 2021 storm")], "nyiso": []}.get(NAME, [])
STATS = {"bias": ("bias: mean error (MW)", 0.0, "daily, monthly, seasonal mean of the hourly errors"),
         "sigma": ("sd of hourly errors (MW)", None, "daily, monthly, seasonal sd of the hourly errors"),
         "tail": ("(q99 - q01) / Gaussian spread", 1.0, "standardised hourly errors; 1 = Gaussian; monthly and seasonal windows only"),
         "corr": ("mean between-zone correlation", None, "mean over zone pairs of the correlation of the hourly errors; monthly and seasonal windows only")}


def mark(ax, label=False):
    for s, e, lab in EVENTS:
        plots.event_span(ax, pd.Timestamp(s), pd.Timestamp(e), lab if label else None)


def series_of(df, zone, stat, hours, res):
    d = df[(df.zone == zone) & (df.stat == stat) & (df.hours == hours) & (df.resolution == res)].dropna(subset=["value"])
    return pd.DatetimeIndex(d.window_start), d.value.to_numpy()


def resolution_args(df, zone, stat, hours):
    """daily, monthly, seasonal arguments of plots.resolution_series (daily/seasonal windows absent for stats without them)."""
    out = {}
    for res in ("daily", "monthly", "seasonal"):
        t, v = series_of(df, zone, stat, hours, res)
        if len(t):
            out[res] = (t, t + pd.DateOffset(months=3), v) if res == "seasonal" else (t, v)
    return out


def grid_figure(df, stat, hours):
    """Small multiples, total first then the zones, one resolution_series panel each (own y scale: sizes differ a lot)."""
    ylab, ref, _ = STATS[stat]
    fig, axes = new_fig(3, 3, figsize=(6.5, 5.6), sharex=True)
    for ax, z in zip(axes.ravel(), [TOTAL] + ZONES):
        plots.resolution_series(ax, ref=ref, **resolution_args(df, z, stat, hours))
        ax.set_title(z, loc="left", fontsize=8)
        if stat == "sigma":
            ax.set_ylim(0, None)
        mark(ax, ax is axes[0, 0])
    for ax in axes[:, 0]:
        ax.set_ylabel(ylab, fontsize=6.5)
    axes[-1, 0].xaxis.set_major_locator(mdates.YearLocator(2))
    axes[-1, 0].xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    fig.tight_layout()
    return fig


def corr_figure(df, hours):
    fig, ax = new_fig(figsize=(6.5, 2.4))
    plots.resolution_series(ax, **resolution_args(df, "pairs", "corr", hours))
    ax.set_ylabel(STATS["corr"][0], fontsize=7)
    mark(ax, True)
    ax.xaxis.set_major_locator(mdates.YearLocator(1))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    fig.tight_layout()
    return fig


def tracking_year_figure(year, kind_labels):
    """Per test season-year rms error of the best tracker against the noise level, zones pooled and total, one panel per kind."""
    fig, axes = new_fig(1, 2, figsize=(6.5, 3.0))
    for ax, (kind, (label, est)) in zip(axes, kind_labels.items()):
        k = year[year.kind == kind]
        for ser, col, lab in (("zones", C1, "zones pooled"), (TOTAL, C2, "total")):
            r = k[k.series == ser].sort_values("year")
            if r.empty:   # stale tracking output without the TOTAL series
                continue
            ax.plot(r.year, r.rms, "o-", color=col, lw=1.2, ms=3, label=f"{lab}: rms error")
            ax.axhline(r.noise_sd.iloc[0], color=col, lw=0.9, ls="--", label=f"{lab}: noise sd")
            ax.axhline(r.delta_all.iloc[0], color=col, lw=0.9, ls=":", label=f"{lab}: Delta, whole period")
        ax.set_title(f"{kind}: {est} tracker", loc="left", fontsize=8)
        ax.set_ylabel(label, fontsize=7)
        ax.set_xlabel("test season-year (start year)")
        ax.set_ylim(0, None)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, fontsize=6.5, loc="lower center", ncol=3)
    fig.tight_layout(rect=(0, 0.17, 1, 1))
    return fig


def tracking_day_figure(daily, kind_labels):
    """Rolling rms (30 and 90 days) of tracker - day's observation, zones pooled and total, with the noise sd as floor."""
    fig, axes = new_fig(2, 1, figsize=(6.5, 4.2), sharex=True)
    for ax, (kind, (label, est)) in zip(axes, kind_labels.items()):
        k = daily[daily.kind == kind]
        for ser, col, lab in (("zones", C1, "zones pooled"), (TOTAL, C2, "total")):
            r = k[k.series == ser].sort_values("date").set_index("date")
            if r.empty:
                continue
            full = r.sq.reindex(pd.date_range(r.index.min(), r.index.max()))
            roll = {w: np.sqrt(full.rolling(w, min_periods=w // 2).mean()) for w in (30, 90)}
            plots.rolling_with_floor(ax, full.index, [(None, roll[30], col, 0.6, 0.35), (f"{lab}: 90-day rms", roll[90], col, 1.4, 1.0)],
                                     [(f"{lab}: noise sd", np.sqrt(r.noise.iloc[0]), col)])
        for s, e, lab in EVENTS:
            plots.event_span(ax, pd.Timestamp(s), pd.Timestamp(e), lab if ax is axes[0] else None)
        ax.set_title(f"{kind}: {est} tracker (thin: 30-day rms)", loc="left", fontsize=8)
        ax.set_ylabel(label, fontsize=7)
        ax.set_ylim(0, None)
        ax.legend(fontsize=6, loc="upper right", ncol=2)
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    fig.tight_layout()
    return fig


def main(formats, blocks):
    paper_fonts()
    df = pd.read_parquet(OUT / "series.parquet")
    for hours in ["all"] + blocks:
        for stat in ("bias", "sigma", "tail"):
            fig = grid_figure(df, stat, hours)
            for ext in formats:
                fig.savefig(OUT / f"error_series_{stat}_{hours}.{ext}", dpi=160)
        fig = corr_figure(df, hours)
        fig.tight_layout()
        for ext in formats:
            fig.savefig(OUT / f"error_series_corr_{hours}.{ext}", dpi=160)
    kind_labels = {"bias": ("rms error, bias/sd units", "EWMA 14"), "spread": ("rms error, log s units", "EWMA 60")}
    fig = tracking_year_figure(pd.read_parquet(OUT / "tracking_year.parquet"), kind_labels)
    for ext in formats:
        fig.savefig(OUT / f"tracking_year.{ext}", dpi=160)
    fig = tracking_day_figure(pd.read_parquet(OUT / "tracking.parquet"), kind_labels)
    for ext in formats:
        fig.savefig(OUT / f"tracking_day.{ext}", dpi=160)
    plt.show()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--png", action="store_true", help="also write PNG copies")
    ap.add_argument("--block", nargs="*", default=["16-19"], help="hour blocks (local hour beginning, as in bias_hourblock BLOCKS)")
    a = ap.parse_args()
    main(("pdf", "png") if a.png else ("pdf",), a.block)
