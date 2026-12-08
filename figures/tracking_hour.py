"""Tracking error by hour of day: bias (Delta, hour-σ units) and spread (Delta_s, log s), from
results/<DATASET>_bias_hour/hour_delta.parquet and results/<DATASET>_spread_tracking/hour_delta.parquet.

Run:  uv run python figures/tracking_hour.py [--png]

Zones pooled = sqrt of the mean Delta^2 over the all zones, negative values shown as 0 (as in the summaries). Only the
bias total lines carry ±1 se intervals: the year bootstrap was saved per hour only for single series, not for the pooled zones. The spread figure shows zones only.
Figures are saved as PDF, then shown; --png also writes PNG copies. With MPLBACKEND=Agg nothing is shown.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from experiments.dataset import NAME, TOTAL
from figures import plots
from figures.style import C1, C2, C3, INK2, new_fig, paper_fonts, slide_fonts

ROOT = Path(__file__).resolve().parents[1] / "results"


def pooled(d, key, est):
    """(sqrt of the mean Delta^2 over zones, clipped at 0) per target, for one estimator; (n,)."""
    z = d[(d.estimator == est) & (d.series != TOTAL)]
    return np.sqrt(z.groupby(key).delta2.mean().clip(lower=0)).values


def nyca(d, key, est):
    """(Delta, se) per target for the total, one estimator; each (n,)."""
    n = d[(d.estimator == est) & (d.series == TOTAL)].sort_values(key)
    return n.delta.values, n.se.values


def panel_pair(axes, d, key, x, specs, ylabel, xlabel, titles):
    """specs: (label, estimator, color). Left panel zones pooled (no intervals), right panel total with intervals."""
    plots.lines_styled(axes[0], x, [(l, pooled(d, key, e), None, c, "-") for l, e, c in specs])
    series = []
    for l, e, c in specs:
        v, se = nyca(d, key, e)
        series.append((l, v, se, c, "-"))
    plots.lines_styled(axes[1], x, series)
    for ax, t in zip(axes, titles):
        ax.set_title(t)
        ax.set_xlabel(xlabel)
        ax.set_ylim(bottom=0)
    axes[0].set_ylabel(ylabel)


# the tracker each dataset's parameter table uses for the Delta values (zones pooled)
SLIDE_PICK = {"nyiso": ("NYISO", C1, "(h) hour curve+kernel e30 b=1", "block ewma 60"),
              "ercot": ("ERCOT", C2, "(f) hour c+e 14", "block ewma 90")}


def slide_figure(formats):
    """One slide figure (5.6 x 2.5 in): tracking error by hour of day, NYISO and ERCOT, zones pooled, with the tracker of the
    parameter table. Left: bias Delta (hour-sd units) by hour; right: spread Delta_s (log s) by 4-hour block."""
    slide_fonts()
    plt.rcParams.update({"axes.titlesize": 8, "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7,
                         "legend.fontsize": 7.5})
    fig, axes = new_fig(1, 2, figsize=(3.4, 2.3), layout="constrained")
    for name, (label, col, bias_est, spread_est) in SLIDE_PICK.items():
        b = pooled(pd.read_parquet(ROOT / f"{name}_bias_hour" / "hour_delta.parquet"), "hour", bias_est)
        sp = pd.read_parquet(ROOT / f"{name}_spread_tracking" / "hour_delta.parquet")
        sp = pooled(sp[sp.resolution == "block"], "target", spread_est)
        axes[0].plot(np.arange(24), b, color=col, lw=1.5, label=label)
        # a move of Delta in log s multiplies s by exp(Delta)
        axes[1].plot(np.arange(6) * 4 + 1.5, 100 * np.expm1(sp), color=col, lw=1.5, marker="o", ms=3, label=label)
    axes[0].set_title("bias")
    axes[1].set_title("spread")
    axes[0].set_ylabel(r"$\Delta$ (unitless $b/\sigma$)")
    axes[1].set_ylabel("Δ (% of s)")
    for ax in axes:
        ax.set_xlabel("hour of day")
        ax.set_xticks([0, 6, 12, 18])
        ax.set_ylim(0, None)
    # empty space under the spread curves (hours 15-22)
    axes[1].legend(loc="lower right", ncol=1, frameon=False, borderaxespad=0.3, handlelength=1.5)
    for ext in formats:
        fig.savefig(ROOT / "nyiso_params" / f"tracking_hour_slide.{ext}", dpi=160)


def main(formats):
    slide_figure(formats)
    paper_fonts()
    # figure 1: bias
    d = pd.read_parquet(ROOT / f"{NAME}_bias_hour" / "hour_delta.parquet")
    hours = np.arange(24)
    specs = [("(a) day tracker (c+e30)", "(a) day c+e30", C2), ("(c) block tracker (c+e30)", "(c) block c+e30", C3),
             ("(h) hour tracker (curve + kernel e30, b = 1)", "(h) hour curve+kernel e30 b=1", C1)]
    fig, axes = new_fig(1, 2, figsize=(6.5, 2.7), sharey=True)
    panel_pair(axes, d, "hour", hours, specs, "bias tracking error Δ (hour-σ units)", "hour of day",
               ["all zones pooled", "total (± 1 se)"])
    for ax in axes:
        ax.set_xticks(range(0, 24, 4))
    axes[0].legend(loc="upper right", fontsize=6)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(ROOT / f"{NAME}_bias_hour" / f"fig_hour_delta.{ext}", dpi=160)

    # figure 2: spread, by block and by hour
    s = pd.read_parquet(ROOT / f"{NAME}_spread_tracking" / "hour_delta.parquet")
    fig, axes = new_fig(1, 2, figsize=(6.5, 2.7), sharey=True)
    for ax, res, est, n, title in [(axes[0], "block", "block ewma 90", 6, "4-hour blocks"),
                                   (axes[1], "hour", "block ewma 60", 24, "single hours")]:
        r = s[s.resolution == res]
        x = np.arange(n)
        # total lines (noisy, many hours at 0) made the panels unreadable, so zones only
        ser = [(f"{est.replace('ewma', 'EWMA')} tracker", pooled(r, "target", est), None, C3, "-"),
               ("day EWMA 60 tracker", pooled(r, "target", "day ewma60"), None, C2, "-")]
        if res == "hour":
            ser.append(("hour EWMA 180 tracker", pooled(r, "target", "hour ewma 180"), None, C1, "-"))
        plots.lines_styled(ax, x, ser)
        ax.set_title(title)
        ax.set_ylim(0, 0.22)
        if res == "block":
            ax.set_xticks(x, [f"{4*i}–{4*i+3}" for i in x])
            ax.set_xlabel("block of hours (local hour beginning)")
        else:
            ax.set_xticks(range(0, 24, 4))
            ax.set_xlabel("hour of day")
    axes[0].set_ylabel("spread tracking error Δ$_s$ (log s)")
    axes[0].legend(loc="lower left", fontsize=6)
    axes[1].legend(loc="lower left", fontsize=6)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(ROOT / f"{NAME}_spread_tracking" / f"fig_hour_delta.{ext}", dpi=160)
    print("wrote figures")
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true", help="also write PNG copies")
    main(("pdf", "png") if parser.parse_args().png else ("pdf",))
