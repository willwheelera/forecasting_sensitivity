"""Figures for the Fourier analysis of RAW ISO day-ahead load-forecast errors (MW) from results/<DATASET>_spectrum/
(experiments/spectrum.py).

1. fig1_spectrum:   Welch power spectrum, total and zones median/range, with the daily and weekly harmonics marked.
2. fig2_daily_time: amplitude (MW) and peak clock hour of the 24 h harmonic per 28-day window, total + 3 largest zones.
3. fig3_annual:     annual harmonic per calendar year: amplitude (MW) and peak day of year, same series.
4. fig4_coherence:  coherence against pair distance in the daily, weekly and low-frequency intervals, cycle kept vs removed.
5. fig5_window_corr: correlation of the daily-cycle window coefficients between zones (long-run mean removed).

Run:  uv run python figures/spectrum.py [--png]   (DATASET=ercot for ERCOT)

Figures are saved as PDF, then shown; --png also writes PNG copies. With MPLBACKEND=Agg nothing is shown.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from experiments.dataset import NAME
from figures import plots
from figures.style import C1, C2, C3, INK2, new_fig, paper_fonts

OUT = Path(__file__).resolve().parents[1] / "results" / f"{NAME}_spectrum"
TOTAL = "total"
TICKS = [4.8, 6, 8, 12, 24, 168]
RAW = "raw ISO forecast error"


def pick_series(win):
    """Total and the three zones with the largest median day-1 amplitude."""
    d1 = win[(win.term == "day1") & (win.zone != TOTAL)].groupby("zone").amp.median().sort_values(ascending=False)
    return [TOTAL] + list(d1.index[:3])


def circ_mean(x, cycle):
    z = np.exp(2j * np.pi * np.asarray(x) / cycle).mean()
    return (np.angle(z) * cycle / (2 * np.pi)) % cycle


def fig_spectrum(formats):
    w = pd.read_parquet(OUT / "welch.parquet")
    w = w[(w.zone_i == w.zone_j) & (w.freq > 0)]
    psd = w.pivot(index="freq", columns="zone_i", values="re")
    period = 1 / psd.index.to_numpy()
    zones = [z for z in psd.columns if z != TOTAL]
    norm = psd[zones] / psd[zones].mean()   # each zone's PSD relative to its own mean over frequency
    paper_fonts()
    fig, axes = new_fig(1, 2, figsize=(6.5, 2.9))
    marks = [24 / k for k in range(1, 6)] + [168]
    ax = axes[0]
    plots.spectrum_band(ax, period, [(f"total ({TOTAL})", psd[TOTAL].to_numpy())], marks=marks, colors=[C1])
    ax.set_title("total, raw ISO error")
    ax.set_ylabel("power (MW² per cycle/h)")
    ax = axes[1]
    plots.spectrum_band(ax, period, [("median over zones", norm.median(axis=1).to_numpy())], marks=marks, colors=[C2],
                        band=(norm.min(axis=1).to_numpy(), norm.max(axis=1).to_numpy(), C2, "zone range"))
    ax.set_title("zones, raw ISO error")
    ax.set_ylabel("power / zone's mean power")
    for ax in axes:
        ax.set_xlim(1400, 2.1)
        ax.set_xticks(TICKS, [f"{t:g}" for t in TICKS])
        ax.minorticks_off()
        ax.set_xlabel("period (h); grey lines: harmonics")
        ax.tick_params(axis="x", labelsize=6, labelrotation=90)
    axes[1].legend(loc="upper right", fontsize=6.5)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig1_spectrum.{ext}", dpi=160)


def fig_daily_time(formats):
    win = pd.read_parquet(OUT / "windows.parquet")
    win = win[win.term == "day1"]
    names = pick_series(pd.read_parquet(OUT / "windows.parquet"))
    paper_fonts()
    fig, axes = new_fig(2, len(names), figsize=(6.5, 3.8), sharex=True)
    for j, z in enumerate(names):
        d = win[win.zone == z].sort_values("mid")
        ax = axes[0, j]
        plots.line_with_band(ax, d.mid, d.amp, (d.amp - d.se_amp).clip(lower=0), d.amp + d.se_amp, color=C1)
        ax.set_ylim(bottom=0)
        ax.set_title(z)
        ax = axes[1, j]
        ctr = circ_mean(d.peak_h, 24)
        # window phases are noise when the amplitude is within ~2 se of 0: draw those faint
        plots.circular_dots(ax, d.mid, d.peak_h, d.se_peak_h.clip(upper=12), 24, ctr, color=C2,
                            alpha=np.where(d.amp > 2 * d.se_amp, 1.0, 0.2))
        ax.set_xlabel("window centre")
        ax.xaxis.set_major_locator(plt.matplotlib.dates.YearLocator(10 if (d.mid.max() - d.mid.min()).days > 4000 else 2))
        ax.xaxis.set_major_formatter(plt.matplotlib.dates.DateFormatter("%Y"))
    axes[0, 0].set_ylabel("24 h amplitude (MW)\nband ± 1 se")
    axes[1, 0].set_ylabel("peak clock hour (h)\nfaint: amp < 2 se")
    fig.suptitle(f"24 h harmonic of the {RAW} in 28-day windows", fontsize=8)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig2_daily_time.{ext}", dpi=160)


def fig_annual(formats):
    ann = pd.read_parquet(OUT / "annual.parquet")
    ann = ann[ann.term == "year1"]
    names = pick_series(pd.read_parquet(OUT / "windows.parquet"))
    paper_fonts()
    fig, axes = new_fig(2, len(names), figsize=(6.5, 3.8), sharex=True)
    for j, z in enumerate(names):
        d = ann[ann.zone == z]
        whole = d[d.year == "all"].iloc[0]
        d = d[d.year != "all"].assign(y=lambda x: x.year.astype(int)).sort_values("y")
        ax = axes[0, j]
        plots.hband(ax, whole.amp, whole.se_amp, color=C3)
        ax.errorbar(d.y, d.amp, yerr=d.se_amp, color=C1, fmt="o", ms=2.5, lw=0.6, elinewidth=0.6, zorder=3)
        ax.set_ylim(bottom=0)
        ax.set_title(z)
        ax = axes[1, j]
        plots.hband(ax, whole.peak, whole.se_peak, color=C3)
        ctr = circ_mean(d.peak, 365.25)
        plots.circular_dots(ax, d.y, d.peak, d.se_peak.clip(upper=180), 365.25, ctr, color=C2)
        ax.axhline(whole.peak, color=C3, lw=0.8, ls="--")
        ax.set_xlabel("calendar year")
        ax.set_xticks(np.arange(d.y.min() + 1, d.y.max() + 1, 10 if len(d) > 12 else 4))
    axes[0, 0].set_ylabel("annual amplitude (MW)\ngreen: whole record ± 1 se")
    axes[1, 0].set_ylabel("peak day of year")
    fig.suptitle(f"annual harmonic of the {RAW}, per calendar year (bars ± 1 se)", fontsize=8)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig3_annual.{ext}", dpi=160)


def fig_coherence(formats):
    p = pd.read_parquet(OUT / "pairs.parquet")
    paper_fonts()
    bands = [("daily", "daily interval (24 h)"), ("weekly", "weekly interval (168 h)"), ("low", "low frequencies (> 168 h)")]
    fig, axes = new_fig(1, 3, figsize=(6.5, 2.6), sharey=True)
    for ax, (b, title) in zip(axes, bands):
        d = p[p.band == b]
        k, r = d[d.cycle == "kept"].sort_values("km"), d[d.cycle == "removed"].sort_values("km")
        plots.scatter_groups(ax, k.km, [("cycle kept", k.coherence, C1, True)])
        plots.scatter_groups(ax, r.km, [("cycle removed", r.coherence, C2, False)])
        ax.set_title(title)
        ax.set_xlabel("pair distance (km)")
        ax.set_ylim(0, 1.05 * p.coherence.max())
    axes[0].set_ylabel(f"coherence ({RAW})")
    axes[0].legend(loc="upper right", fontsize=6.5)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig4_coherence.{ext}", dpi=160)


def fig_window_corr(formats):
    c = pd.read_parquet(OUT / "window_corr.parquet")
    c = c[(c.term == "day1") & c.centred]
    zones = sorted(set(c.zone_i) | set(c.zone_j))
    zones = [z for z in zones if z != TOTAL]
    R = np.eye(len(zones))
    for r in c.itertuples():
        if r.zone_i in zones and r.zone_j in zones:
            i, j = zones.index(r.zone_i), zones.index(r.zone_j)
            R[i, j] = R[j, i] = r.mag
    paper_fonts()
    fig, ax = new_fig(1, 1, figsize=(4.6, 4.2))
    plots.corr_heatmap(fig, ax, R, zones)
    ax.set_title(f"24 h cycle in 28-day windows, {RAW}:\n|complex correlation|, long-run mean removed")
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig5_window_corr.{ext}", dpi=160)


def main(formats):
    for f in (fig_spectrum, fig_daily_time, fig_annual, fig_coherence, fig_window_corr):
        f(formats)
    print(f"wrote figures to {OUT}")
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true", help="also write PNG copies")
    main(("pdf", "png") if parser.parse_args().png else ("pdf",))
