"""Slide figures for results/pjm5_nested/inflated (experiments/pjm5_nested.py --tag inflated --sets ERCOT*2): the one
hypothetical case the deck uses, the base forecast with every ERCOT Delta doubled (variant "all"). Price regions with the
parameter-draw cloud, nested draws against the linear normal, and n* per statistic.

Run:  uv run python figures/pjm5_nested.py [--png]

Saved as PDF in results/pjm5_nested/ (names *_slide); --png also writes PNG copies. With MPLBACKEND=Agg nothing is shown.
"""

import argparse

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from experiments import pjm5_flux as fx
from experiments import pjm5_models as pm
from experiments import pjm5_nested as pn
from figures import plots
from figures.slides import region_fill
from figures.style import C1, C2, INK, INK2, new_fig, slide_fonts
from lmpsens.distributions import MvGaussian

OUT = pm.results_dir("pjm5_nested")
SUB = "inflated"  # folder of the case
SET = pn.scaled_label("ERCOT", 2)
NAME = "hypothetical parameter uncertainty (2x ERCOT)"
VARIANT = "all"
COL = C2


def case_regions():
    """(reg, fac, polys) of the case's explored regions, as saved by the run."""
    reg = pd.read_parquet(OUT / SUB / "regions.parquet").set_index("region")
    fac = pd.read_parquet(OUT / SUB / "facets.parquet")
    fac = fac[fac.neighbors.map(len) == 1].assign(nb=lambda d: d.neighbors.map(lambda v: v[0]))
    return reg, fac, [np.array(v).reshape(-1, 2) for v in reg.vertices]


def region_figure(formats):
    std = fx.setup(2)[1]
    g = np.linspace(-150, 150, 301)
    G = np.stack(np.meshgrid(g, g, indexing="ij"), -1).reshape(-1, 2)
    d = MvGaussian(np.zeros(2), pn.cov_of(std, 0.0, pn.RHO0))
    dens = np.exp(d.logpdf(G)).reshape(len(g), len(g))
    peak = 1 / (2 * np.pi * np.sqrt(np.linalg.det(d.cov)))
    levels = peak * np.exp(-0.5 * np.array([3.0, 2.0, 1.0]) ** 2)
    fig, ax = new_fig(figsize=(3.3, 3.0))
    reg, fac, polys = case_regions()
    draws = pd.read_parquet(OUT / SUB / "draws.parquet")
    region_fill(ax, polys, reg, fac)
    plots.density_contours(ax, g, g, dens, levels, labels=False)
    x = draws[(draws.set == SET) & (draws.variant == "bias")].iloc[:500]
    ax.plot(x.b_B, x.b_D, ".", ms=3, color=INK, alpha=0.7, zorder=5)
    ax.set_xticks([-100, 0, 100]), ax.set_yticks([-100, 0, 100])
    ax.set_xlabel("$\\xi_B$ (MW)"), ax.set_ylabel("$\\xi_D$ (MW)")
    ax.legend([Line2D([], [], color=C1, lw=1.2), Line2D([], [], color=INK, marker=".", ls="none", ms=5)],
              ["error: 1, 2, 3 σ", "drawn bias"], loc="upper center", bbox_to_anchor=(0.5, -0.28), ncol=2,
              fontsize=8.5, frameon=False, handlelength=1.2, columnspacing=1.0)
    plots.price_colorbar(fig, ax, label="$\\lambda_B$ (\\$/MWh)", shrink=0.75)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"regions_slide.{ext}", dpi=160, bbox_inches="tight")


def hist_figure(formats):
    """Slide 11 (0.75 of the text width, 4.8 x 2.1 in): nested draws of two statistics with the linear normal and the theta0 line."""
    stats = [("E[lam_B]", "$E[\\lambda_B]$ (\\$/MWh)"), ("P(lam_B>50)", "$P(\\lambda_B > 50)$ (probability)")]
    draws, tab = pd.read_parquet(OUT / SUB / "draws.parquet"), pd.read_parquet(OUT / SUB / "table.parquet")
    fig, axes = new_fig(1, 2, figsize=(4.8, 2.1))
    for ax, (stat, lab) in zip(axes, stats):
        x = draws[(draws.set == SET) & (draws.variant == VARIANT)][stat].to_numpy()
        row = tab[(tab.set == SET) & (tab.variant == VARIANT) & (tab.stat == stat)].iloc[0]
        plots.draws_histogram(ax, x, row.Q0, row.B, hi=np.quantile(x, 0.99), bins=24, ticks=False)
        ax.set_xlabel(lab, fontsize=8, labelpad=1)
        ax.tick_params(labelsize=8)
    axes[0].set_ylabel("density of draws", fontsize=8)
    fig.legend([Patch(color=C1, alpha=0.55), Line2D([], [], color=C2, lw=1.6), Line2D([], [], color=INK, ls="--", lw=0.9)],
               [f"nested draws ({int(tab.draws.iloc[0])})", "normal, sd = linear interval", "$\\theta_0$ value"],
               loc="lower center", ncol=3, frameon=False, fontsize=8, handlelength=1.4)
    fig.tight_layout(rect=(0, 0.1, 1, 1), pad=0.3, w_pad=1.8)
    for ext in formats:
        fig.savefig(OUT / f"draws_slide.{ext}", dpi=160)


def nstar_figure(formats):
    """Concept of n*: error of a sampled Q against the number n of load-error samples per parameter set.
    Sampling noise sigma_Q/sqrt(n) falls with n; the parameter interval B does not; they cross at n* = (sigma_Q/B)^2.
    Shapes from the toy's E[lam_B]; no y values shown, since the toy's uncertainties are made up."""
    row = pd.read_parquet(OUT / SUB / "table.parquet").query("set == @SET and variant == @VARIANT and stat == 'E[lam_B]'").iloc[0]
    sig, B = np.sqrt(row.var1), row.B
    nstar = (sig / B) ** 2
    n = np.logspace(0, 3, 200)
    fig, ax = new_fig(figsize=(3.0, 2.4))
    ax.plot(n, sig / np.sqrt(n), color=C1, lw=1.6)
    ax.axhline(B, color=C2, lw=1.6)
    ax.plot(n, np.sqrt(sig**2 / n + B**2), color=INK, lw=1.0, ls="--")
    ax.axvline(nstar, color=INK2, lw=0.8, ls=":")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1, 1000)
    ax.set_ylim(B / 4, sig * 1.6)
    ax.set_yticks([])
    ax.minorticks_off()
    ax.set_xticks([1, 10, 100, 1000], ["1", "10", "100", "1000"])
    ax.grid(False)
    ax.set_xlabel("samples per parameter set, $n$")
    ax.set_ylabel("error in $Q$ (log scale)")
    ax.text(950, B * 0.6, "sampling noise $\\sigma_Q/\\sqrt{n}$", color=C1, fontsize=8, ha="right", va="top")
    ax.text(900, B * 0.86, "parameter error $B$", color=C2, fontsize=8, ha="right", va="top")
    ax.text(900, B * 1.12, "total", color=INK, fontsize=8, ha="right", va="bottom")
    ax.text(nstar * 1.12, sig * 1.45, "$n^*$", color=INK2, fontsize=9, va="top")
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"nstar_slide.{ext}", dpi=160)


def main(formats):
    slide_fonts()
    region_figure(formats)
    hist_figure(formats)
    nstar_figure(formats)
    plt.show()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--png", action="store_true", help="also write PNG copies")
    a = ap.parse_args()
    main(["pdf", "png"] if a.png else ["pdf"])
