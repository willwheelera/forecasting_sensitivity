"""Why the bias flux is noisy over ray directions: a facet whose line passes near the forecast.

Schematic in the whitened error plane (standard Gaussian, forecast at the origin), with two
facets, both with normal (0, 1) and a unit price jump:
  facing   y = 1.5, x in [-1, 1]: the ray meets it nearly head on
  grazing  y = 0.15, x in [1, 3]: its line passes 0.15 sd from the forecast, so rays meet it
           almost along the line
A ray at angle a meets a facet's line at r = d / sin a. Its term in the direction average is
2 pi p(r) r^(k-1) (v.n) / (n.u): for the bias in y, v.n = 1, giving 2 pi p r / sin a = 2 pi p r^2 / d;
for the spread, v.n = r (n.u), giving 2 pi p r^2 with no angle factor.

Run:  uv run python figures/ray_tangent.py [--png]
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

from figures import plots
from figures.style import C1, C2, new_fig

OUT = Path(__file__).resolve().parents[1] / "results" / "ray_tangent"
SEED = 20261102
FACETS = {"facing": (1.5, (-1.0, 1.0)), "grazing": (0.15, (1.0, 3.0))}  # y = d, x range
N_GRID = 12
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9})  # sized for the notes' text width, 6.5 in


def terms(a, d, x_range):
    """Bias and spread per-ray terms (2 pi p r / sin a, 2 pi p r^2) for the facet y = d, x in x_range."""
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(np.sin(a) > 0, d / np.sin(a), np.inf)
    x = r * np.cos(a)
    hit = (x >= x_range[0]) & (x <= x_range[1])
    p = np.where(hit, np.exp(-0.5 * r**2) / (2 * np.pi), 0.0)
    return np.where(hit, 2 * np.pi * p * r / np.sin(a), 0.0), np.where(hit, 2 * np.pi * p * r**2, 0.0)


def main(formats):
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    grid = (np.arange(N_GRID) + rng.uniform()) * 2 * np.pi / N_GRID
    a = np.linspace(0, np.pi, 20001)[1:-1]
    deg = np.degrees(a)
    t = {k: terms(a, d, xr) for k, (d, xr) in FACETS.items()}
    exact = {k: stats.norm.pdf(d) * np.diff(stats.norm.cdf(xr))[0] for k, (d, xr) in FACETS.items()}

    fig, axes = new_fig(1, 3, figsize=(6.5, 2.4), gridspec_kw=dict(width_ratios=[1.15, 1, 1]))
    for ax in axes:
        ax.tick_params(labelsize=7)
    segs = [np.array([[xr[0], d], [xr[1], d]]) for d, xr in FACETS.values()]
    plots.ray_fan(axes[0], segs, grid, 3.4, colors=[C1, C2], labels=list(FACETS))
    axes[0].set_xlim(-2.2, 3.4)
    axes[0].set_ylim(-1.2, 2.4)
    axes[0].set_xlabel("$w_1$ (sd)")
    axes[0].set_ylabel("$w_2$ (sd)")
    axes[0].set_title(f"{N_GRID} rays, one rotation")
    axes[0].annotate("facing", (0.0, 1.5), xytext=(0, 5), textcoords="offset points", fontsize=7, color=C1, ha="center")
    axes[0].annotate("grazing, d = 0.15", (2.0, 0.15), xytext=(0, -11), textcoords="offset points", fontsize=7,
                     color=C2, ha="center")
    sample_deg = np.degrees(grid[grid < np.pi])
    for ax, j, name in ((axes[1], 0, "bias"), (axes[2], 1, "spread")):
        series = {f"{k}, total {exact[k] * (1 if j == 0 else FACETS[k][0]):.3f}": t[k][j] for k in FACETS}
        plots.ray_terms_by_angle(ax, deg, series, samples=sample_deg, colors=dict(zip(series, [C1, C2])))
        ax.set_xlim(0, 180)
        ax.set_ylim(0, 5.2)
        ax.set_xlabel("ray angle (degrees)")
        ax.set_ylabel(f"per-ray {name} term")
        ax.set_title(f"{name}: " + ("$p r^2 / d$" if j == 0 else "$p r^2$"))
        ax.legend(loc="upper right", fontsize=7, handlelength=1.2)
    fig.tight_layout()
    for fmt in formats:
        fig.savefig(OUT / f"fig1_tangent.{fmt}", dpi=150)
    plt.show()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--png", action="store_true", help="also write PNG copies")
    main(["pdf", "png"] if ap.parse_args().png else ["pdf"])
