"""Why the bias flux is noisy over ray directions: a facet whose line passes near the forecast.

Schematic in the whitened error plane (standard Gaussian, forecast at the origin), with two
facets, both with normal (0, 1) and a unit price jump:
  facing   y = 1.5, x in [-1, 1]: the ray meets it nearly head on
  grazing  y = 0.15, x in [1, 3]: its line passes 0.15 sd from the forecast, so rays meet it
           almost along the line
A ray at angle a meets a facet's line at r = d / sin a. Its term in the direction average is
2 pi p(r) r^(k-1) (v.n) / (n.u): for the bias in y, v.n = 1, giving 2 pi p r / sin a = 2 pi p r^2 / d;
for the spread, v.n = r (n.u), giving 2 pi p r^2 with no angle factor.

Figure 2 (fig2_rays) is a 2-D example of the ray method for the spread on the exact price regions of a small DC-OPF
(experiments/ray_example.py), so a ray can cross several boundaries. Per ray, the volume form
int (lam - lam_0)(r^2 - 2) e^(-r^2/2) r dr equals the facet form sum_f Dlam_f r_f^2 e^(-r_f^2/2) (integration by
parts); dE/ds is their mean over directions.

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


VIEW = 3.2  # half-width of the plotted window (sd)
LIGHTEN = 0.4  # fraction of surface colour blended into the region fills of fig2


def fig2(formats):
    """2-D ray example on exact DC-OPF price regions (results/ray_example): volume form left, facet form right."""
    from figures.style import INK, INK2, paper_fonts

    d = np.load(OUT.parent / "ray_example" / "data.npz")
    ends = np.cumsum(d["region_vert_n"])
    polys = np.split(d["region_vertices"], ends[:-1])
    keep = d["region_near"]
    cut = lambda n: np.cumsum(n)[:-1]  # noqa: E731
    nodes, node_price = np.split(d["nodes"], cut(d["node_n"])), np.split(d["node_price"], cut(d["node_n"]))
    pts, nrm, wt = (np.split(d[k], cut(d["cross_n"])) for k in ("cross_pts", "cross_nrm", "cross_weight"))
    print(f"fig 2: {len(d['angles'])} rays; 8-ray mean {d['ray_facet'].mean():+.4f}; 2000 rays {float(d['exact']):+.4f}; "
          f"finite difference {float(d['fd']):+.4f}")

    paper_fonts()
    fig, axes = new_fig(1, 2, figsize=(6.5, 3.2), sharex=True, sharey=True, layout="constrained")
    for ax in axes:
        plots.region_polygons(ax, [p for p, k in zip(polys, keep) if k], d["region_price"][keep], (-VIEW, VIEW, -VIEW, VIEW),
                              lighten=LIGHTEN, edges=False)
        for a, b in d["edges"]:  # only boundaries where the price changes
            ax.plot(*np.array([a, b]).T, color=INK, lw=0.5, zorder=1.5)
        for u in d["ray_u"]:
            ax.plot(*np.array([[0, 0], 10 * u]).T, color=INK2, lw=0.7, alpha=0.7, zorder=2)
        ax.plot(0, 0, "+", color=INK, ms=7, mew=1.3, zorder=6)
        ax.set_xlabel("$w_1$")
    axes[0].set_ylabel("$w_2$")
    dot_c = plots.price_colors(d["node_price"], 0.0, deepen=True)
    axes[0].scatter(*d["nodes"].T, s=8, c=dot_c, ec=INK, lw=0.3, zorder=4)
    for m, nv, w in zip(d["cross_pts"], d["cross_nrm"], d["cross_weight"]):  # net flux for s points outward; orange where
        plots.crossing_marks(axes[1], m[None], nv[None], ["#c2410c" if w > 0 else C1], length=0.065 * abs(w),  # price rises
                             halo=False, lw=1.0, head=9)
    plots.price_colorbar(fig, axes, label="LMP ($/MWh)", shrink=0.8, lighten=LIGHTEN)
    for fmt in formats:
        fig.savefig(OUT / f"fig2_rays.{fmt}", dpi=150)
    plt.show()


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
    fig2(formats)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--png", action="store_true", help="also write PNG copies")
    main(["pdf", "png"] if ap.parse_args().png else ["pdf"])
