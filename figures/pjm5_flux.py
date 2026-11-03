"""Figures for the boundary-flux sensitivities, from results/pjm5_flux/ (experiments/pjm5_flux.py).

Run:  uv run python figures/pjm5_flux.py [--png]

Figures are saved as PDF, then shown; --png also writes PNG copies for quick viewing or sharing.
With MPLBACKEND=Agg nothing is shown, for batch runs.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from experiments.pjm5_flux import LR_LOG2N
from experiments.pjm5_models import FORECAST, STD_FRAC
from figures import plots
from figures.style import C1, C2, new_fig

OUT = Path(__file__).resolve().parents[1] / "results" / "pjm5_flux"


def boundary_key(region, neighbors):
    return str((min(region, neighbors[0]), max(region, neighbors[0]))) if len(neighbors) == 1 else str((region, -1))


def main(formats):
    reg = pd.read_parquet(OUT / "regions.parquet")
    fac = pd.read_parquet(OUT / "facets.parquet")
    con = pd.read_parquet(OUT / "contributions.parquet")
    sens = pd.read_parquet(OUT / "sensitivities.parquet")

    # 1. 2-D Gaussian, rho = 0: each region boundary's term in dE[LMP_B]/dtheta
    r2, f2 = reg[reg.dim == 2], fac[(fac.dim == 2) & fac.crossed]
    polys = [np.reshape(v, (-1, 2)) for v in r2.vertices]
    f2 = f2.assign(key=[boundary_key(int(r), [int(i) for i in n]) for r, n in zip(f2.region, f2.neighbors)]).drop_duplicates("key")
    c2 = con[(con.dim == 2) & (con.family == "Gaussian") & (con.rho == 0)]
    sb, sd = STD_FRAC * FORECAST[1], STD_FRAC * FORECAST[3]
    panels = [("bias_B", "bias at B, $\\partial E/\\partial \\mu_B$", "{:+.3f}"),
              ("bias_D", "bias at D, $\\partial E/\\partial \\mu_D$", "{:+.3f}"),
              ("log_s", "spread, $\\partial E/\\partial s$", "{:+.2f}")]
    fig, axes = new_fig(1, 3, figsize=(11, 4.0), sharey=True, layout="constrained")
    for ax, (p, title, fmt) in zip(axes, panels):
        val = c2[c2.param == p].set_index("boundary").value
        ax.set_xlim(-3.2 * sb, 3.2 * sb)
        ax.set_ylim(-3.2 * sd, 3.2 * sd)
        pc = plots.boundary_map(ax, polys, r2.lmp_B.to_numpy(), [np.reshape(v, (2, 2)) for v in f2.vertices],
                                val.reindex(f2.key).to_numpy(), vmin=10, vmax=35, ellipses=[(sb, sd), (2 * sb, 2 * sd)],
                                fmt=fmt.format)
        total = val.sum()
        ax.set_title(f"{title}\ntotal {fmt.format(total)}", fontsize=10)
        ax.set_xlabel("load error at B (MW)")
    axes[0].set_ylabel("load error at D (MW)")
    fig.colorbar(pc, ax=axes, label="LMP at B ($/MWh)", shrink=0.8)
    for ext in formats:
        fig.savefig(OUT / f"fig1_boundary_terms.{ext}", dpi=160)

    # 2. equal budgets, 2-D t4 at rho = 0: relative error against OPF solves
    s = sens[(sens.dim == 2) & (sens.family == "t4") & (sens.rho == 0)].set_index(["param", "method"])
    n = 2.0 ** np.arange(5, 21)
    series, colors = {}, {}
    for p, label, c in (("bias_B", "bias at B", C1), ("log_s", "spread $s$", C2)):
        exact = abs(s.value[p, "exact"])
        lr_se = s.se[p, "lr"] * np.sqrt(2**LR_LOG2N / n) / exact
        series[f"likelihood ratio, {label}"], colors[f"likelihood ratio, {label}"] = (n, lr_se), c
        nf = s.solves[p, "flux"]
        err = abs(s.value[p, "flux"] - s.value[p, "exact"]) / exact
        series[f"boundary flux, {label}"], colors[f"boundary flux, {label}"] = (np.array([nf]), np.array([err])), c
    fig, ax = new_fig(figsize=(6.0, 4.2), layout="constrained")
    plots.convergence(ax, series, colors=colors, dashed=[k for k in series if k.startswith("likelihood")])
    ax.set_ylabel("relative error (likelihood ratio: standard error)")
    ax.legend(fontsize=8, loc="upper right")
    for ext in formats:
        fig.savefig(OUT / f"fig2_budget.{ext}", dpi=160)
    print(f"wrote figures to {OUT}")
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true", help="also write PNG copies")
    main(("pdf", "png") if parser.parse_args().png else ("pdf",))
