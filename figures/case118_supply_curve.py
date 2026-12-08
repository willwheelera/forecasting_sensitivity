"""Merit-order (supply) curve of the PGLib 118-bus case, with the base-case load and the price levels used in results.

Run:  uv run python figures/case118_supply_curve.py [--png]

Costs are the linear offers c1 ($/MWh) that the case118 experiments use (lmpsens.matpower.from_matpower, cost="linear");
c0 and c2 are dropped. Only in-service generators count; each is a step of width pmax (MW) at height c1, ordered by c1.
Load is the sum of bus real demand Pd (MW). VOLL and spill cost are 1000 $/MWh (from_matpower defaults).
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from figures.style import C1, C2, C3, INK, INK2, new_fig, paper_fonts
from lmpsens.matpower import pglib_case

OUT = Path(__file__).resolve().parents[1] / "results" / "case118_supply_curve"
VOLL = 1000.0
THRESHOLD = 35.0  # $/MWh, P(lambda_49 > 35)


def main(formats):
    paper_fonts()
    case, net = pglib_case()
    on = case.gen[:, 7] > 0
    cost, pmax = case.poly_cost()[on, 1], case.gen[on, 8]
    load = case.bus[:, 2].sum()
    order = np.argsort(cost, kind="stable")
    cost, pmax = cost[order], pmax[order]
    edges = np.concatenate([[0.0], np.cumsum(pmax)])
    print(f"{len(cost)} generators, capacity {edges[-1]:.0f} MW, load {load:.0f} MW, cost {cost.min():.2f}..{cost.max():.2f}, "
          f"{len(np.unique(cost))} distinct, {(cost == 0).sum()} at zero")

    fig, ax = new_fig(figsize=(6.5, 3.2))
    ax.stairs(cost, edges, color=C1, lw=1.4)
    ax.axvline(load, color=C2, lw=1.2)
    ax.annotate(f"load {load:.0f} MW", xy=(load, 0.97), xycoords=("data", "axes fraction"), xytext=(-4, 0),
                textcoords="offset points", ha="right", va="top", color=C2)
    ax.axhline(THRESHOLD, color=C3, lw=1.0, ls="--")
    ax.annotate(f"{THRESHOLD:.0f} \\$/MWh (price threshold)", xy=(0.01, THRESHOLD), xycoords=("axes fraction", "data"),
                xytext=(0, 3), textcoords="offset points", color=C3)
    ax.set_xlim(0, edges[-1])
    ax.set_ylim(0, cost.max() * 1.1)
    ax.set_xlabel("cumulative capacity (MW)")
    ax.set_ylabel("marginal cost (\\$/MWh)")
    ax.set_title(f"{len(cost)} generators, {edges[-1]:.0f} MW "
                 f"(VOLL, spill {VOLL:.0f} \\$/MWh, off scale)", loc="left", color=INK2)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"supply_curve.{ext}", dpi=160)
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true", help="also write PNG copies")
    main(("pdf", "png") if parser.parse_args().png else ("pdf",))
