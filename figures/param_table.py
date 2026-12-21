"""Tracking change sizes Delta by parameter, New York and Texas, from results/{nyiso,ercot}_param_table/tracking.parquet.

Delta = sd over the test years of (tracker prediction - later fitted value), noise-corrected, for the tracker each grid
picks (the "pick" column of the table). Errors: raw ISO forecast errors (actual - ISO forecast). Grids are not pooled.

Run:  MPLBACKEND=Agg uv run python figures/param_table.py [--png]

Saved to results/param_table_figures/delta_by_parameter.pdf (6.5 in wide, one panel per parameter, own y axis).
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

from figures import plots
from figures.style import C1, C2, new_fig, paper_fonts

R = Path(__file__).resolve().parents[1] / "results"
OUT = R / "param_table_figures"
GRIDS = [("nyiso", "New York", C1), ("ercot", "Texas", C2)]
# (row of tracking.parquet, panel title with units)
PANELS = [("b, zones pooled (hour's sd units)", "bias b\n(hour's sd)"), ("log_s, zones pooled", "log s\n(log of sd / load)"),
          ("rho, Fisher z (level as z)", "correlation\n(Fisher z)"), ("1/nu, zones pooled", "tail 1/ν"),
          ("JF g, zones pooled (level: whole record)", "skew g")]


def main(formats):
    paper_fonts()
    OUT.mkdir(exist_ok=True)
    t = {g: pd.read_parquet(R / f"{g}_param_table" / "tracking.parquet").set_index("parameter") for g, _, _ in GRIDS}
    fig, axes = new_fig(1, len(PANELS), figsize=(6.5, 2.4))
    for ax, (row, title) in zip(axes, PANELS):
        series = [(name, [t[g].loc[row, "delta"]], [t[g].loc[row, "se"]]) for g, name, _ in GRIDS]
        plots.grouped_dots(ax, [""], series, colors=[c for _, _, c in GRIDS], width=0.8, ms=4)
        ax.set_xticks([])
        ax.set_xlim(-0.6, 0.6)
        ax.set_ylim(0, None)
        ax.set_title(title)
    axes[0].set_ylabel("\u0394 (\u00b11 se)")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=2)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    for f in formats:
        fig.savefig(OUT / f"delta_by_parameter.{f}", dpi=200)
    plt.show()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--png", action="store_true", help="also write PNG copies")
    a = ap.parse_args()
    main(["pdf", "png"] if a.png else ["pdf"])
