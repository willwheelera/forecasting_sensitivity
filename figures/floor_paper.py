"""Paper figure: samples n against uncertainty for the four statistics at NY bus 1486 and TX buses 7049 and 7293, one
7.1 in wide figure (three columns, one bus each; four statistic rows share x). Each column has its own y axes, since a
statistic differs in scale between buses and grids are not pooled. Reads results/<case>_nested/<run>/error_table.parquet
and writes notes/fig_drafts/p_floor.pdf.

MPLBACKEND=Agg uv run python figures/floor_paper.py --png
"""
import argparse
import pandas as pd
from figures.nested import floor_column, LEGEND, STAT_LABELS
from figures.style import new_fig, paper_fonts
from experiments import grid_cases, moderate_cap_stats

paper_fonts()
# paper notation (as in the family figure), set in place so floor_column picks it up
STAT_LABELS[:] = ["$\\mathrm{E}[\\lambda]$" + "\n(\\$/MWh)", "$P(\\lambda>c)$", "$\\mathrm{E}[(\\lambda-c)_+]$" + "\n(\\$/MWh)", "$T$" + "\n(\\$/MWh)"]
LEGEND[:] = [l.replace("\u03b80", "$\\theta_0$") for l in LEGEND]
RUNS = [("ny", "strata_A_ml_inner_tracker_scarcity_iso", "1486", "New York, bus 1486"),
        ("texas2k", "strata_A_ml_inner_tracker_scarcity_iso_fs6000", "7049", "Texas, bus 7049"),
        ("texas2k", "strata_A_ml_inner_tracker_scarcity_iso_fs6000", "7293", "Texas, bus 7293")]

ap = argparse.ArgumentParser()
ap.add_argument("--png", action="store_true")
ap.add_argument("--cap", type=float, default=None, help="price cap $/MWh (default: the saved error tables, VOLL cap; 1000 = the paper cap, from moderate_cap_stats.cap_error_table)")
args = ap.parse_args()

fig, axes = new_fig(4, 3, figsize=(7.1, 5.2), sharex=True, layout="constrained")
for j, (case, run, bus, title) in enumerate(RUNS):
    tab = (pd.read_parquet(grid_cases.ROOT / "results" / f"{case}_nested" / run / "error_table.parquet") if args.cap is None
           else moderate_cap_stats.cap_error_table(case, int(bus), args.cap)).set_index("q")
    floor_column(axes[:, j], tab, bus, ylabels=(j == 0))
    axes[0, j].set_title(title)
    axes[-1, j].set_xlabel("samples n (OPF solves)")
for ax_row in axes:   # one y range per statistic row: the union over the three buses
    lims = [a.get_ylim() for a in ax_row]
    for a in ax_row:
        a.set_ylim(min(l[0] for l in lims), max(l[1] for l in lims))
    for a in ax_row[1:]:
        a.tick_params(labelleft=False)
h, l = axes[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="outside lower center", ncol=3)
out = grid_cases.ROOT / "notes" / "fig_drafts" / ("p_floor" if args.cap is None else f"p_floor_cap{args.cap:g}")
fig.savefig(f"{out}.pdf")
if args.png:
    fig.savefig(f"{out}.png", dpi=150)
