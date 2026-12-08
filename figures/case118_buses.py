"""Figure for the parameter-uncertainty interval at 118-bus prices, from results/case118_buses/compare.parquet
(experiments/case118_buses.py).

Run:  uv run python figures/case118_buses.py [--png]

Left: each group's interval B as a fraction of the total interval (groups add in quadrature), log scale. Bias, spread and rho
from the Gaussian model; tail and skew exist only under skew-t, so those are fractions of the skew-t total.
Right: the total interval under t and skew-t relative to the Gaussian total (100-draw delta runs), and the Gaussian nested
sigma_I (control variate, ±1 se, 1000 draws) divided by the delta-method B of the same 1000-draw run. The P rows at buses 49, 10, 75, 106, 112 are one event (intervals agree within 1%), shown
once from bus 49. Figures are saved as PDF, then shown; --png also writes PNG copies.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from figures import plots
from figures.style import C1, C2, C3, INK, INK2, new_fig, paper_fonts

ROOT_NESTED = Path(__file__).resolve().parents[1] / "results" / "case118_nested" / "buses_gauss_B1000"
OUT = Path(__file__).resolve().parents[1] / "results" / "case118_buses"
# (row label, statistic in compare.parquet); order system -> mixed -> congestion
ROWS = [("E[λ49]  system", "E[λ49]"), ("E[λ10]  system", "E[λ10]"), ("E[λ75]  system", "E[λ75]"),
        ("P: system peak (49, 10, 75, 106, 112)", "P(λ49>35)"), ("E[λ106]  mixed", "E[λ106]"),
        ("E[λ112]  congestion", "E[λ112]"), ("E[λ89]  congestion", "E[λ89]"), ("E[λ103]  congestion", "E[λ103]"),
        ("P(λ89 > 27.25)  congestion", "P(λ89>27.25)"), ("P(λ103 > 28)  congestion", "P(λ103>28)")]
RULES = (4, 5)


def get(d, model, stat, group, col="B"):
    return d[(d.model == model) & (d.q == stat) & (d.group == group)][col].iloc[0] if (
        (d.model == model) & (d.q == stat) & (d.group == group)).any() else np.nan


def main(formats):
    paper_fonts()
    d = pd.read_parquet(OUT / "compare.parquet")
    stats = [s for _, s in ROWS]
    col = lambda model, group, c="B": np.array([get(d, model, s, group, c) for s in stats])
    gauss_total, st_total = col("gauss", "all"), col("skewt", "all")
    labels = [f"{l}\nB = {t:.3g} {'$/MWh' if s[0] == 'E' else ''}".rstrip()
              for (l, s), t in zip(ROWS, gauss_total)]
    fig, axes = new_fig(1, 2, figsize=(6.5, 3.9), sharey=True, gridspec_kw={"width_ratios": [1.5, 1]})
    series = {"bias": (col("gauss", "bias") / gauss_total, C1, "o"),
              "spread": (col("gauss", "spread") / gauss_total, C2, "s"),
              "correlation ρ": (col("gauss", "rho") / gauss_total, C3, "^"),
              "tail 1/ν (skew-t)": (col("skewt", "tail") / st_total, INK2, "v"),
              "skew g (skew-t)": (col("skewt", "skew") / st_total, INK, "D")}
    plots.row_dots(axes[0], labels, series, rules=RULES)
    axes[0].set_xscale("log")
    axes[0].set_xlim(2e-3, 1.4)
    axes[0].set_xlabel("group interval / total interval")
    axes[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), fontsize=6, ncol=3, columnspacing=0.8, handletextpad=0.2)
    n = pd.read_parquet(ROOT_NESTED / "compare.parquet").query("variant == 'all'").set_index("q").loc[stats]
    nested = (n.sigI_cv / n.B).values  # both from the same 1000-draw run
    right = {"t ÷ Gaussian B": (col("t", "all") / gauss_total, C1, "o"), "skew-t ÷ Gaussian B": (col("skewt", "all") / gauss_total, C2, "s"),
             "nested σ$_I$, 1000 draws, ÷ its own B (±1 se)": (nested, INK, "X")}
    err = {"nested σ$_I$, 1000 draws, ÷ its own B (±1 se)": (n.se_sigI_cv / n.B).values}
    plots.row_dots(axes[1], labels, right, errors=err, rules=RULES, ref=1.0,
                   offsets={"t ÷ Gaussian B": 0.18, "skew-t ÷ Gaussian B": 0.0, "nested σ$_I$, 1000 draws, ÷ its own B (±1 se)": -0.18})
    axes[1].set_xlim(0.7, 1.5)
    axes[1].set_xlabel("ratio (see legend); 1 = agreement")
    axes[1].legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), fontsize=6, ncol=1, handletextpad=0.2)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig_band_groups.{ext}", dpi=160)
    print(f"wrote figures to {OUT}")
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true", help="also write PNG copies")
    main(("pdf", "png") if parser.parse_args().png else ("pdf",))
