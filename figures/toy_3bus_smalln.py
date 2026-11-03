"""Figures for the small-n study, from results/toy_3bus_smalln/estimates.parquet
(experiments/toy_3bus_smalln.py). Every n on the saved grid is available; pass --n-max
to cut the plotted range.

Run:  uv run python figures/toy_3bus_smalln.py [--png] [--n-max N]
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

from experiments.toy_3bus_smalln import summarize
from figures import plots
from figures.style import C1, C2, C3, INK, INK2, new_fig

OUT = Path(__file__).resolve().parents[1] / "results" / "toy_3bus_smalln"


def main(formats, n_max):
    s = summarize(pd.read_parquet(OUT / "estimates.parquet"))
    s = s[s["n"] <= n_max]
    pop = pd.read_parquet(OUT / "exact_values.parquet")
    pick = lambda case, method, col, x="evals": (lambda d: (d[x].to_numpy(), d[col].to_numpy()))(
        s[(s["case"] == case) & (s["method"] == method)].sort_values("n"))

    # 1. sensitivity estimators: error and coverage against price evaluations
    colors = {"LR + baseline": C1, "LR, no baseline": C3, "FD + CRN": C2}
    fig, axes = new_fig(2, 2, figsize=(10, 6.5), sharex=True)
    for col, (case, title) in enumerate((("dE/dstd, Gaussian 30", "Gaussian: dE/dstd"),
                                         ("dE/dnu, t4 std 30", "Student-t ν=4: dE/dν at fixed std"))):
        plots.curves(axes[0, col], {m: pick(case, m, "rel_rmse") for m in colors}, colors, logy=True)
        plots.curves(axes[1, col], {m: pick(case, m, "coverage") for m in colors}, colors, refs=[(0.95, "nominal 95%")])
        axes[0, col].set_title(title)
        axes[1, col].set_xlabel("price evaluations (OPF solves) for this parameter")
        axes[1, col].set_ylim(0, 1.02)
    axes[0, 0].set_ylabel("relative RMSE")
    axes[1, 0].set_ylabel("coverage of ±1.96 se")
    axes[0, 0].legend(fontsize=9)
    fig.suptitle("Below ~1000 solves, sensitivity estimates are noisy and their error bars are too narrow", color=INK)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig1_sensitivity_smalln.{ext}", dpi=160)

    # 2. E[LMP] under the t target: direct sampling vs reweighting from the dominating t3 proposal
    case = "E, t4 std 30"
    colors = {"direct": INK2, "IS from t3 scale 35": C1, "SNIS from t3 scale 35": C3}
    labels = {"direct": "sampled from the target", "IS from t3 scale 35": "reweighted from t3",
              "SNIS from t3 scale 35": "same, self-normalised"}
    pop_nse = pop.set_index(["case", "method"])["pop_nse"]
    lc = {labels[m]: c for m, c in colors.items()}
    fig, axes = new_fig(1, 3, figsize=(13, 3.8))
    plots.curves(axes[0], {labels[m]: pick(case, m, "rel_rmse", x="n") for m in colors}, lc, logy=True)
    plots.curves(axes[1], {labels[m]: pick(case, m, "coverage", x="n") for m in colors}, lc,
                 refs=[(0.95, "nominal 95%")])
    plots.curves(axes[2], {labels[m]: (lambda x, y: (x, y / pop_nse[case, m]))(*pick(case, m, "nse", x="n"))
                           for m in colors}, lc, refs=[(1.0, "population value")])
    axes[0].set_ylabel("relative RMSE")
    axes[1].set_ylabel("coverage of ±1.96 se")
    axes[1].set_ylim(0, 1.02)
    axes[2].set_ylabel("median √n·se / population value")
    axes[2].set_ylim(bottom=0)
    for ax in axes:
        ax.set_xlabel("samples n (OPF solves)")
    axes[0].legend(fontsize=9)
    fig.suptitle("E[LMP] under the t model: reweighting from a heavier proposal beats sampling the target",
                 color=INK)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig2_reweighting_smalln.{ext}", dpi=160)

    # 3. one heavy-tailed proposal, several targets
    targets = {"E, Gaussian 15": "Gaussian, std 15", "E, Gaussian 30": "Gaussian, std 30",
               "E, Gaussian 45": "Gaussian, std 45", "E, t4 std 30": "Student-t ν=4, std 30"}
    tc = dict(zip(targets.values(), (C3, C1, C2, INK2)))
    fig, axes = new_fig(1, 2, figsize=(10, 3.8))
    for ax, col in zip(axes, ("rel_rmse", "coverage")):
        plots.curves(ax, {lbl: pick(c, "IS from t3 scale 35", col, x="n") for c, lbl in targets.items()}, tc,
                     logy=col == "rel_rmse", refs=[(0.95, "nominal 95%")] if col == "coverage" else ())
        ax.set_xlabel("samples n from the t3 proposal (OPF solves)")
    axes[0].set_ylabel("relative RMSE")
    axes[1].set_ylabel("coverage of ±1.96 se")
    axes[1].set_ylim(0, 1.02)
    axes[0].legend(fontsize=9, title="target error model", title_fontsize=9)
    fig.suptitle("Reweighting from one proposal: error is largest where the VOLL region matters most", color=INK)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig3_targets_smalln.{ext}", dpi=160)
    # 4. light-tail check: the same target reweighted from a lighter proposal (unbounded weights)
    colors = {"IS from t3 scale 35": C1, "IS from Gaussian 30": C2}
    labels = {"IS from t3 scale 35": "heavier t3 (weights ≤ 1.7)", "IS from Gaussian 30": "lighter Gaussian (unbounded)"}
    lc = {labels[m]: c for m, c in colors.items()}
    series = lambda col: {labels[m]: pick(case, m, col, x="n") for m in colors}
    fig, axes = new_fig(2, 2, figsize=(10, 6.5), sharex=True)
    plots.curves(axes[0, 0], series("coverage"), lc, refs=[(0.95, "nominal 95%")])
    plots.curves(axes[0, 1], series("nse"), lc, refs=[(pop_nse[case, "IS from t3 scale 35"], "t3: population value")])
    plots.curves(axes[1, 0], series("ess_frac"), lc)
    plots.curves(axes[1, 1], series("khat"), lc, refs=[(0.5, "k = 0.5: infinite variance"), (0.7, "k = 0.7: unreliable")])
    axes[0, 0].set_ylabel("coverage of ±1.96 se")
    axes[0, 0].set_ylim(0, 1.02)
    axes[0, 1].set_ylabel("median √n·se ($/MWh)")
    axes[1, 0].set_ylabel("median ESS / n")
    axes[1, 0].set_ylim(0, 1.02)
    axes[1, 1].set_ylabel("median Pareto k-hat")
    for ax in axes[1]:
        ax.set_xlabel("samples n (OPF solves)")
    axes[0, 0].legend(fontsize=9, title="proposal", title_fontsize=9)
    fig.suptitle("Light-tail check: √n·se starts drifting near n = 170; k-hat reaches 0.5 only at n = 1000", color=INK)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig4_lighttail_smalln.{ext}", dpi=160)
    print(f"wrote figures to {OUT}")
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true", help="also write PNG copies")
    parser.add_argument("--n-max", type=int, default=1000, help="largest n to plot")
    args = parser.parse_args()
    main(("pdf", "png") if args.png else ("pdf",), args.n_max)
