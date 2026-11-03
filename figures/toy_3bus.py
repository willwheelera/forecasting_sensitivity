"""Figures for the 3-bus toy, from results/toy_3bus/data.npz (experiments/toy_3bus.py).

Run:  uv run python figures/toy_3bus.py [--png]

Figures are saved as PDF, then shown; --png also writes PNG copies for quick viewing or sharing.
With MPLBACKEND=Agg nothing is shown, for batch runs.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from figures import plots
from figures.style import C1, C2, C3, INK, INK2, new_fig
from lmpsens.distributions import Gaussian, StudentT
from lmpsens.exact1d import PiecewiseConstant

OUT = Path(__file__).resolve().parents[1] / "results" / "toy_3bus"


def main(formats):
    r = np.load(OUT / "data.npz")
    bus, d0, std, nu = int(r["bus"]), float(r["d_forecast"]), float(r["std"]), float(r["nu"])
    pc = PiecewiseConstant(r["breakpoints"], r["levels"])
    G, T = Gaussian(*r["gaussian"]), StudentT(*r["student_t"])

    # 1. price map and error densities, stacked on a shared net-load axis
    fig, (a1, a2) = new_fig(2, 1, figsize=(7, 5.5), sharex=True, gridspec_kw=dict(height_ratios=[3, 2]))
    d = np.linspace(40.0, 340.0, 1201)
    plots.price_map(a1, d, pc(d - d0)[:, bus], breakpoints=d0 + pc.breakpoints,
                    notes=((115, 20, "uncongested\n$20"), (230, 80, "line 1-3 congested\n$80 = 2·50 − 20"),
                           (310, 1000, "shed load\nVOLL $1000")))
    a1.set_ylabel("LMP at bus 3 ($/MWh)")
    a1.set_title("Bus-3 LMP is piecewise constant in net load")
    plots.densities(a2, d, {f"Gaussian, std {std:.0f}": G, f"Student-t ν={nu:.0f}, std {std:.0f}": T}, center=d0)
    a2.set_xlabel("net load at bus 3 (MW)")
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig1_price_map.{ext}", dpi=160)

    # 2. estimator error vs OPF solves; FD and pathwise need 2 solves per sample
    fig, axes = new_fig(1, 2, figsize=(10, 4), sharey=True)
    colors = {"LR + baseline": C1, "LR, no baseline": C3, "FD + CRN": C2, "pathwise": INK2}
    solves_per_sample = {"LR + baseline": 1, "LR, no baseline": 1, "FD + CRN": 2, "pathwise": 2}
    methods = list(r["method_names"])
    for ax, t, rmse_t in zip(axes, r["target_names"], r["rmse"]):
        series = {m: (r["Ns"] * solves_per_sample[m], rmse_t[methods.index(m)]) for m in colors}
        plots.convergence(ax, series, colors=colors, dashed=("pathwise",))
        ax.set_title(str(t))
        ax.set_xlabel("OPF solves for this one parameter")
    axes[1].set_ylabel("")
    axes[0].legend(fontsize=9)
    fig.suptitle("Pathwise gradients are stuck at 100% error; likelihood ratio and FD converge", color=INK)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig2_estimators.{ext}", dpi=160)

    # 3. reweighting sweeps; rw columns are exact, estimate, se, ESS
    fig, axes = new_fig(2, 2, figsize=(10, 6), sharex="col", gridspec_kw=dict(height_ratios=[3, 2]))
    plots.reweighting_sweep(axes[0, 0], axes[1, 0], r["std_grid"], *r["rw_std"].T)
    plots.reweighting_sweep(axes[0, 1], axes[1, 1], r["nu_grid"], *r["rw_nu"].T,
                            log_x=True, xticks=[2.5, 4, 6, 10, 20, 50])
    axes[1, 0].set_xlabel("Gaussian error std (MW)")
    axes[1, 1].set_xlabel(f"Student-t tail index ν (std fixed at {std:.0f})")
    for ax in axes[0]:
        ax.set_ylabel("E[LMP at bus 3] ($/MWh)")
    axes[0, 0].legend(fontsize=9)
    fig.suptitle("20,000 OPF solves from one proposal evaluate every error model", color=INK)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig3_reweighting.{ext}", dpi=160)

    # 4. KL band around the Gaussian error model
    fig, ax = new_fig(1, 1, figsize=(7, 4.2))
    plots.robustness_band(ax, r["etas"], r["band"][:, 0], r["band"][:, 1], float(r["mean_g"]),
                          var=float(r["var_g"]),
                          points=[(float(r["kl_t"]), pc.expectation(T)[bus], f"Student-t ν={nu:.0f} (same variance)")])
    ax.set_xlabel("KL budget η around the Gaussian error model")
    ax.set_ylabel("E[LMP at bus 3] ($/MWh)")
    ax.set_title("How far can E[LMP] move if the error model is only approximately right?")
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig4_kl_band.{ext}", dpi=160)
    print(f"wrote figures to {OUT}")
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true", help="also write PNG copies")
    main(("pdf", "png") if parser.parse_args().png else ("pdf",))
