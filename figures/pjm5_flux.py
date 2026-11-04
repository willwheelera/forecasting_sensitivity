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
from figures import plots
from figures.style import C1, C2, C3, INK2, new_fig, paper_fonts

OUT = Path(__file__).resolve().parents[1] / "results" / "pjm5_flux"


FAMILY_2D = {"Gaussian": "Gaussian", "t4": "$t_4$ copula"}
FAMILY_COLOR = {"Gaussian": C1, "t4": C2, "t4 elliptical": C3}
EVENT = {"line A-B at +limit": "A–B congests", "shedding starts at B": "shedding at B"}  # shorter row names


def main(formats):
    paper_fonts()
    con = pd.read_parquet(OUT / "contributions.parquet")
    sens = pd.read_parquet(OUT / "sensitivities.parquet")

    # 1. which boundaries carry dE[LMP_B]/dtheta, 2-D at rho = 0: each boundary's contribution, price jump x flux
    c2 = con[(con.dim == 2) & (con.rho == 0) & con.family.isin(list(FAMILY_2D))]
    params = [("bias_B", "bias at B", "$\\partial E/\\partial \\mu_B$ (\\$/MWh/MW)"),
              ("bias_D", "bias at D", "$\\partial E/\\partial \\mu_D$ (\\$/MWh/MW)"),
              ("log_s", "spread $s$", "$\\partial E/\\partial s$ (\\$/MWh)")]
    w = c2.pivot_table(index=["boundary", "layer", "label", "lmp_from", "lmp_to"], columns=["param", "family"],
                       values="value", aggfunc="sum").fillna(0.0)
    big = (w.abs() >= 0.02 * w.abs().max()).any(axis=1) & (w.index.get_level_values("boundary") != "overlaps")
    shown, rest = w[big].sort_index(level=["layer", "lmp_from"]), w[~big].sum()
    names = [f"{EVENT.get(lab, lab)} ({a:.2f} → {b:.2f})" for _, _, lab, a, b in shown.index]
    layer = shown.index.get_level_values("layer").to_numpy()
    rules = [i for i in range(1, len(layer)) if layer[i] != layer[i - 1]] + [len(layer), len(layer) + 1]
    fig, axes = new_fig(1, 3, figsize=(6.5, 3.0), sharey=True, layout="constrained")
    for ax, (p, title, xlabel) in zip(axes, params):
        series = {lab: np.r_[shown[(p, fam)].to_numpy(), rest[p, fam], w[(p, fam)].sum()]
                  for fam, lab in FAMILY_2D.items()}
        plots.grouped_hbars(ax, names + ["all other boundaries", "total"], series,
                            colors={lab: FAMILY_COLOR[fam] for fam, lab in FAMILY_2D.items()}, rules=rules)
        ax.set_title(title)
        ax.set_xlabel(xlabel)
    y = len(names) + 1 - np.arange(len(names))
    for L in np.unique(layer):
        axes[-1].annotate(f"layer {L}", (1, y[layer == L].mean()), xycoords=("axes fraction", "data"), xytext=(4, 0),
                          textcoords="offset points", va="center", color=INK2)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=2)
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
    fig, ax = new_fig(figsize=(4.2, 3.0), layout="constrained")
    plots.convergence(ax, series, colors=colors, dashed=[k for k in series if k.startswith("likelihood")])
    ax.set_ylabel("relative error")
    ax.legend(loc="lower right")
    for ext in formats:
        fig.savefig(OUT / f"fig2_budget.{ext}", dpi=160)

    # 3. sensitivities of E[LMP_B] against the error correlation: flux for bias and spread, exact (2-D) or
    # spherical-radial (3-D) for rho and nu
    fam_label = {"Gaussian": "Gaussian", "t4": "$t_4$ copula", "t4 elliptical": "elliptical $t_4$"}
    panels = [("bias_B", "bias at B", "$\\partial E/\\partial \\mu_B$ (\\$/MWh/MW)"),
              ("log_s", "spread $s$", "$\\partial E/\\partial s$ (\\$/MWh)"),
              ("rho", "correlation $\\rho$", "$\\partial E/\\partial \\rho$ (\\$/MWh)"),
              ("nu", "tail index $\\nu$", "$\\partial E/\\partial \\nu$ (\\$/MWh)")]
    best = sens[sens.method.isin(["flux", "exact", "rays"])].copy()
    best["rank"] = best.method.map({"flux": 0, "exact": 1, "rays": 2})
    best = best.sort_values("rank").drop_duplicates(["dim", "family", "rho", "param"])
    fig, axes = new_fig(2, 2, figsize=(6.5, 4.6), sharex=True, layout="constrained")
    axes = axes.ravel()
    for ax, (p, title, ylabel) in zip(axes, panels):
        series, colors, dashed = {}, {}, []
        for fam in fam_label:
            for d in (3, 2):
                g = best[(best.dim == d) & (best.family == fam) & (best.param == p)].sort_values("rho")
                if g.empty:
                    continue
                key = f"{fam_label[fam]}, {d}-D"
                series[key], colors[key] = (g.rho.to_numpy(), g.value.to_numpy()), FAMILY_COLOR[fam]
                if d == 2:
                    dashed.append(key)
        plots.curves(ax, series, colors=colors, logx=False, dashed=dashed, markers=True)
        ax.axhline(0, color=INK2, lw=0.8)
        ax.set_xticks([0, 0.5, 0.9])
        if ax in axes[2:]:
            ax.set_xlabel("error correlation $\\rho$")
        ax.set_ylabel(ylabel)
        ax.set_title(title)
    entries = {lab: h for ax in axes for h, lab in zip(*ax.get_legend_handles_labels())}
    fig.legend(entries.values(), entries.keys(), loc="outside lower center", ncol=3)
    for ext in formats:
        fig.savefig(OUT / f"fig3_sensitivities.{ext}", dpi=160)
    print(f"wrote figures to {OUT}")
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true", help="also write PNG copies")
    main(("pdf", "png") if parser.parse_args().png else ("pdf",))
