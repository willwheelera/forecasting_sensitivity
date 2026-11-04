"""Figures for price risk at bus B and its estimation error, from results/pjm5_risk/ and results/pjm5_estimation/
(experiments/pjm5_risk.py, experiments/pjm5_estimation.py).

Run:  uv run python figures/pjm5_risk.py [--png]

Figures are saved as PDF, then shown; --png also writes PNG copies for quick viewing or sharing.
With MPLBACKEND=Agg nothing is shown, for batch runs.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from experiments import pjm5_flux as fx
from experiments import pjm5_risk as pr
from experiments import pjm5_estimation as pe
from experiments.pjm5_estimation import BIAS_SD, N_MAIN
from figures import plots
from figures.style import C1, C2, C3, INK, INK2, SEQ_BLUE, new_fig, paper_fonts

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / "pjm5_risk"
DIM = 3
FAMILY = {"Gaussian": "Gaussian", "t4": "$t_4$ copula", "t4 elliptical": "elliptical $t_4$"}
FAMILY_COLOR = {"Gaussian": C1, "t4": C2, "t4 elliptical": C3}
SHADES = {"Gaussian": (SEQ_BLUE[1], C1, SEQ_BLUE[5]), "t4": ("#f6b38c", C2, "#a8431b")}  # rho 0, 0.5, 0.9
C_GRID = np.linspace(15.0, 40.0, 2001)  # thresholds ($/MWh)
GROUPS = {"bias (B, C, D)": ("bias_B", "bias_C", "bias_D"), "spread $s$": ("log_s",), "$\\nu$": ("nu",),
          "$\\rho$": ("rho",)}
GROUP_COLOR = dict(zip(GROUPS, (C1, C2, C3, INK2)))


def level_means(dim):
    """{(family, rho): (levels (L,), names, mean (L, 1+P))}: p_v and dp_v/dtheta from every saved block."""
    lv, out = pr.current(pr.saved()[0]), {}
    for label, fam, rho, _, _, names in pr.model_list(dim):
        ml = lv[(lv.dim == dim) & (lv.family == fam) & (lv.rho == rho)]
        levels = pr.cluster(ml.level.to_numpy())
        out[fam, rho] = levels, names, pr.to_array(ml, levels, names, ["block", "batch"]).mean(0)
    return out


def tail(levels, X, c, kind):
    """(len(c), 1+P): P(LMP_B > c) ('P') or E[(LMP_B - c)+] ('excess') and its gradient, from level means X (L, 1+P)."""
    w = levels[None, :] > c[:, None] if kind == "P" else np.maximum(levels[None, :] - c[:, None], 0.0)
    return w @ X


def inverse_fisher(dim, label, names):
    f = pd.read_parquet(ROOT / "pjm5_estimation" / "fisher.parquet")
    I = f[(f.dim == dim) & (f.model == label)].pivot(index="i", columns="j", values="value").loc[names, names]
    return np.linalg.inv(I.to_numpy())


def main(formats):
    paper_fonts()
    lm = level_means(DIM)

    # 1. exceedance curves P(LMP_B > c): the three families at rho = 0, then each copula family over rho
    fig, axes = new_fig(1, 3, figsize=(6.5, 2.6), sharey=True, layout="constrained")
    panels = [({FAMILY[f]: (f, 0.0) for f in FAMILY}, {FAMILY[f]: FAMILY_COLOR[f] for f in FAMILY},
               "the three families, $\\rho$ = 0")]
    for fam in ("Gaussian", "t4"):
        keys = {f"$\\rho$ = {r:g}": (fam, r) for r in (0.0, 0.5, 0.9)}
        panels.append((keys, dict(zip(keys, SHADES[fam])), f"{FAMILY[fam]}, over $\\rho$"))
    for ax, (keys, colors, title) in zip(axes, panels):
        series = {}
        for name, k in keys.items():
            levels, _, X = lm[k]
            y = tail(levels, X, C_GRID, "P")[:, 0]
            series[name] = (C_GRID, np.where(y > 1e-14, y, np.nan))
        plots.curves(ax, series, colors=colors, logx=False, logy=True, step=True)
        ax.set_ylim(1e-12, 1.5)
        ax.set_xlim(14, 40.5)
        ax.set_yticks(10.0 ** np.arange(-12, 1, 2))
        ax.set_title(title)
        ax.set_xlabel("threshold c (\\$/MWh)")
        ax.legend(loc="lower left")
    levels, _, X = lm["Gaussian", 0.0]
    top = levels[X[:, 0] > 0].max()
    for ax in axes[:2]:
        ax.annotate(f"Gaussian: 0\nabove {top:.2f}", (top, 1e-3), xytext=(6, 0), textcoords="offset points",
                    color=C1, va="center")
    axes[0].set_ylabel("P(LMP at B > c)")
    for ext in formats:
        fig.savefig(OUT / f"fig1_exceedance.{ext}", dpi=160)

    # 2. estimation error of the tail quantities from N_MAIN days, by parameter group, against the threshold
    _, std, _ = fx.setup(DIM)
    fig, axes = new_fig(2, 2, figsize=(6.5, 4.8), sharex=True, sharey="row", layout="constrained")
    for col, fam in enumerate(("Gaussian", "t4")):
        levels, names, X = lm[fam, 0.0]
        Ii = inverse_fisher(DIM, f"{fam}, rho 0", names)
        for row, (kind, qname) in enumerate((("P", "$P(\\lambda_B > c)$"), ("excess", "$E(\\lambda_B - c)^+$"))):
            T = tail(levels, X, C_GRID, kind)
            q, g = T[:, 0], T[:, 1:]
            ok = q > 1e-12
            series, colors = {}, {}
            for name, ps in GROUPS.items():
                j = [names.index(p) for p in ps if p in names]
                if not j:
                    continue
                sd = np.sqrt(np.einsum("ci,ij,cj->c", g[:, j], Ii[np.ix_(j, j)], g[:, j]) / N_MAIN)
                series[name], colors[name] = (C_GRID, np.where(ok, sd / np.where(ok, q, 1), np.nan)), GROUP_COLOR[name]
            total = np.sqrt(np.einsum("ci,ij,cj->c", g, Ii, g) / N_MAIN)
            series["all parameters"], colors["all parameters"] = (C_GRID, np.where(ok, total / np.where(ok, q, 1),
                                                                                  np.nan)), INK
            nb = [names.index(p) for p in names if p.startswith("bias")]
            bias = np.abs(g[:, nb] @ (BIAS_SD * std))
            marker = f"bias of {BIAS_SD:g} sd at every bus"
            series[marker], colors[marker] = (C_GRID, np.where(ok, bias / np.where(ok, q, 1), np.nan)), INK
            ax = axes[row, col]
            plots.curves(ax, series, colors=colors, logx=False, logy=True, step=kind == "P", dashed=[marker])
            ax.axhline(1.0, color=INK2, lw=0.8, ls=":")
            ax.set_title(f"{qname}, {FAMILY[fam]}")
            if row == 1:
                ax.set_xlabel("threshold c (\\$/MWh)")
            if col == 0:
                ax.set_ylabel("relative sd")
    handles, labels = axes[0, 1].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=6)
    axes[0, 0].set_ylim(3e-3, 30)
    axes[1, 0].set_ylim(3e-3, 30)
    for ext in formats:
        fig.savefig(OUT / f"fig2_estimation_by_threshold.{ext}", dpi=160)

    # 3. maximum-likelihood fits to synthetic data: spread of the fits against the formula, and the fitted nu
    fits = pd.read_parquet(ROOT / "pjm5_estimation" / "fits.parquet")
    fig, axes = new_fig(1, 2, figsize=(6.5, 2.7), layout="constrained")
    names_of = {"bias_B": "bias at B", "bias_C": "bias at C", "bias_D": "bias at D", "log_s": "spread $s$",
                "rho": "$\\rho$", "nu": "$\\nu$"}
    pcolor = {"bias_B": C1, "bias_C": SEQ_BLUE[1], "bias_D": SEQ_BLUE[5], "log_s": C2, "rho": INK2, "nu": C3}
    label = next(l for _, l in pe.FIT if l.startswith("t4"))
    _, th0, names = pe.builder(DIM, label)
    Ii = inverse_fisher(DIM, label, names)
    g = fits[fits.model == label]
    series, colors = {}, {}
    for j, p in enumerate(names):
        ns = np.array(sorted(g.n.unique()))
        ratio = [np.array(g[g.n == n].theta.tolist())[:, j].std(ddof=1) / np.sqrt(Ii[j, j] / n) for n in ns]
        series[names_of[p]], colors[names_of[p]] = (ns, np.array(ratio)), pcolor[p]
    plots.curves(axes[0], series, colors=colors, logx=True, logy=True, markers=True)
    axes[0].axhline(1.0, color=INK2, lw=0.8, ls=":")
    axes[0].set_xticks(pe.N_DAYS, [f"{n}" for n in pe.N_DAYS])
    axes[0].minorticks_off()
    axes[0].set_xlabel("days of data n")
    axes[0].set_ylabel("sd of fits / formula")
    axes[0].legend(loc="upper right")
    nus = [np.array(gg.theta.tolist())[:, names.index("nu")] for _, gg in g.groupby("n")]
    plots.quantile_boxes(axes[1], np.array(pe.N_DAYS, float), nus, color=C3, width=0.18, logx=True)
    axes[1].axhline(th0[names.index("nu")], color=INK, lw=1, ls="--", label="true $\\nu$")
    axes[1].axhline(pe.NU_GAUSS, color=INK2, lw=0.8, ls=":", label="near Gaussian")
    axes[1].legend(loc="upper right")
    axes[1].set_xscale("log"), axes[1].set_yscale("log")
    axes[1].set_xticks(pe.N_DAYS, [f"{n}" for n in pe.N_DAYS])
    axes[1].set_yticks([2, 4, 10, 20, 50], ["2", "4", "10", "20", "50"])
    axes[1].minorticks_off()
    axes[1].set_xlim(20, 550)
    axes[1].set_xlabel("days of data n")
    axes[1].set_ylabel("fitted $\\nu$")
    for ext in formats:
        fig.savefig(ROOT / "pjm5_estimation" / f"fig1_fit_check.{ext}", dpi=160)
    print(f"wrote figures to {OUT} and {ROOT / 'pjm5_estimation'}")
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true", help="also write PNG copies")
    main(("pdf", "png") if parser.parse_args().png else ("pdf",))
