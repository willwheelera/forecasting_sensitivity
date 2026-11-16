"""Change of each price statistic at bus B for a typical one-year change of each error-model parameter, from
results/pjm5_steps/steps.parquet (experiments/pjm5_steps.py).

Run:  uv run python figures/pjm5_steps.py [--png] [--dim 3] [--rho 0.5]

Figures are saved as PDF, then shown; --png also writes PNG copies for quick viewing or sharing.
With MPLBACKEND=Agg nothing is shown, for batch runs.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from experiments import pjm5_models as pm
from figures import plots
from figures.style import C1, C2, new_fig, paper_fonts, slide_fonts

OUT = pm.results_dir("pjm5_steps")
FAMILY = {"Gaussian": "Gaussian", "t4": "$t_4$ copula"}
COLORS = {FAMILY["Gaussian"]: C1, FAMILY["t4"]: C2}
BUS = "B"
PARAMS_ALL = ("bias_B", "bias_C", "bias_D", "bias_all", "log_s", "rho", "inv_nu")
PARAMS_SLIDE = ("bias_B", "bias_all", "log_s", "rho", "inv_nu")
STATS = [("E", np.nan), ("P", 50.0), ("P", 100.0), ("excess", 50.0), ("excess", 100.0)]
STATS_SLIDE = [("E", np.nan), ("P", 100.0), ("excess", 100.0)]


def param_label(p, r, bias_sd):
    """Row label: the parameter and its change in physical units (r: one row of steps.parquet). A bias of b sd is
    b x STD_FRAC of the bus load at every bus, since each error sd is STD_FRAC of its load."""
    pct = 100 * pm.STD_FRAC * bias_sd
    if p.startswith("bias_") and p != "bias_all":
        return f"bias {p[-1]} +{pct:.1f}% of load"
    return {"bias_all": f"bias B, C, D\n+{pct:.1f}% of load", "log_s": f"spread +{100 * np.expm1(r.step):.0f}%",
            "rho": f"$\\rho$ +{r.step:.2f}", "inv_nu": f"tails 1/$\\nu$ +{r.step:.3f}"}[p]


def stat_title(stat, c, base):
    """Panel title: the statistic and its base values (Gaussian / t4)."""
    name = {"E": "E[$\\lambda_B$]", "P": f"P($\\lambda_B$ > {c:g})", "excess": f"E[($\\lambda_B$ − {c:g})$^+$]"}[stat]
    fmt = "{:.2f}" if stat == "E" or max(base) >= 0.1 else ("{:.4f}" if stat == "P" else "{:.3f}")
    return f"{name}\nbase " + " / ".join(fmt.format(b) for b in base)


def unit(stat):
    return "probability" if stat == "P" else "\\$/MWh"


def panel(ax, sub, stat, c, params, labelled=True, fontsize=7, notes=True):
    """One tornado: change of (stat, c) per parameter, Gaussian and t4, ±1 se; P and excess bars noted with the ratio
    to the base value. Returns the base values (Gaussian, t4)."""
    q = sub[(sub.stat == stat) & ((sub.c == c) | (np.isnan(c) & sub.c.isna()))]
    series, errors, note, base = {}, {}, {}, []
    for fam, name in FAMILY.items():
        f = q[q.family == fam].set_index("param").loc[list(params)]
        series[name], errors[name] = f.change.to_numpy(), f.change_se_total.to_numpy()
        b = f.value.iloc[0]
        base.append(b)
        note[name] = [f"×{1 + x / b:.2f}" for x in f.change] if stat != "E" else [""] * len(f)
    rows = sub[(sub.family == "Gaussian") & (sub.stat == stat)].drop_duplicates("param").set_index("param")
    labels = [param_label(p, rows.loc[p], rows.loc["bias_all", "step"]) for p in params]  # bias_all step: bias / sd
    rules = [list(params).index("bias_all")] if "bias_all" in params and list(params).index("bias_all") > 0 else []
    plots.grouped_hbars(ax, labels, series, colors=COLORS, rules=rules, errors=errors,
                        notes=note if notes else None, fontsize=fontsize)
    if not labelled:
        ax.tick_params(axis="y", labelleft=False)
    lo, hi = ax.get_xlim()
    span = hi - lo
    ax.set_xlim(lo, hi + 0.3 * span)  # room for the notes
    return base


def load(dim, rho):
    df = pd.read_parquet(OUT / "steps.parquet")
    return df[(df.dim == dim) & (df.rho == rho) & (df.bus == BUS) & (df.basis != "pct_load")]


def main(formats, dim, rho):
    sub = load(dim, rho)
    tag = f"{dim}-D, $\\rho$ = {rho:g}"

    # 1. paper: all five statistics, every parameter
    paper_fonts()
    fig, axes = new_fig(1, len(STATS), figsize=(6.5, 3.2), sharey=True)
    for i, (stat, c) in enumerate(STATS):
        base = panel(axes[i], sub, stat, c, PARAMS_ALL, labelled=i == 0, fontsize=6)
        axes[i].set_title(stat_title(stat, c, base), fontsize=7)
        axes[i].set_xlabel(unit(stat), fontsize=7)
    fig.suptitle(f"Price change for a typical one-year parameter change (bus B, {tag}), ±1 se", fontsize=8, x=0.02,
                 ha="left")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper right", ncol=2, fontsize=7, handlelength=1.0)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    for ext in formats:
        fig.savefig(OUT / f"fig1_steps.{ext}", dpi=200)

    # 2. slide, 5.6 x 2.3 in: three statistics, fewer rows
    slide_fonts()
    fig, axes = new_fig(1, len(STATS_SLIDE), figsize=(5.6, 2.3), sharey=True)
    for i, (stat, c) in enumerate(STATS_SLIDE):
        base = panel(axes[i], sub, stat, c, PARAMS_SLIDE, labelled=i == 0, fontsize=8, notes=stat == "P")
        axes[i].set_title(stat_title(stat, c, base), fontsize=9)
        axes[i].set_xlabel(unit(stat), fontsize=9, labelpad=1)
        axes[i].tick_params(axis="x", labelsize=8)
    axes[0].legend(loc="lower right", fontsize=8, handlelength=0.8, borderaxespad=0.1)
    fig.tight_layout(pad=0.3, w_pad=0.4)
    for ext in formats:
        fig.savefig(OUT / f"fig1_steps_slide.{ext}", dpi=200)

    # 3. half-width slide panels, 2.8 x 2.6 in, one statistic each, every parameter
    for stat, c in STATS:
        fig, ax = new_fig(1, 1, figsize=(2.8, 2.6))
        base = panel(ax, sub, stat, c, PARAMS_ALL, fontsize=8)
        ax.set_title(stat_title(stat, c, base), fontsize=9)
        ax.set_xlabel(unit(stat), fontsize=9)
        ax.tick_params(axis="x", labelsize=8)
        ax.tick_params(axis="y", labelsize=8)
        ax.legend(loc="lower right", fontsize=8, handlelength=0.8, borderaxespad=0.1)
        fig.tight_layout(pad=0.3)
        name = stat if stat == "E" else f"{stat}{c:g}"
        for ext in formats:
            fig.savefig(OUT / f"fig1_steps_{name}_half_slide.{ext}", dpi=200)
    plt.show()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--png", action="store_true", help="also write PNG copies")
    ap.add_argument("--dim", type=int, default=3)
    ap.add_argument("--rho", type=float, default=0.5, help="error correlation of the model shown (0, 0.5 or 0.9)")
    a = ap.parse_args()
    main(["pdf", "png"] if a.png else ["pdf"], a.dim, a.rho)
