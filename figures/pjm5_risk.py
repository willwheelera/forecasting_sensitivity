"""Figures for price risk at bus B and its estimation error, from results/pjm5_risk/ and results/pjm5_estimation/
(experiments/pjm5_risk.py, experiments/pjm5_estimation.py).

Run:  uv run python figures/pjm5_risk.py [--png]

Figures are saved as PDF, then shown; --png also writes PNG copies for quick viewing or sharing.
With MPLBACKEND=Agg nothing is shown, for batch runs.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, ListedColormap

from experiments import pjm5_flux as fx
from experiments import pjm5_risk as pr
from experiments import pjm5_estimation as pe
from experiments.pjm5_estimation import BIAS_SD, N_MAIN
from figures import plots
from figures.style import C1, C2, C3, INK, INK2, SEQ_BLUE, SURFACE, new_fig, paper_fonts

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / "pjm5_risk"
DIM = 3
FAMILY = {"Gaussian": "Gaussian", "t4": "$t_4$ copula", "t4 elliptical": "elliptical $t_4$"}
TAIL_MODELS = {"Gaussian": "Gaussian", "t16": "$\\nu$ = 16", "t8": "$\\nu$ = 8", "t4": "$\\nu$ = 4"}  # rho = 0
TAIL_COLOR = {"Gaussian": C1, "t16": "#8fd9bb", "t8": C3, "t4": "#0d6e4b"}  # t copula: darker = heavier tail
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
    panels = [({TAIL_MODELS[f]: (f, 0.0) for f in TAIL_MODELS}, {TAIL_MODELS[f]: TAIL_COLOR[f] for f in TAIL_MODELS},
               "tail index, $t$ copula, $\\rho$ = 0")]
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
        ax.yaxis.set_major_formatter(mticker.LogFormatterMathtext())
        ax.set_title(title)
        ax.set_xlabel("threshold c (\\$/MWh)")
        ax.legend(loc="lower left")
    levels, _, X = lm["Gaussian", 0.0]
    top = levels[X[:, 0] > 0].max()
    for ax in axes[:2]:
        ax.annotate(f"Gaussian: 0\nabove {top:.2f}", (top, 1e-3), xytext=(6, 0), textcoords="offset points",
                    color=C1, va="center")
    axes[0].set_ylabel("$P(\\lambda_B > c)$")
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
    # 4. which statistic is sensitive to which parameter, in $/MWh: the sd of each statistic from the estimation
    # error of one parameter group from N_MAIN days (pjm5_estimation), rho = 0, Gaussian and t4
    groups = pd.read_parquet(ROOT / "pjm5_estimation" / "groups.parquet")
    groups = groups[(groups.dim == pe.TAIL_DIM) & (groups.n == N_MAIN)]
    rows = [("E", "$E\\lambda_B$")] + [(f"excess>{c:g}", f"$E(\\lambda_B - {c:g})^+$") for c in pr.THRESHOLDS]
    rows += [(f"CVaR{a:g}", f"CVaR$_{{{a:g}}}$") for a in pr.ALPHAS]
    cols = {"bias": "bias\n$\\mu$", "log_s": "spread\n$s$", "rho": "corr.\n$\\rho$", "nu": "tail\n$\\nu$",
            "all": "joint"}
    bins = [0.0, 0.01, 0.1, 1.0, np.inf]  # $/MWh
    cmap = ListedColormap([SEQ_BLUE[0], SEQ_BLUE[2], SEQ_BLUE[4], SEQ_BLUE[6]])
    norm = BoundaryNorm(bins[:-1] + [1e3], cmap.N)
    usd = lambda v: "0" if v == 0 else "<0.01" if v < 0.01 else f"{v:.2f}" if v < 0.995 else f"{v:.1f}"  # noqa: E731
    fig, axes = new_fig(1, 2, figsize=(6.5, 2.9), sharey=True, layout="constrained")
    for ax, fam in zip(axes, ("Gaussian", "t4")):
        g = groups[groups.model == f"{fam}, rho 0"]
        sd = g.pivot(index="quantity", columns="group", values="sd")
        value = g.groupby("quantity").value.first()
        Z = np.column_stack([np.full(len(rows), np.nan)] + [
            sd.reindex(columns=list(cols)).loc[[q for q, _ in rows], k].to_numpy() for k in cols])
        text = [["0" if value[q] == 0 else f"{value[q]:.2f}"] + [None] * len(cols) for q, _ in rows]
        im = plots.heat_table(ax, Z, [r for _, r in rows], ["value"] + list(cols.values()), norm, cmap, usd,
                              rules=(1, 1 + len(pr.THRESHOLDS)), text=text)
        ax.axvline(0.5, color=SURFACE, lw=2.5)
        ax.axvline(len(cols) - 0.5, color=SURFACE, lw=2.5)
        ax.set_title(TAIL_MODELS[fam] if fam == "Gaussian" else "$t$ copula, $\\nu$ = 4")
    cb = fig.colorbar(im, ax=axes, orientation="horizontal", location="bottom", shrink=0.5, aspect=40, pad=0.02,
                      label="sd from estimating the parameters, 90 days (\\$/MWh)")
    cb.set_ticks([(lo + hi) / 2 for lo, hi in zip(norm.boundaries[:-1], norm.boundaries[1:])],
                 labels=["below 0.01", "0.01–0.1", "0.1–1", "above 1"])
    cb.ax.tick_params(length=0)
    cb.outline.set_visible(False)
    for ext in formats:
        fig.savefig(ROOT / "pjm5_estimation" / f"fig2_sensitivity_matrix.{ext}", dpi=160)

    # 5. the spike tail (c = 35) against tail weight 1/nu (Gaussian at 0), each with its +-1 sd band from
    # estimating every parameter from N_MAIN days, to first order in log: value x exp(+-sd / value)
    tm = pe.tail_models()
    x = np.array([1 / nu for _, nu in tm])
    nu_ticks = ["$\\infty$" if nu == np.inf else f"{nu:g}" for _, nu in tm]
    tcolor = dict(zip(pr.THRESHOLDS, (C1, C2, C3)))

    def tail_series(q):
        """Value and estimation sd (all parameters) of quantity q at each tail model, light to heavy."""
        g = groups[(groups.quantity == q) & (groups.group == "all")].set_index("model").loc[[m for m, _ in tm]]
        return g.value.to_numpy(), g.sd.to_numpy()

    def nu_axis(ax, xlabel=True):
        ax.set_xticks(x, nu_ticks)
        ax.set_xlim(-0.01, 0.26)
        if xlabel:
            ax.set_xlabel("tail index $\\nu$ (spaced as $1/\\nu$)")

    c = max(pr.THRESHOLDS)
    fig, axes = new_fig(1, 2, figsize=(6.5, 2.6), sharex=True, layout="constrained")
    for ax, (q, ylabel) in zip(axes, ((f"P(>{c:g})", f"$P(\\lambda_B > {c:g})$"),
                                      (f"excess>{c:g}", f"$E(\\lambda_B - {c:g})^+$ (\\$/MWh)"))):
        y, sd = tail_series(q)
        rel = sd / np.where(y > 0, y, 1)
        plots.band_curves(ax, x, {q: (y, y * np.exp(-rel), y * np.exp(rel))}, colors={q: tcolor[c]}, logy=True)
        for xi in x[y <= 0]:  # zero (the Gaussian above $33.51): marked on the lower edge
            ax.plot(xi, 0, marker="v", ms=6, color=tcolor[c], transform=ax.get_xaxis_transform(), clip_on=False)
            ax.annotate("0", (xi, 0), xycoords=("data", "axes fraction"), xytext=(6, 4), textcoords="offset points",
                        color=INK2, va="bottom")
        ax.set_ylim(1e-15, 3)
        ax.set_yticks(10.0 ** np.arange(-15, 1, 3))
        ax.yaxis.set_major_formatter(mticker.LogFormatterMathtext())
        ax.yaxis.set_minor_locator(mticker.NullLocator())
        nu_axis(ax)
        ax.set_ylabel(ylabel)
    for ext in formats:
        fig.savefig(ROOT / "pjm5_estimation" / f"fig3_tail_index.{ext}", dpi=160)

    # 6. the body of the tail (c = 25, 30) against tail weight, linear: value +- 1 sd of estimation from N_MAIN days;
    # shaded, the Gaussian's value +- 1 sd, the range 90 days could not tell apart from it
    body = [c for c in pr.THRESHOLDS if c < max(pr.THRESHOLDS)]
    fig, axes = new_fig(2, len(body), figsize=(6.5, 4.4), sharex=True, layout="constrained")
    for col, c in enumerate(body):
        for row, (q, ylabel) in enumerate(((f"P(>{c:g})", f"$P(\\lambda_B > {c:g})$"),
                                           (f"excess>{c:g}", f"$E(\\lambda_B - {c:g})^+$ (\\$/MWh)"))):
            ax = axes[row, col]
            y, sd = tail_series(q)
            ax.axhspan(y[0] - sd[0], y[0] + sd[0], color=tcolor[c], alpha=0.1, lw=0)
            plots.band_curves(ax, x, {q: (y, y - sd, y + sd)}, colors={q: tcolor[c]})
            nu_axis(ax, xlabel=row == 1)
            ax.set_ylabel(ylabel)
    for ext in formats:
        fig.savefig(ROOT / "pjm5_estimation" / f"fig4_tail_body.{ext}", dpi=160)
    print(f"wrote figures to {OUT} and {ROOT / 'pjm5_estimation'}")
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true", help="also write PNG copies")
    main(("pdf", "png") if parser.parse_args().png else ("pdf",))
