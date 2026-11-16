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
C_GRID = np.linspace(15.0, 130.0, 4601)  # thresholds ($/MWh), from the body of the price levels to just above the top one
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

    # 1. the expected excess E(LMP_B - c)+ ($/MWh) against the threshold c, linear, in two rows because the scales
    # differ ~10x: below and above the middle threshold; columns: tail index at rho = 0, then each copula
    # family over rho
    fig, axes = new_fig(2, 3, figsize=(6.5, 4.4), sharex="row", sharey="row", layout="constrained")
    panels = [({TAIL_MODELS[f]: (f, 0.0) for f in TAIL_MODELS}, {TAIL_MODELS[f]: TAIL_COLOR[f] for f in TAIL_MODELS},
               "$t$ copula, $\\rho$ = 0")]
    for fam in ("Gaussian", "t4"):
        keys = {f"$\\rho$ = {r:g}": (fam, r) for r in (0.0, 0.5, 0.9)}
        panels.append((keys, dict(zip(keys, SHADES[fam])), f"{FAMILY[fam]}, over $\\rho$"))
    edge = sorted(pr.THRESHOLDS)[len(pr.THRESHOLDS) // 2]
    for col, (keys, colors, title) in enumerate(panels):
        series = {name: (C_GRID, tail(lm[k][0], lm[k][2], C_GRID, "excess")[:, 0]) for name, k in keys.items()}
        for row, (lo, hi) in enumerate(((C_GRID[0], edge), (edge, C_GRID[-1]))):
            ax = axes[row, col]
            plots.curves(ax, {n: (C_GRID[(C_GRID >= lo) & (C_GRID <= hi)], y[(C_GRID >= lo) & (C_GRID <= hi)])
                              for n, (_, y) in series.items()}, colors=colors, logx=False)
            ax.set_xlim(lo, hi)
            sel = (C_GRID >= lo) & (C_GRID <= hi)
            ax.set_ylim(0, 1.05 * max(y[sel].max() for _, y in series.values()))
        axes[0, col].set_title(title)
        axes[1, col].set_xlabel("threshold c (\\$/MWh)")
        axes[0, col].legend(loc="upper right")
    axes[0, 0].set_ylabel("$E(\\lambda_B - c)^+$ (\\$/MWh)")
    axes[1, 0].set_ylabel("$E(\\lambda_B - c)^+$ (\\$/MWh)")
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
    for ax in axes[:, 0]:
        ax.set_ylim(3e-3, 30)
    handles, labels = axes[0, 1].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=6)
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
    # one small panel per statistic, since they differ in scale by orders of magnitude; within a panel the
    # Gaussian and t4 bars are compared, one row per parameter group
    fams = {"Gaussian": ("Gaussian", C1), "t4": ("$t_4$ copula, $\\nu$ = 4", C2)}
    glabels = {"bias": "bias $\\mu$", "log_s": "spread $s$", "rho": "corr. $\\rho$", "nu": "tail $\\nu$", "all": "joint"}
    fig, axes = new_fig(2, 3, figsize=(6.5, 4.6), sharey=True, layout="constrained")
    for ax, (q, qname) in zip(axes.ravel(), [r for r in rows if r[0] != "CVaR0.9"]):
        series = {}
        for fam, (name, _) in fams.items():
            sd = groups[(groups.model == f"{fam}, rho 0") & (groups.quantity == q)].set_index("group").sd
            series[name] = sd.reindex(list(glabels)).fillna(0.0).to_numpy()  # Gaussian has no nu
        plots.grouped_hbars(ax, list(glabels.values()), series, colors={n: c for n, c in fams.values()}, rules=(4,))
        ax.set_title(qname)
        ax.set_xlim(left=0)
        ax.set_xlabel("sd (\\$/MWh)")
    axes.ravel()[-1].axis("off")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    axes[1, 2].legend(handles, labels, loc="center", title="error model")
    for ext in formats:
        fig.savefig(ROOT / "pjm5_estimation" / f"fig2_sensitivity_matrix.{ext}", dpi=160)

    # 5. the top-threshold tail against tail weight 1/nu (Gaussian at 0), each with its +-1 sd band from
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
        for xi in x[y <= 0]:  # exactly zero: marked on the lower edge
            ax.plot(xi, 0, marker="v", ms=6, color=tcolor[c], transform=ax.get_xaxis_transform(), clip_on=False)
            ax.annotate("0", (xi, 0), xycoords=("data", "axes fraction"), xytext=(6, 4), textcoords="offset points",
                        color=INK2, va="bottom")
        lowest = (y * np.exp(-rel))[y > 0].min()
        e0 = int(np.floor(np.log10(lowest)))
        ax.set_ylim(10.0 ** e0, 3)
        ax.set_yticks(10.0 ** np.arange(e0, 1, max(1, -e0 // 4)))
        ax.yaxis.set_major_formatter(mticker.LogFormatterMathtext())
        ax.yaxis.set_minor_locator(mticker.NullLocator())
        nu_axis(ax)
        ax.set_ylabel(ylabel)
    for ext in formats:
        fig.savefig(ROOT / "pjm5_estimation" / f"fig3_tail_index.{ext}", dpi=160)

    # 6. the body of the tail (the thresholds below the top one) against tail weight, linear: value +- 1 sd of estimation from N_MAIN days;
    # shaded, the Gaussian's value +- 1 sd, the range 90 days could not tell apart from it
    body = [c for c in pr.THRESHOLDS if c < max(pr.THRESHOLDS)]
    fig, axes = new_fig(len(body), 2, figsize=(6.5, 4.4), sharex=True, layout="constrained")
    for row, c in enumerate(body):
        for col, (q, ylabel) in enumerate(((f"P(>{c:g})", f"$P(\\lambda_B > {c:g})$"),
                                           (f"excess>{c:g}", f"$E(\\lambda_B - {c:g})^+$ (\\$/MWh)"))):
            ax = axes[row, col]
            y, sd = tail_series(q)
            ax.axhspan(y[0] - sd[0], y[0] + sd[0], color=tcolor[c], alpha=0.1, lw=0)
            plots.band_curves(ax, x, {q: (y, y - sd, y + sd)}, colors={q: tcolor[c]})
            nu_axis(ax, xlabel=row == len(body) - 1)
            ax.set_ylabel(ylabel)
    for ext in formats:
        fig.savefig(ROOT / "pjm5_estimation" / f"fig4_tail_body.{ext}", dpi=160)
    # 7. the price levels and the quantile: the staircase P(LMP_B > c) and the piecewise-linear E(LMP_B - c)+ against c,
    # both models overlaid, with VaR and CVaR at alpha = 0.99 (3-D, rho = 0); VaR is a level, CVaR can fall between
    alpha, cx = max(pr.ALPHAS), np.linspace(0.5 * C_GRID[-1], C_GRID[-1], 3001)  # the tail, where VaR and CVaR sit
    models = {"Gaussian": ("Gaussian", C1), "t4": ("$t_4$ copula", C2)}
    fig, axes = new_fig(1, 2, figsize=(6.5, 3.0), sharex=True, layout="constrained")
    # (VaR line height, CVaR line height) as axes fractions, and which side the labels go
    heights = {"Gaussian": (0.80, 0.64), "t4": (0.52, 0.34)}
    shown = set()
    for fam, (name, color) in models.items():
        levels, _, X = lm[fam, 0.0]
        p = X[:, 0]
        var = levels[min(np.searchsorted(np.cumsum(p), alpha), len(levels) - 1)]
        cvar = var + np.maximum(levels - var, 0.0) @ p / (1 - alpha)
        same = cvar - var <= 0.01
        shown |= set(np.round(levels[(p > 1e-9) & (levels >= cx[0]) & (levels <= cx[-1])], 3))
        for ax, kind in zip(axes, ("P", "excess")):
            y = tail(levels, X, cx, kind)[:, 0]
            (ax.step(cx, y, where="post", color=color, lw=2) if kind == "P" else ax.plot(cx, y, color=color, lw=2))
            for x, h, ls, text, side in ((var, heights[fam][0], "--", "VaR" + (" = CVaR" if same else ""), -1 if fam == "Gaussian" else 1),
                                         (None if same else cvar, heights[fam][1], ":", "CVaR", 1)):
                if x is None:
                    continue
                ax.axvline(x, ymin=0, ymax=h, color=color, lw=1.2, ls=ls)
                ax.annotate(f"{text} {x:.2f}", (x, h), xycoords=("data", "axes fraction"), xytext=(4 * side, 2),
                            textcoords="offset points", ha="left" if side > 0 else "right", va="bottom", color=color)
    for v in sorted(shown):  # price levels (either model): ticks along the bottom edge
        for ax in axes:
            ax.plot(v, 0, marker="|", ms=9, mew=1.5, color=INK, transform=ax.get_xaxis_transform(), clip_on=False)
    axes[0].axhline(1 - alpha, color=INK2, lw=0.8, ls=":")
    axes[0].annotate(f"1 $-$ $\\alpha$ = {1 - alpha:g}", (cx[-1], 1 - alpha), xytext=(-2, 3),
                     textcoords="offset points", ha="right", color=INK2)
    for ax, ylabel, kind in zip(axes, ("$P(\\lambda_B > c)$", "$E(\\lambda_B - c)^+$ (\\$/MWh)"), ("P", "excess")):
        ys = {f: tail(lm[f, 0.0][0], lm[f, 0.0][2], cx, kind)[:, 0] for f in models}
        ax.set_ylim(0, 1.15 * max(v.max() for v in ys.values()))
        ax.set_xlabel("threshold c (\\$/MWh)")
        ax.set_ylabel(ylabel)
        ax.set_xlim(cx[0], cx[-1])
        xl = cx[0] + (0.45 if kind == "P" else 0.74) * (cx[-1] - cx[0])  # direct labels, on the curves at one abscissa
        i = np.searchsorted(cx, xl)
        for f, (name, color) in models.items():
            ax.annotate(name, (xl, ys[f][i]), xytext=(0, 4), textcoords="offset points",
                        color=color, ha="center", va="bottom")
    for ext in formats:
        fig.savefig(OUT / f"fig3_levels_quantile.{ext}", dpi=160)

    # 8. the fitted spread against the fitted nu over the synthetic 90-day data sets (t4 copula; fitted at rho = 0.5,
    # the accuracy check's model): the formula's 1-sd ellipse (inverse Fisher information / n) against the scatter
    label = next(l for _, l in pe.FIT if l.startswith("t4"))
    _, th0, names = pe.builder(DIM, label)
    j = [names.index("log_s"), names.index("nu")]
    T = np.array(fits[(fits.model == label) & (fits.n == N_MAIN)].theta.tolist())[:, j]
    C = inverse_fisher(DIM, label, names)[np.ix_(j, j)] / N_MAIN
    fig, ax = new_fig(1, 1, figsize=(4.2, 3.6), layout="constrained")
    # plotted against s = exp(log s); the ellipses are mapped linearly (ds = s dlog s) at their centre
    s_of = lambda th: np.array([np.exp(th[0]), th[1]])  # noqa: E731
    ax.scatter(np.exp(T[:, 0]), T[:, 1], s=14, color=C3, alpha=0.7, lw=0)
    for cov, centre, color, ls, text in ((C, th0[j], INK, "-", "formula"), (np.cov(T.T), T.mean(0), INK2, "--", "sample")):
        D = np.diag([np.exp(centre[0]), 1.0])
        cov, centre = D @ cov @ D, s_of(centre)
        w, V = np.linalg.eigh(cov)
        ax.add_patch(plots.Ellipse(tuple(centre), 2 * np.sqrt(w[1]), 2 * np.sqrt(w[0]),
                                   angle=np.degrees(np.arctan2(V[1, 1], V[0, 1])), fill=False, ec=color, lw=1.3,
                                   ls=ls, label=f"1-sd ellipse, {text}"))
    ax.plot(*s_of(th0[j]), marker="+", ms=10, mew=2, color=INK, ls="none", label="true value")
    ax.set_xlabel("fitted spread $s$")
    ax.set_ylabel("fitted $\\nu$")
    ax.legend(loc="upper right")
    print(f"fit scatter: corr formula {C[0, 1] / np.sqrt(C[0, 0] * C[1, 1]):.2f}, sample {np.corrcoef(T.T)[0, 1]:.2f}")
    for ext in formats:
        fig.savefig(ROOT / "pjm5_estimation" / f"fig5_fit_scatter.{ext}", dpi=160)
    print(f"wrote figures to {OUT} and {ROOT / 'pjm5_estimation'}")
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true", help="also write PNG copies")
    main(("pdf", "png") if parser.parse_args().png else ("pdf",))
