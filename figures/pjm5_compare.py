"""Boundary flux against cached likelihood-ratio sampling: relative error against wall time and against OPF solves,
from results/pjm5_compare/ (experiments/pjm5_compare.py).

Run:  uv run python figures/pjm5_compare.py [--png] [--quantity dE/dmu_B]

Figures are saved as PDF, then shown; --png also writes PNG copies for quick viewing or sharing.
With MPLBACKEND=Agg nothing is shown, for batch runs.
"""

import argparse

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from experiments import pjm5_models as pm
from figures import plots
from figures.style import C1, C2, C3, new_fig, paper_fonts, slide_fonts

OUT = pm.results_dir("pjm5_compare")
FLOOR = 1e-15  # flux errors at rounding level are drawn here on the log axis
TARGET = 1e-4  # LR extrapolated (se ~ n^-1/2, time ~ n) down to this relative se
NAMES = {"dE/dmu_B": "dE[$\\lambda_B$]/d$\\mu_B$", "dE/dlog_s": "dE[$\\lambda_B$]/d$s$",
         "dP100/dmu_B": "dP($\\lambda_B$ > 100)/d$\\mu_B$", "E": "E[$\\lambda_B$]", "P100": "P($\\lambda_B$ > 100)"}
FLUX, NEAR, LR, LRX = "flux (search order)", "flux (nearest regions first)", "sampling (LR se)", "sampling, extrapolated"
COLORS = {FLUX: C1, NEAR: C3, LR: C2, LRX: C2}


def series(fl, lr, dim, q):
    """{label: (time (m,), solves (m,), error (m,))} for one dimension and quantity."""
    f = fl[(fl.dim == dim) & (fl.quantity == q)]
    fd, fn = f[f.order == "discovery"].sort_values("K"), f[f.order == "distance"].sort_values("K")
    ref = fd.value.iloc[-1] if dim == 3 else None  # 3-D: flux against its all-region value (as the summary)
    err = lambda g: np.maximum(np.abs(g.value - ref) / abs(ref) if ref is not None else g.error, FLOOR)  # noqa: E731
    l = lr[(lr.dim == dim) & (lr.quantity == q)].sort_values("n")
    rel = (l.se / l.value.abs()).to_numpy()
    t, s = l.seconds.to_numpy(), l.solves.to_numpy()
    k = (rel[-1] / TARGET) ** 2  # n factor to reach TARGET
    return {FLUX: (fd.seconds.to_numpy(), fd.solves.to_numpy(), err(fd).to_numpy()),
            NEAR: (None, fn.K.to_numpy(), err(fn).to_numpy()),
            LR: (t, s, rel),
            LRX: (np.r_[t[-1], t[-1] * k], np.r_[s[-1], s[-1]], np.r_[rel[-1], TARGET])}


def draw(ax_t, ax_s, ser):
    """Error against seconds (ax_t) and against OPF solves (ax_s)."""
    for ax, col in ((ax_t, 0), (ax_s, 1)):
        for lab in (FLUX, NEAR):
            if ser[lab][col] is not None:
                plots.curves(ax, {lab: (ser[lab][col], ser[lab][2])}, colors=COLORS, logy=True, step=True)
        plots.curves(ax, {LR: (ser[LR][col], ser[LR][2])}, colors=COLORS, logy=True)
        plots.curves(ax, {LRX: (ser[LRX][col], ser[LRX][2])}, colors=COLORS, logy=True, dashed=(LRX,))
        ax.set_ylim(FLOOR / 3, 3)
        ax.set_yticks([1e-15, 1e-12, 1e-9, 1e-6, 1e-3, 1], ["1e-15", "1e-12", "1e-9", "1e-6", "0.001", "1"])
        for y, txt in ((1e-2, "1%"), (1e-4, "0.01%")):
            ax.axhline(y, color="#52514e", lw=0.6, ls=":", zorder=1)
            ax.annotate(txt, (1, y), xycoords=("axes fraction", "data"), xytext=(-2, 1), textcoords="offset points",
                        ha="right", va="bottom", fontsize=7, color="#52514e")
    ax_t.set_xlabel("wall time, serial (s)")
    ax_s.set_xlabel("OPF solves")
    ax_s.set_xlim(0.8, 400)


def main(formats, q):
    fl, lr = pd.read_parquet(OUT / "flux.parquet"), pd.read_parquet(OUT / "lr.parquet")
    dims = sorted(fl.dim.unique())

    # 1. paper: rows = dimensions, columns = time, solves
    paper_fonts()
    fig, axes = new_fig(len(dims), 2, figsize=(6.5, 2.2 * len(dims)), squeeze=False)
    for i, dim in enumerate(dims):
        draw(axes[i, 0], axes[i, 1], series(fl, lr, dim, q))
        axes[i, 0].set_ylabel(f"{dim}-D: relative error")
        axes[i, 1].tick_params(axis="y", labelleft=False)
    for ax in axes[:-1].ravel():
        ax.set_xlabel("")
    handles, labels = axes[0, 1].get_legend_handles_labels()
    fig.suptitle(f"{NAMES[q]}: flux truncated to the first K regions against cached sampling", fontsize=8, y=0.995,
                 x=0.02, ha="left")
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.955), ncol=4, fontsize=7,
               handlelength=1.8)
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    for ext in formats:
        fig.savefig(OUT / f"fig1_compare.{ext}", dpi=200)

    # 2. slide, 5.6 x 2.3 in: 2-D only
    slide_fonts()
    fig, axes = new_fig(1, 2, figsize=(5.6, 2.3), sharey=True)
    draw(axes[0], axes[1], series(fl, lr, 2, q))
    axes[0].set_ylabel("relative error")
    for ax in axes:
        ax.tick_params(labelsize=9)
    axes[1].legend(*axes[1].get_legend_handles_labels(), loc="lower left", fontsize=8, handlelength=1.4,
                   borderaxespad=0.1)
    axes[1].tick_params(axis="y", labelleft=False)
    fig.tight_layout(pad=0.3, w_pad=0.6)
    for ext in formats:
        fig.savefig(OUT / f"fig1_compare_slide.{ext}", dpi=200)
    plt.show()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--png", action="store_true", help="also write PNG copies")
    ap.add_argument("--quantity", default="dE/dmu_B", choices=list(NAMES))
    a = ap.parse_args()
    main(["pdf", "png"] if a.png else ["pdf"], a.quantity)
