"""Figures for the PJM 5-bus model problems, from results/pjm5_models/ (experiments/pjm5_models.py).

Run:  uv run python figures/pjm5_models.py [--png]

Figures are saved as PDF, then shown; --png also writes PNG copies for quick viewing or sharing.
With MPLBACKEND=Agg nothing is shown, for batch runs.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from experiments.pjm5_models import NU, SEED, STD_FRAC
from figures import plots
from figures.style import new_fig
from lmpsens.distributions import GaussianCopulaT, MvGaussian, MvStudentT

OUT = Path(__file__).resolve().parents[1] / "results" / "pjm5_models"


def main(formats):
    cm = pd.read_parquet(OUT / "candidate_maps.parquet")

    # 1. LMP at B over the (load B error, load D error) plane at each candidate operating point
    fig, axes = new_fig(1, 3, figsize=(10, 3.6), sharey=True, layout="constrained")
    for ax, (name, d) in zip(axes, cm.groupby("point", sort=False)):
        x, y = np.unique(d.xi_B), np.unique(d.xi_D)
        price = d.set_index(["xi_B", "xi_D"]).lmp_B.unstack().loc[x, y].to_numpy()
        sb, sd = STD_FRAC * d.f_B.iloc[0], STD_FRAC * d.f_D.iloc[0]
        im = plots.region_map(ax, x, y, price, vmin=10, vmax=35, ellipses=[(sb, sd), (2 * sb, 2 * sd)])
        f = d[["f_B", "f_C", "f_D"]].iloc[0]
        ax.set_title(f"B/C/D = {f.f_B:.0f}/{f.f_C:.0f}/{f.f_D:.0f} MW")
        ax.set_xlabel("load error at B (MW)")
    axes[0].set_ylabel("load error at D (MW)")
    fig.colorbar(im, ax=axes, label="LMP at B ($/MWh)", shrink=0.85)
    for ext in formats:
        fig.savefig(OUT / f"fig1_region_maps.{ext}", dpi=160)

    # 2. How the Gaussian copula builds Student-t errors (top), and the three rho = 0 models (bottom), as
    # density contours. Illustration only: errors in standard deviations, densities computed here.
    rng = np.random.default_rng(SEED)
    rho, n_prob, lim = 0.5, 1_000_000, 6.0
    R = np.array([[1.0, rho], [rho, 1.0]])
    g = np.linspace(-lim, lim, 481)
    G = np.stack(np.meshgrid(g, g, indexing="ij"), -1).reshape(-1, 2)
    ug = np.linspace(0.0025, 0.9975, 400)  # the copula density is infinite at the corners (0, 0) and (1, 1)
    zu = stats.norm.ppf(np.stack(np.meshgrid(ug, ug, indexing="ij"), -1).reshape(-1, 2))
    copula_dens = np.exp(stats.multivariate_normal.logpdf(zu, np.zeros(2), R) - stats.norm.logpdf(zu).sum(1))
    dens_levels = 10.0 ** np.arange(-6, 0)  # per sd^2
    fmt = "$10^{{{:.0f}}}$"
    exp_fmt = lambda v: fmt.format(np.log10(v))  # noqa: E731
    copula_t = GaussianCopulaT(np.zeros(2), R, NU)
    corr = lambda d: np.corrcoef(d.sample(n_prob, rng).T)[0, 1]  # noqa: E731
    fig, axes = new_fig(2, 3, figsize=(8.5, 6.0), layout="constrained")
    top = [(g, np.exp(MvGaussian(np.zeros(2), R).logpdf(G)), dens_levels, exp_fmt, f"corr {rho:.2f} (= $\\rho$)",
            "1. Gaussian $z \\sim N(0, R)$, $\\rho = 0.5$", "z", ""),
           (ug, copula_dens, [0.5, 1, 2, 4, 8], "{:g}".format, "1 = independent",
            "2. $u_i = \\Phi(z_i)$: the Gaussian copula\n(each axis uniform on (0, 1))", "u", ""),
           (g, np.exp(copula_t.logpdf(G)), dens_levels, exp_fmt, f"corr {corr(copula_t):.2f}",
            "3. $\\xi_i = F_i^{-1}(u_i)$: Student-$t$ marginals,\nsame copula", "\\xi", " (sd)")]
    for ax, (x, dens, levels, f, note, title, v, unit) in zip(axes[0], top):
        plots.density_contours(ax, x, x, dens.reshape(len(x), len(x)), levels, note=note, fmt=f)
        if v != "u":
            ax.set_xticks(np.arange(-6, 7, 3)), ax.set_yticks(np.arange(-6, 7, 3))
        ax.set_title(title, fontsize=10)
        ax.set_xlabel(f"${v}_1${unit}")
        ax.set_ylabel(f"${v}_2${unit}")
    models = [("Gaussian", MvGaussian(np.zeros(2), np.eye(2))),
              ("Student-$t$, Gaussian copula, $\\rho = 0$:\nindependent", GaussianCopulaT(np.zeros(2), np.eye(2), NU)),
              ("elliptical Student-$t$:\nuncorrelated, not independent", MvStudentT(np.zeros(2), np.eye(2), NU))]
    for ax, (title, d) in zip(axes[1], models):
        x = d.sample(n_prob, rng)
        both = np.mean((np.abs(x) > 3).all(1))
        plots.density_contours(ax, g, g, np.exp(d.logpdf(G)).reshape(len(g), len(g)), dens_levels, fmt=exp_fmt,
                               note=f"corr {np.corrcoef(x.T)[0, 1]:.2f}\nP(both |$\\xi$| > 3 sd) = {both:.1e}")
        ax.set_title(title, fontsize=10)
        ax.set_xticks(np.arange(-6, 7, 3)), ax.set_yticks(np.arange(-6, 7, 3))
        ax.set_xlabel("$\\xi_1$ (sd)")
        ax.set_ylabel("$\\xi_2$ (sd)")
    for ext in formats:
        fig.savefig(OUT / f"fig2_copula.{ext}", dpi=160)
    print(f"wrote figures to {OUT}")
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true", help="also write PNG copies")
    main(("pdf", "png") if parser.parse_args().png else ("pdf",))
