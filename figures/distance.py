"""Figure for the error correlation between zones against distance, from results/<DATASET>_distance/
(experiments/distance.py). Panels 3-4 (shapes, size attenuation) exist only where that script ran part 3 (NYISO).

Run:  uv run python figures/distance.py [--png]   (DATASET=ercot for ERCOT)

Figures are saved as PDF, then shown; --png also writes PNG copies. With MPLBACKEND=Agg nothing is shown.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from experiments.dataset import NAME
from experiments.distance import MODELS, SHAPES, atten
from figures import plots
from figures.style import C1, C2, C3, GRID, INK, INK2, new_fig, paper_fonts

OUT = Path(__file__).resolve().parents[1] / "results" / f"{NAME}_distance"
NOTED = {  # NYISO pairs worth labelling; other datasets get no labels
    "NYC|LONGIL": ("NYC–LI", (5, 1)), "GENESE|CENTRL": ("GENESE–CENTRL", (5, 2)),
    "MILLWD|DUNWOD": ("MILLWD–DUNWOD", (4, -9)), "NORTH|CAPITL": ("NORTH–CAPITL", (-10, -10))}


def fit_text(fits, kind):
    f = fits[(fits.kind == kind) & (fits.model == "M1")].set_index("param")
    return (f"c$_0$ = {f.value.c0:.2f} ± {f.se_jk.c0:.2f}, $d_0$ = {f.value.L:.0f} ± {f.se_jk.L:.0f} km, "
            f"R² = {f.r2.iloc[0]:.2f}")


def legend(ax, fits, kinds, title):
    h, lab = ax.get_legend_handles_labels()
    ax.legend(h, [f"{l}\n  {fit_text(fits, k)}" for l, k in zip(lab, kinds)], loc="upper right", title=title,
              title_fontsize=6, fontsize=6, alignment="left")


def main(formats):
    pairs = pd.read_parquet(OUT / "pairs.parquet")
    fits = pd.read_parquet(OUT / "fits.parquet")
    full = (OUT / "shapes.parquet").exists()
    grid = np.linspace(0, 1.05 * pairs.km.max(), 200)

    def curve(kind):
        p = fits[(fits.kind == kind) & (fits.model == "M1")].value.to_numpy()
        return [(grid, MODELS["M1"][0](grid, *p), "-")]

    paper_fonts()
    fig, axes = new_fig(2, 2, figsize=(6.5, 6.2)) if full else new_fig(1, 2, figsize=(6.5, 3.2))
    axes = axes.ravel()
    ax = axes[0]
    for kind, color, label, filled in [("hourly", C1, "hourly errors, whole record", True),
                                       ("within_month", C2, "within month-year (ρ)", False)]:
        x = pairs[pairs.kind == kind]
        notes = [(r.km, r.corr, *NOTED[r.pair]) for r in x.itertuples() if r.pair in NOTED] if kind == "hourly" else ()
        plots.scatter_fit(ax, x.km.to_numpy(), x["corr"].to_numpy(), x.se.to_numpy(), curve(kind), color=color,
                          label=label, filled=filled, notes=notes)
    ax.set_title("error correlation between zones")
    legend(ax, fits, ["hourly", "within_month"], "lines: c$_0$·exp(−d/$d_0$), ± jackknife se")
    ax.set_ylim(-0.1, 1.0)

    ax = axes[1]
    for kind, color, label, filled in [("dep_b", C1, "b = bias / sd", True), ("dep_log_s", C2, "sd / load (spread)", False)]:
        x = pairs[pairs.kind == kind]
        plots.scatter_fit(ax, x.km.to_numpy(), x["corr"].to_numpy(), x.se.to_numpy(), curve(kind), color=color,
                          label=label, filled=filled)
    ax.axhline(0, color=INK2, lw=0.8, zorder=1)
    ax.set_title("correlation of year-to-year departures")
    legend(ax, fits, ["dep_b", "dep_log_s"], "lines: c$_0$·exp(−d/$d_0$), 1/se² weights, ± jackknife se")
    ax.set_ylim(-1.1, 2.2)
    for ax in axes[:3 if full else 2]:
        ax.set_xlabel("distance between zone load centres (km)")
        ax.set_ylabel("correlation (bars ± 1 se)" if not (full and ax is axes[2]) else "correlation")

    if not full:
        fig.tight_layout()
        for ext in formats:
            fig.savefig(OUT / f"fig1_corr_distance.{ext}", dpi=160)
        print(f"wrote figures to {OUT}")
        plt.show()
        return

    # 3. shapes near d = 0: distance-only fits of the four shapes; no pair is closer than 26 km
    shp = pd.read_parquet(OUT / "shapes.parquet")
    ax = axes[2]
    x = pairs[pairs.kind == "hourly"]
    ax.axvspan(0, x.km.min(), color=GRID, alpha=0.8, lw=0, zorder=1)
    ax.text(x.km.min() / 2, 0.02, "no\npairs", ha="center", fontsize=6, color=INK2)
    plots.scatter_fit(ax, x.km.to_numpy(), x["corr"].to_numpy(), color=INK2, filled=False, ms=3)
    g0 = np.linspace(0, 1.05 * pairs.km.max(), 300)
    names = {"exponential": "exponential", "gaussian": "Gaussian", "matern32": "Matérn 3/2", "matern52": "Matérn 5/2"}
    for (sh, label), color, ls in zip(names.items(), [C1, C2, C3, INK], ["-", "-", "-", "--"]):
        r = shp[(shp["shape"] == sh) & (shp.variant == "dist")].iloc[0]
        ax.plot(g0, r.c0 * SHAPES[sh](g0 / r.L), color=color, lw=1.4, ls=ls, zorder=4,
                label=f"{label}: c(0) = {r.c0:.2f}, CV rms {r.cv_rms:.3f}")
    ax.set_title("hourly correlation: shapes, distance only")
    ax.legend(loc="upper right", fontsize=6.5)
    ax.set_ylim(-0.1, 1.0)

    # 4. size attenuation a(L) with kappa ± 1 jackknife se; NYISO zones on the curve
    zl = pd.read_parquet(OUT / "zone_load.parquet")
    r = shp[(shp["shape"] == "exponential") & (shp.variant == "size1")].iloc[0]
    lg = np.geomspace(1.5, 8000, 300)
    ax = axes[3]
    marks = [(l, atten(l, r.kappa), z if z in ("MILLWD", "NORTH", "NYC") else "") for z, l in zip(zl.zone, zl.load_mw)]
    plots.curve_with_marks(ax, lg, atten(lg, r.kappa), atten(lg, r.kappa + r.kappa_se),
                           atten(lg, r.kappa - r.kappa_se), marks=marks, color=C1)
    ax.set_xlabel("mean load (MW)")
    ax.set_ylabel("a = sd share of the smooth part")
    ax.set_ylim(0, 1.05)
    ax.set_title("size attenuation, exponential c(d), c(0) = 1")
    ax.text(0.03, 0.97, f"a² = 1 / (1 + κ / load), κ = {r.kappa:.0f} ± {r.kappa_se:.0f} MW\n"
            "dots: zones (fit)\nρ_ij = c(d_ij) a_i a_j",
            transform=ax.transAxes, va="top", fontsize=6.5, color=INK2)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig1_corr_distance.{ext}", dpi=160)
    print(f"wrote figures to {OUT}")
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true", help="also write PNG copies")
    main(("pdf", "png") if parser.parse_args().png else ("pdf",))
