"""Figure for the Jones-Faddy score-to-value map T(z; nu, g), from results/jf_shape/ (experiments/jf_shape.py).

Run:  uv run python figures/jf_shape.py [--png]

Saved as PDF, then shown; --png also writes a PNG copy. With MPLBACKEND=Agg nothing is shown.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from experiments.jf_shape import base_shape
from figures import plots
from figures.style import C1, C2, C3, INK, INK2, SEQ_BLUE, new_fig, paper_fonts

OUT = Path(__file__).resolve().parents[1] / "results" / "jf_shape"


def main(formats):
    paper_fonts()
    nu0, g0 = base_shape()
    cv, tl = pd.read_parquet(OUT / "curves.parquet"), pd.read_parquet(OUT / "tails.parquet")
    fig, ax = new_fig(2, 2, figsize=(6.5, 6.2))

    # 1-2: raw T against z; the Gaussian limit is T = z
    for a, sweep, fmt, ttl, base in ((ax[0, 0], "inv_nu", "1/ν={:g}", f"tail heaviness 1/ν, g = {g0:.4f}", None),
                                     (ax[0, 1], "g", "g={:g}", f"skew g, ν = {nu0:.2f}", None)):
        d = cv[cv.sweep == sweep]
        vals = sorted(d.value.unique())
        z = d[d.value == vals[0]].z.to_numpy()
        ys = np.array([d[d.value == v].sort_values("z")["T"].to_numpy() for v in vals])
        base_i = int(np.argmin([abs(v - (1 / nu0 if sweep == "inv_nu" else 0.0)) for v in vals]))
        labels = [fmt.format(v) for v in vals]
        if sweep == "inv_nu":
            labels[base_i] = f"1/ν={vals[base_i]:g} (base)"
        else:
            labels[base_i] = "g=0"
        plots.curve_family(a, z, ys, labels, base=base_i, ref=z, ref_label="Gaussian (T = z)", linthresh=1.0, legend=True)
        a.set_xlim(-8, 8)
        a.set_xlabel("score z")
        a.set_ylabel("T(z) (raw)")
        a.set_title(ttl)
        a.set_ylim(-1200, 1200) if sweep == "inv_nu" else a.set_ylim(-400, 400)
        a.set_yticks([-1000, -100, -10, -1, 0, 1, 10, 100, 1000])
        a.set_yticklabels([f"{v:g}" for v in a.get_yticks()])
        a.margins(x=0.02)
    # 3-4: asinh T against the tail parameter of the side the score points to
    zs = sorted(tl.z.abs().unique())
    ramp = [SEQ_BLUE[1], SEQ_BLUE[3], SEQ_BLUE[4], SEQ_BLUE[6]]
    for a, side, sign, name in ((ax[1, 0], "R", 1, "1/ν_R (z > 0)"), (ax[1, 1], "L", -1, "1/ν_L (z < 0)")):
        for zz, c in zip(zs, ramp):
            d = tl[(tl.side == side) & (tl.z == sign * zz)].sort_values("tail")
            a.plot(d["tail"], d.asinh_T * sign, color=c, lw=1.6, marker="o", ms=2.5, markevery=5)
            a.annotate(f"z={sign * zz:g}", (d["tail"].iloc[-1], d.asinh_T.iloc[-1] * sign), xytext=(4, 0),
                       textcoords="offset points", va="center", fontsize=7, color=c)
        u = 1 / nu0 + sign * g0 / 2
        a.axvline(u, color=INK2, lw=0.8, ls=":")
        a.annotate("base", (u, 0.02), xycoords=("data", "axes fraction"), xytext=(2, 0), textcoords="offset points",
                   fontsize=7, color=INK2)
        a.set_xlim(0, 0.56)
        a.set_xlabel(name + ", other side at base")
    ax[1, 0].set_title("asinh T against the tail parameter, right side")
    ax[1, 1].set_title("asinh |T| against the tail parameter, left side")
    ax[1, 1].set_ylabel("asinh |T(z)|")
    ax[1, 0].set_ylabel("asinh T(z)")
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig1_jf_quantile.{ext}", dpi=150)
    plt.show()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--png", action="store_true")
    main(["pdf", "png"] if ap.parse_args().png else ["pdf"])
