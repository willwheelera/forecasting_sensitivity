"""Delta-method gap sigma_I / B at every 118-bus price, from results/case118_allbus/allbus.parquet
(experiments/case118_nested.py --buses all, B = 1000 theta draws).

Run:  uv run python figures/case118_allbus.py [--png]

Left: sigma_I / B (±1 se) of the P(lambda > c) events against the probability of the rarer side of the event,
min(Q0, 1 - Q0), log scale, for the three error models. Right: sigma_I / B of the 117 bus means E[lambda_i] per model.
Ratio 1 means the delta-method interval B equals the nested spread sigma_I; above 1 the interval is too small.
Figures are saved as PDF, then shown; --png also writes PNG copies.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from figures.style import C1, C2, C3, INK2, new_fig, paper_fonts

OUT = Path(__file__).resolve().parents[1] / "results" / "case118_allbus"
MODELS = [("gauss", "Gaussian", C1, "o"), ("t", "Student-t", C2, "s"), ("skewt", "skew-t", C3, "^")]


def main(formats):
    paper_fonts()
    d = pd.read_parquet(OUT / "allbus.parquet")
    a = d[d.group == "all"]
    fig, axes = new_fig(1, 2, figsize=(6.5, 3.0), sharey=True, gridspec_kw={"width_ratios": [1.3, 1]})
    ax = axes[0]
    ax.axhline(1.0, color=INK2, lw=0.8, ls="--")
    for k, (m, name, c, mk) in enumerate(MODELS):
        p = a[(a.model == m) & (a.kind == "P")]
        x = np.minimum(p.Q0, 1 - p.Q0) * (1 + 0.04 * (k - 1))  # small horizontal shift so the models do not overlap
        ax.errorbar(x, p.ratio, p.se_ratio, fmt=mk, color=c, ms=3.5, lw=0.8, capsize=1.5, label=f"{name} ({len(p)} events)")
    ax.set_xscale("log")
    ax.set_xlabel("probability of the rarer side of the event, min(Q$_0$, 1 − Q$_0$)")
    ax.set_ylabel("σ$_I$ / B")
    ax.set_title("P(λ$_i$ > c) events", fontsize=8, pad=30)
    ax.annotate("0.3% event, buses 26, 29, 39, 54", xy=(2.7e-3, 1.38), xytext=(1.2e-2, 1.45), fontsize=6, color=INK2,
                arrowprops=dict(arrowstyle="-", lw=0.5, color=INK2), va="center")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), fontsize=6, ncol=3, columnspacing=0.8, handletextpad=0.2)
    ax = axes[1]
    ax.axhline(1.0, color=INK2, lw=0.8, ls="--")
    rng = np.random.default_rng(0)
    for k, (m, name, c, mk) in enumerate(MODELS):
        e = a[(a.model == m) & (a.kind == "E")]
        ax.plot(k + rng.uniform(-0.25, 0.25, len(e)), e.ratio, mk, color=c, ms=2.5, alpha=0.6, mew=0)
        ax.hlines(e.ratio.median(), k - 0.35, k + 0.35, color="k", lw=1)
    t = a[(a.model == "t") & (a.q == "E[λ112]")].iloc[0]
    ax.annotate(f"E[λ112]\n{t.ratio:.2f} ± {t.se_ratio:.2f}", xy=(1, t.ratio), xytext=(1.45, t.ratio - 0.12), fontsize=6, color=INK2,
                arrowprops=dict(arrowstyle="-", lw=0.5, color=INK2), va="center")
    ax.set_xticks(range(3), [n for _, n, _, _ in MODELS])
    ax.set_title("bus means E[λ$_i$], 117 buses", fontsize=8, pad=30)
    ax.set_xlim(-0.6, 2.6)
    fig.tight_layout()
    for ext in formats:
        fig.savefig(OUT / f"fig_gap.{ext}", dpi=160)
    print(f"wrote figures to {OUT}")
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true", help="also write PNG copies")
    main(("pdf", "png") if parser.parse_args().png else ("pdf",))
