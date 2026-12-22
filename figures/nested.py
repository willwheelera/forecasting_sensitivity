"""Samples n against uncertainty of one statistic of a nested run (outline Fig. 3 style). Reads
results/<case>_nested/<run>/error_table.parquet (experiments.nested.error_table) and writes floor_<stat>.pdf there.

MPLBACKEND=Agg uv run python figures/nested.py --case ny --run strata_A_ml --bus 1486 --png
(TX: --case texas2k --bus 7293)
"""
import argparse
import re
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from figures import plots
from figures.style import new_fig, paper_fonts, C1, C2, INK
from experiments import grid_cases

paper_fonts()
plt.rcParams.update({"pdf.fonttype": 42})

STAT_LABELS = ["E[λ]\n($/MWh)", "P(λ>c)", "E[(λ−c)+]\n($/MWh)", "T(λ>c)\n($/MWh)"]
LEGEND = ["estimate at θ0 ± standard error", "estimate at θ0 ± standard deviation\nwith parameter uncertainty", "parameter-averaged mean\n± standard error"]


def floor_column(axes, tab, bus, ylabels=True):
    """Draw the four statistics of one bus (rows of axes (4,)) against the sample count n; returns the statistic names."""
    b = re.escape(bus)
    pats = [rf"E\[λ{b}\]", rf"P\(λ{b}>", rf"E\[\(λ{b}−", rf"T\(λ{b}>"]
    names = [next(q for q in tab.index if re.match(p_, q)) for p_ in pats]
    n = np.logspace(1, 4, 200)
    for ax, q, lab in zip(axes, names, STAT_LABELS):
        r = tab.loc[q]
        se0 = r.Q0_se * np.sqrt(r.n0 / n)                      # plain se at theta0, scaled from the n0 samples behind Q0_se
        s2 = r.get("sigma2_plain", np.nan)                    # E_theta[sigma^2(theta)] from the per-draw second moments (subset rerun), else NaN: the mean ± se band is not drawn (the ratio estimate of E_theta sigma^2 is not positive: T of TX bus 7293)
        s2 = s2 if np.isfinite(s2) and s2 > 0 else np.nan
        se_nest = np.sqrt((s2 + r.nested_sd**2) / n)          # one sample per parameter draw: sqrt((E_theta sigma^2 + s_theta^2) / n)
        total = np.sqrt(r.nested_sd**2 + r.Q0_se**2 * r.n0 / n)
        bound = float(re.search(r">([\d.]+)\)", q).group(1)) if q[0] == "T" else 0.0 if q[0] == "P" or "−" in q else None
        plots.samples_floor(ax, n, r.Q0, se0, r.nested_mean, se_nest, total, LEGEND, lower=bound, upper=1.0 if q[0] == "P" else None)
        top = np.fmax.reduce([r.Q0 + total, r.Q0 + se0, np.minimum(r.nested_mean + se_nest, 1.0 if q[0] == 'P' else np.inf)])
        bot = np.fmin.reduce([r.Q0 - total, r.Q0 - se0, np.maximum(r.nested_mean - se_nest, -np.inf if bound is None else bound)])
        lo, hi = (bot.min() if bound is None else max(bot.min(), bound)), top.max()
        pad = 0.05 * (hi - lo)
        ax.set(xlim=(10, 1e4), ylim=(lo - pad if bound is None else bound, hi + pad), ylabel=lab if ylabels else "")
    return names


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="ny")
    ap.add_argument("--run", default="strata_A_ml")
    ap.add_argument("--bus", default="1486")
    ap.add_argument("--png", action="store_true")
    args = ap.parse_args()

    d = grid_cases.ROOT / "results" / f"{args.case}_nested" / args.run
    tab = pd.read_parquet(d / "error_table.parquet").set_index("q")
    fig, axes = new_fig(4, 1, figsize=(3.3, 5.8), sharex=True, layout="constrained")
    names = floor_column(axes, tab, args.bus)
    axes[-1].set_xlabel("samples n (OPF solves)")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=1)
    name = f"floor_bus{args.bus}"
    fig.savefig(d / f"{name}.pdf")
    if args.png:
        fig.savefig(d / f"{name}.png", dpi=150)
    print(names)
    plt.show()
