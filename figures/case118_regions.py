"""How probability is spread over the 118-bus price regions, plain Monte Carlo against importance sampling.

Run:  uv run python figures/case118_regions.py [--png]

Plain: results/case118_nested/allbus_{t,skewt}_B1000/nested_samples.parquet (variant 'all', 1000 draws x 1000 samples);
a region's probability is count / 1e6. Importance sampling: results/case118_is/samples.parquet, runs 'nested t' and
'nested skewt' (1e6 samples each); target probability is sum(exp(log_w)) / 1e6 per region, and the sampling frequency is
count / 1e6. Each series is ranked by its own probabilities. Left: probability against rank. Right: probability outside the top k
regions (1 - cumulative share), with dots where 90%, 99% and 99.9% are reached.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from figures import plots
from figures.style import C1, C2, INK2, new_fig, paper_fonts

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / "case118_is"
N = 1_000_000
LEVELS = (0.9, 0.99, 0.999)


def probs(model, is_run, samples):
    """Return {series: (n,) region probabilities} for plain, IS-weighted and IS-frequency, all with N samples."""
    p = pd.read_parquet(ROOT / "case118_nested" / f"allbus_{model}_B1000" / "nested_samples.parquet", columns=["variant", "region"])
    plain = p[p.variant == "all"].region.value_counts().to_numpy() / N
    s = samples[samples.run == is_run]
    freq = s.region.value_counts().to_numpy() / N
    weighted = np.exp(s.log_w).groupby(s.region).sum().to_numpy() / N
    return {"plain": plain, "IS weighted": weighted, "IS frequency": freq}


def main(formats):
    paper_fonts()
    samples = pd.read_parquet(OUT / "samples.parquet", columns=["run", "log_w", "region"])
    style = {"plain": (C1, "-"), "IS weighted": (C2, "-"), "IS frequency": (INK2, "--")}
    models = [("t", "nested t", "Student-t"), ("skewt", "nested skewt", "skew-t")]
    allprobs = {m: probs(m, r, samples) for m, r, _ in models}
    # loglog is the figure for the notes; semilogx (linear y) is for looking at the bulk and is not used in the notes
    for tag, logy in [("fig_regions", True), ("fig_regions_semilogx", False)]:
        fig, axes = new_fig(2, 2, figsize=(6.5, 5.2))
        for row, (model, is_run, name) in enumerate(models):
            pr = allprobs[model]
            series = [(f"{k} ({len(v):,} regions)", v, *style[k]) for k, v in pr.items()]
            plots.rank_curves(axes[row, 0], series, floor=1 / N if logy else None, logy=logy)
            plots.cumulative_share(axes[row, 1], series, LEVELS, logy=logy)
            axes[row, 0].set_ylabel(f"{name}\nregion probability")
            axes[row, 1].set_ylabel("probability outside the top k regions")
            if logy:
                axes[row, 0].annotate("1 in 1M", xy=(1, 1 / N), xytext=(1.3, 1.6 / N), fontsize=6, color=INK2)
                axes[row, 0].set_ylim(1e-11, 0.5)
                axes[row, 1].set_ylim(1e-6, 1)
            else:
                axes[row, 0].set_ylim(0, 0.2)
                axes[row, 1].set_ylim(0, 1)
            axes[row, 0].legend(fontsize=6, loc="upper right")
            if logy:
                print(name, {k: dict(n=len(v), singletons=int((np.round(v * N) == 1).sum()) if k != "IS weighted" else None,
                                     top=[int(np.searchsorted(np.cumsum(np.sort(v)[::-1]) / v.sum(), lv) + 1) for lv in LEVELS])
                             for k, v in pr.items()})
        axes[1, 0].set_xlabel("rank of region")
        axes[1, 1].set_xlabel("number of top regions k")
        fig.tight_layout()
        for ext in formats:
            fig.savefig(OUT / f"{tag}.{ext}", dpi=160)
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--png", action="store_true", help="also write PNG copies")
    main(("pdf", "png") if parser.parse_args().png else ("pdf",))
