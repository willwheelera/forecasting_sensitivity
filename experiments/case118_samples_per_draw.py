"""Samples per draw R for the nested estimate of sigma_I^2, at a fixed total budget N = B R (no OPF solves).

Subsamples the saved Gaussian all-bus nested run (results/case118_nested/allbus_gauss_B1000, variant 'all', 1000 theta
draws x 1000 samples): for each budget N and R, the first B = N / R draws and their first R samples. Statistics: E[lambda_49]
and P(lambda_49 > 35) ($/MWh). Plain nested estimate sigma_I^2 = var(draw means) - mean(within-draw var) / R; its se by
bootstrap over draws (1000 resamples, seed SEED), against the normal-approximation formula
sqrt(2 / B) (sigma_I^2 + sigma_Q^2 / R), which is smallest at R* = sigma_Q^2 / sigma_I^2 = n*.

Run:  uv run python experiments/case118_samples_per_draw.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "results" / "case118_nested" / "allbus_gauss_B1000"
OUT = ROOT / "results" / "case118_samples_per_draw"
SEED = 20261702
BUDGETS = (10_000, 25_000, 100_000)
RS = (5, 10, 20, 25, 50, 100, 250, 1000)
N_BOOT = 1000


def nested_var(Q):
    """Plain nested sigma_I^2 from Q (B, R): sample variance of the draw means minus mean within-draw variance / R."""
    return Q.mean(1).var(ddof=1) - Q.var(1, ddof=1).mean() / Q.shape[1]


def main():
    d = pd.read_parquet(SRC / "nested_samples.parquet")
    d = d[d.variant == "all"].sort_values(["draw", "sample"])
    lam = pd.read_parquet(SRC / "regions.parquet").set_index("region")["lmp_49"].reindex(d.region.values).values
    lam = lam.reshape(d.draw.nunique(), -1)  # (1000, 1000) $/MWh
    stats = {"E[lambda_49]": lam, "P(lambda_49 > 35)": (lam > 35).astype(float)}
    rng = np.random.default_rng(SEED)
    rows = []
    for name, Q in stats.items():
        sI2, sQ2 = nested_var(Q), Q.var(1, ddof=1).mean()
        for N in BUDGETS:
            for R in RS:
                B = N // R
                if B > Q.shape[0] or B < 10:
                    continue
                Qs = Q[:B, :R]
                boot = [nested_var(Qs[rng.integers(0, B, B)]) for _ in range(N_BOOT)]
                rows.append(dict(statistic=name, N=N, B=B, R=R, est=nested_var(Qs), se_boot=np.std(boot, ddof=1),
                                 se_formula=np.sqrt(2 / B) * (sI2 + sQ2 / R), sigma_I2_full=sI2, sigma_Q2_full=sQ2,
                                 n_star=sQ2 / sI2))
    t = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    t.to_parquet(OUT / "se_by_R.parquet", index=False)
    lines = ["# Samples per draw for the nested estimate of sigma_I^2 (fixed budget N = B R)\n",
             f"Source: {SRC.relative_to(ROOT)} (Gaussian, variant 'all', 1000 draws x 1000 samples), subsampled: first B "
             f"draws, first R samples each. se: bootstrap over draws ({N_BOOT} resamples, seed {SEED}); formula: "
             "sqrt(2/B) (sigma_I^2 + sigma_Q^2/R) with the full-data sigma_I^2 and sigma_Q^2, smallest at R* = n*. "
             "No OPF solves.\n"]
    for name, g in t.groupby("statistic", sort=False):
        lines.append(f"\n## {name}: full-data sigma_I^2 {g.sigma_I2_full.iloc[0]:.4g}, sigma_Q^2 "
                     f"{g.sigma_Q2_full.iloc[0]:.4g}, n* = {g.n_star.iloc[0]:.0f}\n")
        lines.append("| N | B | R | estimate | se (bootstrap) | se (formula) |\n|---|---|---|---|---|---|")
        for r in g.itertuples():
            lines.append(f"| {r.N:,} | {r.B} | {r.R} | {r.est:.4g} | {r.se_boot:.3g} | {r.se_formula:.3g} |")
    lines.append("\n`se_by_R.parquet`: statistic, N, B, R, est, se_boot, se_formula, sigma_I2_full, sigma_Q2_full, n_star.")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
