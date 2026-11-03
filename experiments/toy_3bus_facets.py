"""Facet-by-facet sensitivity from the forecast region (3-bus toy), step 1.

Start from the region R0 that contains the forecast (error xi = 0), and list the
facets outward by distance. Each facet f carries two numbers that Li's (2007)
ratio test gives from OPF solves near the forecast: its signed distance d_f from
the forecast (MW) and the price jump across it, dlam_f ($/MWh). This script checks
how much of each sensitivity dE/dtheta those two numbers determine.

For a location-scale error xi = mu + sigma Z the flux across a facet is a
surface integral S_f = int_f p dS (= p(d_f) in 1-D) times a geometric factor:
    mean shift:   dE/dmu    = sum_f dlam_f S_f
    scale:        dE/dsigma = sum_f dlam_f (d_f / sigma) S_f
For the t tail index nu at fixed std there is no such factor; in 1-D the flux is
d/dnu P(xi > d_f), still a function of d_f alone.

Facets here are read from the tabulated price map. Ground truth is the exact 1-D
gradient from lmpsens.exact1d.

Writes results/toy_3bus_facets/summary.md.
Run:  uv run python experiments/toy_3bus_facets.py
"""

from pathlib import Path

import numpy as np

from experiments.toy_3bus import BUS, D_FORECAST, NU, STD, at_fixed_variance, t_var_matched
from lmpsens.dcopf import three_bus
from lmpsens.distributions import Gaussian
from lmpsens.exact1d import find_breakpoints

OUT = Path(__file__).resolve().parents[1] / "results" / "toy_3bus_facets"

lines = []


def report(s=""):
    print(s)
    lines.append(s)


def facet_terms(d, jump, dist):
    """Per-facet contributions (F, 3) to dE/d(mu, std, nu at fixed std) for 1-D facets at
    signed distances d (F,) with price jumps (F,) (upper minus lower level).

    mu and std use the location-scale form jump * S_f * (1, d/std) with S_f = p(d);
    nu uses jump * d/dnu P(xi > d) at fixed std (nan for a Gaussian).
    """
    S = np.exp(dist.logpdf(d))
    std = STD
    nu = np.full_like(d, np.nan)
    if hasattr(dist, "nu"):
        nu = -at_fixed_variance(dist.cdf_grad(d), dist)[0]
    return jump[:, None] * np.column_stack([S, S * d / std, nu])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    net = three_bus()
    pc = find_breakpoints(lambda xi: net.solve([0.0, 0.0, D_FORECAST + xi]).lmp, -500.0, 500.0, n_grid=201)
    lam = pc.levels[:, BUS]
    d = pc.breakpoints  # signed distance of each facet from the forecast, MW
    jump = np.diff(lam)  # price above minus price below each facet, $/MWh
    r0 = np.searchsorted(d, 0.0)  # index of the forecast region
    # layer 1: the two facets of R0; layer k: k-1 regions away from R0
    layer = np.where(np.arange(len(d)) < r0, r0 - np.arange(len(d)), np.arange(len(d)) - r0 + 1)

    G, T = Gaussian(0.0, STD), t_var_matched(NU)
    exact = {"Gaussian": np.r_[pc.expectation_grad(G)[:, BUS], np.nan],
             "t4": np.r_[pc.expectation_grad(T)[0, BUS],
                         at_fixed_variance(pc.expectation_grad(T)[:, BUS], T)[::-1]]}

    report("# 3-bus toy: sensitivity facet by facet from the forecast region (step 1)\n")
    report(f"Forecast {D_FORECAST:.0f} MW at bus 3, error std {STD:.0f} MW. Forecast region R0: "
           f"{D_FORECAST + d[r0 - 1]:.0f}-{D_FORECAST + d[r0]:.0f} MW, LMP {lam[r0]:.0f} $/MWh.\n")
    report("Facets (d = signed distance from the forecast, jump = price above minus below):\n")
    report("| facet load (MW) | d (MW) | jump ($/MWh) | layer |")
    report("|---|---|---|---|")
    for k in np.argsort(np.abs(d)):
        report(f"| {D_FORECAST + d[k]:.0f} | {d[k]:+.0f} | {jump[k]:+.0f} | {layer[k]} |")

    params = ("dE/dmu", "dE/dstd", "dE/dnu at fixed std")
    for name, dist in (("Gaussian", G), ("t4", T)):
        terms = facet_terms(d, jump, dist)
        report(f"\n## {name} error, std {STD:.0f} MW\n")
        report("| facet load (MW) | layer | " + " | ".join(params) + " |")
        report("|---|---|" + "---|" * len(params))
        for k in np.argsort(np.abs(d)):
            report(f"| {D_FORECAST + d[k]:.0f} | {layer[k]} | "
                   + " | ".join("-" if np.isnan(v) else f"{v:+.4f}" for v in terms[k]) + " |")
        r0_sum, total = terms[layer == 1].sum(0), terms.sum(0)
        for label, v in (("R0 facets only (layer 1)", r0_sum), ("all facets", total), ("exact", exact[name])):
            report(f"| **{label}** | | " + " | ".join("-" if np.isnan(x) else f"{x:+.4f}" for x in v) + " |")
        assert np.allclose(total[~np.isnan(total)], exact[name][~np.isnan(total)], rtol=1e-6), name

    report("\nUnits: $/MWh per MW for mu and std; $/MWh per unit nu. The all-facet sums equal the exact"
           " 1-D gradients (asserted to 1e-6).")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
