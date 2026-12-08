"""Exact 1-D price tables at bus B for the slide diagrams: PJM 5-bus base case, load error at B in MW.

LMP_B is piecewise constant in the load error xi_B (MW), so with the breakpoints and levels from
lmpsens.exact1d every quantity below is exact (no sampling):
  steps:       price at B ($/MWh) on each interval of xi_B, with the interval ends (MW)
  levels:      probability of each price level under Gaussian and t4 errors of sd 10% of the 320 MW load at B
  exceedance:  P(LMP_B > c) and E[(LMP_B - c)+] on a fine grid of c ($/MWh), both families

Writes results/pjm5_slides1d/{steps,levels,exceedance}.parquet and summary.md.

Run:  uv run python experiments/pjm5_slides1d.py
"""

import numpy as np
import pandas as pd

from experiments import pjm5_models as pm
from experiments.pjm5_models import FORECAST, NU, PRICE_BUS, STD_FRAC
from lmpsens.distributions import Gaussian, StudentT
from lmpsens.exact1d import find_breakpoints

OUT = pm.results_dir("pjm5_slides1d")
C_GRID = np.arange(0.0, 130.01, 0.25)  # $/MWh


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    net = pm.network()
    sd = STD_FRAC * FORECAST[PRICE_BUS]
    e_B = np.eye(5)[PRICE_BUS]
    pc = find_breakpoints(lambda x: net.solve(FORECAST + e_B * x).lmp[PRICE_BUS], *pm.BP_RANGE, n_grid=1201)
    price = pc.levels[:, 0]
    edges = np.concatenate([[pm.BP_RANGE[0]], pc.breakpoints, [pm.BP_RANGE[1]]])
    steps = pd.DataFrame({"lo": edges[:-1], "hi": edges[1:], "lmp_B": price})
    # same sd for every family: the t scale is sd * sqrt((nu - 2) / nu)
    fams = {"Gaussian": Gaussian(0.0, sd)}
    for nu in (16, 8, NU):
        fams[f"t{nu:g}"] = StudentT(0.0, sd * np.sqrt((nu - 2) / nu), nu)
    lev, exc = [], []
    for fam, d in fams.items():
        p = pc.region_probs(d)
        lev.append(pd.DataFrame({"family": fam, "lmp_B": price, "prob": p}))
        exc.append(pd.DataFrame({"family": fam, "c": C_GRID,
                                 "p_exceed": [p[price > c].sum() for c in C_GRID],
                                 "excess": [(p * np.maximum(price - c, 0.0)).sum() for c in C_GRID]}))
    steps.to_parquet(OUT / "steps.parquet")
    pd.concat(lev).to_parquet(OUT / "levels.parquet")
    pd.concat(exc).to_parquet(OUT / "exceedance.parquet")
    (OUT / "summary.md").write_text(
        "# 1-D price tables at bus B (the 5-bus example)\n\n"
        f"Error at B: sd {sd:g} MW (10% of {FORECAST[PRICE_BUS]:g} MW); Gaussian and t{NU:g} of the same sd. "
        f"Breakpoints of LMP_B (MW): {np.round(pc.breakpoints, 2).tolist()}; levels ($/MWh): {np.round(price, 2).tolist()}.\n")
    print(steps)


if __name__ == "__main__":
    main()
