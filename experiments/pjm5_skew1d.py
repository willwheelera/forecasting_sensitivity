"""Sensitivity of price risk at bus B to the skew of the load error: PJM 5-bus base case, 1-D (load B).

The error at B is the Jones-Faddy skew-t (lmpsens.distributions.SkewT) with mean 0 and sd 32 MW (10% of
the 320 MW forecast). Tail weights 1/nu_L = 1/nu - g/2 and 1/nu_R = 1/nu + g/2: nu is the mean tail index
and g the tail-weight difference (g > 0: heavier right tail, right skew), both at fixed mean and variance.
Points (nu, g): near-Gaussian (100, 0), symmetric t (8, 0), and skewed (8, -0.05), (8, +0.05).

Quantities: E[LMP_B] and P(LMP_B > c), c in THRESHOLDS ($/MWh), and their derivatives in
theta = (mu (MW), sigma (MW), nu, g).
  exact:  lmpsens.exact1d, breakpoints of LMP_B along load B, derivatives sum_j jump_j dF(b_j)/dtheta
  MC:     score function (lmpsens.estimators.score_function) on N iid samples, one OPF solve each

Writes results/pjm5_skew1d/:
  samples.parquet  one row per (point, sample): xi_B (MW), LMP_B ($/MWh), scores
  summary.md

Run:  uv run python experiments/pjm5_skew1d.py
"""

import time

import numpy as np
import pandas as pd

from experiments import pjm5_models as pm
from experiments.pjm5_models import FORECAST, PRICE_BUS, STD_FRAC
from lmpsens.distributions import SkewT
from lmpsens.estimators import score_function
from lmpsens.exact1d import PiecewiseConstant, find_breakpoints

OUT = pm.results_dir("pjm5_skew1d")
SEED = 202611110
N = 2**18  # OPF solves per point
THRESHOLDS = pm.CASES[pm.CASE]["thresholds"]
POINTS = ((100.0, 0.0), (8.0, 0.0), (8.0, -0.05), (8.0, 0.05))  # (nu, g)
BOX_SD = 200.0  # breakpoint search range, sds of the error
NU, G = SkewT.param_names.index("nu"), SkewT.param_names.index("g")


def quantities(lmp):
    """(n,) LMP_B -> (n, 1 + C): LMP_B and the indicators LMP_B > c."""
    lmp = np.asarray(lmp, dtype=float)
    return np.column_stack([lmp] + [lmp > c for c in THRESHOLDS]).astype(float)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    net = pm.network()
    sd = STD_FRAC * FORECAST[PRICE_BUS]
    e_B = np.eye(5)[PRICE_BUS]
    lmp_B = lambda x: net.solve(FORECAST + e_B * x).lmp[PRICE_BUS]
    pc = find_breakpoints(lmp_B, -BOX_SD * sd, BOX_SD * sd, n_grid=4000)
    pq = PiecewiseConstant(pc.breakpoints, quantities(pc.levels[:, 0]))
    qnames = ["E"] + [f"P(>{c:g})" for c in THRESHOLDS]

    lines = ["# PJM 5-bus, 1-D (load B): sensitivity of price risk at B to skew\n",
             f"Case {pm.CASE}. Error at B: Jones-Faddy skew-t (Jones & Faddy 2003), mean 0, sd {sd:g} MW; nu (mean tail "
             "index, 1/nu = mean of 1/nu_L and 1/nu_R) and g = 1/nu_R - 1/nu_L move tails and skew at fixed mean and variance. "
             f"Breakpoints of LMP_B: {len(pc.breakpoints)} over +-{BOX_SD:g} sd, levels "
             + ", ".join(f"{v:.2f}" for v in pc.levels[:, 0]) + " $/MWh.\n",
             f"MC: score function, N = {N} iid samples = {N} OPF solves per point, seed "
             f"default_rng([{SEED}, point]). se = sample sd / sqrt(N). z = (MC - exact) / se.\n",
             "Units: E in $/MWh, P as probabilities; d/dmu and d/dsigma per MW; d/dnu per unit nu; d/dg per unit g "
             "(g = 0.01 moves one tail's 1/nu by +0.005 and the other's by -0.005). d/dskew = d/dg / (dskew/dg) at "
             "fixed nu, mean and variance, dskew/dg by central difference of the closed-form skewness.\n"]
    rows, t0 = [], time.time()
    for i, (nu, g) in enumerate(POINTS):
        d = SkewT(0.0, sd, nu, g)
        dskew = (d.with_params(g=g + 1e-6).skewness - d.with_params(g=g - 1e-6).skewness) / 2e-6
        val, grad = pq.expectation(d), pq.expectation_grad(d)  # (Q,), (P, Q)
        x = d.sample(N, np.random.default_rng([SEED, i]))
        lmp = np.array([lmp_B(v) for v in x])
        f, sc = quantities(lmp), d.score(x)
        est, se = score_function(f, sc)
        rows.append(pd.DataFrame({"point": i, "nu": nu, "g": g, "xi_B": x, "lmp_B": lmp,
                                  **{f"score_{n}": sc[:, j] for j, n in enumerate(d.param_names)}}))
        lines += [f"## nu = {nu:g}, g = {g:+g} (nu_L = {1 / (1 / nu - g / 2):.3g}, nu_R = {1 / (1 / nu + g / 2):.3g}; "
                  f"skewness {d.skewness:+.4f}, dskew/dg = {dskew:.4f})\n",
                  "| quantity | value exact | value MC (se) | d/dg exact | d/dg MC (se) | z | d/dskew exact "
                  "| d/dnu exact | d/dnu MC (se) | z | d/dmu exact | d/dsigma exact |",
                  "|---|---|---|---|---|---|---|---|---|---|---|---|"]
        fm, fse = f.mean(0), f.std(0, ddof=1) / np.sqrt(N)
        for q, name in enumerate(qnames):
            zs = [f"{(est[j, q] - grad[j, q]) / se[j, q]:+.2f}" if se[j, q] > 0 else "n/a (no hits)" for j in (G, NU)]
            lines.append(f"| {name} | {val[q]:.6g} | {fm[q]:.6g} ({fse[q]:.2g}) | {grad[G, q]:.6g} | "
                         f"{est[G, q]:.6g} ({se[G, q]:.2g}) | {zs[0]} | {grad[G, q] / dskew:.6g} | {grad[NU, q]:.6g} | "
                         f"{est[NU, q]:.6g} ({se[NU, q]:.2g}) | {zs[1]} | {grad[0, q]:.6g} | {grad[1, q]:.6g} |")
        lines.append("")
    lines.append(f"Total {len(POINTS) * N} OPF solves for MC (plus the breakpoint search), {time.time() - t0:.0f} s.")
    pd.concat(rows).to_parquet(OUT / "samples.parquet")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
