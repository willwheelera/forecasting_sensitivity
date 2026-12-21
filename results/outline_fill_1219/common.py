"""Shared helpers for results/outline_fill_1219 (no OPF solves). Prices $/MWh, errors MW."""
import numpy as np
import pandas as pd

from experiments import cap_sweep as cs
from experiments import nested as nst
from experiments import outer_strata as es
from lmpsens import nested as lnest
from lmpsens import outer_is as oi

ROOT = cs.gc.ROOT
RUNS = {"ny": ("ny_nested/strata_A_ml_inner_tracker_scarcity_iso", "strata_A_ml_inner_tracker_scarcity_iso", 2000.0, "1486", 20261900),
        "texas2k": ("texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000", "strata_A_ml_inner_tracker_scarcity_iso_fs6000", 5000.0, "7293", 20261950)}
OUT = ROOT / "results" / "outline_fill_1219"
JK = 10  # jackknife groups of the production runs (gP0..gP9)


def samples(case):
    """theta0 plain samples, lmp columns capped at VOLL (n,)."""
    d = ROOT / "results" / RUNS[case][0]
    s = pd.read_parquet(d / "samples.parquet")
    lc = [c for c in s.columns if c.startswith("lmp_")]
    s[lc] = np.minimum(s[lc].to_numpy(), RUNS[case][2])
    return s


def nested_rows(case, q):
    """nested.parquet rows (variant all) of statistic q sorted by draw."""
    n = pd.read_parquet(ROOT / "results" / RUNS[case][0] / "nested.parquet")
    return n[(n.variant == "all") & (n.q == q)].sort_values("draw", ignore_index=True)


def strat_weights(h, K):
    """(n,) weights W_h / n_h with equal stratum probabilities 1/K."""
    nh = np.bincount(h, minlength=K)
    return (np.full(K, 1.0 / K) / nh)[h]
