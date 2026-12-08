"""Exceedance curves P(lam > c) over a grid of thresholds c at theta0 and as a nested 5-95% interval (no OPF solves).

From the saved per-sample prices: samples.parquet (theta0, n = 100000) and nested_samples.parquet (variant all, B = 100 draws x
R = 1000 samples; lmp0, lmp1 the prices at the two test buses in the order of nested.parquet). Raw ISO forecast errors; c in $/MWh,
P unitless. c grid: theta0 sample quantiles 0.50 to 0.995 (the saved 0.9-quantile threshold is one of the points).
Per (case, bus, c): P0 and its binomial se (theta0), per-draw P_b = mean(lam_b > c), the mean, q05 and q95 over the draws (with bootstrap
se over the draws, seed [SEED, case index]), and the deconvolved nested sd sqrt(Var_b(P_b) - mean(P_b (1 - P_b) / (R - 1)))
(NaN where that is <= 0). q05 and q95 include the inner binomial noise.
Writes results/exceedance_curves/exceedance.parquet (tidy) and summary.md."""
import pathlib
import re

import numpy as np
import pandas as pd

from experiments import nstar_grids as ng

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exceedance_curves"
SEED = 20261208
N_BOOT = 1000
QGRID = np.r_[np.linspace(0.5, 0.95, 19), np.linspace(0.96, 0.995, 8)]


def exceedance(lam, c):
    """(n,) prices, (K,) thresholds -> (K,) P(lam > c) by the sample mean."""
    return (lam[:, None] > c).mean(axis=0)


def draw_exceedance(lam, c):
    """(B, R) prices of B draws, (K,) thresholds -> (B, K) per-draw P_b(c)."""
    return (lam[:, :, None] > c).mean(axis=1)


def run_case(case, ci):
    d = ROOT / "results" / f"{case}_nested" / ng.TAG[case]
    s, ns = pd.read_parquet(d / "samples.parquet"), pd.read_parquet(d / "nested_samples.parquet")
    nested = pd.read_parquet(d / "nested.parquet", columns=["q", "R"])
    order = list(dict.fromkeys(m[1] for m in (re.fullmatch(r"E\[λ(\d+)\]", q) for q in nested.q) if m))  # bus names of lmp0, lmp1
    buses = [c[4:] for c in s.columns if c.startswith("lmp_") and c[4:].isdigit()]
    R = int(nested.R.iloc[0])
    rng = np.random.default_rng([SEED, ci])
    ns = ns.sort_values(["draw", "sample"])
    rows = []
    for b in buses:
        k = order.index(b)  # lmp<k> column of nested_samples is the k-th bus of the nested run, matched by name
        lam0 = s[f"lmp_{b}"].to_numpy()
        c = np.quantile(lam0, QGRID)
        P0 = exceedance(lam0, c)
        Pb = draw_exceedance(ns[f"lmp{k}"].to_numpy().reshape(-1, R), c)  # (B, K)
        idx = rng.integers(0, len(Pb), (N_BOOT, len(Pb)))
        qb = np.quantile(Pb[idx], [0.05, 0.95], axis=1)  # (2, N_BOOT, K)
        v = Pb.var(axis=0, ddof=1) - (Pb * (1 - Pb) / (R - 1)).mean(axis=0)
        rows.append(pd.DataFrame(dict(
            case=case, bus=b, q_theta0=QGRID, c=c, P0=P0, P0_se=np.sqrt(P0 * (1 - P0) / len(lam0)), mean=Pb.mean(axis=0),
            q05=np.quantile(Pb, 0.05, axis=0), q95=np.quantile(Pb, 0.95, axis=0),
            q05_se=qb[0].std(axis=0, ddof=1), q95_se=qb[1].std(axis=0, ddof=1),
            sd_nested=np.sqrt(np.where(v > 0, v, np.nan)), draws=len(Pb), R=R, n0=len(lam0), seed=SEED)))
    return pd.concat(rows, ignore_index=True)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    df = pd.concat([run_case(c, i) for i, c in enumerate(("ny", "texas2k"))], ignore_index=True)
    df.to_parquet(OUT / "exceedance.parquet", index=False)
    f = lambda x: f"{x:.3g}"
    L = ["# Exceedance curves P(lambda > c) at theta0 and nested 5-95% (variant all, raw ISO forecast errors)", "",
         __doc__.split("Writes")[0].strip(), "", "Selected thresholds (all 27 per bus in exceedance.parquet):", "",
         "| case | bus | theta0 quantile | c ($/MWh) | P0 ± se | nested mean | nested 5-95% (se of ends) | nested sd (deconv.) |", "|---|---|---|---|---|---|---|---|"]
    for r in df[df.q_theta0.round(3).isin([0.5, 0.8, 0.9, 0.98, 0.995])].itertuples():
        L.append(f"| {r.case} | {r.bus} | {r.q_theta0:.3f} | {f(r.c)} | {f(r.P0)} ± {f(r.P0_se)} | {f(r.mean)} | {f(r.q05)} ({f(r.q05_se)}) – {f(r.q95)} ({f(r.q95_se)}) | {f(r.sd_nested)} |")
    (OUT / "summary.md").write_text("\n".join(L) + "\n")
    print(df[df.q_theta0.round(3).isin([0.5, 0.9, 0.995])][["case", "bus", "q_theta0", "c", "P0", "mean", "q05", "q95"]].to_string(float_format=lambda x: f"{x:.3g}"))


if __name__ == "__main__":
    main()
