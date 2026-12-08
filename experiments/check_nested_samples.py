"""Check that nested_samples.parquet reproduces nested.parquet: per variant, draw and statistic, Qbar (and k for T rows)
recomputed from the per-sample prices. Usage: uv run python experiments/check_nested_samples.py results/<case>_nested/<tag>
Statistics E[λ<bus>], P(λ<bus>><c>), E[(λ<bus>-c)+], T(λ<bus>><c>) ($/MWh); bus j of the names is column lmp<j>. The names round c, so
c is recomputed as the 0.9 quantile of the theta0 samples.parquet of the same folder (grid_cases: thr)."""
import re
import sys

import numpy as np
import pandas as pd


def recompute(x, kind, c):
    """x (draws, R) $/MWh prices -> (Qbar, k) (draws,): kind 'E' mean, 'P' mean of 1{x > c}, 'X' mean of (x - c)+, 'T' c + mean excess
    / P (NaN if k = 0); k = exceeder count (NaN unless T)."""
    k = (x > c).sum(1)
    if kind == "E":
        return x.astype(np.float64).mean(1), np.full(len(x), np.nan)
    if kind == "P":
        return k / x.shape[1], np.full(len(x), np.nan)
    ex = np.maximum(x - c, 0).mean(1)
    if kind == "X":
        return ex, np.full(len(x), np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(k > 0, c + ex / (k / x.shape[1]), np.nan), k.astype(float)


def main(folder, tol=1e-3):
    nest, smp = pd.read_parquet(f"{folder}/nested.parquet"), pd.read_parquet(f"{folder}/nested_samples.parquet")
    th0 = pd.read_parquet(f"{folder}/samples.parquet")
    buses = list(dict.fromkeys(re.findall(r"E\[λ(\d+)\]", " ".join(nest.q))))
    bad = n = 0
    for var, g in smp.groupby("variant", observed=True):
        for q in dict.fromkeys(nest.q):
            if (m := re.fullmatch(r"E\[λ(\d+)\]", q)): kind, bus, c = "E", m[1], 0.0
            elif (m := re.fullmatch(r"([PT])\(λ(\d+)>([-0-9.]+)\)", q)): kind, bus, c = m[1], m[2], float(m[3])
            elif (m := re.fullmatch(r"E\[\(λ(\d+)−([-0-9.]+)\)\+\]", q)): kind, bus, c = "X", m[1], float(m[2])
            else:
                continue
            c = np.quantile(th0[f"lmp_{bus}"], 0.9) if kind != "E" else c
            ref = nest[(nest.variant == var) & (nest.q == q)].sort_values("draw")
            x = g[f"lmp{buses.index(bus)}"].to_numpy().reshape(-1, int(ref.R.iloc[0]))
            Q, k = recompute(x, kind, c)
            dQ = np.nanmax(np.abs(Q - ref.Qbar.to_numpy()))
            dk = np.nanmax(np.abs(k - ref.k.to_numpy())) if kind == "T" else 0
            n += 1
            bad += (dQ > tol) or (dk > 0) or (np.isnan(Q) != ref.Qbar.isna().to_numpy()).any()
            print(f"{var} {q}: max |dQbar| {dQ:.2e}" + (f", max |dk| {dk:g}" if kind == "T" else ""))
    print(f"{n} statistic rows checked: " + ("OK" if bad == 0 else f"MISMATCH ({bad})"))
    return bad


if __name__ == "__main__":
    sys.exit(int(main(sys.argv[1]) > 0))
