"""Which 3-month season partition makes months more alike in error parameters?

W = sum_seasons var(3 month means) / var(12 month means), per (parameter, zone, block).
Lower = more homogeneous seasons. Bootstrap over season-years (seed 20261118, 1000 reps).
"""
import numpy as np
import pandas as pd
from pathlib import Path

from experiments.dataset import NAME, PARAMS_DIR
from experiments.period import SEASON, SEASONS, YEAR_SPAN

SEED, B = 20261118, 1000
PARAMS = ["b", "log_s", "inv_nu", "skew"]
CAL = np.array([0, 0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3])      # Jan..Dec -> Jan-Mar, ...
MET = np.array([SEASONS.index(SEASON[m]) for m in range(1, 13)])   # Dec,Jan,Feb = 0, ... (period)
OUT = Path(f"results/{NAME}_season_partition")


def load():
    """Return array (P, Z, K, 12, Y) of month values and the zone/block labels."""
    d = pd.read_parquet(PARAMS_DIR / "params.parquet")
    d = d[(d.grouping == "month") & d.parameter.isin(PARAMS) & (d.block != "all") & ~d.zone.str.contains(r"\|")]
    d = d.assign(month=d.period.astype(int))
    d = d[d.groupby("year").month.transform("nunique") == 12]      # drop partial season-years
    piv = d.pivot_table(index=["parameter", "zone", "block", "month", "year"], values="value")["value"]
    ps, zs, ks = PARAMS, sorted(d.zone.unique()), sorted(d.block.unique())
    yrs = sorted(d.year.unique())
    idx = pd.MultiIndex.from_product([ps, zs, ks, range(1, 13), yrs])
    A = piv.reindex(idx).to_numpy().reshape(len(ps), len(zs), len(ks), 12, len(yrs))
    assert not np.isnan(A).any()
    return A, zs, ks, yrs


def within_share(M, part):
    """M (..., 12) month means -> W (...): sum over seasons of var of its 3 months / var of 12 (ddof 0, same weights)."""
    tot = M.var(-1)
    within = sum(M[..., part == s].var(-1) * 3 for s in range(4)) / 12
    return within / tot


def month_means(A, counts=None):
    """A (P,Z,K,12,Y); counts (Y,) bootstrap multiplicities -> (P,Z,K,12) means over years."""
    if counts is None:
        return A.mean(-1)
    return A @ counts / counts.sum()


def main():
    A, zs, ks, yrs = load()
    Y = len(yrs)
    rng = np.random.default_rng(SEED)
    cnt = rng.multinomial(Y, np.ones(Y) / Y, size=B).astype(float)
    W0 = {n: within_share(month_means(A), p) for n, p in [("cal", CAL), ("met", MET)]}
    Wb = {n: np.stack([within_share(month_means(A, c), p) for c in cnt]) for n, p in [("cal", CAL), ("met", MET)]}  # (B,P,Z,K)

    def stats(W):  # (..., P, Z, K) -> per-parameter median, mean over zones x blocks
        return np.median(W.reshape(*W.shape[:-2], -1), -1), W.reshape(*W.shape[:-2], -1).mean(-1)

    L = [f"# Season partition: calendar quarters vs meteorological (DJF/MAM/JJA/SON)\n",
         f"Data: {PARAMS_DIR / 'params.parquet'}, grouping 'month', {Y} season-years ({yrs[0]}-{yrs[-1]}, {YEAR_SPAN}), "
         f"{len(zs)} zones x {len(ks)} hour blocks (block 'all' and zone-pair rho excluded), parameters {PARAMS}. "
         "No total aggregate exists at month level; the pooled rows stand in for it.\n",
         f"W = sum over seasons of var of the season's 3 month means / var of the 12 month means (month means averaged over years). Lower = more homogeneous. "
         f"Bootstrap: resample season-years with replacement, {B} replicates, seed {SEED}. se is the bootstrap sd. Diff = W_cal - W_met (positive favours meteorological).\n",
         "## Pooled over zones x blocks\n",
         "| parameter | stat | W calendar | W meteorological | diff | se(diff) |", "|---|---|---|---|---|---|"]
    for j, p in enumerate(PARAMS):
        for si, sn in enumerate(["median", "mean"]):
            w = {n: stats(W0[n])[si][j] for n in W0}
            wb = {n: stats(Wb[n])[si][:, j] for n in Wb}
            d = wb["cal"] - wb["met"]
            L.append(f"| {p} | {sn} | {w['cal']:.3f} | {w['met']:.3f} | {w['cal']-w['met']:+.3f} | {d.std(ddof=1):.3f} |")
    L += ["", "## Share of zone x block cells where meteorological is lower\n", "| parameter | share |", "|---|---|"]
    for j, p in enumerate(PARAMS):
        L.append(f"| {p} | {(W0['met'][j] < W0['cal'][j]).mean():.2f} |")

    # months driving the difference: each month's contribution to within-season sum of squares
    L += ["", "## Which months drive the difference\n",
          "Mean (over zones x blocks) of each month's squared deviation from its season mean, divided by the total sum of squares of the 12 month means; "
          "summing over months gives W. Columns are months; calendar row then meteorological row.\n",
          "| parameter | partition | " + " | ".join(["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]) + " |",
          "|---|---|" + "---|" * 12]
    M = month_means(A)
    tss = ((M - M.mean(-1, keepdims=True)) ** 2).sum(-1, keepdims=True)
    contrib = {}
    for n, part in [("cal", CAL), ("met", MET)]:
        sm = np.stack([M[..., part == s].mean(-1) for s in range(4)], -1)[..., part]
        contrib[n] = ((M - sm) ** 2 / tss).reshape(len(PARAMS), -1, 12).mean(1)
    for j, p in enumerate(PARAMS):
        for n, nm in [("cal", "calendar"), ("met", "meteor.")]:
            L.append(f"| {p} | {nm} | " + " | ".join(f"{v:.3f}" for v in contrib[n][j]) + " |")
    L += ["", "Difference (calendar - meteorological) by month, same units:\n",
          "| parameter | " + " | ".join(["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]) + " |",
          "|---|" + "---|" * 12]
    for j, p in enumerate(PARAMS):
        L.append(f"| {p} | " + " | ".join(f"{v:+.3f}" for v in contrib["cal"][j] - contrib["met"][j]) + " |")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
