"""Bias tracking error per season x 4-hour block cell (extension of bias_hourblock, whose results are unchanged).

Same tracker, target, test years (period.TEST_YEARS), lag-2 rolling origin and noise correction as bias_hourblock, estimator
(c) block c+e 30, zones (Delta^2 averaged over the 11 zone diagonals). Only the evaluation days change: a cell's Delta^2 uses
the target days t in the season (period.SEASON months) in the MSE and in the lag products Cov(x(t - l), eps(t)),
t in the season (x(t - l) any day, so the products over the long lags are not the pooled ones: the slow-part quadratic fit
uses only lag products whose later day is in the season).
Units: Delta in block-month sd units of the hourly errors (the within-month-year sd, hourblock), which are the cell's own
error sd units (the sd of the cell relative to its block-month sd is 1 by construction, so there is no separate rescaling).
sd_ratio: the cell's total sd of the hourly errors over the whole-record total sd (all hours, all seasons), the sd the bus sds
use (error_summary.moments, about the mean), same season-years as Delta, per zone, rms over the 11 zones.
Check: season 'all' reproduces hourblock_delta.parquet (c) block c+e 30, zones.
se of Delta: bootstrap over test years (same draws in every cell, seed 20261223) and year jackknife (leave one year out;
8 years only, so both are rough).
Writes results/<DATASET>_bias_season_block/seasonblock_delta.parquet (season, block, delta_own, se_boot, se_jack, sd_ratio) and
seasonblock_summary.md.
Run: uv run python experiments/bias_season_block.py [--boot 200]
"""

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

from experiments import bias_hourblock as nbh
from experiments import bias_tracking as nbt
from experiments.dataset import NAME, PARAMS_DIR, TOTAL, ZONES, load_errors
from experiments.period import SEASON, SEASONS, fold_index, season_year

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / f"{NAME}_bias_season_block"
SEED = 20261223
EST = "(c) block c+e 30"
Z = len(ZONES)


def acov_masked(days, X, tmask, test_years, K=nbt.SLOW_FIT[1]):
    """As nbt.acov_sums, but a product d(t) d(t+h) counts only if tmask[t+h] (the later, target day is in the cell).
    The product still belongs to the test year of its first day t. G, C (Yn, S, S, K + 1)."""
    d = X - nbt.fit_curve(nbt.harmonics_doy(days), X, np.ones(len(days), bool))
    ok = np.isfinite(d)
    d0 = np.where(ok, d, 0)
    year = season_year(days)
    T, S = d.shape
    G = np.zeros((len(test_years), S, S, K + 1))
    C = np.zeros_like(G)
    for i, y in enumerate(test_years):
        idx = np.flatnonzero(year == y)
        for h in range(K + 1):
            t = idx[idx + h < T]
            t = t[tmask[t + h]]
            G[i, :, :, h] = d0[t].T @ d0[t + h]
            C[i, :, :, h] = ok[t].T.astype(float) @ ok[t + h]
    return G, C


def cell_delta2(days, Xb, X, fac, ests, k, tmask, sel, fold, Yn):
    """Delta^2 (R, S, S) of block k's estimator EST on target days tmask. sel (R, Yn) year multiplicities."""
    tgt = Xb[k]
    J = np.concatenate([tgt, X * fac[k]], 1)
    G, C = acov_masked(days, J, tmask, nbt.TEST_YEARS)
    ok = (fold >= 0)[:, None] & np.isfinite(tgt) & tmask[:, None]
    for P, _, _ in ests[k].values():
        ok &= np.isfinite(P)
    P, W, _ = ests[k][EST]
    CP, NP = nbt.error_sums(np.where(ok, P - tgt, np.nan), fold, Yn)
    out = []
    S = X.shape[1]
    for c in range(0, len(sel), nbh.CHUNK):
        sc = sel[c:c + nbh.CHUNK]
        _, _, gam = nbt.noise_acov(np.einsum("ry,yzwh->rzwh", sc, G), np.einsum("ry,yzwh->rzwh", sc, C))
        out.append(nbt.delta2(sc, CP, NP, W, (gam[:, :S, :S, 0], gam[:, :S, :S, :nbt.KW + 1]))[0])
    return np.concatenate(out)


def hourly_cells(df):
    """sd_ratio per (season, block index or 'all'): cell total sd of the hourly errors over the whole-record total sd
    (all hours, all seasons), per zone, rms over zones; test years only. Total sd = sd about the mean, as
    error_summary.moments (the bus sds), so the monthly bias is part of it. Returns a dict."""
    w = df.pivot(index="t", columns="zone", values="error")[ZONES].dropna()
    w = w[np.isin(season_year(w.index), nbt.TEST_YEARS)]
    e = w.to_numpy()
    blk = w.index.hour.to_numpy() // 4
    seas = np.array([SEASON[m] for m in w.index.month])
    v_all = e.var(0)
    return {(s, k): np.sqrt(np.mean(e[(seas == s if s != "all" else True) & (blk == k if k != "all" else True)].var(0) / v_all))
            for s in SEASONS + ["all"] for k in list(range(nbh.NB)) + ["all"]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=200)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    df = load_errors()
    days, Xb, X, fac, names = nbh.load_blocks(df)
    Yn = len(nbt.TEST_YEARS)
    fold = fold_index(days, nbt.TEST_YEARS)
    rng = np.random.default_rng(SEED)
    nb = args.boot
    sel = np.vstack([np.ones(Yn), rng.multinomial(Yn, np.full(Yn, 1 / Yn), size=nb), 1 - np.eye(Yn)]).astype(float)
    ests = nbh.block_estimators(days, Xb, X, fac)
    sea = np.array([SEASON[m] for m in days.month])
    rs = hourly_cells(df)
    rows = []
    for s in SEASONS + ["all"]:
        tmask = (sea == s) if s != "all" else np.ones(len(days), bool)
        for k in range(nbh.NB):
            d2 = cell_delta2(days, Xb, X, fac, ests, k, tmask, sel, fold, Yn)
            v = np.sqrt(np.maximum(np.diagonal(d2, axis1=1, axis2=2)[:, :Z].mean(1), 0))
            vj = v[1 + nb:]
            se_jack = np.sqrt((Yn - 1) / Yn * np.sum((vj - vj.mean()) ** 2))
            rows.append(dict(season=s, block=nbh.BLOCKS[k], delta_own=v[0], se_boot=np.std(v[1:1 + nb], ddof=1),
                             se_jack=se_jack, sd_ratio=rs[s, k], boot_seed=SEED, n_boot=nb))
    res = pd.DataFrame(rows)
    res.to_parquet(OUT / "seasonblock_delta.parquet", index=False)
    chk = pd.read_parquet(nbh.OUT / "hourblock_delta.parquet")
    chk = chk[(chk.estimator == EST) & (chk.series == "zones")].set_index("block").delta
    L = ["# Bias tracking error per season x 4-hour block (estimator " + EST + ", zones)", "",
         f"Script experiments/bias_season_block.py; test season-years {nbt.TEST_YEARS[0]}-{nbt.TEST_YEARS[-1]}. Delta_own = Delta in the cell's own error sd units "
         "(block-month sd of the hourly errors; the cell's target days only enter the MSE and the lag products). "
         f"se_boot: bootstrap over season-years (n = {nb}, seed {SEED}); se_jack: leave-one-season-year-out jackknife. "
         f"With {len(nbt.TEST_YEARS)} test years both se are rough. sd ratio = cell total sd of the hourly errors over the whole-record total sd "
         f"(all hours, all seasons, the sd the bus sds use), rms over the {len(ZONES)} zones, {nbt.TEST_YEARS[0]}-{nbt.TEST_YEARS[-1]}. Seasons as period.SEASON "
         "(winter = Dec-Feb, spring = Mar-May, summer = Jun-Aug, autumn = Sep-Nov). 'all blocks' = rms of Delta_own over blocks.", "",
         "## Delta_own, boot se / jackknife se", "", "| season | " + " | ".join(nbh.BLOCKS) + " | all blocks |", "|---" * 8 + "|"]
    for s in SEASONS + ["all"]:
        r = res[res.season == s].set_index("block")
        pooled = np.sqrt(np.mean(r.delta_own ** 2))
        L.append(f"| {s} | " + " | ".join(f"{r.delta_own[b]:.3f} ({r.se_boot[b]:.3f}/{r.se_jack[b]:.3f})" for b in nbh.BLOCKS) + f" | {pooled:.3f} |")
    L += ["", "## Error sd relative to the all-hours whole-record sd", "", "| season | " + " | ".join(nbh.BLOCKS) + " |", "|---" * 7 + "|"]
    for s in SEASONS + ["all"]:
        r = res[res.season == s].set_index("block")
        L.append(f"| {s} | " + " | ".join(f"{r.sd_ratio[b]:.3f}" for b in nbh.BLOCKS) + " |")
    L += ["", "## Check: season 'all' against hourblock_delta.parquet (delta in block-month sd units)", "",
          "| block | here | hourblock_delta |", "|---|---|---|"]
    a = res[res.season == "all"].set_index("block")
    L += [f"| {b} | {a.delta_own[b]:.4f} | {chk[b]:.4f} |" for b in nbh.BLOCKS]
    L += ["", f"Wall time {time.perf_counter() - t0:.0f} s."]
    (OUT / "seasonblock_summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
