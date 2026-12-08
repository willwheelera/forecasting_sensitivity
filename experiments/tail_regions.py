"""Do neighbouring ERCOT zones with similar shapes merge into regions that beat per-zone shapes? Summer x 16-19 cell.

Run with DATASET=ercot. Zones are adjacent if an in-service Texas2k branch joins them. Start from per-zone fits and greedily
merge the adjacent pair of regions with the smallest 2-df Wald statistic for equal (1/nu, g), until one region is left. A
region's fit is the Newton-refined grid argmax of the log-likelihood pooled over its zones and years (tail_cells.argmax2); the
Wald covariance is the week-bootstrap covariance of the difference of the two regions' fits (the same cluster weights as
tail_cells.bootstrap, so the draws are paired across regions; at-edge fits are not dropped). Each partition on the path is
scored by leave-one-year-out CV on the grid (a block's fit on the training years is the grid argmax of the summed log-lik, its
score the held-out year's log-lik there, as tail_cells.cv_tables). The path is chosen from the same data, so its CV is
optimistic. Writes results/<ds>_params/tail_regions.parquet (the path) and a section of tail_cells_summary.md; if a merged
partition is at least as good as per-zone in CV, also tail_regions_fit.parquet (region rows of the best such partition).
"""
import numpy as np
import pandas as pd
import scipy.stats as st

from experiments import period as pr
from experiments import tail_cells as tc
from experiments.dataset import NAME, PARAMS_DIR, ZONES, load_errors
from experiments.families import standardised


def adjacency(zones):
    """(Z, Z) bool: zones joined by an in-service Texas2k branch."""
    from experiments import grid_cases as gc
    c, _, bz = gc.load_network("texas2k")
    ids = list(c.bus_ids)
    zi = {z: i for i, z in enumerate(zones)}
    zb = {b: zi.get(z, -1) for b, z in zip(ids, bz)}
    A = np.zeros((len(zones), len(zones)), bool)
    for f, t, s in zip(c.branch[:, 0].astype(int), c.branch[:, 1].astype(int), c.branch[:, 10]):
        a, b = zb[f], zb[t]
        if s > 0 and a >= 0 and b >= 0 and a != b:
            A[a, b] = A[b, a] = True
    return A


def block_scores(LY, blocks):
    """LY (Y, Z, K) per-year log-likelihood over the (u, g) grid (K = flattened grid). For each block (tuple of zones)
    returns H (nb, Y, Y): H[b, o, y] = log-likelihood in year y of the grid argmax fitted on all years except o and y
    (y = o: fitted on all years except o). Block sums are over the block's zones."""
    Y = LY.shape[0]
    H = np.zeros((len(blocks), Y, Y))
    for bi, blk in enumerate(blocks):
        S = LY[:, list(blk)].sum(1)                                              # (Y, K)
        tot = S.sum(0)
        for o in range(Y):
            for y in range(Y):
                tr = tot - S[o] - (S[y] if y != o else 0)
                H[bi, o, y] = S[y][tr.argmax()]
    return H


def paired(d):
    """(sum, se) of per-year differences d (Y,), se = sd * sqrt(Y) as in tail_cells.cv_tables."""
    return d.sum(), d.std(ddof=1) * np.sqrt(len(d))


def cv_by_year(H, blocks, part):
    """(Y,) held-out log-lik per year of a partition (tuple of blocks): sum of H[b, o, o] (fit on all years but o, scored on o)."""
    bi = {b: i for i, b in enumerate(blocks)}
    return sum(H[bi[b]].diagonal() for b in part)


def name(b, zones):
    return "+".join(zones[i] for i in b)


def pstr(p, zones):
    return " / ".join(name(b, zones) for b in p)


def boot_weights(cm, B=tc.B, seed=tc.SEED):
    """(B, C) week-bootstrap cluster weights, drawn exactly as tail_cells.bootstrap (resampled within calendar month)."""
    rng = np.random.default_rng(seed)
    Wc = np.zeros((B, len(cm)))
    for m in range(1, 13):
        ix = np.flatnonzero(cm == m)
        Wc[:, ix] = rng.multinomial(len(ix), np.full(len(ix), 1 / len(ix)), size=B)
    return Wc


def region_fit(Lc, Wc, blk):
    """Lc (C, Z, nU, nG) per-cluster log-lik of the cell, Wc (B, C) bootstrap weights, blk tuple of zones ->
    point fit (2,) = (1/nu, g) and bootstrap fits (B, 2) of the region pooled over its zones."""
    S = Lc[:, list(blk)].sum(1)                                                   # (C, nU, nG)
    u, g = tc.argmax2(S.sum(0))
    Sb = (Wc @ S.reshape(len(S), -1)).reshape(len(Wc), *S.shape[1:])
    ub, gb = tc.argmax2(Sb)
    return np.array([u, g]), np.stack([ub, gb], 1)


def wald_pair(fa, fb):
    """2-df Wald statistic and p for equal (1/nu, g) of two regions; fa, fb = (point (2,), draws (B, 2)) from region_fit."""
    d = fa[0] - fb[0]
    V = np.cov(fa[1] - fb[1], rowvar=False)
    W = float(d @ np.linalg.solve(V, d))
    return W, float(st.chi2.sf(W, 2))


def greedy_path(Lc, Wc, A):
    """Greedy merge of adjacent regions by smallest Wald statistic. Lc (C, Z, nU, nG), Wc (B, C), A (Z, Z) adjacency.
    Returns list of steps (partition tuple of sorted tuples, merged pair (blockA, blockB) or None, W, p); step 0 is per-zone."""
    Z = Lc.shape[1]
    regs = [(i,) for i in range(Z)]
    fits = {r: region_fit(Lc, Wc, r) for r in regs}
    path = [(tuple(regs), None, np.nan, np.nan)]
    while len(regs) > 1:
        cand = [(wald_pair(fits[a], fits[b]), a, b) for i, a in enumerate(regs) for b in regs[i + 1:]
                if A[np.ix_(a, b)].any()]
        (W, p), a, b = min(cand, key=lambda c: c[0][0])
        m = tuple(sorted(a + b))
        regs = [r for r in regs if r not in (a, b)] + [m]
        fits[m] = region_fit(Lc, Wc, m)
        path.append((tuple(sorted(regs)), (a, b), W, p))
    return path


def summer_cell(YM, sea):
    """YM (Y, 12, 6, Z, nU, nG) -> LY (Y, Z, K): the summer x 16-19 cell per year."""
    return YM[:, sea == 1][:, :, 4].sum(1).reshape(YM.shape[0], YM.shape[3], -1)


def fit_groups(LY, blocks, zones):
    """Tidy rows (zone = block name, cell summer|16-19, inv_nu / g) of each block's fit on all years: the same Newton-refined
    argmax2 as tail_cells' per-zone rows (value only; no se)."""
    rows = []
    for b in blocks:
        u, g = tc.argmax2(LY[:, list(b)].sum((0, 1)).reshape(len(tc.U), len(tc.G)))
        rows += [dict(zone=name(b, zones), cell="summer|16-19", parameter=p, value=float(v)) for p, v in (("inv_nu", u), ("g", g))]
    return pd.DataFrame(rows)


def main():
    assert NAME == "ercot"
    zones = list(ZONES)
    df = load_errors()
    t = df.pivot(index="t", columns="zone", values="error")[zones].dropna().index
    L, cy, cm, _ = tc.cluster_loglik(standardised(df)[0], t)
    L[~np.isfinite(L)] = tc.NEG
    sea = np.array([tc.SEASONS.index(pr.SEASON[m]) for m in range(1, 13)])
    YM = tc.month_sums(L, cy, cm)
    LY = summer_cell(YM, sea)
    del YM
    summ = sea[cm - 1] == 1
    Lc, Wc = L[summ][:, 4], boot_weights(cm)[:, summ]
    del L
    A = adjacency(zones)
    path = greedy_path(Lc, Wc, A)
    blocks = sorted({b for p, *_ in path for b in p})
    H = block_scores(LY, blocks)
    ref = cv_by_year(H, blocks, path[0][0])
    rows = []
    for k, (part, mg, W, p) in enumerate(path):
        d, se = paired(cv_by_year(H, blocks, part) - ref)
        rows.append(dict(step=k, merged="" if mg is None else name(mg[0], zones) + " + " + name(mg[1], zones), wald=W, p=p,
                         n_regions=len(part), partition=pstr(part, zones), d_vs_perzone=d, se=se))
    tab = pd.DataFrame(rows)
    tab.to_parquet(PARAMS_DIR / "tail_regions.parquet")
    lines = ["", "## Regions sharing a shape (ERCOT, summer|16-19, greedy merge of adjacent zones)", "",
             f"Zones adjacent if a Texas2k branch joins them; at each step the adjacent pair of regions with the smallest 2-df Wald "
             f"statistic for equal (1/nu, g) (week bootstrap, B = {tc.B}) is merged and refitted. CV: leave-one-year-out held-out "
             f"log-lik over {LY.shape[0]} season-years, difference from per-zone (positive = better), se paired by year. "
             "The path is chosen from the same data, so the CV is optimistic.", "",
             "| step | merged | Wald p | regions | CV vs per-zone | se |", "|---|---|---|---|---|---|"]
    lines += [f"| {r.step} | {r.merged or 'per-zone'} | {'' if np.isnan(r.p) else f'{r.p:.3f}'} | {r.n_regions} | {r.d_vs_perzone:.1f} | {r.se:.1f} |"
              for r in tab.itertuples()]
    f = PARAMS_DIR / "tail_cells_summary.md"
    s = f.read_text() if f.exists() else ""
    f.write_text(s.split("\n\n## Regions sharing a shape")[0].rstrip("\n") + "\n" + "\n".join(lines) + "\n")
    print("\n".join(lines))
    ok = tab[(tab.step > 0) & (tab.d_vs_perzone >= 0)]
    if len(ok):
        r = ok.loc[ok.d_vs_perzone.idxmax()]
        fit_groups(LY, path[int(r.step)][0], zones).to_parquet(PARAMS_DIR / "tail_regions_fit.parquet")
        print("region rows written for step", int(r.step), r.partition)


if __name__ == "__main__":
    main()
