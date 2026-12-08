"""Tail shape (u = 1/nu, g) of the Jones-Faddy skew-t per zone x cell (season x 4-h block, month x block), pooled over years.

Errors: raw ISO forecast, actual - forecast, MW, standardised per (zone, season-year, season, 4-h block) by families.standardised (the held-out year in CV is thus
standardised with its own mean and sd, i.e. held-out log-likelihoods assume a known scale).
Stage 1 builds per-cluster log-likelihood surfaces on a (u, g) grid; cluster = (season-year, month, week-of-month k = min((day-1)//7, 3)).
Stage 2 gives the MLE per cell (grid max + one Newton step) with bootstrap se: clusters resampled within calendar month
(se, seed SEED) and whole season-years (se_year, seed SEED + 1).
Stage 3: Wald tests of equality across cells / zones (week bootstrap covariance), leave-one-season-year-out CV of structures
and of target-cell (summer 16-19) estimators.
Stage 4 (NYISO only, `--skip-prob` to omit): P(NYC + LONGIL > t) under the NY base model with per-zone (u, g) replaced, no OPF.

Writes results/<dataset>_params/{tail_cells,tail_wald,tail_cv,tail_prob}.parquet and tail_cells_summary.md.
Select the dataset with DATASET=<name> as in params.py.
"""
import argparse
import time

import numpy as np
import pandas as pd
import scipy.special as sp
import scipy.sparse as sps
import scipy.stats as st

from experiments import period as pr
from experiments.dataset import NAME, PARAMS_DIR, ZONES, load_errors
from experiments.families import standardised
from lmpsens.distributions import _jf_ab, jf_moments

SEED, B = 20261130, 400
CHUNK = 50                       # bootstrap draws per block
PROB_N = 100_000                 # draws for the tail-probability check (seed ny_bootstrap.TAIL_SEED = 20262200)
THR = [1686, 1924, 2161, 2399]   # MW, thresholds on NYC + LONGIL load error
NEG = -1e12
EDGE_FRAC = 0.1                   # a cell is at_edge if its estimate, or more than this share of week-bootstrap draws, sits on the grid edge
WALD_RCOND = 1e-10               # relative singular-value cutoff for the Wald covariance pseudo-inverse
U = np.round(np.arange(0.005, 0.4901, 0.01), 4)     # 1/nu grid; (u, g) with u + |g|/2 >= 0.5 (infinite variance) are skipped
G = np.round(np.arange(-0.40, 0.4001, 0.01), 4)     # g grid
SEASONS = ["spring", "summer", "autumn", "winter"]
BLK = ["0-3", "4-7", "8-11", "12-15", "16-19", "20-23"]
H = len(BLK)
UP = ["WEST", "GENESE", "CENTRL", "NORTH", "MHKVL", "CAPITL"]    # NYISO groupings
DOWN = ["HUDVL", "MILLWD", "DUNWOD", "NYC", "LONGIL"]


# ---------------- stage 1: grid likelihood ----------------
def jf_std_logpdf(x, u, g):
    """log density of the zero-mean unit-variance JF skew-t with 1/nu = u (scalar), skew g (scalar) at x (any shape).
    Equals SkewT(0, 1, 1/u, g).logpdf(x), but takes (a, b) moments once per call, so x can be a whole (T, Z) array."""
    a, b, _, _ = _jf_ab(1 / u, g)
    m, s, _, _ = jf_moments(a, b)
    c = a + b
    t = m + s * x
    r = np.sqrt(c + t * t)
    big = r + np.abs(t)
    small = c / big
    rp, rm = np.where(t >= 0, big, small), np.where(t >= 0, small, big)   # r + t, r - t, without cancellation
    lr = np.log(r)
    logC = (c - 1) * np.log(2) + sp.betaln(a, b) + 0.5 * np.log(c)
    return np.log(s) - logC + (a + 0.5) * (np.log(rp) - lr) + (b + 0.5) * (np.log(rm) - lr)


def feasible(u, g):
    """bool: (u, g) gives a skew-t with finite variance and both tail parameters positive."""
    return (np.abs(g) / 2 < u - 1e-9) & (u + np.abs(g) / 2 < 0.5 - 1e-9)


def cluster_loglik(x, t):
    """Per-cluster log-likelihood grid. x (T, Z) standardised, t (T,) times -> L (C, 6, Z, nU, nG) (-inf infeasible),
    cluster years cy (C,), months cm (C,), obs counts nobs (C, 6)."""
    h = t.hour.to_numpy() // 4
    wk = np.minimum((t.day.to_numpy() - 1) // 7, 3)
    kc, kuniq = pd.factorize(pd.MultiIndex.from_arrays([pr.season_year(t), t.month.to_numpy(), wk]), sort=True)
    C, Z = len(kuniq), x.shape[1]
    idx = kc * H + h
    L = np.full((C, H, Z, len(U), len(G)), -np.inf)
    onehot = sps.csr_matrix((np.ones(len(idx)), (idx, np.arange(len(idx)))), shape=(C * H, len(idx)))   # (C H, T)
    for i, u in enumerate(U):
        for j, g in enumerate(G):
            if feasible(u, g):
                L[:, :, :, i, j] = (onehot @ jf_std_logpdf(x, u, g)).reshape(C, H, Z)
    nobs = np.bincount(idx, minlength=C * H).reshape(C, H)
    cy, cm, _ = (np.array(kuniq.get_level_values(k)) for k in range(3))
    return L, cy, cm, nobs


# ---------------- stage 2: MLE and bootstrap ----------------
def argmax2(S):
    """(u, g) maximising S (..., nU, nG): grid max refined by one Newton step on central differences (clipped to
    +-1 step; grid point if at an edge, next to an infeasible point or not concave). Returns two (...,) arrays."""
    nU, nG = S.shape[-2:]
    sh = S.shape[:-2]
    F = S.reshape(-1, nU, nG)
    i, j = np.unravel_index(F.reshape(len(F), -1).argmax(1), (nU, nG))
    ic, jc = np.clip(i, 1, nU - 2), np.clip(j, 1, nG - 2)
    n = np.arange(len(F))
    v = lambda a, b: F[n, ic + a, jc + b]
    l0 = v(0, 0)
    Lu, Lg = (v(1, 0) - v(-1, 0)) / 2, (v(0, 1) - v(0, -1)) / 2
    Luu, Lgg = v(1, 0) - 2 * l0 + v(-1, 0), v(0, 1) - 2 * l0 + v(0, -1)
    Lug = (v(1, 1) - v(1, -1) - v(-1, 1) + v(-1, -1)) / 4
    nb = np.stack([v(a, b) for a in (-1, 0, 1) for b in (-1, 0, 1)])
    det = Luu * Lgg - Lug**2
    ok = (i == ic) & (j == jc) & (nb > NEG / 2).all(0) & (Luu < 0) & (det > 0)
    du = np.clip(np.where(ok, -(Lgg * Lu - Lug * Lg) / np.where(ok, det, 1), 0), -1, 1)
    dg = np.clip(np.where(ok, -(Luu * Lg - Lug * Lu) / np.where(ok, det, 1), 0), -1, 1)
    return (U[i] + du * (U[1] - U[0])).reshape(sh), (G[j] + dg * (G[1] - G[0])).reshape(sh)


_FEAS = feasible(U[:, None], G[None, :])                                         # (nU, nG)
ULO = np.array([U[f.argmax()] if f.any() else np.nan for f in _FEAS.T])         # lowest / highest feasible u per g grid point
UHI = np.array([U[::-1][f[::-1].argmax()] if f.any() else np.nan for f in _FEAS.T])


def edge_mask(u, g):
    """bool, shape of u: estimate (u, g) sits at the lowest or highest feasible u grid point for its g, or at |g| = max(G).
    Newton steps never leave the interior, so edge estimates are exact grid points."""
    j = np.clip(np.rint((g - G[0]) / (G[1] - G[0])).astype(int), 0, len(G) - 1)
    return (u <= ULO[j] + 1e-6) | (u >= UHI[j] - 1e-6) | (np.abs(g) >= G[-1] - 1e-6)


def define_cells(sea_of_m):
    """name -> (month mask (12,), block mask (6,)) for all, season, season x block, block, month x block, not-summer 16-19."""
    ones12, ones6 = np.ones(12, bool), np.ones(H, bool)
    cells = {"all": (ones12, ones6)}
    for s, sn in enumerate(SEASONS):
        cells[f"{sn}|all"] = (sea_of_m == s, ones6)
        for h in range(H):
            cells[f"{sn}|{BLK[h]}"] = (sea_of_m == s, np.arange(H) == h)
    for h in range(H):
        cells[f"all|{BLK[h]}"] = (ones12, np.arange(H) == h)
        for m in range(12):
            cells[f"m{m + 1:02d}|{BLK[h]}"] = (np.arange(12) == m, np.arange(H) == h)
    cells["notsummer|16-19"] = (sea_of_m != 1, np.arange(H) == 4)
    return cells


def cell_sums(Mx, cells):
    """Mx (..., 12, 6, Z, nU, nG) -> (..., ncells, Z, nU, nG): log-likelihood summed over each cell's months and blocks."""
    return np.stack([Mx[..., m, :, :, :, :][..., b, :, :, :].sum((-5, -4)) for m, b in cells.values()], -4)


def month_sums(L, cy, cm):
    """L (C, 6, Z, nU, nG) -> YM (Y, 12, 6, Z, nU, nG) per season-year and calendar month, nYM (Y, 12, 6) counts omitted."""
    years = np.unique(cy)
    YM = np.zeros((len(years), 12) + L.shape[1:])
    np.add.at(YM, (np.searchsorted(years, cy), cm - 1), L)
    return YM


def bootstrap(L, YM, cm, cells, seed):
    """Bootstrap MLEs (u, g) each (B, ncells, Z): clusters resampled within calendar month (week bootstrap), and whole
    season-years (year bootstrap, seed + 1)."""
    C, _, Z, nU, nG = L.shape
    Y = YM.shape[0]
    rng = np.random.default_rng(seed)
    Wc = np.zeros((B, C))
    for m in range(1, 13):
        ix = np.flatnonzero(cm == m)
        Wc[:, ix] = rng.multinomial(len(ix), np.full(len(ix), 1 / len(ix)), size=B)
    Wy = np.random.default_rng(seed + 1).multinomial(Y, np.full(Y, 1 / Y), size=B).astype(float)
    out = {k: np.empty((B, len(cells), Z)) for k in ("uw", "gw", "uy", "gy")}
    out |= {k: np.empty((B, len(cells))) for k in ("uwA", "gwA", "uyA", "gyA")}
    for lo in range(0, B, CHUNK):                                                      # draws in chunks to bound memory
        sl = slice(lo, min(lo + CHUNK, B))
        n = sl.stop - sl.start
        Mall, Yall = 0, 0                                                              # all-zone log-likelihood sums
        for z in range(Z):
            Lz = L[:, :, z].reshape(C, H, -1)
            Mb = np.zeros((n, 12, H, nU * nG))
            for m in range(12):
                ix = np.flatnonzero(cm == m + 1)
                Mb[:, m] = np.einsum("bc,chk->bhk", Wc[sl][:, ix], Lz[ix])
            out["uw"][sl, :, z], out["gw"][sl, :, z] = argmax2(cell_sums(Mb.reshape(n, 12, H, 1, nU, nG), cells)[:, :, 0])
            Mall = Mall + Mb
            My = np.einsum("by,ymhk->bmhk", Wy[sl], YM[:, :, :, z].reshape(Y, 12, H, -1))
            Yall = Yall + My
            out["uy"][sl, :, z], out["gy"][sl, :, z] = argmax2(cell_sums(My.reshape(n, 12, H, 1, nU, nG), cells)[:, :, 0])
        for k, M in (("w", Mall), ("y", Yall)):
            out[f"u{k}A"][sl], out[f"g{k}A"][sl] = argmax2(cell_sums(M.reshape(n, 12, H, 1, nU, nG), cells)[:, :, 0])
    return out


# ---------------- stage 3: Wald tests, CV ----------------
def wald(est, bw, names, zones, cellz, params, edge):
    """Wald chi2 of equality of params over the (cell, zone) list with the week-bootstrap covariance, after dropping
    at-edge cells (edge (ncells, Z) bool). Uses the pseudo-inverse of A V A^T (singular values below WALD_RCOND * max
    dropped) and df = rank. Returns dict W, df, p, cond (largest / smallest kept singular value), rank, k, k_drop; NaN W if < 2 cells remain.
    est[p] (ncells, Z) point estimates, bw[p] (B, ncells, Z) bootstrap draws."""
    k_all = len(cellz)
    cellz = [(c, z) for c, z in cellz if not edge[names.index(c), zones.index(z)]]
    k = len(cellz)
    out = dict(W=np.nan, df=0, p=np.nan, cond=np.nan, rank=0, k=k, k_drop=k_all - k)
    if k < 2:
        return out
    th = np.concatenate([[est[p][names.index(c), zones.index(z)] for c, z in cellz] for p in params])
    Tb = np.concatenate([np.stack([bw[p][:, names.index(c), zones.index(z)] for c, z in cellz], 1) for p in params], 1)
    A = []
    for q in range(len(params)):
        for i in range(1, k):
            r = np.zeros(len(th)); r[q * k] = -1; r[q * k + i] = 1; A.append(r)
    A = np.array(A)
    d = A @ th
    V = A @ np.cov(Tb, rowvar=False) @ A.T
    sv = np.linalg.svd(V, compute_uv=False)
    rank = int((sv > WALD_RCOND * sv[0]).sum())
    W = d @ np.linalg.pinv(V, rcond=WALD_RCOND, hermitian=True) @ d
    return dict(W=W, df=rank, p=st.chi2.sf(W, rank), cond=sv[0] / sv[rank - 1], rank=rank, k=k, k_drop=k_all - k)


def wald_table(est, bw, names, zones, edge):
    """Tidy table (zone, test, param, W, df, p, cond, rank, k, k_drop): within-zone tests across seasons / blocks / months,
    and across zone groups. est / bw / edge carry the shared all-zone fit as column Z (zone "ALL"), tested like a zone."""
    rows = []
    zall = zones + ["ALL"]
    for z in zall:
        tests = {
            "seasons @16-19": [(f"{s}|16-19", z) for s in SEASONS],
            "summer vs rest @16-19": [("summer|16-19", z), ("notsummer|16-19", z)],
            "blocks @summer": [(f"summer|{h}", z) for h in BLK],
            "months @16-19": [(f"m{m:02d}|16-19", z) for m in range(1, 13)],
            "summer months @16-19": [(f"m{m:02d}|16-19", z) for m in (6, 7, 8)],
            "season x block": [(f"{s}|{h}", z) for s in SEASONS for h in BLK],
        }
        for tn, cz in tests.items():
            for ps in (["inv_nu"], ["g"]):
                rows.append(dict(zone=z, test=tn, param="+".join(ps), **wald(est, bw, names, zall, cz, ps, edge)))
    groups = [("all zones", zones)]
    if all(z in zones for z in UP + DOWN):                                              # NYISO groupings
        groups += [("upstate A-F", UP), ("downstate G-K", DOWN), ("NYC,LONGIL", ["NYC", "LONGIL"])]
    for gname, zl in groups:
        if len(zl) < 2:
            continue
        for cell in ("summer|16-19", "summer|all", "all"):
            for ps in (["inv_nu"], ["g"]):
                rows.append(dict(zone=gname, test=f"zones equal @{cell}", param=ps[0],
                                 **wald(est, bw, names, zall, [(cell, z) for z in zl], ps, edge)))
    return pd.DataFrame(rows)


def cv_tables(YM, zones, sea):
    """Leave-one-season-year-out held-out log-likelihood (sum over years). Returns tidy tables
    structures (zone, structure, d_loglik vs const, se) and target (estimator, zone, d_loglik vs summer|16-19 / own, se)."""
    Y, Z = YM.shape[0], YM.shape[3]
    YM = YM.reshape(Y, 12, H, Z, -1)
    TOT = YM.sum(0)
    blk = np.arange(H)
    struct = {"const": np.zeros((12, H), int), "summer/rest": np.repeat((sea == 1)[:, None], H, 1).astype(int),
              "season": np.repeat(sea[:, None], H, 1), "block": np.repeat(blk[None], 12, 0),
              "summer16-19/rest": ((sea == 1)[:, None] & (blk == 4)[None]).astype(int),
              "season x block": sea[:, None] * H + blk[None], "month x block": np.arange(12)[:, None] * H + blk[None]}
    cv = {k: np.zeros((Y, Z)) for k in struct}
    for y in range(Y):
        tr = TOT - YM[y]
        for k, lab in struct.items():
            for gi in np.unique(lab):
                msk = lab == gi
                j = tr[msk].sum(0).argmax(-1)                                      # (Z,)
                cv[k][y] += np.take_along_axis(YM[y][msk].sum(0), j[:, None], -1)[:, 0]
    rows = []
    for k in struct:
        dlt = cv[k] - cv["const"]
        rows += [dict(zone=zones[z], structure=k, d_loglik=dlt[:, z].sum(), se=dlt[:, z].std(ddof=1) * np.sqrt(Y)) for z in range(Z)]
        rows.append(dict(zone="sum", structure=k, d_loglik=dlt.sum(), se=dlt.sum(1).std(ddof=1) * np.sqrt(Y)))
    cvw = pd.DataFrame(rows)

    ms, m16 = sea == 1, blk == 4
    zi = {z: i for i, z in enumerate(zones)}
    grp = {"own": {z: [z] for z in zones}, "all zones": {z: zones for z in zones}}
    if all(z in zi for z in UP + DOWN):                                             # NYISO groupings
        upd = {z: (UP if z in UP else DOWN) for z in zones}
        ghi = {z: (UP if z in UP else (["NYC", "LONGIL"] if z in ("NYC", "LONGIL") else ["HUDVL", "MILLWD", "DUNWOD"])) for z in zones}
        grp = {"own": grp["own"], "up/down": upd, "up/GHI/NYC+LI": ghi, "all zones": grp["all zones"]}
    cellsel = {"all": (np.ones(12, bool), np.ones(H, bool)), "all|16-19": (np.ones(12, bool), m16),
               "summer|all": (ms, np.ones(H, bool)), "summer|16-19": (ms, m16), "summer|12-23": (ms, blk >= 3)}
    tcv = {}
    for y in range(Y):
        tr = TOT - YM[y]
        held = YM[y][ms][:, m16].sum((0, 1))                                        # (Z, K)
        for cn_, (mm, hh) in cellsel.items():
            trc = tr[mm][:, hh].sum((0, 1))                                          # (Z, K)
            for gn, gmap in grp.items():
                v = tcv.setdefault(f"{cn_} / {gn}", np.zeros((Y, Z)))
                for z in zones:
                    v[y, zi[z]] += held[zi[z], trc[[zi[q] for q in gmap[z]]].sum(0).argmax()]
        v = tcv.setdefault("month|16-19 / own", np.zeros((Y, Z)))                    # Jun, Jul, Aug each own fit, own zone
        for m in (5, 6, 7):
            j = tr[m, 4].argmax(-1)
            v[y] += np.take_along_axis(YM[y][m, 4], j[:, None], -1)[:, 0]
    ref = tcv["summer|16-19 / own"]
    show = [z for z in ("NYC", "LONGIL") if z in zi]
    trows = []
    for k, v in tcv.items():
        dl = v - ref
        trows += [dict(estimator=k, zone=zz, d_loglik=dl[:, zi[zz]].sum(), se=dl[:, zi[zz]].std(ddof=1) * np.sqrt(Y)) for zz in show]
        trows.append(dict(estimator=k, zone="sum", d_loglik=dl.sum(), se=dl.sum(1).std(ddof=1) * np.sqrt(Y)))
    return cvw, pd.DataFrame(trows)


# ---------------- stage 4: downstate tail probabilities (NYISO) ----------------
def tail_prob(cells_tidy, n):
    """P(NYC + LONGIL > t) (t in THR, MW) under the NY base model with per-zone shapes replaced, no OPF. Returns tidy-wide
    DataFrame, one row per variant: sd, skew of D, P>t and binomial se>t, seconds."""
    from experiments import case118_nested as cn
    from experiments import grid_cases as gc
    from experiments import ny_bootstrap as nb
    c, net, zone_all = gc.load_network("ny")
    fam = pd.read_parquet(PARAMS_DIR / "fits_families.parquet")
    fam = fam[fam.family == "skewt"].set_index("zone")

    def shapes(cell, with_g):
        v = cells_tidy[cells_tidy.cell == cell].pivot(index="zone", columns="parameter", values="value")
        return v.inv_nu, (v.g if with_g else 0 * v.g)

    variants = {"current (pooled nu, g=0; ny_bootstrap)": None, "pooled nu, pooled g": (1 / fam.nu, fam.g),
                "summer16-19 u, g=0": shapes("summer|16-19", False), "summer16-19 u, g": shapes("summer|16-19", True)}
    rows = []
    m0 = gc.build_model("ny", "gauss", c, zone_all)
    zones = list(m0["zones"])
    for name, sh in variants.items():
        t0 = time.perf_counter()
        m = dict(m0)
        if sh is not None:
            u, g, _ = cn.clip_shape(sh[0].reindex(zones).to_numpy()[m["zone"]], sh[1].reindex(zones).to_numpy()[m["zone"]])
            m["nu"], m["g"] = 1 / u, g
        zs = nb.model_zone_sums(m, np.random.default_rng(nb.TAIL_SEED), n)
        D = zs[:, zones.index("NYC")] + zs[:, zones.index("LONGIL")]
        r = dict(variant=name, sd=D.std(ddof=1), skew=((D - D.mean())**3).mean() / D.std()**3)
        for th in THR:
            p = (D > th).mean(); r[f"P>{th}"] = p; r[f"se>{th}"] = np.sqrt(p * (1 - p) / n)
        r["sec"] = time.perf_counter() - t0
        rows.append(r)
    return pd.DataFrame(rows)


# ---------------- summary ----------------
def summary(tidy, wt, tc, tp, secs):
    """Markdown lines: summer 16-19 shapes per zone, Wald p-values of zone equality, target-cell CV, tail probabilities."""
    s = tidy[tidy.cell == "summer|16-19"]
    v = s.pivot(index="zone", columns="parameter", values="value")
    e = s.pivot(index="zone", columns="parameter", values="se")
    lines = [f"# Tail shape cells ({NAME})", "",
             f"Raw ISO forecast errors (actual - forecast, MW), standardised per zone, season-year, season, 4-h block. Jones-Faddy skew-t "
             f"u = 1/nu and g by cell, pooled over years; se from week-cluster bootstrap (B = {B}, seed {SEED}). Runtime {secs:.0f} s.", "",
             "## Summer 16-19 (u, g, se)", "", "| zone | u | se(u) | g | se(g) |", "|---|---|---|---|---|"]
    lines += [f"| {z} | {v.inv_nu[z]:.3f} | {e.inv_nu[z]:.3f} | {v.g[z]:.3f} | {e.g[z]:.3f} |" for z in v.index]
    w = wt[wt.test == "zones equal @summer|16-19"]
    lines += ["", "## Wald test, shape equal across zones at summer 16-19", "", "| group | param | W | df | p |", "|---|---|---|---|---|"]
    lines += [f"| {r.zone} | {r.param} | {r.W:.1f} | {r.df} | {r.p:.2g} |" for r in w.itertuples()]
    ed = tidy[(tidy.parameter == "inv_nu") & tidy.at_edge]
    lines += ["", "## At-edge cells (excluded from the Wald tests)", "",
              f"A (zone, cell) is at the edge if its estimate sits at the lowest or highest feasible u grid point for its g (u in [{U[0]}, {U[-1]}], "
              f"u + |g|/2 < 0.5 for finite variance) or at |g| = {G[-1]}, or if more than {EDGE_FRAC:.0%} of the week-bootstrap draws do. "
              f"{len(ed)} of {tidy[tidy.parameter == 'inv_nu'].shape[0]} cells.", "",
              "| zone | cell | u | g | share of draws at edge |", "|---|---|---|---|---|"]
    gv = tidy[tidy.parameter == "g"].set_index(["zone", "cell"]).value
    lines += [f"| {r.zone} | {r.cell} | {r.value:.3f} | {gv[(r.zone, r.cell)]:.3f} | {r.edge_frac:.2f} |" for r in ed.itertuples()]
    lines += ["", "Wald statistics use the pseudo-inverse of the bootstrap covariance (relative singular-value cutoff "
              f"{WALD_RCOND:g}, df = rank); condition number, rank and cells kept / dropped are in tail_wald.parquet.",
              "CV: the held-out season-year is standardised with its own mean and sd, so held-out log-likelihoods assume a known scale."]
    lines += ["", "## Held-out log-likelihood on summer 16-19 relative to own-zone summer|16-19 fit (sum over zones)", "",
              "| estimator | d_loglik | se |", "|---|---|---|"]
    lines += [f"| {r.estimator} | {r.d_loglik:.1f} | {r.se:.1f} |" for r in tc[tc.zone == "sum"].itertuples()]
    if tp is not None:
        lines += ["", f"## P(NYC + LONGIL error > t MW), {PROB_N} draws, seed 20262200", "",
                  "| variant | " + " | ".join(f"P>{t}" for t in THR) + " |", "|---|" + "---|" * len(THR)]
        lines += [f"| {r['variant']} | " + " | ".join(f"{r[f'P>{t}']:.5f} ({r[f'se>{t}']:.5f})" for t in THR) + " |" for _, r in tp.iterrows()]
    return lines


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-prob", action="store_true", help="skip the NYISO downstate tail-probability check")
    ap.add_argument("--n-prob", type=int, default=PROB_N)
    a = ap.parse_args()
    t0 = time.perf_counter()
    PARAMS_DIR.mkdir(parents=True, exist_ok=True)
    zones = list(ZONES)
    df = load_errors()
    t = df.pivot(index="t", columns="zone", values="error")[zones].dropna().index
    L, cy, cm, nobs = cluster_loglik(standardised(df)[0], t)
    L[~np.isfinite(L)] = NEG
    print("grid done", L.shape, f"{time.perf_counter() - t0:.0f} s", flush=True)
    YM = month_sums(L, cy, cm)
    nYM = np.zeros((YM.shape[0], 12, H), int)
    np.add.at(nYM, (np.searchsorted(np.unique(cy), cy), cm - 1), nobs)
    sea = np.array([SEASONS.index(pr.SEASON[m]) for m in range(1, 13)])
    cells = define_cells(sea)
    names = list(cells)
    S = cell_sums(YM.sum(0), cells)
    u_hat, g_hat = argmax2(S)
    n_hat = np.array([nYM.sum(0)[m][:, b].sum() for m, b in cells.values()])
    lmax = S.max((-2, -1))
    bt = bootstrap(L, YM, cm, cells, SEED)
    print("bootstrap done", f"{time.perf_counter() - t0:.0f} s", flush=True)
    rows = []
    for ci, c in enumerate(names):
        for z, zn in enumerate(zones):
            for p, est, bw, by in (("inv_nu", u_hat, bt["uw"], bt["uy"]), ("g", g_hat, bt["gw"], bt["gy"])):
                rows.append(dict(zone=zn, cell=c, parameter=p, value=est[ci, z], se=bw[:, ci, z].std(ddof=1),
                                 se_year=by[:, ci, z].std(ddof=1), n=n_hat[ci], loglik=lmax[ci, z]))
    uA, gA = argmax2(S.sum(1))                                                       # shared all-zone fit, (ncells,)
    lA = S.sum(1).max((-2, -1))
    for ci, c in enumerate(names):
        for p, est, bw, by in (("inv_nu", uA, bt["uwA"], bt["uyA"]), ("g", gA, bt["gwA"], bt["gyA"])):
            rows.append(dict(zone="ALL", cell=c, parameter=p, value=est[ci], se=bw[:, ci].std(ddof=1),
                             se_year=by[:, ci].std(ddof=1), n=n_hat[ci], loglik=lA[ci]))
    ext = lambda a, b: np.concatenate([a, b[..., None]], -1)                         # append the ALL column
    est_u, est_g = ext(u_hat, uA), ext(g_hat, gA)
    bw_u, bw_g = ext(bt["uw"], bt["uwA"]), ext(bt["gw"], bt["gwA"])                  # (B, ncells, Z + 1)
    edge_est = edge_mask(est_u, est_g)                                               # (ncells, Z + 1)
    edge_frac = edge_mask(bw_u, bw_g).mean(0)
    edge = edge_est | (edge_frac > EDGE_FRAC)
    zn_all = zones + ["ALL"]
    tidy = pd.DataFrame(rows)
    tidy["at_edge"] = [edge[names.index(c), zn_all.index(z)] for z, c in zip(tidy.zone, tidy.cell)]
    tidy["edge_est"] = [edge_est[names.index(c), zn_all.index(z)] for z, c in zip(tidy.zone, tidy.cell)]
    tidy["edge_frac"] = [edge_frac[names.index(c), zn_all.index(z)] for z, c in zip(tidy.zone, tidy.cell)]
    tidy.to_parquet(PARAMS_DIR / "tail_cells.parquet")
    wt = wald_table({"inv_nu": est_u, "g": est_g}, {"inv_nu": bw_u, "g": bw_g}, names, zones, edge)
    wt.to_parquet(PARAMS_DIR / "tail_wald.parquet")
    del L
    cvw, tc = cv_tables(YM, zones, sea)
    pd.concat([cvw.assign(table="structures"), tc.rename(columns={"estimator": "structure"}).assign(table="target")]
              ).to_parquet(PARAMS_DIR / "tail_cv.parquet")
    tp = None
    if NAME == "nyiso" and not a.skip_prob:
        tp = tail_prob(tidy[tidy.zone != "ALL"], a.n_prob)
        tp.to_parquet(PARAMS_DIR / "tail_prob.parquet")
    (PARAMS_DIR / "tail_cells_summary.md").write_text("\n".join(summary(tidy, wt, tc, tp, time.perf_counter() - t0)) + "\n")
    print("done", f"{time.perf_counter() - t0:.0f} s")


if __name__ == "__main__":
    main()
