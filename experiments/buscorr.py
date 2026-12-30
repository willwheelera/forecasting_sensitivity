"""Bus-level forecast-error correlation for the NY and Texas2k cases, fitted to observed zone correlations.

Model (lmpsens.buscorr): loaded buses i (Pd > 0, MW) at their substation coordinates; sd_i = s_z L_i sqrt(1 + kappa/L_i)
(MW), rho_ij = c(d_ij) a_i a_j, a_i^2 = 1 / (1 + kappa / L_i), c(d) = w + (1 - w) r(d / ell), d chordal km. A zone error
is the sum of its buses' errors. The correlation parameters (ell km, kappa MW, w) are fitted by weighted least squares
of the implied zone correlations on the observed ones; the zone scales s_z then reproduce the observed zone sd / load.

Targets (raw ISO day-ahead forecast errors): results/<dataset>_params/params.parquet, grouping season, period summer,
block 16-19 (hours 16-19): per zone pair, the mean over season-years of the within-cell correlation rho; se_year = sd
over years / sqrt(n years) (weights), se_cell = sqrt(sum se^2) / n (sampling only, reported). Zone sd fraction =
exp(mean over years of log_s), log_s = log(sd / load).
--target pooled (outputs in results/<case>_buscorr_pooled/): per year and pair, the equal-weight mean of rho over the
4 seasons x 6 hour blocks (block "all" excluded: it is not de-trended by hour). Each cell's rho is computed after
removing that cell's bias and scale, so this is the correlation of errors standardised per (year, season, block) cell
and pooled, up to cell-size weighting. Years without all 24 cells for a pair are dropped for that pair. Then mean and
se_year over years as above; zone sd fraction pooled the same way from log_s (it does not affect the rho fit).
Cases: ny = lmpsens.matpower NY_ONPEAK (UW PERFORM NY 2019 on-peak), zones and lat/lon from
data/UW_PERFORM_NY/bus_zones.csv, NYISO targets; texas2k = TEXAS2K file loads (texas2k_operating_point keeps these
loads), zones and substation lat/lon from data/Texas2k_series2025/bus_zones.csv (data_prep/texas2k_bus_coords.py),
ERCOT targets.

Variants (VARIANTS, EXTRA): free parameters and shape r. The chosen variant is picked among CONTENDERS (all have
kappa > 0; kappa = 0 makes R = C singular for co-located buses, e.g. two buses at one substation; "exp" is a reference
fit only) by leave-one-year-out (LOYO) loss: the fewest-parameter contender whose mean LOYO loss is within one paired
se (over years) of the lowest; ties in parameter count go to the lower loss (see choose). Leave-one-zone-out (LOZO:
drop a zone's pairs, refit from the full-data fit, predict them) is reported but not used (few zones). Parameter se: least squares
(Gauss-Newton, scaled by max(1, chi2/dof); pairs treated as independent) and the leave-one-zone-out jackknife (pairs
share zones, so this is the honest one). Parameters fitted at a bound are flagged (at_bound) and get no se.
Leave-out schemes for CONTENDERS: LOYO (the choice; leave one
year out: fit the other years' mean, predict the held-out year, standardised by the single-year sd of the others),
LOPO (reported; leave one pair out, standardised by se_year; pairs share zones, so optimistic) and LOCO (reported; pooled target only:
leave one season x block cell out: fit the pooled mean of the other 23 cells, predict the held-out cell's year mean,
standardised by its se_year; the loss includes real time variation of rho). Refits start from the full fit.

Richer variants (EXTRA; eligible for the choice when in CONTENDERS, e.g. ns_exp_size): Gaussian, Matern 5/2, generalised Cauchy,
two-scale mixtures (exp + exp, exp + Gaussian), and the Paciorek-Schervish nonstationary exponential with a per-zone
length scale interpolated to buses (inverse-squared-distance weights to load-weighted zone centroids), kappa common
(sharez variants: kappa fixed at the exp_size value; per-zone kappa, ns_exp_sizez, is unidentified and runs only with --unidentified). summary.md gets a comparison
table (n params, chi2/dof, rms resid, CV, min eigenvalue of the bus R).

Writes results/<case>_buscorr_pooled/ (default target; results/<case>_buscorr/ for summer1619): summary.md, params.parquet (variant, param, value, at_bound, se_ls, se_jk; per-zone
parameters as ell[ZONE], kappa[ZONE]), pairs.parquet
(variant, pair, km, observed, se_year, se_cell, implied; all variants), cv.parquet (variant, zone, loss),
cv_schemes.parquet (variant, scheme LOZO / LOYO / LOPO / LOCO, fold, loss),
zones.parquet, bus.parquet
(chosen variant: bus, zone, lat, lon, load_mw, sd_mw, a).

--frac (run_frac): fractional local noise, e_i = s_z L_i (sqrt(1 - nug) x_i + sqrt(nug) eps_i), variants FRAC, all
contenders for the LOYO rule, plus a profile over fixed nug (NUG_PROFILE) for PROFILED; writes results/<case>_buscorr_frac/
(summary.md, params, pairs, cv_schemes, profile, zones, bus parquet).
--local (run_local, after --frac): kernel (1 - nug) [p e^(-d/ell_s) + (1 - p) c_long], c_long the chosen --frac variant's
form, profiled over ell_s x p (ELL_S, P_LOCAL); the delta chi2 <= 4 set is the equal-fit family; adds
local_family.parquet and a summary.md section.
--adopt (run_adopt, after --frac): the adopted variant ADOPTED[case] refitted at each fixed nug in ADOPT_NUG (central
nug 0.5, interval [0.3, 0.7], tangent points 0.49 / 0.51) and free; writes results/<case>_buscorr_frac/adopted.parquet
(variant, nug, fixed, param, value, chi2, dof, dchi2, flat), read by experiments/grid_cases.

Run:  uv run python experiments/buscorr.py [--case ny texas2k] [--target pooled|summer1619|winter1619] [--frac | --local | --adopt]
"""

import os

os.environ.setdefault("OMP_NUM_THREADS", "4")

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

from lmpsens import buscorr as bc
from lmpsens.matpower import NY_ONPEAK, TEXAS2K, read_matpower

ROOT = Path(__file__).resolve().parents[1]
CASES = {"ny": (NY_ONPEAK, ROOT / "data" / "UW_PERFORM_NY" / "bus_zones.csv", "nyiso"),
         "texas2k": (TEXAS2K, ROOT / "data" / "Texas2k_series2025" / "bus_zones.csv", "ercot")}
CELL = dict(grouping="season", period="summer", block="16-19")
VARIANTS = {"exp": (("ell",), "exponential"),
            "exp_size": (("ell", "kappa"), "exponential"),
            "matern32_size": (("ell", "kappa"), "matern32"),
            "exp_size_floor": (("ell", "kappa", "w"), "exponential")}
# Richer variants, compared only (not eligible for the choice): extra shapes and the nonstationary exponential with
# per-zone length scale ell_z (ellz), kappa common or per zone (kappaz).
EXTRA = {"gauss_size": (("ell", "kappa"), "gaussian"),
         "matern52_size": (("ell", "kappa"), "matern52"),
         "cauchy_size": (("ell", "beta", "kappa"), "cauchy"),
         "exp2_size": (("ell", "ell2", "p", "kappa"), "exp2"),
         "exp_gauss_size": (("ell", "ell2", "p", "kappa"), "exp_gauss"),
         "ns_exp_size": (("ellz", "kappa"), "ns_exp"),
         # zone shared fraction beta: smooth error sqrt(beta) u + sqrt(1 - beta) v, v independent between zones
         "exp_share": (("ell", "kappa", "share"), "exponential"),
         "exp_sharez": (("ell", "sharez"), "exponential"),
         "matern52_sharez": (("ell", "sharez"), "matern52")}
# kappa is confounded with per-zone beta (zone corr depends on sqrt(beta_A) (1 + kappa L_A / Q_AA)^(-1/2)), so these
# variants hold kappa at the exp_size fitted value.
KAPPA_FIXED = ("exp_sharez", "matern52_sharez")
# Per-zone ell and kappa: unidentified (NY chi2/dof 0.28 with jac cond 6.6e7, TX jac cond 2.2e8; NY fit 624 s), so
# run only with --unidentified.
UNIDENTIFIED = {"ns_exp_sizez": (("ellz", "kappaz"), "ns_exp")}
ALL = {**VARIANTS, **EXTRA}
# NY only: MHKVL against the rest of the network, piecewise-constant ell (and kappa) per group, nonstationary kernel.
GROUP_ZONE = "MHKVL"
EIG_FLAG = 1e-3  # min eigenvalue of the bus R below which a variant is flagged near-singular
GROUPED = {"ns_exp_mhkvl": (("ellz", "kappaz"), "ns_exp"),
           "ns_exp_mhkvl_k": (("ellz", "kappa"), "ns_exp")}
SHARE0 = 0.7  # start for the zone shared fraction
NS_SEED, NS_STARTS, NS_JITTER = 20261125, 2, 0.5  # random starts for per-zone fits: log values + 0.5 N(0, 1)


SEASONS = ("winter", "spring", "summer", "autumn")
BLOCKS = ("0-3", "4-7", "8-11", "12-15", "16-19", "20-23")  # not "all": that cell is not de-trended by hour
TARGETS = ("summer1619", "winter1619", "pooled")
TARGET_PERIOD = {"summer1619": "summer", "winter1619": "winter"}      # season-cell targets: the season of the 16-19 cell
TARGET_SUFFIX = {"pooled": "", "summer1619": "_s1619", "winter1619": "_w1619"}   # results/<case>_buscorr_frac<suffix>/
# Variants scored by the extra leave-out schemes (LOYO, LOPO, LOCO); others get "-" there.
CONTENDERS = ("exp_size", "exp_share", "exp_sharez", "matern52_sharez", "ns_exp_size")


def pool_cells(p, parameter):
    """One parameter in the 24 season x block cells (grouping season; block "all" excluded), per (year, zone):
    value and se DataFrames, index (year, zone), columns (period, block) in SEASONS x BLOCKS order, keeping only
    rows with all 24 cells; and the number of (year, zone) rows dropped as incomplete."""
    q = p[(p.grouping == "season") & (p.parameter == parameter) & p.block.isin(BLOCKS) & p.period.isin(SEASONS)]
    cols = pd.MultiIndex.from_product([SEASONS, BLOCKS], names=["period", "block"])
    assert not q.duplicated(["year", "zone", "period", "block"]).any(), "duplicate (year, zone, season, block) rows"
    v, s = (q.pivot(index=["year", "zone"], columns=["period", "block"], values=c).reindex(columns=cols)
            for c in ("value", "se"))
    full = v.notna().all(axis=1)
    return v[full], s.reindex(v.index)[full], int((~full).sum())


def year_summary(v, s):
    """Per-zone (pair) target from per-(year, zone) values v and sampling se s (Series, index (year, zone)):
    DataFrame observed = mean over years, se_year = sd over years / sqrt(n), se_cell = sqrt(sum s^2) / n, n_years."""
    g = pd.DataFrame(dict(v=v, s2=s**2)).groupby(level="zone")
    r = pd.DataFrame(dict(observed=g.v.mean(), n_years=g.v.size()))
    r["se_cell"] = np.sqrt(g.s2.sum()) / r.n_years
    r["se_year"] = g.v.std() / np.sqrt(r.n_years)
    return r


def read_params(dataset):
    """results/<dataset>_params/params.parquet (raw ISO day-ahead forecast-error parameters per cell)."""
    return pd.read_parquet(ROOT / "results" / f"{dataset}_params" / "params.parquet")


def targets(dataset, target="summer1619"):
    """build_targets of read_params(dataset)."""
    return build_targets(read_params(dataset), target)


def build_targets(p, target="summer1619"):
    """Observed zone-pair correlations from a params frame p (grouping, period, year, block, zone, parameter, value,
    se; raw ISO day-ahead forecast errors). target summer1619: the season summer, block 16-19 cell, per year. target pooled: per year, the
    equal-weight mean of rho over the 24 season x block cells (years without all 24 cells for a pair dropped);
    each cell's rho is computed after removing that cell's bias and scale, so this is the correlation of errors
    standardised per (year, season, block) cell and pooled, up to cell-size weighting.
    Returns pairs DataFrame (pair, a, b, observed, se_year, se_cell, n_years; mean and se over years), zone sd
    fraction Series (sd / load = exp(mean over years of log_s), log_s pooled over the 24 cells for pooled; it
    does not affect the rho fit), and dict: Y DataFrame (years, pairs) per-year rho (NaN where missing), cells
    (24, n years, P) per-cell rho (NaN for a pair's incomplete years; pooled only, else None), cell labels, dropped
    (year, pair) rows."""
    if target in TARGET_PERIOD:
        q = p[(p.grouping == CELL["grouping"]) & (p.period == TARGET_PERIOD[target]) & (p.block == CELL["block"])]
        rq = q[q.parameter == "rho"].set_index(["year", "zone"])
        v, s = rq.value, rq.se
        ls = q[q.parameter == "log_s"].set_index(["year", "zone"]).value
        cells, labels, dropped = None, None, 0
    else:
        cv, cs, dropped = pool_cells(p, "rho")
        v, s = cv.mean(axis=1), np.sqrt((cs**2).sum(axis=1)) / cv.shape[1]
        ls = pool_cells(p, "log_s")[0].mean(axis=1)
        labels = [f"{a} {b}" for a, b in cv.columns]
    r = year_summary(v, s)
    ab = r.index.str.split("|")
    r["a"], r["b"] = ab.str[0], ab.str[1]
    frac = np.exp(ls.groupby(level="zone").mean())
    Y = v.unstack("zone").reindex(columns=r.index)
    if target not in TARGET_PERIOD:  # (24, years, P), NaN for a pair's incomplete years
        cells = np.stack([cv[c].unstack("zone").reindex(index=Y.index, columns=r.index).to_numpy()
                          for c in cv.columns])
    return r.reset_index(names="pair"), frac, dict(Y=Y, cells=cells, labels=labels, dropped=dropped)


def loyo_folds(Y):
    """Leave-one-year-out folds from per-year targets Y (n, P) (NaN = missing): per held-out year k, fit target
    y_fit = mean of the other years, se_fit = their sd / sqrt(count); test target the year-k value, scaled by the
    single-year sd of the other years. Returns dict of (n, P) arrays y_fit, se_fit, y_true, scale and bool keep
    (pairs in the fit), test (pairs scored)."""
    Y = np.asarray(Y, float)
    n = len(Y)
    O = np.stack([np.delete(Y, k, 0) for k in range(n)])  # (n, n - 1, P)
    cnt = np.sum(~np.isnan(O), 1)
    sd = np.nanstd(O, 1, ddof=1)
    keep = cnt >= 2
    return dict(y_fit=np.nanmean(O, 1), se_fit=sd / np.sqrt(cnt), y_true=Y, scale=sd, keep=keep,
                test=keep & ~np.isnan(Y))


def lopo_folds(y, se):
    """Leave-one-pair-out folds (P folds): fit all pairs but p to (y, se), score pair p standardised by se_p.
    Pairs share zones, so the held-out pair's zones are still constrained by the fit: optimistic."""
    P = len(y)
    e = np.eye(P, dtype=bool)
    t = np.broadcast_to(y, (P, P))
    s = np.broadcast_to(se, (P, P))
    return dict(y_fit=t, se_fit=s, y_true=t, scale=s, keep=~e, test=e)


def loco_folds(cells):
    """Leave-one-cell-out folds from per-cell targets cells (C, n, P) (NaN for a pair's incomplete years): fit the pooled mean of the
    other C - 1 cells (per-year mean over cells, then mean and sd / sqrt(n) over years); score the held-out cell's
    year-mean rho, scaled by its se_year (sd over years / sqrt(n)). The loss includes real variation of rho across
    seasons and hour blocks, not only sampling error."""
    C, n, P = cells.shape
    m = np.stack([np.delete(cells, c, 0).mean(0) for c in range(C)])  # (C, n, P), NaN where the year is incomplete
    rn = np.sqrt(np.sum(~np.isnan(cells[0]), 0))
    return dict(y_fit=np.nanmean(m, 1), se_fit=np.nanstd(m, 1, ddof=1) / rn, y_true=np.nanmean(cells, 1),
                scale=np.nanstd(cells, 1, ddof=1) / rn, keep=np.ones((C, P), bool), test=np.ones((C, P), bool))


def lozo_folds(y, se, pairs, Z):
    """Leave-one-zone-out folds (Z folds): fit the pairs without zone z to (y, se), score zone z's pairs
    standardised by se. Returns the folds dict of (Z, P) arrays (as loyo_folds)."""
    keep = (pairs[None] != np.arange(Z)[:, None, None]).all(2)  # (Z, P)
    t, s = np.broadcast_to(y, keep.shape), np.broadcast_to(se, keep.shape)
    return dict(y_fit=t, se_fit=s, y_true=t, scale=s, keep=keep, test=~keep)


def lozo_ties(free, groups, Z):
    """(Z,) per-fold tie for leave-one-zone-out: the dropped zone's group if the variant has per-zone parameters and
    the zone is alone in its group (its parameters are then unconstrained by the kept pairs, so they are tied to the
    mean of the other groups' values: geometric for ell and kappa, arithmetic for the shared fraction; otherwise
    they would keep the full-fit value, which saw the dropped pairs), else None."""
    g = np.arange(Z) if groups is None else np.asarray(groups)
    vec = any(n in bc.VECTOR for n in free)
    return [g[z] if vec and (g == g[z]).sum() == 1 else None for z in range(Z)]


def paired_se(c, r):
    """se of the mean paired difference of fold losses c, r (F,): sd(c - r) / sqrt(F); 0 when c is r. Treats folds
    as independent (a lower bound when folds share zones or neighbouring cells)."""
    d = np.asarray(c) - np.asarray(r)
    return float(d.std(ddof=1) / np.sqrt(len(d))) if np.any(d) else 0.0


def refit_folds(km, load, zone, Z, pairs, folds, free, shape, full, M=None, groups=None, fixed=None, cache=None,
                max_nfev=None, ties=None):
    """Score folds (dict of (F, P) arrays from lozo_folds / loyo_folds / lopo_folds / loco_folds): per fold refit to
    y_fit, se_fit on the kept pairs, starting at the full fit, and score
    loss_k = mean over test pairs of ((implied - y_true) / scale)^2.
    fixed: None, one dict for every fold, or a list of F dicts (per-fold values, e.g. kappa from the same fold of
    exp_size). ties: None or (F,) per-fold tie group (lozo_ties). Returns loss (F,) and the F refitted named
    parameter dicts (natural units)."""
    W = bc.zone_matrix(zone, load, Z)
    cache = {} if cache is None else cache
    F = len(folds["keep"])
    fx = fixed if isinstance(fixed, list) else [fixed] * F
    tie = [None] * F if ties is None else ties
    loss, named = np.zeros(F), []
    for k in range(F):  # F refits, each a nonlinear least squares
        kp, ts = folds["keep"][k], folds["test"][k]
        f = bc.fit_bus_corr(km, load, zone, Z, pairs[kp], folds["y_fit"][k][kp], folds["se_fit"][k][kp], free,
                            shape, x0=full["named"], M=M, tie=tie[k], cache=cache, groups=groups, fixed=fx[k],
                            max_nfev=max_nfev)
        q = f["params"]
        G = bc.zone_cov_q(bc.smooth_q(km, W, q, shape, M, cache), W.sum(0), q["kappa"], q["w"], q["share"],
                          q["nug"], (W**2).sum(0))
        pred = bc.zone_corr(G)[pairs[ts, 0], pairs[ts, 1]]
        loss[k] = np.mean(((pred - folds["y_true"][k][ts]) / folds["scale"][k][ts]) ** 2)
        named.append(f["named"] | {"kappa": q["kappa"], "nug": q["nug"]})
    return loss, named


def case_buses(case):
    """Loaded buses of a case: DataFrame bus, zone, lat, lon, load_mw (Pd > 0)."""
    f, zf, _ = CASES[case]
    c = read_matpower(f)
    b = pd.read_csv(zf).set_index("bus").loc[c.bus_ids].reset_index()
    b["load_mw"] = c.pd
    return b[b.load_mw > 0].reset_index(drop=True)


def ns_starts(free, fits, G, base_fit="exp_size"):
    """Starts for per-zone fits (None otherwise): all zones at the base_fit fit (ell, kappa or nug; shared fraction
    beta at SHARE0), plus NS_STARTS seeded jitters by NS_JITTER N(0, 1) of every log value, and of logit beta and
    logit nug (rng seed NS_SEED); beta and nug are first clipped to [0.01, 0.99] so a value at 0 or 1 still moves."""
    if not any(n in bc.VECTOR for n in free):
        return None
    q = fits[base_fit]["params"] | {"share": SHARE0}
    base = {n: np.full(G, q[bc.VECTOR[n]]) if n in bc.VECTOR else q[n] for n in free}
    rng = np.random.default_rng(NS_SEED)

    def jitter(n, v):
        e = NS_JITTER * rng.standard_normal(np.shape(v))
        if bc.VECTOR.get(n, n) in ("share", "nug"):
            v = np.clip(v, 0.01, 0.99)
        return 1 / (1 + (1 / v - 1) * np.exp(-e)) if bc.VECTOR.get(n, n) in ("share", "nug") else v * np.exp(e)
    jit = [{n: jitter(n, v) for n, v in base.items()} for _ in range(NS_STARTS)]
    return [base] + jit


def bus_kw(q, shape, M):
    """bus_model keyword arguments from fitted model parameters q (ns_exp: zone ell interpolated to buses by M)."""
    kw = dict(ell=bc.bus_ell(M, q["ell"]) if shape == "ns_exp" else q["ell"], kappa=q["kappa"], w=q["w"], shape=shape,
              share=q["share"], nug=q.get("nug", 0.0))
    if shape == "cauchy":
        kw["beta"] = q["beta"]
    if shape in ("exp2", "exp_gauss") + tuple(bc.LOCAL):
        kw.update(ell2=q["ell2"], p=q["p"])
    return kw


def choose(cvx):
    """Selection rule on leave-one-year-out (LOYO, the cleanest scheme: independent folds) over the CONTENDERS, which
    are the VARIANTS with kappa > 0 plus the nonstationary and shared-fraction variants: the fewest-parameter
    variant whose mean LOYO loss is within one paired se (over years) of the lowest. Ties in parameter count go to
    the lower LOYO loss. cvx: dict variant -> (loss (F,), n params). LOZO is not used (few zones, noisy); LOPO and
    LOCO are reported only (folds share zones or neighbouring cells)."""
    m = {v: c.mean() for v, (c, _) in cvx.items()}
    best = min(m, key=m.get)
    ok = [v for v, (c, _) in cvx.items()
          if m[v] - m[best] <= paired_se(c, cvx[best][0])]
    return min(ok, key=lambda v: (cvx[v][1], m[v]))


def compare(spec, fits, cv, params, timing, pairs_out, pick, y, se, km, load, zone, Z):
    """Summary lines: comparison table over ALL variants (n params, chi2/dof, rms resid, CV, min eigenvalue of the
    bus R), per-zone parameters of the nonstationary variants, and the worst 5 pairs of the lowest-CV variant."""
    L = ["## Richer correlation models (comparison only)", "",
         "| variant | shape | n params | params | chi2 / dof | chi2/dof | rms resid | CV loss (se vs chosen) | "
         "min eig R | jac cond | fit s |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for v, sp in spec.items():
        free, sh = sp["free"], sp["shape"]
        f, pr = fits[v], params[params.variant == v]
        sc = pr[~pr.param.str.contains(r"\[")]
        ps = [f"{r.param} {r.value:.4g}" + (" (at bound)" if r.at_bound else "") for r in sc.itertuples()]
        for n in free:
            if n in bc.VECTOR:
                x = f["named"][n]
                ps.append(f"{bc.VECTOR[n]}_z {x.min():.3g} to {x.max():.3g} (median {np.median(x):.3g}; "
                          f"{int(f['at_bound'][n].sum())} at bound)")
        eig = (np.linalg.eigvalsh(bc.bus_model(km, load, zone, Z, s0=1.0, **bus_kw(f["params"], sh, sp["M"]))["R"])[0]
               if np.min(f["params"]["kappa"]) > 0 else 0.0)  # kappa = 0: singular (co-located buses)
        d = cv[v] - cv[pick]
        L.append(f"| {v} | {sh} | {len(f['theta'])} | {'; '.join(ps)} | {f['chi2']:.1f} / {f['dof']} | "
                 f"{f['chi2'] / f['dof']:.2f} | {np.sqrt(np.mean((f['implied'] - y) ** 2)):.3f} | "
                 f"{cv[v].mean():.2f} ({d.std(ddof=1) / np.sqrt(Z):.2f}) | {eig:.3g}"
                 f"{' (near-singular)' if eig < EIG_FLAG else ''} | "
                 f"{f['jac_cond']:.2g} | {timing[v]:.1f} |")
    ns = [v for v, sp in spec.items() if sp["shape"] == "ns_exp" and sp["groups"] is None]
    names = spec[ns[0]]["labels"]
    L += ["", "Shapes: cauchy r = (1 + (d/ell)^2)^-beta; exp2 r = p e^(-d/ell) + (1 - p) e^(-d/ell2); exp_gauss "
          "r = p e^(-d/ell) + (1 - p) e^(-(d/ell2)^2); ns_exp the Paciorek-Schervish nonstationary exponential "
          "(2 l_i l_j / (l_i^2 + l_j^2))^(3/2) exp(-sqrt(2) d / sqrt(l_i^2 + l_j^2)), bus length scale "
          "l_i = exp(sum_A M_iA log ell_A), M inverse-squared-distance weights from bus i to the load-weighted zone "
          "centroids (chordal km, floored at 1 km). ns_exp_size: per-zone ell, common kappa. No regularisation. "
          "Per-zone ell and kappa (ns_exp_sizez) was unidentified (NY chi2/dof 0.28 with jac cond 6.6e7, TX jac "
          "cond 2.2e8), so it is not run by default. "
          f"Per-zone fits start from the exp_size fit plus {NS_STARTS} jitters (log values + {NS_JITTER} N(0,1), "
          f"seed {NS_SEED}). In leave-one-zone-out the dropped zone's per-zone parameters are tied to the geometric "
          "mean of the other zones'. min eig R: bus correlation matrix of each variant; jac cond: ratio of largest "
          "to smallest singular value of the interior Jacobian (large = weakly identified combinations); above "
          f"{bc.COND_MAX:.0e} no least-squares se is reported. A parameter within {bc.BOUND_TOL} (fitted scale, log "
          "for scales and kappa) of a bound, or active in the solver, is at bound: no se, not counted in dof. "
          f"Variants with min eig R below {EIG_FLAG} are flagged (near-singular R: co-located buses with kappa "
          "near 0).", "",
          "| zone | " + " | ".join(f"{v} {bc.VECTOR[n]}" for v in ns for n in spec[v]["free"] if n in bc.VECTOR) + " |",
          "|---|" + "---|" * sum(n in bc.VECTOR for v in ns for n in spec[v]["free"])]
    for z, zn in enumerate(names):
        L.append(f"| {zn} | " + " | ".join(
            f"{fits[v]['named'][n][z]:.4g}" + (" (at bound)" if fits[v]["at_bound"][n][z] else "")
            for v in ns for n in spec[v]["free"] if n in bc.VECTOR) + " |")
    grp = [v for v, sp in spec.items() if sp["groups"] is not None]
    if grp:
        gl = spec[grp[0]]["labels"]
        L += ["", f"Two-group variants ({', '.join(grp)}): ns_exp with piecewise-constant ell, ell_{gl[0]} on "
              f"{gl[0]} buses and ell_{gl[1]} elsewhere (no interpolation), kappa per group ({grp[0]}) or common "
              f"({grp[1] if len(grp) > 1 else ''}). In leave-one-zone-out, dropping {gl[0]} ties its group "
              "parameters to the rest's.", "", "| group | " + " | ".join(
                  f"{v} {bc.VECTOR[n]}" for v in grp for n in spec[v]["free"] if n in bc.VECTOR) + " |",
              "|---|" + "---|" * sum(n in bc.VECTOR for v in grp for n in spec[v]["free"])]
        L += [f"| {lab} | " + " | ".join(
            f"{fits[v]['named'][n][g]:.4g}" + (" (at bound)" if fits[v]["at_bound"][n][g] else "")
            for v in grp for n in spec[v]["free"] if n in bc.VECTOR) + " |" for g, lab in enumerate(gl)]
        L += ["", f"chi2 split: pairs involving {gl[0]} against the rest.", "",
              f"| variant | chi2 pairs with {gl[0]} (n) | chi2 other pairs (n) |", "|---|---|---|"]
        for v in ["exp_size", *grp]:
            d = pairs_out[pairs_out.variant == v]
            c = ((d.implied - d.observed) / d.se_year) ** 2
            inv = d.pair.str.split("|").apply(lambda ab: gl[0] in ab).to_numpy()
            L.append(f"| {v} | {c[inv].sum():.1f} ({inv.sum()}) | {c[~inv].sum():.1f} ({(~inv).sum()}) |")
    sh_v = [v for v, sp in spec.items() if "sharez" in sp["free"]]
    if sh_v:
        L += ["", "Zone shared fraction (exp_share: one beta; " + ", ".join(sh_v) + ": beta per zone). Smooth bus "
              "error sqrt(beta_z) u_i + sqrt(1 - beta_z) v_i with u one network field and v a field of the same "
              "shape independent between zones, so C_ij = r(d_ij/ell) within a zone and sqrt(beta_A beta_B) "
              "r(d_ij/ell) across zones; kappa is fixed at the exp_size fit (" + ", ".join(
                  f"{v}: {fits[v]['params']['kappa']:.4g} MW" for v in sh_v) + "), not fitted: kappa and per-zone beta "
              "are confounded (the zone correlation depends on sqrt(beta_A) (1 + kappa L_A / Q_AA)^(-1/2)), so only the "
              "beta <= 1 bound would pin kappa; exp_share (one beta) is fitted jointly with kappa. Zone sums: G_AB = sqrt(beta_A beta_B) Q_AB (A != B), G_AA = "
              "Q_AA + kappa L_A (Q = W^T r W, built once per ell). beta in [0, 1], fitted on the bounded linear scale. "
              "Unlike exp_size_floor (a constant field added to every bus pair), beta lowers cross-zone correlation "
              "only. In leave-one-zone-out the dropped zone's beta is tied to the arithmetic mean of the other zones' "
              "(kappa stays at the full-data exp_size value). "
              "Per-zone beta, value (least-squares se):", "",
              "| zone | " + " | ".join(f"{v} beta" for v in sh_v) + " |", "|---|" + "---|" * len(sh_v)]
        for zn in spec[sh_v[0]]["labels"]:
            cells = []
            for v in sh_v:
                r = params[(params.variant == v) & (params.param == f"share[{zn}]")].iloc[0]
                cells.append(f"{r.value:.3g} ({'at bound' if r.at_bound else f'{r.se_ls:.2g}'})")
            L.append(f"| {zn} | " + " | ".join(cells) + " |")
    best = pick  # the LOYO choice
    for v in dict.fromkeys([best, *sh_v, *grp]):
        pb = pairs_out[pairs_out.variant == v].assign(z=lambda d: (d.implied - d.observed) / d.se_year)
        L += ["", f"Worst 5 pairs under {v}{' (chosen)' if v == best else ''} (chi2/dof "
              f"{fits[v]['chi2'] / fits[v]['dof']:.2f}):", "",
              "| pair | km | observed | se_year | implied | z |", "|---|---|---|---|---|---|"]
        L += [f"| {r.pair} | {r.km:.0f} | {r.observed:.3f} | {r.se_year:.3f} | {r.implied:.3f} | {r.z:+.1f} |"
              for r in pb.reindex(pb.z.abs().sort_values(ascending=False).index).head(5).itertuples()]
    return L + [""]


def loyo_expected(n):
    """Expected LOYO loss with n normal years, no year effect, held-out year scaled by the sd s of the other n - 1
    years ((n - 2) s^2 / sigma^2 ~ chi2_(n-2), E[sigma^2 / s^2] = (n - 2)/(n - 4)): (lo, hi) = (n - 2)/(n - 4) when
    the prediction is the true mean, (1 + 1/(n - 1)) (n - 2)/(n - 4) when it is the mean of the other years
    (saturated fit). An exact model with few parameters lies between."""
    n = np.asarray(n, float)
    n = np.where(n <= 4, np.nan, n)  # the chi2 inverse moment needs n > 4
    lo = (n - 2) / (n - 4)
    return lo, (1 + 1 / (n - 1)) * lo


def schemes_table(spec, fits, cv, cvx, t_cv, schemes, names, n_years, max_nfev=None):
    """Summary lines: mean CV loss under each leave-out scheme with the se of the paired difference to exp_size
    (over folds), for the CONTENDERS; other variants get LOZO only. n_years (P,) years per pair (LOYO reference)."""
    sc = ["LOZO", *schemes]
    nf = {"LOZO": len(names)} | {s: len(f["keep"]) for s, f in schemes.items()}
    lb = {"LOZO", "LOPO", "LOCO"}  # folds share zones / neighbouring cells: the paired se is a lower bound
    L = ["## Leave-out schemes", "",
         "| variant | n params | chi2/dof | " + " | ".join(
             f"{s} ({nf[s]} folds; se of diff vs exp_size{', lower bound' if s in lb else ''})" for s in sc)
         + " | CV s |", "|---|---|---|" + "---|" * len(sc) + "---|"]
    for v in spec:
        cells = []
        for s in sc:
            c = cv.get(v) if s == "LOZO" else cvx.get((v, s))
            r = cv["exp_size"] if s == "LOZO" else cvx.get(("exp_size", s))
            cells.append("-" if c is None else f"{c.mean():.2f} ({paired_se(c, r):.2f})")
        L.append(f"| {v} | {len(fits[v]['theta'])} | {fits[v]['chi2'] / fits[v]['dof']:.2f} | " + " | ".join(cells)
                 + f" | {sum(t for (u, _), t in t_cv.items() if u == v):.0f} |")
    ns = np.unique(n_years)
    lo, hi = loyo_expected(ns)
    ref = "; ".join(f"n = {k}: {a:.2f} to {b:.2f}" for k, a, b in zip(ns, lo, hi))
    cap = ("uncapped (max_nfev not set)" if max_nfev is None else
           f"capped at max_nfev = {max_nfev}; warm starts from the full fit then leak the held-out data into the "
           "fold losses (a capped refit stays near the full fit)")
    L += ["", "Loss per fold: mean squared standardised prediction error of the held-out pairs; table entries are the "
          "mean over folds and, in brackets, the se over folds of the paired difference to exp_size (not a ratio). "
          "For LOPO and LOCO the folds are not independent (pairs share zones; neighbouring season x block cells "
          "are correlated), so that se is a lower bound. "
          "LOZO: leave one zone out (all its pairs), standardised by se_year; its paired se is also a lower bound (folds share pairs). LOYO: leave one year out; fit the mean "
          "of the other years (se = their sd / sqrt(n - 1)), predict the held-out year's rho, standardised by the "
          "single-year sd of the other years. With n normal years and no year effect the expected LOYO loss is "
          "(n - 2)/(n - 4) if the prediction is the true mean and (1 + 1/(n - 1)) (n - 2)/(n - 4) if it is the mean "
          f"of the other years (saturated); an exact model with few parameters lies between ({ref}). LOPO: "
          "leave one pair out, standardised by se_year; pairs share zones, so the held-out pair's zones stay in the "
          "fit and LOPO is optimistic. LOCO (pooled target only): leave one season x block cell out, fit the pooled "
          "mean of the other 23 cells, predict the held-out cell's year-mean rho standardised by its se_year; this "
          "tests whether one time-invariant bus model fits every season and hour block, so the loss includes real "
          "time variation of rho, not only sampling error. Every refit starts from the full-data fit and is "
          f"{cap}. {', '.join(KAPPA_FIXED)} hold kappa fixed, in each fold at the exp_size kappa refitted on that "
          f"same fold (in the full fit at the full exp_size kappa). LOYO/LOPO/LOCO run for "
          f"{', '.join(CONTENDERS)} only ('-' elsewhere). CV s: seconds for all schemes of the variant.", ""]
    return L


def pooled_table(pairs_df, p):
    """Summary lines from the pooled pairs_df and the params frame p (read_params): per pair the pooled observed
    rho, the summer 16-19 observed rho, and the min / max over the 24 season x block cells of the cell's mean rho
    over years (raw ISO day-ahead forecast errors)."""
    cv = pool_cells(p, "rho")[0]
    cm = cv.groupby(level="zone").mean()  # (pairs, 24) cell means over years (complete years)
    s1619 = build_targets(p)[0].set_index("pair").observed
    d = pairs_df.set_index("pair").assign(summer=s1619, lo=cm.min(axis=1), hi=cm.max(axis=1),
                                          arg_lo=cm.idxmin(axis=1).map(" ".join), arg_hi=cm.idxmax(axis=1).map(" ".join))
    L = ["## Pooled against summer 16-19 targets", "",
         "Observed rho of raw ISO day-ahead forecast errors per zone pair: pooled over the 24 season x hour-block "
         "cells (equal weight) and the summer 16-19 cell (each the mean over years), and the range of the 24 cell "
         "means over years (lowest and highest cell).", "",
         "| pair | pooled (se_year) | summer 16-19 | min cell mean (cell) | max cell mean (cell) |",
         "|---|---|---|---|---|"]
    L += [f"| {k} | {r.observed:.3f} ({r.se_year:.3f}) | {r.summer:.3f} | {r.lo:.3f} ({r.arg_lo}) | "
          f"{r.hi:.3f} ({r.arg_hi}) |" for k, r in d.sort_values("observed").iterrows()]
    return L + [""]


def run(case, unidentified=False, target="pooled", max_nfev=None):
    out = ROOT / "results" / (f"{case}_buscorr" + ("" if target == "summer1619" else f"_{target}"))
    out.mkdir(parents=True, exist_ok=True)
    praw = read_params(CASES[case][2])
    pairs_df, frac, tx = build_targets(praw, target)
    b = case_buses(case)
    names = sorted(b.zone.unique())
    assert set(names) == set(frac.index), (names, frac.index)
    zi = {n: k for k, n in enumerate(names)}
    Z = len(names)
    zone = b.zone.map(zi).to_numpy()
    load = b.load_mw.to_numpy()
    km = bc.chord_km(b.lat.to_numpy(), b.lon.to_numpy())
    pairs = np.stack([pairs_df.a.map(zi), pairs_df.b.map(zi)], 1)
    y, se = pairs_df.observed.to_numpy(), pairs_df.se_year.to_numpy()
    schemes = dict(LOYO=loyo_folds(tx["Y"].to_numpy()), LOPO=lopo_folds(y, se))
    if tx["cells"] is not None:
        schemes["LOCO"] = loco_folds(tx["cells"])
    W = bc.zone_matrix(zone, load, Z)
    cen = (W.T @ km @ W) / np.outer(W.sum(0), W.sum(0))  # load-weighted mean bus distance between zones
    pairs_df["km"] = cen[pairs[:, 0], pairs[:, 1]]

    clat, clon = bc.zone_centroids(b.lat.to_numpy(), b.lon.to_numpy(), load, zone, Z)
    M = bc.idw_weights(bc.chord_km(b.lat.to_numpy(), b.lon.to_numpy(), clat, clon))

    variants = ALL | (UNIDENTIFIED if unidentified else {})
    spec = {v: dict(free=fr, shape=sh, M=M, groups=None, labels=names) for v, (fr, sh) in variants.items()}
    if GROUP_ZONE in names:
        gz = np.where(np.array(names) == GROUP_ZONE, 0, 1)
        Mz = bc.zone_matrix(zone, np.ones(len(load)), Z)  # one-hot bus -> zone: piecewise-constant ell
        spec |= {v: dict(free=fr, shape=sh, M=Mz, groups=gz, labels=[GROUP_ZONE, "rest"])
                 for v, (fr, sh) in GROUPED.items()}

    folds = dict(LOZO=lozo_folds(y, se, pairs, Z)) | schemes
    fits, cv, prow, pair_rows, timing = {}, {}, [], [], {}
    cvx, t_cv, fold_par = {}, {}, {}  # (variant, scheme) -> loss (F,), seconds, F refitted named-parameter dicts
    for v, sp in spec.items():  # exp_size comes first: KAPPA_FIXED variants take kappa from its fits per fold
        free, shape, Mv, gv = sp["free"], sp["shape"], sp["M"], sp["groups"]
        G = Z if gv is None else int(gv.max()) + 1
        t = time.perf_counter()
        fixed = {"kappa": fits["exp_size"]["params"]["kappa"]} if v in KAPPA_FIXED else None
        f = bc.fit_bus_corr(km, load, zone, Z, pairs, y, se, free, shape, starts=ns_starts(free, fits, G), M=Mv,
                            groups=gv, fixed=fixed)
        timing[v] = time.perf_counter() - t
        fits[v], cache = f, {}
        for sc, fo in folds.items():
            if sc != "LOZO" and v not in CONTENDERS:
                continue
            # no leak: a KAPPA_FIXED refit holds kappa at exp_size's kappa refitted on the same fold
            fx = [{"kappa": nm["kappa"]} for nm in fold_par["exp_size", sc]] if v in KAPPA_FIXED else None
            t = time.perf_counter()
            loss, fold_par[v, sc] = refit_folds(km, load, zone, Z, pairs, fo, free, shape, f, Mv, gv, fx, cache,
                                                max_nfev, lozo_ties(free, gv, Z) if sc == "LOZO" else None)
            t_cv[v, sc] = time.perf_counter() - t
            if sc == "LOZO":
                cv[v] = loss
            else:
                cvx[v, sc] = loss
                print(f"    {sc}: {loss.mean():.2f} ({t_cv[v, sc]:.1f} s)", flush=True)
        loss = cv[v]
        scal = [n for n in free if n not in bc.VECTOR]
        th = np.array([[nm[n] for n in scal] for nm in fold_par[v, "LOZO"]]).reshape(Z, len(scal))
        se_jk = dict(zip(scal, np.sqrt((Z - 1) / Z * ((th - th.mean(0)) ** 2).sum(0))))
        for n in free:
            if n in bc.VECTOR:  # per zone / group; no jackknife (a dropped zone's value is tied in lozo)
                prow += [dict(variant=v, param=f"{bc.VECTOR[n]}[{lab}]", value=f["named"][n][g],
                              at_bound=bool(f["at_bound"][n][g]), se_ls=f["se"][n][g], se_jk=np.nan)
                         for g, lab in enumerate(sp["labels"])]
                continue
            ab = bool(f["at_bound"][n])
            prow.append(dict(variant=v, param=n, value=f["named"][n], at_bound=ab, se_ls=f["se"][n],
                             se_jk=np.nan if ab else se_jk[n]))
        pair_rows.append(pairs_df.assign(variant=v, implied=f["implied"]))
        print(f"  {case} {v}: chi2 {f['chi2']:.1f}/{f['dof']} cv {loss.mean():.2f} fit {timing[v]:.1f} s", flush=True)
    pick = choose({v: (cvx[v, "LOYO"], len(fits[v]["theta"])) for v in CONTENDERS})
    params = pd.DataFrame(prow)
    pairs_out = pd.concat(pair_rows, ignore_index=True)
    cvdf = pd.DataFrame([dict(variant=v, zone=names[z], loss=c[z]) for v, c in cv.items() for z in range(Z)])
    cvx_df = pd.DataFrame([dict(variant=v, scheme="LOZO", fold=names[z], loss=c[z]) for v, c in cv.items()
                           for z in range(Z)]
                          + [dict(variant=v, scheme=sc, fold=str(k), loss=x) for (v, sc), c in cvx.items()
                             for k, x in enumerate(c)])

    free, shape = spec[pick]["free"], spec[pick]["shape"]
    q = fits[pick]["params"]
    t = time.perf_counter()
    m = bc.bus_model(km, load, zone, Z, sd_frac=frac.reindex(names).to_numpy(), **bus_kw(q, shape, spec[pick]["M"]))
    t_build = time.perf_counter() - t
    t = time.perf_counter()
    np.linalg.cholesky(m["R"])
    t_chol = time.perf_counter() - t
    eig_min = float(np.linalg.eigvalsh(m["R"])[0])
    iu = np.triu_indices(len(load), 1)
    roff = m["R"][iu]
    n_dup = int(np.sum(km[iu] == 0))
    kr = params.query("variant == @pick and param == 'kappa'")
    kap_jk = float(kr.se_jk.iloc[0]) if len(kr) else np.nan  # nan: kappa held fixed (sharez variants), no jackknife
    ell_txt = f"ell {q['ell']:.4g} km" if not params[(params.variant == pick) & (params.param == "ell")].empty else ""
    for pre, lab in (("ell[", "per-zone ell (km)"), ("beta[", "per-zone share beta")):
        pz = params[(params.variant == pick) & params.param.str.startswith(pre)]
        if len(pz):
            ell_txt += ("; " if ell_txt else "") + lab + ": " + ", ".join(
                f"{r.param[len(pre):-1]} {r.value:.4g}" + (" (at bound)" if r.at_bound else "") for r in pz.itertuples())
    LA = W.sum(0)
    zones = pd.DataFrame(dict(zone=names, n_bus=np.bincount(zone, minlength=Z), load_mw=LA,
                              sd_frac=frac.reindex(names).to_numpy(), s_zone=m["s_zone"],
                              smooth_share=np.diag(m["WCW"]) / np.diag(m["G"])))
    bus = b.assign(sd_mw=m["sd"], a=m["a"])

    params.to_parquet(out / "params.parquet")
    pairs_out.to_parquet(out / "pairs.parquet")
    cvdf.to_parquet(out / "cv.parquet")
    cvx_df.to_parquet(out / "cv_schemes.parquet")
    zones.to_parquet(out / "zones.parquet")
    bus.to_parquet(out / "bus.parquet")

    tdesc = (f"season {TARGET_PERIOD[target]}, block 16-19" if target in TARGET_PERIOD else
             "pooled: per year the equal-weight mean of rho over the 4 seasons x 6 hour blocks (each cell "
             "de-trended and standardised by its own bias and scale; block 'all' excluded), then mean over years; "
             f"{tx['dropped']} (year, pair) rows dropped for missing cells")
    ny = pairs_df.n_years
    L = [f"# Bus-level error correlation, {case} ({CASES[case][2]} targets, {target})", "",
         f"**Chosen model: {pick}** ({len(fits[pick]['theta'])} parameters, Paciorek-Schervish nonstationary "
         "exponential when ns_exp). " + f"{ell_txt}; kappa {q['kappa']:.4g} MW. Min eigenvalue of bus R "
         f"{eig_min:.3g}; median off-diagonal bus rho {np.median(roff):.3g}.",
         "A very large ell (e.g. NY MHKVL) or an ell at the 1 km floor (e.g. TX FWEST) is not a physical length "
         "scale: through the PS prefactor (2 l_i l_j / (l_i^2 + l_j^2))^(3/2) it acts as a decoupling factor that "
         "lowers that zone's correlation with the others.",
         "Selection rule: on leave-one-year-out (LOYO) loss among the contenders (" + ", ".join(CONTENDERS)
         + "), the fewest-parameter variant within one paired se (over years) of the lowest LOYO loss; ties in "
         "parameter count go to the lower loss. LOZO is not used (few zones, noisy). LOYO: "
         + ", ".join(f"{v} {cvx[v, 'LOYO'].mean():.2f}" for v in CONTENDERS) + ".", "",
         f"Targets: {CASES[case][2]}_params, {tdesc}, raw ISO day-ahead forecast errors; "
         f"{len(y)} zone pairs, {ny.min()}" + (f" to {ny.max()}" if ny.max() > ny.min() else "")
         + " years. Weights 1/se_year^2.",
         f"Buses: {len(load)} loaded (Pd > 0), total {load.sum():.0f} MW, {Z} zones.", "",
         "Model: sd_i = s_z L_i sqrt(1 + kappa/L_i) MW; rho_ij = (w + (1 - w) r(d_ij/ell)) a_i a_j, "
         "a_i^2 = 1/(1 + kappa/L_i); d chordal km. Parameters at fixed zone sd (s_z set from the observed sd fraction).",
         "", "## Variants", "",
         "| variant | shape | params (se_ls, se_jk) | chi2 / dof | rms resid | rms se_year | CV loss (se) | fit s |",
         "|---|---|---|---|---|---|---|---|"]
    for v, (fr, sh) in {**VARIANTS, **({pick: ALL[pick]} if pick not in VARIANTS else {})}.items():
        f = fits[v]
        pr = params[(params.variant == v) & ~params.param.str.contains(r"\[")]
        ps = "; ".join(f"{r.param} {r.value:.4g} (at bound)" if r.at_bound
                       else f"{r.param} {r.value:.4g} ({r.se_ls:.2g}, {r.se_jk:.2g})" for r in pr.itertuples())
        d = cv[v] - cv[pick]
        L.append(f"| {v}{' (chosen)' if v == pick else ''} | {sh} | {ps} | {f['chi2']:.1f} / {f['dof']} | "
                 f"{np.sqrt(np.mean((f['implied'] - y) ** 2)):.3f} | {np.sqrt(np.mean(se**2)):.3f} | "
                 f"{cv[v].mean():.2f} ({d.std(ddof=1) / np.sqrt(Z):.2f} vs chosen) | {timing[v]:.1f} |")
    L += ["", "CV loss: leave-one-zone-out mean squared standardised error of the dropped zone's pairs, averaged over "
          "zones; se of the paired difference to the chosen variant over zones. Chosen by the LOYO rule stated at the top "
          "(not by this LOZO loss). "
          f"kappa = 0 (variant exp) is not eligible: {n_dup} bus pairs share coordinates, so R = C would be singular. "
          "Parameters at a bound of the fit are marked 'at bound' and given no se.", "",
          *schemes_table(spec, fits, cv, cvx, t_cv, schemes, names, pairs_df.n_years.to_numpy(), max_nfev),
          *(pooled_table(pairs_df, praw) if target == "pooled" else []),
          *compare(spec, fits, cv, params, timing, pairs_out, pick, y, se, km, load, zone, Z),
          f"## Chosen variant {pick}", "",
          f"Bus correlation matrix: k = {len(load)}, min eigenvalue {eig_min:.3g}, build {t_build:.2f} s, "
          f"Cholesky {t_chol:.2f} s.",
          f"kappa = {q['kappa']:.4g} MW"
          + (f", jackknife se {kap_jk:.2g} MW" if np.isfinite(kap_jk) else " (held fixed, not fitted)")
          + (": barely identified (se above half the value); the zone pairs constrain the local-noise share weakly."
             if kap_jk > q["kappa"] / 2 else "."),
          "The sd fraction (zone sd / zone load) is measured against the mean ISO zone load in the cell and applied "
          "to the case zone load L_A, so zone sd in MW scales with the case load, not the ISO load.",
          "Off-diagonal bus rho quantiles (0, 10, 50, 90, 100%): "
          + " / ".join(f"{x:.3g}" for x in np.quantile(roff, [0, 0.1, 0.5, 0.9, 1])) + ".",
          "a_i quantiles (0, 50, 100%): " + " / ".join(f"{x:.3g}" for x in np.quantile(m["a"], [0, 0.5, 1])) + ".", "",
          "| zone | buses | load MW | sd / load | s_z | smooth share of zone variance |", "|---|---|---|---|---|---|"]
    L += [f"| {r.zone} | {r.n_bus} | {r.load_mw:.0f} | {r.sd_frac:.4f} | {r.s_zone:.4f} | {r.smooth_share:.3f} |"
          for r in zones.itertuples()]
    pc = pairs_out[pairs_out.variant == pick].sort_values("km")
    L += ["", "| pair | km (load-weighted mean bus distance) | observed | se_year | se_cell | implied | z |",
          "|---|---|---|---|---|---|---|"]
    L += [f"| {r.pair} | {r.km:.0f} | {r.observed:.3f} | {r.se_year:.3f} | {r.se_cell:.3f} | {r.implied:.3f} | "
          f"{(r.implied - r.observed) / r.se_year:+.1f} |" for r in pc.itertuples()]
    (out / "summary.md").write_text("\n".join(L) + "\n")
    print(f"{case}: chosen {pick}; " + "; ".join(f"{v} chi2 {fits[v]['chi2']:.1f} cv {cv[v].mean():.2f}"
                                               for v in VARIANTS)
          + f"; params {q}; eig_min {eig_min:.3g}; chol {t_chol:.2f} s")

# --frac: fractional independent noise, e_i = s_z L_i (sqrt(1 - nug) x_i + sqrt(nug) eps_i), x the smooth field (Corr C),
# so sd_i = s_z L_i and G = (1 - nug) W^T C W + nug diag(H_A), H_A = sum_{i in A} L_i^2. Outputs results/<case>_buscorr_frac/.
FRAC = {"exp_nug": (("ell", "nug"), "exponential"),
        "matern52_nug": (("ell", "nug"), "matern52"),
        "exp_share_nug": (("ell", "nug", "share"), "exponential"),
        "exp_sharez_nug": (("ell", "sharez", "nug"), "exponential"),
        "matern52_sharez_nug": (("ell", "sharez", "nug"), "matern52"),
        "ns_exp_nug": (("ellz", "nug"), "ns_exp")}
# nug and per-zone beta are confounded as kappa and beta are (zone corr depends on sqrt(beta_A) (1 + t H_A / Q_AA)^(-1/2),
# t = nug / (1 - nug)); nug is still fitted free in the sharez variants (and in every fold), and marked unidentified when
# its profile is flat (flat_profile).
NUG_PROFILE = (0.01, 0.1, 0.3, 0.5, 0.7, 0.8, 0.9, 0.98)
PROFILED = ("exp_nug", "exp_sharez_nug", "matern52_sharez_nug")
FLAT_CHI2 = 1.0
NUG_START2 = 0.1  # extra nug start for the sharez variants (the exp_nug value can sit past the edge of the flat region)
PROFILE_KM = (10.0, 50.0)
# Adopted bus model per case (chosen --frac variant; nug is unidentified there, so it is fixed by choice): central
# nug ADOPT_NUG0 = 0.5, band [0.3, 0.7]; 0.49 / 0.51 give the tangent of the equal-fit curve theta(nug).
FRAC_SUFFIX = ""  # derived from --target in main ("" pooled, _s1619 summer1619) to write results/<case>_buscorr_frac<suffix>/ for another target
ADOPTED = {"ny": "exp_sharez_nug", "texas2k": "matern52_sharez_nug"}
ADOPT_NUG0, ADOPT_NUG_BAND, ADOPT_NUG_H = 0.5, (0.3, 0.7), 0.01
ADOPT_NUG0_S1619 = {"ny": 0.12, "texas2k": 0.5}  # central nug on the summer 16-19 target (ny: the free fit 0.119 rounded)
NUG_RANGE_LO = 0.01  # lower end of the nug range used by the model
NUG_TOP = 0.99  # upper end of the nug search (the ridge is singular at nug = 1)
ADOPT_NUG = (ADOPT_NUG_BAND[0], ADOPT_NUG0 - ADOPT_NUG_H, ADOPT_NUG0, ADOPT_NUG0 + ADOPT_NUG_H, ADOPT_NUG_BAND[1])


def flat_profile(grid, chi2, chi2_free, dof, nug_hat, bounds=(0.0, 1.0), tol=FLAT_CHI2):
    """Flat-profile test for a 1-D profile chi2 (n,) on sorted grid (n,). dchi2 = (chi2 - c0) / max(1, chi2_free / dof),
    c0 = min(chi2_free, min chi2) (the same chi2/dof inflation as se_ls). Centre = nug_hat, or the grid argmin if the
    free fit is not within tol of c0. A side is wide if its two nearest grid points both have dchi2 < tol, and open if every grid point on it does
    (so the tolerance interval runs to the bound). Flat iff both sides are wide, or one side is wide and open.
    Returns (flat, dchi2 (n,), lo, hi) with [lo, hi] the contiguous within-tol range around the centre."""
    grid, chi2 = np.asarray(grid, float), np.asarray(chi2, float)
    c0 = min(chi2_free, chi2.min())
    d = (chi2 - c0) / max(1.0, chi2_free / dof)
    c = nug_hat if (chi2_free - c0) / max(1.0, chi2_free / dof) < tol else grid[np.argmin(chi2)]  # argmin is arbitrary on a plateau
    left, right = (d[grid < c] < tol)[::-1], d[grid > c] < tol  # nearest first
    run_l, run_r = np.cumprod(left).sum(), np.cumprod(right).sum()  # contiguous within-tol points each side
    wide_l, wide_r = run_l >= 2, run_r >= 2
    open_l, open_r = run_l == len(left), run_r == len(right)
    flat = bool((wide_l and wide_r) or (wide_l and open_l) or (wide_r and open_r))
    lo = grid[grid < c][::-1][run_l - 1] if run_l else c
    hi = grid[grid > c][run_r - 1] if run_r else c
    if open_l and run_l:
        lo = bounds[0]
    if open_r and run_r:
        hi = bounds[1]
    return flat, d, float(lo), float(hi)


def within_rho(nug, zone, load, Z, rd):
    """Load-weighted mean over zones of the within-zone bus-pair rho (1 - nug_z) rd, nug scalar or (Z,), rd (m,)
    the kernel at m distances. Returns (m,)."""
    wz = np.bincount(zone, load, Z) / load.sum()
    return float(wz @ (1 - np.broadcast_to(nug, (Z,)))) * np.asarray(rd)


def nug_implied(km, load, zone, Z, q, shape, M, iu):
    """Implied bus quantities of fitted parameters q: median off-diagonal bus rho over pairs iu, within-zone bus-pair
    rho (1 - nug) r(d / ell) at PROFILE_KM (load-weighted over zones for per-zone nug) (scalar-ell shapes; nan for ns_exp), max |sd_i / L_i - s_z(i)| (s0 = 1)."""
    m = bc.bus_model(km, load, zone, Z, s0=1.0, **bus_kw(q, shape, M))
    rk = (within_rho(q["nug"], zone, load, Z, bc.kernel(np.array(PROFILE_KM), shape, q["ell"])) if shape != "ns_exp"
          else np.full(len(PROFILE_KM), np.nan))
    return float(np.median(m["R"][iu])), rk, float(np.max(np.abs(m["sd"] / load - m["s_zone"][zone])))


def run_frac(case, target="pooled", max_nfev=None):
    """Fit the fractional-noise variants FRAC (all contenders for the LOYO rule), profile nug for PROFILED, write
    results/<case>_buscorr_frac/."""
    out = ROOT / "results" / f"{case}_buscorr_frac{FRAC_SUFFIX}"
    out.mkdir(parents=True, exist_ok=True)
    praw = read_params(CASES[case][2])
    pairs_df, frac, tx = build_targets(praw, target)
    b = case_buses(case)
    names = sorted(b.zone.unique())
    zi = {n: k for k, n in enumerate(names)}
    Z = len(names)
    zone = b.zone.map(zi).to_numpy()
    load = b.load_mw.to_numpy()
    lat, lon = b.lat.to_numpy(), b.lon.to_numpy()
    km = bc.chord_km(lat, lon)
    pairs = np.stack([pairs_df.a.map(zi), pairs_df.b.map(zi)], 1)
    y, se = pairs_df.observed.to_numpy(), pairs_df.se_year.to_numpy()
    folds = dict(LOZO=lozo_folds(y, se, pairs, Z), LOYO=loyo_folds(tx["Y"].to_numpy()), LOPO=lopo_folds(y, se))
    if tx["cells"] is not None:
        folds["LOCO"] = loco_folds(tx["cells"])
    W = bc.zone_matrix(zone, load, Z)
    LA, HA = W.sum(0), (W**2).sum(0)
    clat, clon = bc.zone_centroids(lat, lon, load, zone, Z)
    M = bc.idw_weights(bc.chord_km(lat, lon, clat, clon))
    iu = np.triu_indices(len(load), 1)

    fits, timing, cvx, fold_par, prow, pair_rows = {}, {}, {}, {}, [], []
    for v, (free, shape) in FRAC.items():  # exp_nug first: the per-zone starts use its fit
        t = time.perf_counter()
        st = ns_starts(free, fits, Z, "exp_nug")
        if st is not None and "nug" in free:
            st = st + [st[0] | {"nug": NUG_START2}]
        f = bc.fit_bus_corr(km, load, zone, Z, pairs, y, se, free, shape, starts=st, M=M)
        timing[v] = time.perf_counter() - t
        fits[v], cache = f, {}
        for sc, fo in folds.items():
            cvx[v, sc], fold_par[v, sc] = refit_folds(km, load, zone, Z, pairs, fo, free, shape, f, M, None, None,
                                                      cache, max_nfev,
                                                      lozo_ties(free, None, Z) if sc == "LOZO" else None)
        scal = [n for n in free if n not in bc.VECTOR]
        th = np.array([[nm[n] for n in scal] for nm in fold_par[v, "LOZO"]]).reshape(Z, len(scal))
        se_jk = dict(zip(scal, np.sqrt((Z - 1) / Z * ((th - th.mean(0)) ** 2).sum(0))))
        for n in free:
            if n in bc.VECTOR:
                prow += [dict(variant=v, param=f"{bc.VECTOR[n]}[{lab}]", value=f["named"][n][g],
                              at_bound=bool(f["at_bound"][n][g]), se_ls=f["se"][n][g], se_jk=np.nan)
                         for g, lab in enumerate(names)]
                continue
            ab = bool(f["at_bound"][n])
            prow.append(dict(variant=v, param=n, value=f["named"][n], at_bound=ab, se_ls=f["se"][n],
                             se_jk=np.nan if ab else se_jk[n]))
        pair_rows.append(pairs_df.assign(variant=v, implied=f["implied"]))
        print(f"  {case} {v}: chi2 {f['chi2']:.1f}/{f['dof']} LOYO {cvx[v, 'LOYO'].mean():.2f} nug "
              f"{np.round(f['params']['nug'], 4)} fit {timing[v]:.1f} s", flush=True)
    pick = choose({v: (cvx[v, "LOYO"], len(fits[v]["theta"])) for v in FRAC})
    params = pd.DataFrame(prow)
    pairs_out = pd.concat(pair_rows, ignore_index=True)
    cvx_df = pd.DataFrame([dict(variant=v, scheme=sc, fold=str(k), loss=x) for (v, sc), c in cvx.items()
                           for k, x in enumerate(c)])

    # nug profile: other parameters refitted at each fixed nug
    prof = []
    for v in PROFILED:
        free = tuple(n for n in FRAC[v][0] if n != "nug")
        shape = FRAC[v][1]
        cache = {}
        for nug in NUG_PROFILE:
            f = bc.fit_bus_corr(km, load, zone, Z, pairs, y, se, free, shape, M=M, fixed={"nug": nug}, cache=cache,
                                starts=ns_starts(free, fits, Z, "exp_nug") or [{"ell": fits["exp_nug"]["params"]["ell"]}])
            med, rk, dev = nug_implied(km, load, zone, Z, f["params"], shape, M, iu)
            sh = np.atleast_1d(f["params"]["share"])
            prof.append(dict(variant=v, nug=nug, chi2=f["chi2"], dof=f["dof"], ell=f["params"]["ell"],
                             share_min=sh.min(), share_median=np.median(sh), rho_median=med,
                             **{f"rho_{d:.0f}km": r for d, r in zip(PROFILE_KM, rk)}, sd_dev=dev))
    prof = pd.DataFrame(prof)
    flat_edge, dch = {}, []
    for v in PROFILED:
        g = prof[prof.variant == v]
        flat, d, lo, hi = flat_profile(g.nug.to_numpy(), g.chi2.to_numpy(), fits[v]["chi2"], fits[v]["dof"],
                                       fits[v]["params"]["nug"], bc.BOUNDS["nug"])
        dch.append(d)
        if flat:
            flat_edge[v] = (lo, hi)
    prof["dchi2"] = np.concatenate(dch)
    params["note"] = ""
    nug_flat = params.variant.isin(list(flat_edge)) & (params.param == "nug")
    params.loc[nug_flat, ["se_ls", "se_jk"]] = np.nan
    params.loc[nug_flat, "note"] = "unidentified (flat profile)"

    # chosen model: bus Sigma summed to zones against the observed zone sd and correlations
    sp = FRAC[pick]
    q = fits[pick]["params"]
    m = bc.bus_model(km, load, zone, Z, sd_frac=frac.reindex(names).to_numpy(), **bus_kw(q, sp[1], M))
    S = m["sd"][:, None] * m["R"] * m["sd"][None]
    E = bc.zone_matrix(zone, np.ones(len(load)), Z)
    Gz = E.T @ S @ E
    rz = bc.zone_corr(Gz)[pairs[:, 0], pairs[:, 1]]
    sd_ratio = np.sqrt(np.diag(Gz)) / LA / frac.reindex(names).to_numpy()
    sd_dev = float(np.max(np.abs(m["sd"] / load - m["s_zone"][zone])))
    eig_min = float(np.linalg.eigvalsh(m["R"])[0])
    nugz = np.broadcast_to(np.asarray(q["nug"], float), (Z,))
    Qd = np.diag(m["WCW"]) / (1 - nugz)  # W^T C W diagonal (smooth sum, MW^2)
    zones = pd.DataFrame(dict(zone=names, n_bus=np.bincount(zone, minlength=Z), load_mw=LA, hhi=HA / LA**2,
                              n_eff=LA**2 / HA, q_frac=Qd / LA**2, sd_frac=frac.reindex(names).to_numpy(),
                              s_zone=m["s_zone"], local_share=nugz * HA / np.diag(m["G"]), sd_ratio=sd_ratio))
    bus = b.assign(sd_mw=m["sd"], sd_over_load=m["sd"] / load, a=m["a"])
    for nm, df in dict(params=params, pairs=pairs_out, cv_schemes=cvx_df, profile=prof, zones=zones,
                       bus=bus).items():
        df.to_parquet(out / f"{nm}.parquet")

    sch = list(folds)
    best = min(FRAC, key=lambda v: cvx[v, "LOYO"].mean())
    L = [f"# Bus-level error correlation with fractional local noise, {case} ({CASES[case][2]} targets, {target})", "",
         "Model: e_i = s_z L_i (sqrt(1 - nug) x_i + sqrt(nug) eps_i), nug the nugget share, x a unit-variance field with Corr(x_i, x_j) = C_ij "
         "(kernel r(d/ell), optional zone shared fraction beta), eps iid N(0, 1). So sd_i = s_z L_i MW (a fixed "
         "fraction of bus load), bus rho_ij = (1 - nug) C_ij (i != j), zone covariance per unit scale "
         "G = (1 - nug) W^T C W + nug diag(H_A), H_A = sum_{i in A} L_i^2 (MW^2). Same targets, WLS weights 1/se_year^2, "
         f"se and LOYO rule as results/{case}_buscorr_pooled; contenders: all variants below. "
         "The nugget share is fitted free (bounds [0, 0.999)) in every variant and every fold; it is confounded with "
         "per-zone beta as kappa is, so it is marked unidentified (flat profile, se not reported) where the profile "
         "dchi2 = (chi2 - min(free-fit chi2, profile min)) / max(1, chi2/dof) stays below "
         f"{FLAT_CHI2:g} for at least two grid points on both sides of the minimum, or for at least two grid points on "
         "one side all the way to the bound. Per-zone starts: the exp_nug fit plus {NS_STARTS} jitters "
         f"(seed {NS_SEED}), plus the exp_nug start with nug = {NUG_START2} for the sharez variants.", "",
         "Flat nugget-share range (dchi2 below the tolerance, open sides extended to the bound): "
         + ("; ".join(f"{v} {a:g} to {b_:g}" for v, (a, b_) in flat_edge.items()) or "none") + ".", "",
         f"**Chosen model (LOYO rule): {pick}**; lowest LOYO {best}. Bus R min eigenvalue {eig_min:.3g}.", "",
         "## Variants", "",
         "| variant | n params | params value (se_ls, se_jk) | chi2 / dof | chi2/dof | jac cond | "
         + " | ".join(f"{sc} (se diff vs {best})" for sc in sch) + " | fit s |",
         "|---|---|---|---|---|---|" + "---|" * len(sch) + "---|"]
    for v in FRAC:
        f = fits[v]
        pr = params[(params.variant == v) & ~params.param.str.contains(r"\[")]
        ps = [f"{r.param} {r.value:.4g}" + (f" ({r.note})" if r.note else " (at bound)" if r.at_bound else
                                             "" if r.param.endswith("(fixed)") else f" ({r.se_ls:.2g}, {r.se_jk:.2g})")
              for r in pr.itertuples()]
        for n in FRAC[v][0]:
            if n in bc.VECTOR:
                x = f["named"][n]
                ps.append(f"{bc.VECTOR[n]}_z {x.min():.3g} to {x.max():.3g} (median {np.median(x):.3g}; "
                          f"{int(f['at_bound'][n].sum())} at bound)")
        L.append(f"| {v}{' (chosen)' if v == pick else ''} | {len(f['theta'])} | {'; '.join(ps)} | "
                 f"{f['chi2']:.1f} / {f['dof']} | {f['chi2'] / f['dof']:.2f} | {f['jac_cond']:.2g} | "
                 + " | ".join(f"{cvx[v, sc].mean():.2f} ({paired_se(cvx[v, sc], cvx[best, sc]):.2f})" for sc in sch)
                 + f" | {timing[v]:.1f} |")
    vec = [(v, n) for v in FRAC for n in FRAC[v][0] if n in bc.VECTOR]
    L += ["", "Per-zone parameters (least-squares se):", "",
          "| zone | " + " | ".join(f"{v} {bc.VECTOR[n]}" for v, n in vec) + " |", "|---|" + "---|" * len(vec)]
    for z, zn in enumerate(names):
        L.append(f"| {zn} | " + " | ".join(
            f"{fits[v]['named'][n][z]:.4g} (" + ("at bound" if fits[v]["at_bound"][n][z]
                                                else f"{fits[v]['se'][n][z]:.2g}") + ")" for v, n in vec) + " |")
    L += ["", "## Nugget-share profile", "",
          "Other parameters refitted at each fixed nugget share nug (exp_nug: ell; sharez variants: ell and per-zone beta). rho median: "
          "median off-diagonal bus rho; rho at d km: within-zone bus-pair rho (1 - nug) r(d/ell). max |sd/L - s_z|: "
          "bus sd over load against the zone scale (s0 = 1).", "",
          "| variant | nugget share | chi2 / dof | dchi2 (scaled) | ell km | beta min / median | rho median | "
          + " | ".join(f"rho at {d:.0f} km" for d in PROFILE_KM) + " | max abs sd/L - s_z |",
          "|---|---|---|---|---|---|---|" + "---|" * len(PROFILE_KM) + "---|"]
    for r in prof.itertuples():
        L.append(f"| {r.variant} | {r.nug:g} | {r.chi2:.1f} / {r.dof} | {r.dchi2:.1f} | {r.ell:.4g} | "
                 f"{r.share_min:.3g} / {r.share_median:.3g} | {r.rho_median:.3g} | "
                 + " | ".join(f"{getattr(r, f'rho_{d:.0f}km'):.3g}" for d in PROFILE_KM) + f" | {r.sd_dev:.1e} |")
    L += ["", f"## Chosen variant {pick}: bus model against the zone targets", "",
          f"Bus sd / load equals s_z for every bus: max |sd_i/L_i - s_z(i)| = {sd_dev:.1e}. Summing the bus covariance "
          f"to zones: max |implied - observed| zone rho {np.max(np.abs(rz - y)):.3f} (rms {np.sqrt(np.mean((rz - y)**2)):.3f}; "
          f"max |bus-sum - fit implied| {np.max(np.abs(rz - fits[pick]['implied'])):.1e}); zone sd / observed sd "
          f"{sd_ratio.min():.6f} to {sd_ratio.max():.6f}. Off-diagonal bus rho quantiles (0, 10, 50, 90, 100%): "
          + " / ".join(f"{x:.3g}" for x in np.quantile(m["R"][iu], [0, 0.1, 0.5, 0.9, 1])) + ".", "",
          "hhi = H_A / L_A^2 (Herfindahl of bus loads), n_eff = 1 / hhi; q_frac = (W^T C W)_AA / L_A^2 under the "
          "chosen model's C; local share = nug H_A / G_AA (share of zone variance from the local term).", "",
          "| zone | buses | load MW | hhi | n_eff | q_frac | sd / load | s_z | local share | zone sd ratio |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    L += [f"| {r.zone} | {r.n_bus} | {r.load_mw:.0f} | {r.hhi:.4f} | {r.n_eff:.1f} | {r.q_frac:.3f} | "
          f"{r.sd_frac:.4f} | {r.s_zone:.4f} | {r.local_share:.4f} | {r.sd_ratio:.6f} |" for r in zones.itertuples()]
    (out / "summary.md").write_text("\n".join(L) + "\n")
    print(f"{case} frac: chosen {pick}; " + "; ".join(f"{v} chi2 {fits[v]['chi2']:.1f} LOYO {cvx[v, 'LOYO'].mean():.2f}"
                                                     for v in FRAC))


def ridge_share(share, nug_from, nug_to, Qd, HA):
    """(Z,) per-zone beta at nug_to on the exact equal-fit ridge from share (Z,) at nug_from: the zone correlation
    depends on beta_A g_A^2, g_A^2 = (1 - nug) Q_AA / ((1 - nug) Q_AA + nug H_A) (Qd (Z,) = Q_AA, HA (Z,) MW^2), so
    beta_A(nug_to) = beta_A g_A(nug_from)^2 / g_A(nug_to)^2 (may exceed 1: then off the ridge)."""
    g2 = lambda v: (1 - v) * Qd / ((1 - v) * Qd + v * HA)  # noqa: E731
    return np.asarray(share) * g2(nug_from) / g2(nug_to)


def adopt_setup(case, target="pooled"):
    """Data and fits of run_adopt for ADOPTED[case]: dict names (zones), Z, f0 (free fit), q0 = f0 params, Qd (Z,), HA (Z,),
    fit_at(nug) (refit of ell and per-zone beta at fixed nug, starting also from the exact ridge share of the free fit)."""
    v = ADOPTED[case]
    pairs_df, _, _ = build_targets(read_params(CASES[case][2]), target)
    b = case_buses(case)
    names = sorted(b.zone.unique())
    zi = {n: k for k, n in enumerate(names)}
    Z = len(names)
    zone, load = b.zone.map(zi).to_numpy(), b.load_mw.to_numpy()
    km = bc.chord_km(b.lat.to_numpy(), b.lon.to_numpy())
    pairs = np.stack([pairs_df.a.map(zi), pairs_df.b.map(zi)], 1)
    y, se = pairs_df.observed.to_numpy(), pairs_df.se_year.to_numpy()
    W = bc.zone_matrix(zone, load, Z)
    HA = (W**2).sum(0)
    free, shape = FRAC[v]
    fits = {"exp_nug": bc.fit_bus_corr(km, load, zone, Z, pairs, y, se, *FRAC["exp_nug"])}
    st = ns_starts(free, fits, Z, "exp_nug")
    f0 = bc.fit_bus_corr(km, load, zone, Z, pairs, y, se, free, shape, starts=st + [st[0] | {"nug": NUG_START2}])
    q0 = f0["params"]
    Qd = np.diag(bc.bus_model(km, load, zone, Z, s0=1.0, **bus_kw(q0, shape, None))["WCW"]) / (1 - q0["nug"])
    free_fx = tuple(n for n in free if n != "nug")
    cache = {}

    def fit_at(nug):
        st = ns_starts(free_fx, fits, Z, "exp_nug")
        ridge = np.clip(ridge_share(q0["share"], q0["nug"], nug, Qd, HA), 0.0, 1.0)
        return bc.fit_bus_corr(km, load, zone, Z, pairs, y, se, free_fx, shape, fixed={"nug": nug}, cache=cache,
                               starts=st + [{"ell": q0["ell"], "sharez": ridge}])
    return dict(names=names, Z=Z, f0=f0, q0=q0, Qd=Qd, HA=HA, fit_at=fit_at)


def run_adopt(case, target="pooled"):
    """Refit ADOPTED[case] free and at each fixed nug in ADOPT_NUG (ell and per-zone beta refitted); write
    results/<case>_buscorr_frac/adopted.parquet: variant, nug, fixed, param (ell, share[ZONE], nug), value, chi2, dof,
    dchi2 (flat_profile scale against the free fit), flat (dchi2 < FLAT_CHI2). Prints the flat check and the max
    relative departure of beta_A g_A(nug)^2 from the free fit's (exact ridge: 0)."""
    out = ROOT / "results" / f"{case}_buscorr_frac{FRAC_SUFFIX}"
    v = ADOPTED[case]
    a0 = adopt_setup(case, target)
    names, f0, q0, Qd, HA, fit_at = (a0[k] for k in ("names", "f0", "q0", "Qd", "HA", "fit_at"))
    rows, res = [], [(q0["nug"], False, f0)]
    nugs = ADOPT_NUG
    if target in TARGET_PERIOD:  # nug identified up to a range: scaled dchi2 = (chi2 - chi2_free) / (chi2_free / dof) <= 1
        # summer: the chosen ADOPT_NUG0_S1619; winter: the free fit's nug rounded to 0.01 (the rule behind the NY summer value)
        nug0, rng = (ADOPT_NUG0_S1619[case] if target == "summer1619" else float(np.round(q0["nug"], 2))), {}
        d = lambda f_: (f_["chi2"] - f0["chi2"]) / max(1.0, f0["chi2"] / f0["dof"])  # noqa: E731
        lo, hi = 0.0, NUG_TOP
        t0_, t1_ = d(fit_at(lo)) < 1.0, d(fit_at(hi)) < 1.0
        a_, b_ = (q0["nug"], hi) if not t1_ else (None, None)
        while not t1_ and b_ - a_ > 0.005:
            mid = 0.5 * (a_ + b_)
            a_, b_ = (mid, b_) if d(fit_at(mid)) < 1.0 else (a_, mid)
        hi = hi if t1_ else np.floor(a_ * 100) / 100
        a_, b_ = (lo, q0["nug"]) if not t0_ else (None, None)
        while not t0_ and b_ - a_ > 0.005:
            mid = 0.5 * (a_ + b_)
            a_, b_ = (a_, mid) if d(fit_at(mid)) < 1.0 else (mid, b_)
        lo = NUG_RANGE_LO if t0_ else np.ceil(b_ * 100) / 100  # the range touches 0 but bus_model is singular at nug 0 (co-located buses)
        pd.DataFrame([dict(case=case, target=target, nug0=nug0, lo=lo, hi=hi, touches_0=bool(t0_), touches_1=bool(t1_),
                           chi2_free=f0["chi2"], dof=f0["dof"], scale=max(1.0, f0["chi2"] / f0["dof"]), nug_free=q0["nug"])]
                     ).to_parquet(out / "nug_range.parquet", index=False)
        print(f"  {case} nug range {lo:g}-{hi:g} (touches 0: {bool(t0_)}, touches top {NUG_TOP}: {bool(t1_)})", flush=True)
        nugs = (lo, nug0 - ADOPT_NUG_H, nug0, nug0 + ADOPT_NUG_H, hi)
    for nug in nugs:
        res.append((nug, True, fit_at(nug)))
    c0 = min(f["chi2"] for _, _, f in res)
    infl = max(1.0, f0["chi2"] / f0["dof"])
    g2 = lambda v_: (1 - v_) * Qd / ((1 - v_) * Qd + v_ * HA)  # noqa: E731
    inv0 = q0["share"] * g2(q0["nug"])
    for nug, fx, f in res:
        q = f["params"]
        d = (f["chi2"] - c0) / infl
        common = dict(variant=v, nug=nug, fixed=fx, chi2=f["chi2"], dof=f["dof"], dchi2=d, flat=bool(d < FLAT_CHI2))
        rows += [common | dict(param="ell", value=q["ell"]), common | dict(param="nug", value=nug)]
        rows += [common | dict(param=f"share[{n}]", value=s_) for n, s_ in zip(names, q["share"])]
        ridge_dev = np.max(np.abs(q["share"] * g2(nug) / inv0 - 1))
        print(f"  {case} {v} nug {nug:.4g} ({'fixed' if fx else 'free'}): chi2 {f['chi2']:.4f}/{f['dof']} dchi2 "
              f"{d:.2e} flat {d < FLAT_CHI2}; ell {q['ell']:.4f} km; beta {q['share'].min():.3f}-"
              f"{q['share'].max():.3f}; ridge rel. dev. {ridge_dev:.1e}", flush=True)
    a = pd.DataFrame(rows)
    assert a.flat.all(), f"{case} {target}: an adopted refit is off the flat curve (nothing written)"
    a.to_parquet(out / "adopted.parquet", index=False)
    return a


NUG_GRID_N = 21  # refits on linspace(lo, hi, NUG_GRID_N) over the nug range (grid_cases interpolates ell and beta between them)


def run_nug_grid(case, target="summer1619"):
    """Equal-fit curve theta(nug) on a grid for the nested nug draws: refits of ADOPTED[case] at fixed nug (adopt_setup fit_at)
    on linspace(lo, hi, NUG_GRID_N) of nug_range.parquet, 10 more in its top tenth (where ell bends as dchi2 nears 1), plus nug0, and direct refits at 3 grid midpoints (check=True rows,
    to test the linear interpolation of grid_cases.cp_at_nug). Writes results/<case>_buscorr_frac<suffix>/nug_grid.parquet:
    nug, check, ell (km), share[ZONE], chi2, dchi2 (scaled as nug_range: (chi2 - chi2_free) / max(1, chi2_free / dof))."""
    out = ROOT / "results" / f"{case}_buscorr_frac{FRAC_SUFFIX}"
    r = pd.read_parquet(out / "nug_range.parquet").iloc[0]
    a0 = adopt_setup(case, target)
    f0 = a0["f0"]
    grid = np.unique(np.r_[np.linspace(r.lo, r.hi, NUG_GRID_N), np.linspace(r.hi - 0.1 * (r.hi - r.lo), r.hi, 11), r.nug0].round(10))
    mids = 0.5 * (grid[:-1] + grid[1:])
    chk = mids[np.linspace(0, len(mids) - 1, 3).round().astype(int)]
    scale = max(1.0, f0["chi2"] / f0["dof"])
    rows = []
    for nug, check in [(v, False) for v in grid] + [(v, True) for v in chk]:
        f = a0["fit_at"](float(nug))
        q = f["params"]
        rows.append(dict(case=case, nug=float(nug), check=check, ell=q["ell"], chi2=f["chi2"],
                         dchi2=(f["chi2"] - f0["chi2"]) / scale) | {f"share[{n}]": s_ for n, s_ in zip(a0["names"], q["share"])})
    g = pd.DataFrame(rows)
    g.to_parquet(out / "nug_grid.parquet", index=False)
    print(f"  {case} nug grid {r.lo:g}-{r.hi:g}: {len(grid)} refits + {len(chk)} checks; ell {g.ell.min():.2f}-{g.ell.max():.2f} km; "
          f"max dchi2 {g.dchi2.max():.3f}", flush=True)
    return g


def run_pairz(case, target="pooled"):
    """Variant pairz next to ADOPTED[case] at fixed nug ADOPT_NUG0: the cross-zone factor sqrt(beta_A beta_B) replaced by a free
    per-pair B_AB (B symmetric, unit diagonal), same kernel and nug. ell is KEPT from the ADOPTED fit at nug ADOPT_NUG0
    (adopted.parquet), not refitted. The zone correlation is exact when B_AB = rho_AB sqrt(G_AA G_BB) / ((1 - nug) Q_AB),
    G_AA = (1 - nug) Q_AA + nug H_A. Scores LOYO (prediction = mean of the other years, as pairz is saturated) against ADOPTED
    refitted per fold at nug fixed; writes pairz.parquet (a, b, B, se_B = year sd / sqrt(n), rho, Q) and prints B checks
    (|B| <= 1, min eigenvalue of B; nothing is clipped)."""
    out = ROOT / "results" / f"{case}_buscorr_frac{FRAC_SUFFIX}"
    v, nug = ADOPTED[case], ADOPT_NUG0
    pairs_df, _, tx = build_targets(read_params(CASES[case][2]), target)
    b = case_buses(case)
    names = sorted(b.zone.unique())
    zi = {n: k for k, n in enumerate(names)}
    Z = len(names)
    zone, load = b.zone.map(zi).to_numpy(), b.load_mw.to_numpy()
    km = bc.chord_km(b.lat.to_numpy(), b.lon.to_numpy())
    pairs = np.stack([pairs_df.a.map(zi), pairs_df.b.map(zi)], 1)
    y, se = pairs_df.observed.to_numpy(), pairs_df.se_year.to_numpy()
    a = pd.read_parquet(out / "adopted.parquet")
    a = a[(a.variant == v) & a.fixed & np.isclose(a.nug, nug)].set_index("param").value
    ell = float(a["ell"])
    share = np.array([a[f"share[{n}]"] for n in names])
    free, shape = FRAC[v]
    free_fx = tuple(n for n in free if n != "nug")
    W = bc.zone_matrix(zone, load, Z)
    HA = (W**2).sum(0)
    Q = bc.smooth_q(km, W, dict(ell=ell, kappa=0.0, w=0.0, share=1.0, nug=nug), shape)
    G = (1 - nug) * np.diag(np.diag(Q)) + nug * np.diag(HA)
    f = bc.fit_bus_corr(km, load, zone, Z, pairs, y, se, free_fx, shape, fixed={"nug": nug},
                        starts=[{"ell": ell, "sharez": share}])
    scale = np.sqrt(np.diag(G)[pairs[:, 0]] * np.diag(G)[pairs[:, 1]]) \
        / ((1 - nug) * Q[pairs[:, 0], pairs[:, 1]])  # B_AB = rho scale
    Bp, Yb = y * scale, tx["Y"].to_numpy() * scale
    nyr = np.sum(~np.isnan(Yb), 0)
    se_B = np.nanstd(Yb, 0, ddof=1) / np.sqrt(nyr)
    B = np.eye(Z)
    B[pairs[:, 0], pairs[:, 1]] = B[pairs[:, 1], pairs[:, 0]] = Bp
    ev = np.linalg.eigvalsh(B)
    bad = [pairs_df.pair[i] + f" B={Bp[i]:.3f}" for i in np.flatnonzero(np.abs(Bp) > 1)]
    fo = loyo_folds(tx["Y"].to_numpy())
    cv, _ = refit_folds(km, load, zone, Z, pairs, fo, free_fx, shape, f, None, None, fixed={"nug": nug}, cache={})
    lp = np.array([np.mean(((fo["y_fit"][k][fo["test"][k]] - fo["y_true"][k][fo["test"][k]]) / fo["scale"][k][fo["test"][k]]) ** 2)
                   for k in range(len(fo["keep"]))])
    lo, hi = loyo_expected(np.median(nyr))
    pd.DataFrame(dict(a=pairs_df.a, b=pairs_df.b, B=Bp, se_B=se_B, rho=y, Q=Q[pairs[:, 0], pairs[:, 1]],
                      n_years=nyr)).to_parquet(out / "pairz.parquet", index=False)
    msg = [f"{case} pairz (target {target}, ell {ell:.1f} km kept from {v} at nug {nug}): "
           f"LOYO adopted {cv.mean():.3f}  pairz {lp.mean():.3f}  diff pairz-adopted {np.mean(lp - cv):+.3f} "
           f"(paired se {paired_se(lp, cv):.3f}); folds {len(cv)}; exact-model range {lo:.2f} to {hi:.2f} (n = {np.median(nyr):.0f})",
           f"  adopted chi2 {f['chi2']:.1f}/{f['dof']}; B range {Bp.min():.3f} to {Bp.max():.3f}; |B|>1: {bad or 'none'}; "
           f"min eig(B) {ev.min():.4f}; se_B median {np.median(se_B):.3f} (min {se_B.min():.3f}, max {se_B.max():.3f}); "
           f"adopted implied B = sqrt(beta beta): rms diff {np.sqrt(np.mean((np.sqrt(share[pairs[:, 0]] * share[pairs[:, 1]]) - Bp) ** 2)):.3f}"]
    print("\n".join(msg), flush=True)
    (out / "pairz.txt").write_text("\n".join(msg) + "\n")


def nearest_corr(B, iters=500, tol=1e-10):
    """Higham (2002) nearest correlation matrix to symmetric B (Z, Z) in Frobenius norm: Dykstra alternating projections onto
    the PSD cone and the unit-diagonal set. Returns (Z, Z), unit diagonal, PSD up to tol."""
    Y, dS = np.asarray(B, float).copy(), np.zeros_like(B, dtype=float)
    for _ in range(iters):
        R = Y - dS
        w, V = np.linalg.eigh(R)
        X = (V * np.maximum(w, 0)) @ V.T
        dS = X - R
        Yn = X.copy()
        np.fill_diagonal(Yn, 1.0)
        if np.abs(Yn - Y).max() < tol:
            Y = Yn
            break
        Y = Yn
    return 0.5 * (Y + Y.T)


def factor_corr(B, k, n_start=6, seed=0):
    """Factor-model correlation matrix B_f = L L^T + diag(1 - |L_i|^2) (Z, Z), L (Z, k) with rows rescaled to norm <= 1
    (x_i / max(1, |x_i|)), least squares to the off-diagonal of B (Z, Z); n_start seeded starts (default_rng(seed)).
    Free parameters k Z - k (k - 1) / 2. PSD with unit diagonal by construction."""
    import scipy.optimize
    Z = len(B)
    iu = np.triu_indices(Z, 1)

    def lam(x):
        L = x.reshape(Z, k)
        return L / np.maximum(1.0, np.linalg.norm(L, axis=1, keepdims=True))
    rng = np.random.default_rng(seed)
    best = None
    for _ in range(n_start):
        r = scipy.optimize.least_squares(lambda x: (lam(x) @ lam(x).T - B)[iu], 0.5 * rng.standard_normal(Z * k))
        best = r if best is None or r.cost < best.cost else best
    L = lam(best.x)
    Bf = L @ L.T
    np.fill_diagonal(Bf, 1.0)
    return Bf


def run_pairz_constrained(case, target="summer1619"):
    """LOYO of valid versions of the pairz B on `target`, against ADOPTED[case] held at its free-nug fit (ell and nug of that
    fit set the rho -> B scale; ADOPTED refitted free per fold). Per fold: B from the other years' mean rho (pairs with < 2 years:
    all-year mean, else 0), then (a) Higham nearest correlation matrix, (b) factor models with 1 and 2 factors; predicted
    rho_AB = B_AB / scale_AB; loss = mean over test pairs of ((pred - y_true) / fold scale)^2 as run_pairz. Paired se over folds
    as run_pairz. Writes results/<case>_buscorr_frac<suffix>/pairz_constrained.txt. No OPF solves."""
    out = ROOT / "results" / f"{case}_buscorr_frac{FRAC_SUFFIX}"
    v = ADOPTED[case]
    pairs_df, _, tx = build_targets(read_params(CASES[case][2]), target)
    b = case_buses(case)
    names = sorted(b.zone.unique())
    zi = {n: k for k, n in enumerate(names)}
    Z = len(names)
    zone, load = b.zone.map(zi).to_numpy(), b.load_mw.to_numpy()
    km = bc.chord_km(b.lat.to_numpy(), b.lon.to_numpy())
    pairs = np.stack([pairs_df.a.map(zi), pairs_df.b.map(zi)], 1)
    y, se = pairs_df.observed.to_numpy(), pairs_df.se_year.to_numpy()
    free, shape = FRAC[v]
    fits = {"exp_nug": bc.fit_bus_corr(km, load, zone, Z, pairs, y, se, *FRAC["exp_nug"])}
    st = ns_starts(free, fits, Z, "exp_nug")
    f0 = bc.fit_bus_corr(km, load, zone, Z, pairs, y, se, free, shape, starts=st + [st[0] | {"nug": NUG_START2}])
    q0 = f0["params"]
    W = bc.zone_matrix(zone, load, Z)
    HA = (W**2).sum(0)
    nug = q0["nug"]
    Q = bc.smooth_q(km, W, dict(ell=q0["ell"], kappa=0.0, w=0.0, share=1.0, nug=nug), shape)
    G = (1 - nug) * np.diag(np.diag(Q)) + nug * np.diag(HA)
    ia, ib = pairs[:, 0], pairs[:, 1]
    scale = np.sqrt(np.diag(G)[ia] * np.diag(G)[ib]) / ((1 - nug) * Q[ia, ib])
    Y = tx["Y"].to_numpy()
    fo = loyo_folds(Y)
    cv, _ = refit_folds(km, load, zone, Z, pairs, fo, free, shape, f0, None, None, fixed=None, cache={})
    allm = np.nan_to_num(np.nanmean(Y, 0))
    variants = {"pairz (unconstrained)": (lambda B: B, Z * (Z - 1) // 2), "nearest corr (Higham)": (nearest_corr, Z * (Z - 1) // 2),
                "factor k=1": (lambda B: factor_corr(B, 1), Z), "factor k=2": (lambda B: factor_corr(B, 2), 2 * Z - 1)}
    F = len(fo["keep"])
    lp = {n: np.zeros(F) for n in variants}
    for k in range(F):
        yk = np.where(fo["keep"][k], fo["y_fit"][k], allm)
        B = np.eye(Z)
        B[ia, ib] = B[ib, ia] = yk * scale
        ts = fo["test"][k]
        for n, (fn, _) in variants.items():
            Bn = fn(B)
            pred = Bn[ia, ib] / scale
            lp[n][k] = np.mean(((pred[ts] - fo["y_true"][k][ts]) / fo["scale"][k][ts]) ** 2)
    nyr = np.sum(~np.isnan(Y), 0)
    lo, hi = loyo_expected(np.median(nyr))
    L = [f"{case} pairz constrained (target {target}); ADOPTED {v} free fit: ell {q0['ell']:.1f} km, nug {nug:.4g}, chi2 {f0['chi2']:.1f}/{f0['dof']}, "
         f"{Z + 2} parameters; folds {F}; exact-model range {lo:.2f} to {hi:.2f}",
         f"LOYO ADOPTED (free nug, refitted per fold) {cv.mean():.3f}"]
    for n, (_, npar) in variants.items():
        L.append(f"LOYO {n} ({npar} parameters) {lp[n].mean():.3f}; diff {n} - ADOPTED {np.mean(lp[n] - cv):+.3f} (paired se {paired_se(lp[n], cv):.3f})")
    print("\n".join(L), flush=True)
    (out / "pairz_constrained.txt").write_text("\n".join(L) + "\n")


def run_higham(case, target="summer1619"):
    """Higham variant of pairz (opt-in LMPSENS_CORR_VARIANT=higham in grid_cases): cross-zone factor B(ell, nug) = Higham nearest
    correlation matrix of the per-pair B_AB = rho_obs scale_AB (scale_AB = sqrt(G_AA G_BB) / ((1 - nug) Q_AB)); predicted
    rho_AB = B_AB / scale_AB. ell is held at the ADOPTED fixed-nug fit at nug0 (free, it is unidentified); chi2 = sum ((y - pred) / se)^2;
    nug0 = ADOPT_NUG0_S1619[case] (the chi2 profile is flat below the range end), range = nug with chi2 - chi2(nug0) scaled dchi2 <= 1 (scale =
    max(1, chi2/dof) of the ADOPTED free fit, same as run_adopt). Writes higham.parquet (nug, ell, chi2, a, b, B: rows at the range ends,
    nug0 -/+ ADOPT_NUG_H, nug0) and higham_range.parquet (nug0, lo, hi, ...) in results/<case>_buscorr_frac<suffix>/. No OPF solves."""
    import scipy.optimize
    out = ROOT / "results" / f"{case}_buscorr_frac{FRAC_SUFFIX}"
    v = ADOPTED[case]
    pairs_df, _, tx = build_targets(read_params(CASES[case][2]), target)
    b = case_buses(case)
    names = sorted(b.zone.unique())
    zi = {n: k for k, n in enumerate(names)}
    Z = len(names)
    zone, load = b.zone.map(zi).to_numpy(), b.load_mw.to_numpy()
    km = bc.chord_km(b.lat.to_numpy(), b.lon.to_numpy())
    pairs = np.stack([pairs_df.a.map(zi), pairs_df.b.map(zi)], 1)
    ia, ib = pairs[:, 0], pairs[:, 1]
    y, se = pairs_df.observed.to_numpy(), pairs_df.se_year.to_numpy()
    free, shape = FRAC[v]
    fits = {"exp_nug": bc.fit_bus_corr(km, load, zone, Z, pairs, y, se, *FRAC["exp_nug"])}
    st = ns_starts(free, fits, Z, "exp_nug")
    f0 = bc.fit_bus_corr(km, load, zone, Z, pairs, y, se, free, shape, starts=st + [st[0] | {"nug": NUG_START2}])
    W = bc.zone_matrix(zone, load, Z)
    HA = (W**2).sum(0)
    infl = max(1.0, f0["chi2"] / f0["dof"])

    def at(nug, ell):
        Q = bc.smooth_q(km, W, dict(ell=ell, kappa=0.0, w=0.0, share=1.0, nug=nug), shape)
        d = (1 - nug) * np.diag(Q) + nug * HA
        scale = np.sqrt(d[ia] * d[ib]) / ((1 - nug) * Q[ia, ib])
        B = np.eye(Z)
        B[ia, ib] = B[ib, ia] = y * scale
        B = nearest_corr(B)
        return float(np.sum(((y - B[ia, ib] / scale) / se) ** 2)), B

    nug0 = ADOPT_NUG0_S1619[case]  # chi2 is flat (B absorbs nug) below the range end, so the minimum is arbitrary: keep the ADOPTED nug0
    ad = pd.read_parquet(out / "adopted.parquet")
    ell0 = float(ad[(ad.variant == v) & ad.fixed & np.isclose(ad.nug, nug0) & (ad.param == "ell")].value.iloc[0])

    def best(nug):  # ell fixed at the ADOPTED fit at nug0: ell is unidentified once B is free, and refitting it makes B(nug) jump
        c, B = at(nug, ell0)
        return c, ell0, B
    c0 = best(nug0)[0]
    d = lambda n: (best(n)[0] - c0) / infl - 1.0  # noqa: E731
    t0_, t1_ = d(NUG_RANGE_LO) < 0, d(NUG_TOP) < 0
    lo = NUG_RANGE_LO if t0_ else np.ceil(scipy.optimize.brentq(d, NUG_RANGE_LO, nug0, xtol=1e-3) * 100) / 100
    hi = NUG_TOP if t1_ else np.floor(scipy.optimize.brentq(d, nug0, NUG_TOP, xtol=1e-3) * 100) / 100
    rows = []
    for nug in (lo, nug0 - ADOPT_NUG_H, nug0, nug0 + ADOPT_NUG_H, hi):
        c, ell, B = best(nug)
        rows.append(pd.DataFrame(dict(nug=nug, ell=ell, chi2=c, a=pairs_df.a.to_numpy(), b=pairs_df.b.to_numpy(), B=B[ia, ib])))
        print(f"  {case} higham nug {nug:.4g}: chi2 {c:.3f}, dchi2/scale {(c - c0) / infl:+.3f}, ell {ell:.2f} km, "
              f"B {B[ia, ib].min():.3f} to {B[ia, ib].max():.3f}, min eig {np.linalg.eigvalsh(B).min():.4f}", flush=True)
    pd.concat(rows, ignore_index=True).to_parquet(out / "higham.parquet", index=False)
    pd.DataFrame([dict(case=case, target=target, nug0=nug0, lo=lo, hi=hi, touches_0=bool(t0_), touches_1=bool(t1_), chi2_min=c0,
                       dof=f0["dof"], scale=infl, nug_free=f0["params"]["nug"])]).to_parquet(out / "higham_range.parquet", index=False)
    print(f"{case} higham: nug0 {nug0}, range {lo:g}-{hi:g} (touches 0: {bool(t0_)}, touches {NUG_TOP}: {bool(t1_)}); "
          f"chi2_min {c0:.2f} (ADOPTED free {f0['chi2']:.1f}/{f0['dof']}, scale {infl:.2f})", flush=True)


# --local: equal-fit family. Kernel C = (1 - nug) [p e^(-d/ell_s) + (1 - p) c_long(d)] off the diagonal, c_long the
# chosen --frac variant's long-range form (exp or matern52, with its share / sharez); the short part, like the nugget,
# mostly adds to Q_AA, so (p, ell_s) and nug trade off at nearly constant chi2. Grid over (ell_s, p), nug and the
# long-range parameters refitted at each point; the family is delta chi2 <= FAMILY_CHI2.
ELL_S = (2.0, 5.0, 10.0, 25.0, 50.0)
P_LOCAL = (0.0, 0.1, 0.2, 0.4, 0.6, 0.8)
FAMILY_CHI2 = 4.0
LOCAL_KM = (1.0, 10.0, 50.0)
NUG_FLOOR = 1e-9  # bus_model needs nug > 0 with co-located buses; only for implied rho when a fit puts nug at 0


def run_local(case, target="pooled"):
    """Profile the local + long-range kernel over ELL_S x P_LOCAL for the chosen --frac variant; writes
    local_family.parquet and a section of summary.md in results/<case>_buscorr_frac/."""
    import re
    out = ROOT / "results" / f"{case}_buscorr_frac{FRAC_SUFFIX}"
    text = (out / "summary.md").read_text().split("\n## Equal-fit family")[0].rstrip("\n")
    pick = re.search(r"\*\*Chosen model \(LOYO rule\): (\w+)\*\*", text).group(1)
    free, long = FRAC[pick]
    shape = {"exponential": "exp_local", "matern52": "matern52_local"}[long]  # KeyError: no local form for ns_exp
    praw = read_params(CASES[case][2])
    pairs_df, frac, tx = build_targets(praw, target)
    b = case_buses(case)
    names = sorted(b.zone.unique())
    zi = {n: k for k, n in enumerate(names)}
    Z = len(names)
    zone = b.zone.map(zi).to_numpy()
    load = b.load_mw.to_numpy()
    km = bc.chord_km(b.lat.to_numpy(), b.lon.to_numpy())
    pairs = np.stack([pairs_df.a.map(zi), pairs_df.b.map(zi)], 1)
    y, se = pairs_df.observed.to_numpy(), pairs_df.se_year.to_numpy()
    W = bc.zone_matrix(zone, load, Z)
    LA, sdf = W.sum(0), frac.reindex(names).to_numpy()
    iu = np.triu_indices(len(load), 1)
    t0 = time.perf_counter()
    # p = 0 is the chosen model whatever ell_s: fit it once, started from the chosen fit in params.parquet
    par = pd.read_parquet(out / "params.parquet").query("variant == @pick").set_index("param").value
    start = {n: (par[[f"{bc.VECTOR[n]}[{lab}]" for lab in names]].to_numpy() if n in bc.VECTOR else par[n])
             for n in free}
    base = bc.fit_bus_corr(km, load, zone, Z, pairs, y, se, free, shape, starts=[start],
                           fixed={"ell2": ELL_S[0], "p": 0.0})
    print(f"  {case} p = 0 base ({pick}): chi2 {base['chi2']:.3f}, nug {np.round(base['params']['nug'], 4)}",
          flush=True)
    rows, cache = [], {}
    for es in ELL_S:
        prev = base["named"]  # warm start along p from the p = 0 (chosen) fit
        for p in P_LOCAL:
            f = base if p == 0 else bc.fit_bus_corr(km, load, zone, Z, pairs, y, se, free, shape, cache=cache,
                                                    starts=[prev, base["named"]], fixed={"ell2": es, "p": p})
            prev, q = f["named"], f["params"]
            m = bc.bus_model(km, load, zone, Z, sd_frac=sdf, **(bus_kw(q, shape, None) |
                                                                {"nug": np.maximum(q["nug"], NUG_FLOOR)}))
            rk = within_rho(q["nug"], zone, load, Z, bc.kernel(np.array(LOCAL_KM), shape, q["ell"], es, p))
            sh = np.atleast_1d(q["share"])
            rows.append(dict(ell_s=es, p=p, chi2=f["chi2"], dof=f["dof"], nug=q["nug"], ell=q["ell"],
                             share_median=np.median(sh), rho_median=float(np.median(m["R"][iu])),
                             **{f"rho_{d:g}km": r for d, r in zip(LOCAL_KM, rk)},
                             s_mean=float(m["s_zone"] @ LA / LA.sum()), s_min=m["s_zone"].min(),
                             s_max=m["s_zone"].max()))
    fam = pd.DataFrame(rows)
    fam["dchi2"] = fam.chi2 - fam.chi2.min()
    fam["family"] = fam.dchi2 <= FAMILY_CHI2
    fam.to_parquet(out / "local_family.parquet")
    secs = time.perf_counter() - t0
    F = fam[fam.family]
    L = ["", "## Equal-fit family: local + long-range kernel", "",
         f"Kernel off the diagonal: C = (1 - nug) [p e^(-d/ell_s) + (1 - p) c_long(d/ell)], c_long the {long} form of "
         f"the chosen variant {pick} (free: {', '.join(free)}), shape {shape}. At each (ell_s, p) the free parameters "
         f"are refitted (uncapped least squares; warm starts from the previous p at the same ell_s and from the p = 0 "
         f"fit, which is fitted once, started from the chosen fit in params.parquet, and shared by every ell_s). s_z: bus sd / bus load (zone sd matched to the observed); mean weighted by zone load. Family: "
         f"delta chi2 <= {FAMILY_CHI2:g} from the best grid point ({len(F)} of {len(fam)} points; {secs:.0f} s, "
         f"{len(fam) - len(ELL_S) + 1} fits). Within-zone bus rho at d km: (1 - nug) [p e^(-d/ell_s) + (1 - p) c_long(d/ell)].", "",
         f"Within the family: rho at 10 km {F['rho_10km'].min():.3g} to {F['rho_10km'].max():.3g}; rho at 1 km "
         f"{F['rho_1km'].min():.3g} to {F['rho_1km'].max():.3g}; load-weighted mean s_z {F.s_mean.min():.4f} to "
         f"{F.s_mean.max():.4f} (zone s_z {F.s_min.min():.4f} to {F.s_max.max():.4f}); nug {F.nug.min():.3g} to "
         f"{F.nug.max():.3g} (nugget share).", "",
         "| ell_s km | p | chi2 / dof | delta chi2 | family | nugget share | ell km | beta median | rho 1 km | rho 10 km | "
         "rho 50 km | rho median | s_z mean | s_z min | s_z max |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    L += [f"| {r.ell_s:g} | {r.p:g} | {r.chi2:.1f} / {r.dof} | {r.dchi2:.1f} | {'yes' if r.family else ''} | "
          f"{r.nug:.3g} | {r.ell:.4g} | {r.share_median:.3g} | {r.rho_1km:.3g} | {r.rho_10km:.3g} | {r.rho_50km:.3g} | "
          f"{r.rho_median:.3g} | {r.s_mean:.4f} | {r.s_min:.4f} | {r.s_max:.4f} |" for r in fam.itertuples()]
    (out / "summary.md").write_text(text + "\n" + "\n".join(L) + "\n")
    print(f"{case} local family ({pick}, {shape}): {len(F)}/{len(fam)} points with delta chi2 <= {FAMILY_CHI2:g}; "
          f"rho10 {F['rho_10km'].min():.3g}-{F['rho_10km'].max():.3g}; s_z mean {F.s_mean.min():.4f}-"
          f"{F.s_mean.max():.4f}; {secs:.0f} s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", nargs="+", default=list(CASES))
    ap.add_argument("--unidentified", action="store_true", help="also fit ns_exp_sizez (per-zone ell and kappa)")
    ap.add_argument("--target", choices=TARGETS, default="pooled",
                    help="summer 16-19 cell, or rho pooled over all season x hour-block cells (results/<case>_buscorr_pooled)")
    ap.add_argument("--max-nfev", type=int, default=None, help="cap on residual evaluations per LOYO/LOPO/LOCO refit")
    ap.add_argument("--frac", action="store_true",
                    help="fractional local noise, nugget share nug (FRAC variants and nug profile; results/<case>_buscorr_frac)")
    ap.add_argument("--local", action="store_true",
                    help="equal-fit family of local + long-range kernels for the chosen --frac variant (run --frac first)")
    ap.add_argument("--pairz", action="store_true", help="free per-pair cross-zone factor B_AB next to ADOPTED (run_pairz; needs --adopt first)")
    ap.add_argument("--pairz-constrained", action="store_true", help="LOYO of Higham / factor-model versions of pairz B (run_pairz_constrained)")
    ap.add_argument("--higham", action="store_true", help="Higham-projected pairz B with its nug0 and range (run_higham)")
    ap.add_argument("--nug-grid", action="store_true",
                    help="refits on a grid over the nug range for the nested nug draws (run_nug_grid; needs --adopt first)")
    ap.add_argument("--adopt", action="store_true",
                    help="refit the adopted --frac variant at fixed nug ADOPT_NUG (results/<case>_buscorr_frac/adopted.parquet)")
    args = ap.parse_args()
    FRAC_SUFFIX = TARGET_SUFFIX[args.target]  # derived, so a pooled fit never lands in an s1619 dir
    for c in args.case:
        if args.pairz_constrained:
            run_pairz_constrained(c, args.target)
        elif args.higham:
            run_higham(c, args.target)
        elif args.pairz:
            run_pairz(c, args.target)
        elif args.adopt:
            run_adopt(c, args.target)
        elif args.nug_grid:
            run_nug_grid(c, args.target)
        elif args.local:
            run_local(c, args.target)
        elif args.frac:
            run_frac(c, args.target, args.max_nfev)
        else:
            run(c, args.unidentified, args.target, args.max_nfev)
