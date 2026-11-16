"""Feasibility check: load-forecast-error correlation between two NYISO zones as a function of distance, and how such a
decay could be carried over to the buses of IEEE case118, which has no geography.

Part 1, NYISO (11 zones, 55 pairs). Each zone gets an approximate load-centre coordinate (ZONE_COORDS: a city in the
zone, chosen by hand, not a load-weighted centroid); distance = great-circle distance between centres, km.
Pair correlations (all MW errors, day-ahead, 2015-2025, results/nyiso_errors and results/nyiso_params):
  hourly        Pearson correlation of hourly errors over the whole record, as figures/nyiso_errors.py fig3. se from a
                bootstrap over whole calendar months (B_MONTH replicates, seed SEED), since errors persist from day to
                day (lag-24 h autocorrelation 0.42).
  within_month  mean over the 132 month-year cells of rho, the correlation within a cell (each zone's errors centred
                on the cell mean; params.parquet, whole day): the model's correlation parameter, without the slow
                common drift of the bias. se: sd over the 11 annual means / sqrt(11) (se_year), and the within-cell
                sampling se sqrt(mean se^2 / 132) (se_cell).
  dep_b, dep_log_s  correlation between zones of the same-month-year departures of b (bias / sd) and log_s
                (log(sd / load)) from their seasonal curves, net of correlated sampling noise, per pair (the
                pair-average is in results/nyiso_params/departure_corr.parquet). Sampling-error correlations from the
                1-day bootstrap of experiments/nyiso_departures.py (--day-boot replicates, seed SEED + 1); se from a
                bootstrap over whole years (--boot replicates, seed SEED + 2).
Fits: M1 c(d) = c0 exp(-d / L); M2 c(d) = c0 + c1 exp(-d / L) with c0, c1 in [0, 1] (a free floor goes negative
and is not identified) (least squares; departures weighted by 1 / se^2).
se of the parameters three ways: least squares (pairs as independent, iid residuals), leave-one-zone-out jackknife
(drops a zone's 10 pairs; pairs share zones, so this is the honest one), and the month bootstrap (sampling noise
only). Mantel test of corr against distance: zone labels permuted (N_PERM, seed SEED + 3).

Part 2, case118 (data/pglib, PGLib v23.07). Distances between the 99 load buses (Pd > 0): hop count; shortest path
in branch reactance (p.u.); Thevenin (resistance-type) distance Z_ii + Z_jj - 2 Z_ij with Z the pseudo-inverse of the
DC susceptance Laplacian (p.u.; checked against a grounded solve); and shortest path in km implied by each line's reactance, X(ohm) = x baseKV^2 /
baseMVA at X_PER_KM ohm/km (transformers 0 km). Mappings of these to km, and for each the fitted decay's correlation
matrix over the 99 load buses (diagonal 1): minimum eigenvalue and mean off-diagonal.

Writes results/nyiso_distance/: pairs.parquet (per pair and kind: km, corr, se), fits.parquet, zone_bias.parquet,
case118.npz (load-bus distance matrices), mappings.parquet, shapes.parquet (part 3 fits and CV),
case118_matrix.parquet, zone_load.parquet, summary.md.

Part 3: shape of c(d) near 0 (exponential, Gaussian, Matern 3/2 and 5/2) and size attenuation rho_ij = c(d) a_i a_j,
a_i^2 = 1 / (1 + (kappa / L_i)^beta), compared by leave-one-zone-out prediction error on the 55 hourly pairs; the
chosen model applied to case118's load buses (Thevenin distance, three km scales, a_i from each bus's Pd).

Run:  uv run python experiments/nyiso_distance.py [--boot 400] [--month-boot 400] [--day-boot 200]
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from experiments.nyiso_errors import ZONES
from experiments.nyiso_params import PAIRS

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / "nyiso_distance"
SEED = 20261113
N_PERM = 9999
X_PER_KM = 0.4    # ohm/km, a typical positive-sequence reactance of 138-345 kV overhead lines (assumed, not fitted)
# Approximate load centres (lat, lon in degrees): a city in each zone, picked by hand.
ZONE_COORDS = {"WEST": ("Buffalo", 42.886, -78.878), "GENESE": ("Rochester", 43.157, -77.616),
               "CENTRL": ("Syracuse", 43.048, -76.147), "NORTH": ("Plattsburgh", 44.699, -73.453),
               "MHKVL": ("Utica", 43.100, -75.233), "CAPITL": ("Albany", 42.653, -73.756),
               "HUDVL": ("Poughkeepsie", 41.700, -73.921), "MILLWD": ("Millwood", 41.193, -73.794),
               "DUNWOD": ("Yonkers", 40.931, -73.899), "NYC": ("New York City (lower Manhattan)", 40.713, -74.006),
               "LONGIL": ("Hicksville (central Long Island)", 40.768, -73.525)}
lines = []


def report(s=""):
    print(s)
    lines.append(s)


# --- part 1: NYISO ------------------------------------------------------------------------------------------------

def great_circle_km(lat, lon):
    """(Z, Z) haversine distance between points (Z,) in degrees, Earth radius 6371 km."""
    p, l = np.radians(lat), np.radians(lon)
    a = (np.sin((p[:, None] - p[None]) / 2) ** 2
         + np.cos(p[:, None]) * np.cos(p[None]) * np.sin((l[:, None] - l[None]) / 2) ** 2)
    return 2 * 6371.0 * np.arcsin(np.sqrt(a))


def month_sums(errors):
    """Per calendar month of hourly errors e (T, Z): count (M,), sum e (M, Z), sum e e^T (M, Z, Z)."""
    w = errors.pivot(index="t", columns="zone", values="error")[ZONES].dropna()
    e = w.to_numpy()
    _, m = np.unique(w.index.to_period("M"), return_inverse=True)
    M = m.max() + 1
    n = np.bincount(m, minlength=M).astype(float)
    s1 = np.zeros((M, len(ZONES)))
    np.add.at(s1, m, e)
    s2 = np.zeros((M, len(ZONES), len(ZONES)))
    np.add.at(s2, m, e[:, :, None] * e[:, None, :])
    return n, s1, s2


def corr_from_sums(n, s1, s2):
    """Pearson correlation (..., Z, Z) from totals n (...,), s1 (..., Z), s2 (..., Z, Z)."""
    mu = s1 / n[..., None]
    cov = s2 / n[..., None, None] - mu[..., :, None] * mu[..., None, :]
    sd = np.sqrt(np.einsum("...ii->...i", cov))
    return cov / (sd[..., :, None] * sd[..., None, :])


def hourly_corr(errors, n_boot, rng):
    """Whole-record pair correlations (P,) and month-bootstrap replicates (B, P)."""
    n, s1, s2 = month_sums(errors)
    i, j = np.array(PAIRS).T
    est = corr_from_sums(n.sum(), s1.sum(0), s2.sum(0))[i, j]
    W = rng.multinomial(len(n), np.full(len(n), 1 / len(n)), size=n_boot).astype(float)    # (B, M) month counts
    reps = corr_from_sums(W @ n, W @ s1, np.einsum("bm,mij->bij", W, s2))[:, i, j]
    return est, reps


def within_month_corr(params):
    """Mean over month-year cells of rho per pair (P,), se over years (P,), within-cell sampling se (P,)."""
    r = params[(params.parameter == "rho") & (params.grouping == "month") & (params.block == "all")]
    names = [f"{ZONES[i]}|{ZONES[j]}" for i, j in PAIRS]
    g = r.groupby("zone")
    est = g.value.mean().reindex(names).to_numpy()
    annual = r.groupby(["zone", "year"]).value.mean().unstack().reindex(names).to_numpy()
    se_year = annual.std(1, ddof=1) / np.sqrt(annual.shape[1])
    se_cell = np.sqrt((g.se.apply(lambda s: np.mean(s**2)) / g.size()).reindex(names).to_numpy())
    return est, se_year, se_cell


def pair_net_corr(d, se, Rzz):
    """Per-pair correlation of true departures net of correlated sampling noise:
    (mean d_u d_v - mean c_uv se_u se_v) / sqrt(s2_u s2_v), s2 = mean d^2 - mean se^2. d, se (Z, Y, 12); Rzz (Z, Z,
    Y, 12). Returns (P,), nan where s2 <= 0."""
    i, j = np.array(PAIRS).T
    s2 = np.nanmean(d**2, (1, 2)) - np.nanmean(se**2, (1, 2))
    prod = np.nanmean(d[i] * d[j], (1, 2))
    samp = np.nanmean(Rzz[i, j] * se[i] * se[j], (1, 2))
    with np.errstate(invalid="ignore"):
        return (prod - samp) / np.sqrt(s2[i] * s2[j])


def departure_corrs(errors, n_day, n_boot, seed):
    """Per-pair departure correlations for b and log_s: {p: (est (P,), year-bootstrap reps (B, P))}."""
    from experiments.nyiso_departures import PARS, block, load, sampling_corr
    from experiments.nyiso_params import daily_sums

    d, se, years = load(pd.read_parquet(ROOT / "nyiso_params" / "departures.parquet"))
    days, n, pw, A, C = daily_sums(errors)
    R, _, _ = sampling_corr(days, n, pw, A, C, years, n_day, np.random.default_rng(seed))
    idx = np.random.default_rng(seed + 1).integers(0, len(years), size=(n_boot, len(years)))
    out = {}
    for p in ["b", "log_s"]:
        Rzz = block(R, PARS.index(p), PARS.index(p))
        est = pair_net_corr(d[p], se[p], Rzz)
        reps = np.array([pair_net_corr(d[p][:, ix], se[p][:, ix], Rzz[:, :, ix]) for ix in idx])
        out[p] = (est, reps)
    return out


def m1(x, c0, L):
    return c0 * np.exp(-x / L)


def m2(x, c0, c1, L):
    return c0 + c1 * np.exp(-x / L)


MODELS = {"M1": (m1, ["c0", "L"], [0.8, 300.0], ([-1, 1.0], [1, 1e5])),
          "M2": (m2, ["c0", "c1", "L"], [0.1, 0.6, 200.0], ([0, 0, 1.0], [1, 1, 1e5]))}   # floor c0 >= 0


def fit(model, x, y, sigma=None):
    """Least-squares fit of a decay model; returns (params, ols se) or nans if it fails."""
    import scipy.optimize
    f, names, p0, bounds = MODELS[model]
    ok = np.isfinite(y)
    try:
        p, cov = scipy.optimize.curve_fit(f, x[ok], y[ok], p0=p0, bounds=bounds,
                                          sigma=None if sigma is None else sigma[ok], maxfev=20000)
        return p, np.sqrt(np.diag(cov))
    except (RuntimeError, ValueError):
        return np.full(len(names), np.nan), np.full(len(names), np.nan)


def mantel(dist, y, rng, n_perm=N_PERM):
    """Pearson r between pair values y (P,) and distances, and its permutation p-value (zone labels permuted)."""
    i, j = np.array(PAIRS).T
    Z = len(ZONES)
    Y = np.full((Z, Z), np.nan)
    Y[i, j] = Y[j, i] = y
    ok = np.isfinite(y)
    r0 = np.corrcoef(dist[i, j][ok], y[ok])[0, 1]
    perms = np.array([rng.permutation(Z) for _ in range(n_perm)])
    yp = Y[perms[:, i], perms[:, j]]                                    # (n_perm, P)
    rp = np.array([np.corrcoef(dist[i, j][np.isfinite(v)], v[np.isfinite(v)])[0, 1] for v in yp])
    return r0, (1 + np.sum(np.abs(rp) >= abs(r0))) / (n_perm + 1)


def analyse(kind, km, y, se, reps=None, weighted=False):
    """Fit both models; jackknife over zones; bootstrap se if replicates given. Returns rows for fits.parquet."""
    i, j = np.array(PAIRS).T
    rows = []
    sig = se if weighted else None
    for model, (f, names, _, _) in MODELS.items():
        p, se_ols = fit(model, km, y, sig)
        ok = np.isfinite(y)
        res = (y - f(km, *p))[ok]
        w = 1 / se[ok] ** 2 if weighted else np.ones(ok.sum())
        r2 = 1 - np.sum(w * res**2) / np.sum(w * (y[ok] - np.average(y[ok], weights=w)) ** 2)
        jk = np.array([fit(model, km[(i != z) & (j != z)], y[(i != z) & (j != z)],
                           None if sig is None else sig[(i != z) & (j != z)])[0] for z in range(len(ZONES))])
        se_jk = np.sqrt((len(jk) - 1) / len(jk) * np.sum((jk - jk.mean(0)) ** 2, 0))
        se_bt = (np.nanstd([fit(model, km, r, sig)[0] for r in reps], 0, ddof=1) if reps is not None
                 else np.full(len(names), np.nan))
        for k, nm in enumerate(names):
            rows.append(dict(kind=kind, model=model, param=nm, value=p[k], se_ols=se_ols[k], se_jk=se_jk[k],
                             se_boot=se_bt[k], jk_min=jk[:, k].min(), jk_max=jk[:, k].max(), r2=r2,
                             resid_sd=np.sqrt(np.mean(res**2)), rms_se=np.sqrt(np.nanmean(se**2)), n=int(ok.sum())))
    return rows


# --- part 2: case118 ----------------------------------------------------------------------------------------------

def case118_distances():
    """Distances between load buses (L = 99): dict of (L, L) arrays hops, xpath (p.u.), thevenin (p.u.), km_implied;
    load-bus ids; implied lengths of the lines (km)."""
    import scipy.sparse.csgraph
    from lmpsens.matpower import pglib_case

    case, _ = pglib_case()
    bus, br = case.bus, case.branch[case.branch[:, 10] > 0]
    index = {b: k for k, b in enumerate(case.bus_ids)}
    N = len(bus)
    f = np.array([index[int(b)] for b in br[:, 0]])
    t = np.array([index[int(b)] for b in br[:, 1]])
    tap = np.where(br[:, 8] == 0, 1.0, br[:, 8])
    x = br[:, 3] * tap
    kv = bus[:, 9]
    is_line = (br[:, 8] == 0) & (kv[f] == kv[t])
    km_line = np.where(is_line, x * kv[f] ** 2 / case.base_mva / X_PER_KM, 1e-6)  # transformers ~0 km

    def path(weight):
        G = np.full((N, N), np.inf)
        for a, b, w in zip(f, t, weight):                       # parallel branches: the shortest one
            G[a, b] = G[b, a] = min(G[a, b], w)
        G[~np.isfinite(G)] = 0                                   # dense csgraph: 0 = no edge
        return scipy.sparse.csgraph.shortest_path(G, directed=False)

    A = np.zeros((len(br), N))
    A[np.arange(len(br)), f], A[np.arange(len(br)), t] = 1, -1
    Lap = A.T @ (A / x[:, None])
    # Pseudo-inverse via inv(Lap + J) - J, J = 11^T / N (exact for a connected network); np.linalg.pinv keeps the
    # numerically zero eigenvalue (~1e-14) and loses ~5% on Z_ii + Z_jj - 2 Z_ij to cancellation.
    J = np.full((N, N), 1 / N)
    Zp = np.linalg.inv(Lap + J) - J
    dz = np.diag(Zp)
    thev = dz[:, None] + dz[None] - 2 * Zp
    load = np.flatnonzero(bus[:, 2] > 0)
    sel = np.ix_(load, load)
    D = {"hops": path(np.ones(len(br)))[sel], "xpath": path(x)[sel], "thevenin": np.maximum(thev[sel], 0),
         "km_implied": path(km_line)[sel]}
    return D, case.bus_ids[load], km_line[is_line], bus[load, 2]


def corr_matrix(km, model, p):
    """Correlation matrix from a distance matrix (km) and fitted decay, diagonal 1."""
    C = MODELS[model][0](km, *p)
    np.fill_diagonal(C, 1.0)
    return C


def describe(x):
    q = np.quantile(x, [0, 0.1, 0.5, 0.9, 1])
    return " / ".join(f"{v:.3g}" for v in q)



# --- part 3: shape near d = 0 and size attenuation ------------------------------------------------------------------

# Correlation shapes r(h), h = d / L, r(0) = 1. The exponential has slope -1/L at 0; the others are flat there.
SHAPES = {"exponential": lambda h: np.exp(-h),
          "gaussian": lambda h: np.exp(-h**2),
          "matern32": lambda h: (1 + np.sqrt(3) * h) * np.exp(-np.sqrt(3) * h),
          "matern52": lambda h: (1 + np.sqrt(5) * h + 5 * h**2 / 3) * np.exp(-np.sqrt(5) * h)}
# Size variants: "dist" c0 r(d/L) (no size term); "size1" r(d/L) a_i a_j, c(0) = 1; "size_c0" c0 r(d/L) a_i a_j;
# "size_beta" r(d/L) a_i a_j with a^2 = 1 / (1 + (K / L_i)^beta). K (MW) is the zone load at which a^2 = 1/2; with
# beta = 1 it is kappa = (local noise variance per MW) / (smooth sd per MW)^2.
VARIANTS = {"dist": ["c0", "L"], "size1": ["L", "kappa"], "size_c0": ["c0", "L", "kappa"],
            "size_beta": ["L", "kappa", "beta"]}


def atten(load, kappa, beta=1.0):
    """a = sqrt(1 / (1 + (kappa / load)^beta)), load (MW) any shape: share of a load's error sd that is smooth."""
    return 1 / np.sqrt(1 + (kappa / load) ** beta)


def unpack(variant, theta):
    """Parameter vector (c0, logL, logkappa, beta as present) -> dict c0, L, kappa, beta."""
    t = dict(zip(VARIANTS[variant], theta))
    return dict(c0=t.get("c0", 1.0), L=np.exp(t["L"]), kappa=np.exp(t["kappa"]) if "kappa" in t else 0.0,
                beta=t.get("beta", 1.0))


def predict(shape, variant, theta, d, li, lj):
    """Predicted pair correlation (n,) at distances d (n,) km between zones of mean loads li, lj (n,) MW."""
    q = unpack(variant, theta)
    a = atten(li, q["kappa"], q["beta"]) * atten(lj, q["kappa"], q["beta"]) if q["kappa"] > 0 else 1.0
    return q["c0"] * SHAPES[shape](d / q["L"]) * a


def fit_size(shape, variant, d, li, lj, y):
    """Least squares over pairs; several starts in L and kappa. Returns theta (c0, logL, logkappa, beta as present)."""
    import scipy.optimize
    lo = {"c0": 0.0, "L": np.log(1.0), "kappa": np.log(1e-2), "beta": 0.1}
    hi = {"c0": 1.0, "L": np.log(1e5), "kappa": np.log(1e6), "beta": 3.0}
    names = VARIANTS[variant]
    best = None
    for L0 in (100.0, 300.0, 1000.0):
        for k0 in (30.0, 300.0):
            x0 = [{"c0": 0.6, "L": np.log(L0), "kappa": np.log(k0), "beta": 1.0}[n] for n in names]
            r = scipy.optimize.least_squares(lambda t: predict(shape, variant, t, d, li, lj) - y, x0,
                                             bounds=([lo[n] for n in names], [hi[n] for n in names]))
            if best is None or r.cost < best.cost:
                best = r
    return best.x


def lozo(shape, variant, d, li, lj, y, zi, zj, Z):
    """Leave-one-zone-out: fit without zone z's pairs, predict them. Returns fold thetas (Z, k), squared errors
    per fold (Z,) (sum over the held-out pairs) and the held-out predictions (Z, n) (nan where not held out)."""
    thetas, sse, pred = [], [], np.full((Z, len(y)), np.nan)
    for z in range(Z):
        out = (zi == z) | (zj == z)
        t = fit_size(shape, variant, d[~out], li[~out], lj[~out], y[~out])
        p = predict(shape, variant, t, d[out], li[out], lj[out])
        thetas.append(t)
        sse.append(np.sum((p - y[out]) ** 2))
        pred[z, out] = p
    return np.array(thetas), np.array(sse), pred


def jk_se(x):
    """Jackknife se from leave-one-out estimates x (Z,)."""
    return np.sqrt((len(x) - 1) / len(x) * np.sum((x - x.mean()) ** 2))


def total_sd_ratio(C):
    """sd of the summed error over independent buses with equal per-bus sd: sqrt(1^T C 1 / N)."""
    return np.sqrt(C.sum() / len(C))


# --- main ---------------------------------------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=400, help="year-bootstrap replicates (departure correlations)")
    ap.add_argument("--month-boot", type=int, default=400, help="month-bootstrap replicates (hourly correlations)")
    ap.add_argument("--day-boot", type=int, default=200, help="1-day bootstrap replicates per month-year cell")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    i, j = np.array(PAIRS).T
    pair_names = [f"{ZONES[a]}|{ZONES[b]}" for a, b in PAIRS]

    report("# Error correlation against distance: NYISO zones, and a carry-over to case118\n")
    report(f"Feasibility check (experiments/nyiso_distance.py). Errors: NYISO day-ahead zonal load forecast errors, MW, "
           f"2015-2025. Seeds: month bootstrap {SEED}, sampling correlations {SEED + 1}, year bootstrap {SEED + 2}, "
           f"Mantel permutations {SEED + 3}. Replicates: month bootstrap {args.month_boot}, year bootstrap "
           f"{args.boot}, 1-day bootstrap {args.day_boot} per month-year cell, {N_PERM} permutations. "
           "No OPF solves.\n")

    report("## Zone coordinates (approximate)\n")
    report("A city in each zone stands in for its load centre; these are hand-picked, not load-weighted centroids.\n")
    report("| zone | place | lat | lon |\n|---|---|---|---|")
    for z in ZONES:
        name, la, lo = ZONE_COORDS[z]
        report(f"| {z} | {name} | {la:.3f} | {lo:.3f} |")
    lat = np.array([ZONE_COORDS[z][1] for z in ZONES])
    lon = np.array([ZONE_COORDS[z][2] for z in ZONES])
    dist = great_circle_km(lat, lon)
    km = dist[i, j]
    span = km.max()
    report(f"\nGreat-circle distances between the 55 pairs: min {km.min():.0f} km "
           f"({pair_names[km.argmin()]}), median {np.median(km):.0f} km, max {span:.0f} km "
           f"({pair_names[km.argmax()]}).\n")

    errors = pd.read_parquet(ROOT / "nyiso_errors" / "errors.parquet")
    params = pd.read_parquet(ROOT / "nyiso_params" / "params.parquet")
    h_est, h_reps = hourly_corr(errors, args.month_boot, np.random.default_rng(SEED))
    w_est, w_se_year, w_se_cell = within_month_corr(params)
    dep = departure_corrs(errors, args.day_boot, args.boot, SEED + 1)

    series = {"hourly": (h_est, h_reps.std(0, ddof=1), h_reps, False),
              "within_month": (w_est, w_se_year, None, False),
              "dep_b": (dep["b"][0], np.nanstd(dep["b"][1], 0, ddof=1), dep["b"][1], True),
              "dep_log_s": (dep["log_s"][0], np.nanstd(dep["log_s"][1], 0, ddof=1), dep["log_s"][1], True)}
    pairs = pd.concat([pd.DataFrame({"kind": k, "pair": pair_names, "zone_i": [ZONES[a] for a in i],
                                     "zone_j": [ZONES[b] for b in j], "km": km, "corr": v[0], "se": v[1]})
                       for k, v in series.items()])
    pairs.loc[pairs.kind == "within_month", "se_cell"] = w_se_cell
    pairs.to_parquet(OUT / "pairs.parquet")

    rows = []
    for k, (y, se, reps, weighted) in series.items():
        rows += analyse(k, km, y, se, reps, weighted)
    fits = pd.DataFrame(rows)
    rng_m = np.random.default_rng(SEED + 3)
    mant = {k: mantel(dist, v[0], rng_m) for k, v in series.items()}

    report("## 1. Pair correlation against distance\n")
    report("Kinds: hourly = Pearson correlation of hourly errors over the whole record (se: month bootstrap); "
           "within_month = mean over month-year cells of the within-cell correlation rho (se: over years; the "
           "within-cell sampling se is smaller still); dep_b, dep_log_s = between-zone correlation of the "
           "month-year departures of b and log_s, net of sampling noise (se: year bootstrap; fits weighted by "
           "1/se^2).\n")
    report("| kind | pairs | corr: min / median / max | rms se | Mantel r (corr vs km) | permutation p |")
    report("|---|---|---|---|---|---|")
    for k, (y, se, _, _) in series.items():
        ok = np.isfinite(y)
        report(f"| {k} | {ok.sum()} | {np.nanmin(y):.2f} / {np.nanmedian(y):.2f} / {np.nanmax(y):.2f} | "
               f"{np.sqrt(np.nanmean(se**2)):.3f} | {mant[k][0]:.2f} | {mant[k][1]:.4f} |")
    report(f"\nwithin_month within-cell sampling se (rms): {np.sqrt(np.mean(w_se_cell**2)):.4f}.\n")

    report("Fits. M1: c(d) = c0 exp(-d/L); M2: c(d) = c0 + c1 exp(-d/L); d in km. se_ols treats the 55 pairs as "
           "independent with iid residuals; se_jk is the leave-one-zone-out jackknife (zones share pairs, so this "
           "is the one to use); se_boot is sampling noise only (month or year bootstrap, refitted). jk range: the "
           "11 leave-one-zone-out estimates. R^2 = 1 - SS_res / SS_tot (weighted for departures); resid sd = rms "
           "residual against rms se, the sampling se of a pair correlation.\n")
    report("| kind | model | param | value | se_ols | se_jk | se_boot | jk range | R^2 | resid sd | rms se |")
    report("|---|---|---|---|---|---|---|---|---|---|---|")
    for r in fits.itertuples():
        report(f"| {r.kind} | {r.model} | {r.param} | {r.value:.3g} | {r.se_ols:.2g} | {r.se_jk:.2g} | "
               f"{r.se_boot:.2g} | {r.jk_min:.3g} to {r.jk_max:.3g} | {r.r2:.2f} | {r.resid_sd:.3f} | "
               f"{r.rms_se:.3f} |")
    report()

    # Influence: the largest residuals under M1 (hourly), and refits without NYC-LONGIL and without NYC.
    report("### Which pairs drive the fit (hourly, M1)\n")
    p1 = fits[(fits.kind == "hourly") & (fits.model == "M1")].value.to_numpy()
    res = h_est - m1(km, *p1)
    top = np.argsort(-np.abs(res))[:6]
    report("Largest residuals:\n")
    report("| pair | km | corr | fit | residual |\n|---|---|---|---|---|")
    for t_ in top:
        report(f"| {pair_names[t_]} | {km[t_]:.0f} | {h_est[t_]:.2f} | {m1(km[t_], *p1):.2f} | {res[t_]:+.2f} |")
    report()
    report("| refit without | c0 | L (km) | R^2 |\n|---|---|---|---|")
    for label, keep in [("nothing", np.ones(len(km), bool)),
                        ("NYC|LONGIL", np.array([n != "NYC|LONGIL" for n in pair_names])),
                        ("pairs < 60 km", km >= 60),
                        ("all NYC pairs", (i != ZONES.index("NYC")) & (j != ZONES.index("NYC"))),
                        ("all NORTH pairs", (i != ZONES.index("NORTH")) & (j != ZONES.index("NORTH"))),
                        ("all MHKVL pairs", (i != ZONES.index("MHKVL")) & (j != ZONES.index("MHKVL")))]:
        p, _ = fit("M1", km[keep], h_est[keep])
        rr = h_est[keep] - m1(km[keep], *p)
        r2 = 1 - np.sum(rr**2) / np.sum((h_est[keep] - h_est[keep].mean()) ** 2)
        report(f"| {label} | {p[0]:.3f} | {p[1]:.0f} | {r2:.2f} |")
    report()
    zone_res = {z: np.sqrt(np.mean(res[(i == k) | (j == k)] ** 2)) for k, z in enumerate(ZONES)}
    report("rms M1 residual of each zone's 10 pairs (hourly): "
           + ", ".join(f"{z} {v:.3f}" for z, v in zone_res.items()) + ".\n")
    fits.to_parquet(OUT / "fits.parquet")

    # Zone bias levels.
    st = pd.read_parquet(ROOT / "nyiso_errors" / "stats.parquet")
    st = st[(st.group == "all") & (st.zone != "all") & st.statistic.isin(["bias_sd", "bias_pct"])]
    zb = st.pivot(index="zone", columns="statistic", values=["value", "se"]).reindex(ZONES)
    zb.columns = [f"{s}_{v}" for v, s in zb.columns]
    zb.to_parquet(OUT / "zone_bias.parquet")
    report("## Per-zone bias\n")
    report("Whole record (results/nyiso_errors stats, day bootstrap se). b = bias / sd (dimensionless); bias % of "
           "the zone's mean load.\n")
    report("| zone | b = bias / sd | bias % of load |\n|---|---|---|")
    for z in ZONES:
        r = zb.loc[z]
        report(f"| {z} | {r.bias_sd_value:.2f} ± {r.bias_sd_se:.2f} | {r.bias_pct_value:.2f} ± {r.bias_pct_se:.2f} |")
    b = zb.bias_sd_value.to_numpy()
    nomh = np.array([z != "MHKVL" for z in ZONES])
    dep_sig = pd.read_parquet(ROOT / "nyiso_params" / "departure_corr.parquet")
    sig_b = dep_sig[(dep_sig.kind == "sigma_yr") & (dep_sig.parameter == "b")].iloc[0]
    report(f"\nBetween-zone sd of b: {b.std(ddof=1):.2f} (without MHKVL {b[nomh].std(ddof=1):.2f}); range "
           f"{b.min():.2f} to {b.max():.2f}; rms se {np.sqrt(np.mean(zb.bias_sd_se**2)):.2f}. For scale, the "
           f"year-to-year sd of a zone's monthly b (sigma_yr, departure_corr.parquet) is {sig_b.raw:.2f} for the "
           f"median zone, {sig_b.estimate:.2f} rms over zones.")
    rb, pb = mantel(dist, np.abs(b[i] - b[j]), np.random.default_rng(SEED + 4))
    report(f"Is b spatially smooth? Mantel r between |b_i - b_j| and distance: {rb:.2f} (p = {pb:.3f}, seed "
           f"{SEED + 4}).\n")

    # --- part 2 ---
    D, ids, line_km, pd_load = case118_distances()
    np.savez(OUT / "case118.npz", bus_ids=ids, pd=pd_load, **D)
    L = len(ids)
    iu = np.triu_indices(L, 1)
    report("## 2. case118 geography\n")
    report("data/pglib/pglib_opf_case118_ieee.m: every bus has area 1 and zone 1 (no division), and the file "
           "carries no coordinates or bus names. Its description of the system, quoted in full: \"Power flow data "
           "for IEEE 118 bus test case.\", \"Converted from IEEE CDF file from: "
           "http://www.ee.washington.edu/research/pstca/\", and the CDF header \"08/25/93 UW ARCHIVE 100.0 1961 W "
           "IEEE 118 Bus Test Case\". Nothing in the file says which utility or region it represents. "
           "baseKV: 106 buses at 138 kV, 11 at 345 kV, 1 at 161 kV; 186 branches, 11 of them transformers.\n")
    report(f"Distances between the {L} load buses ({L * (L - 1) // 2} pairs), min / 10% / median / 90% / max:\n")
    report("| distance | unit | min / p10 / median / p90 / max |\n|---|---|---|")
    units = {"hops": "branches", "xpath": "p.u. reactance", "thevenin": "p.u. (Z_ii + Z_jj - 2 Z_ij)",
             "km_implied": f"km (x at {X_PER_KM} ohm/km)"}
    for k, v in D.items():
        report(f"| {k} | {units[k]} | {describe(v[iu])} |")
    report(f"\nImplied line lengths (175 lines, transformers excluded), km: {describe(line_km)}. "
           "Rank correlation between distance measures over pairs: "
           + ", ".join(f"{a}-{b_} {pd.Series(D[a][iu]).corr(pd.Series(D[b_][iu]), method='spearman'):.2f}"
                       for a, b_ in [("hops", "thevenin"), ("hops", "km_implied"), ("thevenin", "km_implied")])
           + ".\n")

    line_med = np.median(line_km)
    maps = {"A hops scaled to NYISO span": D["hops"] * span / D["hops"][iu].max(),
            "B hops x median implied line": D["hops"] * line_med,
            "C Thevenin scaled to NYISO span": D["thevenin"] * span / D["thevenin"][iu].max(),
            "D implied km (reactance / 0.4 ohm/km)": D["km_implied"]}
    report(f"Mappings to km. NYISO span = largest zone-centre distance = {span:.0f} km; median implied line length "
           f"= {line_med:.0f} km. Correlation matrix over the {L} load buses from the fitted hourly and "
           "within-month decays (diagonal 1): minimum eigenvalue (must be > 0) and mean off-diagonal.\n")
    report("| mapping | median km | max km | decay | min eigenvalue | mean off-diagonal |")
    report("|---|---|---|---|---|---|")
    mrows = []
    for name, kmat in maps.items():
        for kind in ["hourly", "within_month"]:
            for model in MODELS:
                p = fits[(fits.kind == kind) & (fits.model == model)].value.to_numpy()
                C = corr_matrix(kmat, model, p)
                ev = np.linalg.eigvalsh(C).min()
                mo = C[iu].mean()
                mrows.append(dict(mapping=name, kind=kind, model=model, median_km=np.median(kmat[iu]),
                                  max_km=kmat[iu].max(), min_eig=ev, mean_offdiag=mo))
                report(f"| {name} | {np.median(kmat[iu]):.0f} | {kmat[iu].max():.0f} | {kind} {model} | "
                       f"{ev:.3f} | {mo:.2f} |")
    # Kernel alone (c0 = 1, no nugget): shows whether the distance itself gives a valid exp kernel.
    report("\nThe kernel exp(-d/L) alone (c0 = 1, hourly M1 L), minimum eigenvalue: "
           + ", ".join(f"{name.split()[0]} {np.linalg.eigvalsh(np.exp(-kmat / p1[1])).min():.3g}"
                       for name, kmat in maps.items())
           + ". Thevenin distance is a squared Euclidean distance (Z_ii + Z_jj - 2 Z_ij = |Z^1/2 (e_i - e_j)|^2), "
           "so exp(-d/L) of it is positive definite for every L; shortest-path distances (A, B, D) carry no such "
           "guarantee, and with c0 < 1 the nugget 1 - c0 is what keeps the matrix positive definite.\n")
    pd.DataFrame(mrows).to_parquet(OUT / "mappings.parquet")
    report("Weaknesses of each mapping:\n")
    report("| mapping | weakness |\n|---|---|")
    report("| A hops scaled to span | assumes case118 covers an area as large as New York State (nothing says so); "
           "every branch counts the same length; exp kernel alone not positive definite |")
    report(f"| B hops x median line | line length rests on the assumed {X_PER_KM} ohm/km; every branch the same "
           "length; reaches beyond the fitted 502 km (extrapolation); kernel alone not positive definite |")
    report("| C Thevenin scaled to span | same arbitrary scale as A; measures network strength, not weather "
           "geography (the 345 kV backbone and parallel paths pull distant buses together); positive definite for "
           "any L |")
    report(f"| D implied km | rests on the assumed {X_PER_KM} ohm/km; a path along lines is longer than the "
           "straight line the NYISO fit uses; transformers 0 km; diameter about twice the fitted range "
           "(extrapolation); kernel alone not positive definite |\n")
    report("Common to all: the decay is fitted between zone aggregates of 300-5800 MW. A bus's error carries "
           "idiosyncratic noise that a zone sum averages out, so correlations between single buses would be lower "
           "than c(d), and c0 (the limit as d -> 0) is a zone-level number, not the correlation of two nearby "
           "buses.\n")


    # --- part 3 ---
    report("## 3. Shape near d = 0 and size attenuation (hourly correlations)\n")
    load = errors.groupby("zone").actual.mean().reindex(ZONES).to_numpy()
    pd.DataFrame({"zone": ZONES, "load_mw": load}).to_parquet(OUT / "zone_load.parquet")
    li, lj = load[i], load[j]
    y = h_est
    Z = len(ZONES)
    report("Model: a zone's error = smooth part (sd proportional to load, correlation c(d) between zones) + local "
           "noise independent between zones (variance proportional to load^(2 - beta), beta = 1 baseline). Then "
           "rho_ij = c(d_ij) a_i a_j, a_i^2 = 1 / (1 + (kappa / L_i)^beta), L_i the zone's mean load (MW): "
           + ", ".join(f"{z} {l:.0f}" for z, l in zip(ZONES, load)) + ". c(d) = c0 r(d/L) with shapes "
           "exponential exp(-h), gaussian exp(-h^2), matern32 (1 + sqrt3 h) exp(-sqrt3 h), matern52 "
           "(1 + sqrt5 h + 5h^2/3) exp(-sqrt5 h); variants: dist (c0 free, no size term), size1 (c(0) = 1, kappa), "
           "size_c0 (c0 free, kappa), size_beta (c(0) = 1, kappa, beta free). Least squares over the 55 pairs. "
           "CV: leave-one-zone-out, each zone's 10 pairs predicted from a fit to the other 45; rms over the 110 "
           "held-out predictions; delta = mean over the 11 folds of the held-out sum of squares minus that of "
           "exponential/dist, ± se over folds (folds share pairs, so the se is rough). Parameter ± = jackknife "
           "se over the 11 folds.\n")
    report("| shape | variant | c0 | L (km) | kappa (MW) | beta | in-sample rms | CV rms | delta CV SS vs exp/dist |")
    report("|---|---|---|---|---|---|---|---|---|")
    rows3, cv = [], {}
    for variant in VARIANTS:
        for shape in SHAPES:
            th = fit_size(shape, variant, km, li, lj, y)
            q = unpack(variant, th)
            thetas, sse, pred = lozo(shape, variant, km, li, lj, y, i, j, Z)
            qs = [unpack(variant, t) for t in thetas]
            se = {k: jk_se(np.array([qq[k] for qq in qs])) for k in ("c0", "L", "kappa", "beta")}
            cv[(shape, variant)] = sse
            rows3.append(dict(shape=shape, variant=variant, **q, **{f"{k}_se": v for k, v in se.items()},
                              rms=np.sqrt(np.mean((predict(shape, variant, th, km, li, lj) - y) ** 2)),
                              cv_rms=np.sqrt(np.nansum((pred - y) ** 2) / np.isfinite(pred).sum()),
                              kappa_jk_min=min(qq["kappa"] for qq in qs), kappa_jk_max=max(qq["kappa"] for qq in qs),
                              theta=list(th)))
    ref = cv[("exponential", "dist")]
    for r in rows3:
        dlt = cv[(r["shape"], r["variant"])] - ref
        r["dcv"], r["dcv_se"] = dlt.mean(), dlt.std(ddof=1) / np.sqrt(Z)
        c0 = f"{r['c0']:.2f} ± {r['c0_se']:.2f}" if "c0" in VARIANTS[r["variant"]] else "1"
        kap = f"{r['kappa']:.0f} ± {r['kappa_se']:.0f}" if r["kappa"] > 0 else "-"
        bet = f"{r['beta']:.2f} ± {r['beta_se']:.2f}" if r["variant"] == "size_beta" else "1" if r["kappa"] else "-"
        report(f"| {r['shape']} | {r['variant']} | {c0} | {r['L']:.0f} ± {r['L_se']:.0f} | {kap} | {bet} | "
               f"{r['rms']:.4f} | {r['cv_rms']:.4f} | {r['dcv']:+.4f} ± {r['dcv_se']:.4f} |")
    shp = pd.DataFrame(rows3)
    shp.to_parquet(OUT / "shapes.parquet")

    def pick(shape, variant):
        return shp[(shp["shape"] == shape) & (shp["variant"] == variant)].iloc[0]
    near = {sh: [] for sh in SHAPES}
    for r in rows3:
        if r["variant"] == "dist":
            near[r["shape"]] = [r["c0"] * SHAPES[r["shape"]](x / r["L"]) for x in (0.0, 26.0)]
    report("\nDistance-only fits at d = 0 and at the nearest pair (26 km): "
           + "; ".join(f"{sh} {v[0]:.2f} / {v[1]:.2f}" for sh, v in near.items())
           + f". Sampling se of one pair correlation: about {np.sqrt(np.mean(h_reps.std(0, ddof=1) ** 2)):.2f}.\n")

    # Does zone size explain the distance-only residuals?
    res = y - m1(km, *p1)
    s_load = np.log(li) + np.log(lj)
    r_size = np.corrcoef(res, s_load)[0, 1]
    rng5 = np.random.default_rng(SEED + 5)
    perm = np.array([np.corrcoef(res, np.log(load[pz][i]) + np.log(load[pz][j]))[0, 1]
                     for pz in (rng5.permutation(Z) for _ in range(N_PERM))])
    p_size = (1 + np.sum(np.abs(perm) >= abs(r_size))) / (N_PERM + 1)
    report(f"Residuals of the exponential distance-only fit against log L_i + log L_j: r = {r_size:.2f}, "
           f"permutation p = {p_size:.3f} (zone loads permuted among zones, {N_PERM} permutations, seed {SEED + 5}). "
           "Mean residual of each zone's 10 pairs:\n")
    report("| zone | mean load (MW) | mean residual |\n|---|---|---|")
    for k in np.argsort(load):
        report(f"| {ZONES[k]} | {load[k]:.0f} | {res[(i == k) | (j == k)].mean():+.3f} |")

    # Cross-check: the same decomposition read off the zones' error variance, var = s^2 L^2 + n^2 L.
    import scipy.optimize
    sd_mw = errors.groupby("zone").error.std().reindex(ZONES).to_numpy()
    (s2, n2), _ = scipy.optimize.curve_fit(lambda L_, s2_, n2_: np.log(np.sqrt(s2_ * L_**2 + n2_ * L_)), load,
                                           np.log(sd_mw), p0=[1e-3, 1.0], bounds=([0, 0], [np.inf, np.inf]))
    report(f"\nCross-check from the zones' error sd (MW) alone: fitting sd^2 = s^2 L^2 + n^2 L (in log sd) gives "
           f"kappa = n^2 / s^2 = {n2 / s2:.0f} MW. This uses no correlations, and the zones' relative sd differs "
           "for reasons other than size (MHKVL), so it is a rough check only.\n")

    # Case118 bus correlation matrix for the chosen model.
    size_rows = shp[shp.variant != "dist"]
    best = size_rows.loc[size_rows.cv_rms.idxmin()]
    report(f"Model with the smallest CV rms among the size variants: {best['shape']} / {best['variant']} "
           f"(CV rms {best.cv_rms:.4f}; exponential / dist {pick('exponential', 'dist').cv_rms:.4f}).\n")
    bus_loads = pd_load
    flat = size_rows[(size_rows["shape"] != "exponential") & (size_rows.variant == "size1")]
    flat = flat.loc[flat.cv_rms.idxmin()]
    for nm, row in [(f"{best['shape']} / {best['variant']}", best), (f"{flat['shape']} / size1 (flat at 0)", flat)]:
        a43 = atten(42.8, row["kappa"], row["beta"])
        lo_k, hi_k = row["kappa"] - row["kappa_se"], row["kappa"] + row["kappa_se"]
        report(f"{nm}: a at a 42.8 MW bus (case118 mean) = {a43:.2f} (kappa ± 1 jackknife se: "
               f"{atten(42.8, hi_k, row['beta']):.2f} to {atten(42.8, max(lo_k, 1e-6), row['beta']):.2f}); "
               f"across the 99 bus loads ({bus_loads.min():.0f}-{bus_loads.max():.0f} MW) a = "
               f"{atten(bus_loads.min(), row['kappa'], row['beta']):.2f} to "
               f"{atten(bus_loads.max(), row['kappa'], row['beta']):.2f}, median "
               f"{np.median(atten(bus_loads, row['kappa'], row['beta'])):.2f}. Two buses 0 km apart at 42.8 MW "
               f"would correlate at {row['c0'] * a43**2:.2f}.")
    report(f"\nkappa is fitted on zones of {load.min():.0f}-{load.max():.0f} MW and applied to buses of "
           f"{bus_loads.min():.0f}-{bus_loads.max():.0f} MW, an extrapolation: a^2 = 1 / (1 + kappa / L) assumes a "
           "bus's local noise per MW equals a zone's, and that the smooth part's sd stays proportional to load.\n")
    thev = D["thevenin"]
    scales = [("330 km: Columbus OH - South Bend IN, if the case covers only the Ohio-Indiana core", 330.0),
              ("502 km: NYISO span", span),
              ("730 km: South Bend IN - Roanoke VA, the full Indiana-to-Virginia spread", 730.0)]
    report("Bus correlation matrix over the 99 load buses: C_ij = c(d_ij) a_i a_j, diagonal 1, d = Thevenin "
           "distance scaled so the largest load-bus distance equals the scale; a_i from the bus's Pd (MW). The "
           "scale range comes from the statement that case118 approximates the AEP system in the US Midwest "
           "(1962, TAMU test-case page, as quoted by the user); the end points are my great-circle distances "
           "between cities in AEP's operating area, approximate and not checked against a 1962 service map. "
           "Total-error ratio = sd of the summed bus errors over its value with independent buses, equal "
           f"per-bus sd (independent 1, fully correlated sqrt(99) = {np.sqrt(L):.2f}).\n")
    report("| model | scale | mean off-diagonal | min eigenvalue | total-error sd ratio |\n|---|---|---|---|---|")
    crows = []
    models = [("chosen " + f"{best['shape']}/{best['variant']}", best, True),
              (f"{flat['shape']}/size1 (flat at 0)", flat, True),
              ("exponential/dist (no size term)", pick("exponential", "dist"),
               False)]
    for nm, row, sized in models:
        a = atten(bus_loads, row["kappa"], row["beta"]) if sized else np.ones(L)
        for label, sc in scales:
            kmat = thev * sc / thev[iu].max()
            C = row["c0"] * SHAPES[row["shape"]](kmat / row["L"]) * np.outer(a, a)
            np.fill_diagonal(C, 1.0)
            ev, mo, tr = np.linalg.eigvalsh(C).min(), C[iu].mean(), total_sd_ratio(C)
            crows.append(dict(model=nm, scale_km=sc, mean_offdiag=mo, min_eig=ev, total_ratio=tr))
            report(f"| {nm} | {sc:.0f} km | {mo:.3f} | {ev:.3f} | {tr:.2f} |")
    pd.DataFrame(crows).to_parquet(OUT / "case118_matrix.parquet")
    report("\nScales: " + "; ".join(lbl for lbl, _ in scales) + ".\n")

    (OUT / "summary.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
