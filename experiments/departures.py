"""Year-to-year changes of the error-model parameters: their distribution and their correlations over years, zones
and parameters (NYISO zones, whole day).

Input: results/<DATASET>_params/departures.parquet (experiments/params.py). A departure d is a month-year estimate
minus the zone's smooth seasonal curve; var d = sigma_yr^2 (true year-to-year change) + se^2 (sampling noise, the
autocorrelation-based se of that month-year). Parameters: b = bias/sd, log_s = log(sd/load), rho (per zone pair;
"rho_z" is the mean of a zone's 10 pairs), inv_nu_k = 1/nu of the Student-t with the measured kurtosis (its sigma_yr
is below its se, so its numbers are noisy). 1/nu by maximum likelihood is left out: at month level its departures
are pure sampling noise (sigma_yr^2 <= 0 in params).

1. Distribution. t = d / sqrt(se^2 + s2_u), s2_u = mean d^2 - mean se^2 per zone (pair) u, pooled over units,
   months and years, against the Gaussian (Q-Q). Excess kurtosis of t (noise included) and of the true change,
   deconvolved assuming Gaussian noise: kurt_t = kurt_a mean(w^2), w = s2_u / (s2_u + se^2) per row.
2. Correlation over years. Annual means A_uy = mean over months of d (noise variance mean se^2 / 12), centred per
   unit; r_k = mean_u [mean_y A_uy A_u,y+k / mean_y A_uy^2] (lag_corr). With Y = 21 season-years r_k is biased low
   (centring alone gives about -1/Y, more with persistence; noise lowers it too), so it is compared with its
   expected value on simulated data (lag_sim: AR(1) over years at phi, phi = 1 a random walk, innovations
   equicorrelated across units at the measured between-unit correlation, per-unit spread and noise as measured).
   phi_hat solves E r_1*(phi) = r_1: the bias-corrected lag-1 correlation (lag_models). Resampling years would
   break their order, so the se of r_k is the sd of r_k* under the fitted AR(1).
3. Between zones, same month-year. corr_uv = (mean d_u d_v - mean c_uv se_u se_v) / sqrt(s2_u s2_v), c_uv the
   correlation of the two sampling errors, averaged over the 55 zone pairs.
4. Between parameters, same zone-month-year: the same with the two parameters' sampling-error correlation,
   averaged over zones. Zones are weighted equally throughout, so that MHKVL (sigma_yr of b about 1, other zones
   0.15-0.37) does not dominate. TODO: recompute after 21-year rerun (these numbers are from the 11-year run).
Sampling-error correlations c (3, 4): 1-day Poisson bootstrap of each month-year cell from the hourly errors
(B_DAY replicates, seed SEED), as the se in params, assuming the day-to-day autocorrelation inflates the
variances but leaves the correlations of the estimates unchanged. se of 1, 3, 4: bootstrap over whole years
(B_YEAR replicates, seed SEED + 1): the Y season-years drawn with replacement, all zones, months and parameters of a year kept
together; s2_u recomputed in each replicate.

Writes results/<DATASET>_params/:
  departure_corr.parquet    tidy: kind, parameter, parameter2, lag, estimate, raw, se, lo, hi, sampling (mean
                            sampling-error correlation), n (units or rows), note; kinds: kurtosis_t, kurtosis_true,
                            tail, sigma_yr, lag (raw), lag_indep / lag_fit / lag_walk (expected raw value under
                            independent years / fitted AR(1) / random walk), ar1_phi, annual_units, zones, params,
                            params_annual
  departure_qq.parquet      per (parameter, prob): normal quantile, empirical quantile of t, se (year bootstrap)
  departure_annual.parquet  per (parameter, unit, year): annual-mean departure, noise variance
  step_sizes.parquet        reference step (section 5): per (grouping month/season, block, parameter, unit): sigma
                            (sd of the one-year change, net of noise), se, s2, s2_se, upper, separable, sigma_yr,
                            se_cell, mw, pct_load (+ se), nu0, nu_lo, nu_hi; unit = zone / pair, 'pooled', 'median',
                            'pooled_no_MHKVL'
and replaces its sections at the end of summary.md (rerunning experiments/params.py drops them; run this after).

5. Reference step (step_sizes): sigma_D^2 = mean over (period, year pair) of (v_y - v_(y-1))^2 - se_y^2 - se_(y-1)^2
   per zone (pair) and calendar month or season, whole day and per 4-h block, from params.parquet; pooled over
   zones with equal weight; se by resampling year pairs (and zones for pooled), seed SEED + 3.

Run:  uv run python experiments/departures.py [--boot 1000] [--day-boot 200] [--steps-only]
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from experiments.dataset import NAME, PARAMS_DIR, TOTAL, ZONES, load_errors
from experiments.params import PAIRS, cell_stats, daily_sums
from experiments.period import SEASON, YEARS, season_year

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = PARAMS_DIR
SEED = 20261113
HEADING = "## Year-to-year departures: distribution and correlation (experiments/departures.py)"
PARS = ["b", "log_s", "rho_z", "inv_nu_k"]          # per zone; rho_z = mean of the zone's pairs
NAMES = {"b": "b", "log_s": "log_s", "rho": "rho", "rho_z": "rho (zone mean)", "inv_nu_k": "inv_nu_k"}
PAR_PAIRS = [("b", "log_s"), ("b", "rho_z"), ("log_s", "rho_z"), ("b", "inv_nu_k"), ("log_s", "inv_nu_k"),
             ("rho_z", "inv_nu_k")]
LAGS = (1, 2, 3)
QQ_PROBS = np.r_[0.001, 0.0025, 0.005, np.linspace(0.01, 0.99, 99), 0.995, 0.9975, 0.999]


# --- data ---------------------------------------------------------------------------------------------------------

def load(dep):
    """Whole-day departures as arrays (U, Y, 12): d[p], se[p] for p in b, log_s, inv_nu_k (U = zones), rho (U =
    pairs, in PAIRS order); years (Y,)."""
    a = dep[dep.block == "all"]
    years = np.sort(a.year.unique())
    pair_names = [f"{ZONES[i]}|{ZONES[j]}" for i, j in PAIRS]
    d, se = {}, {}
    for p, units in [("b", ZONES), ("log_s", ZONES), ("inv_nu_k", ZONES), ("rho", pair_names)]:
        x = a[a.parameter == p].set_index(["zone", "year", "month"]).sort_index()
        idx = pd.MultiIndex.from_product([units, years, range(1, 13)])
        d[p] = x.departure.reindex(idx).to_numpy().reshape(len(units), len(years), 12)
        se[p] = x.se.reindex(idx).to_numpy().reshape(len(units), len(years), 12)
    return d, se, years


def zone_pairs():
    """(Z, P) membership matrix / 10: row z averages the pairs that contain zone z."""
    M = np.zeros((len(ZONES), len(PAIRS)))
    for k, (i, j) in enumerate(PAIRS):
        M[i, k] = M[j, k] = 1
    return M / M.sum(1, keepdims=True)


# --- sampling-error correlations within a month-year cell ----------------------------------------------------------

def sampling_corr(days, n, pw, A, C, years, n_boot, rng):
    """1-day Poisson bootstrap of the whole-day estimates of every month-year cell. Vector per cell:
    [b (Z), log_s (Z), inv_nu_k (Z), rho_z (Z)], rho_z = zone mean of rho over its pairs.
    Returns R (Y, 12, 4Z, 4Z) correlation of the replicates, sd (Y, 12, 4Z) and sd_pair (Y, 12, P) of the replicates
    (the latter two to scale rho_z's se to the autocorrelation-based se of its pairs)."""
    M = zone_pairs()
    Z, P = len(ZONES), len(PAIRS)
    nd, pwd, Ad, Cd = n.sum(1), pw.sum(2), A.sum(1), C.sum(1)        # whole day: (D,), (4, D, Z), (D, Z), (D, P)
    R = np.full((len(years), 12, 4 * Z, 4 * Z), np.nan)
    sd = np.full((len(years), 12, 4 * Z), np.nan)
    sdp = np.full((len(years), 12, P), np.nan)
    syear = season_year(days)
    for yi, y in enumerate(years):
        for m in range(1, 13):
            sel = np.flatnonzero((syear == y) & (days.month == m))
            if len(sel) == 0:
                continue
            W = rng.poisson(1.0, size=(n_boot, len(sel))).astype(float)
            s = cell_stats(W @ nd[sel], np.einsum("rd,kdz->krz", W, pwd[:, sel]), W @ Ad[sel], W @ Cd[sel])
            v = np.concatenate([s["b"], s["log_s"], s["inv_nu_k"], s["rho"] @ M.T], 1)   # (B, 4Z)
            with np.errstate(invalid="ignore", divide="ignore"):
                R[yi, m - 1] = np.corrcoef(v, rowvar=False)
            sd[yi, m - 1] = v.std(0, ddof=1)
            sdp[yi, m - 1] = s["rho"].std(0, ddof=1)
    return R, sd, sdp


def add_rho_z(d, se, sd, sdp):
    """Zone-mean rho departures (Z, Y, 12) and their se: 1-day bootstrap sd of the mean times the root-mean
    autocorrelation inflation se^2 / sd_1day^2 of its pairs."""
    M = zone_pairs()
    Z = len(ZONES)
    d["rho_z"] = np.einsum("zp,pym->zym", M, d["rho"])
    infl = (se["rho"] / np.moveaxis(sdp, 2, 0)) ** 2                       # (P, Y, 12)
    se["rho_z"] = np.moveaxis(sd[..., 3 * Z:], 2, 0) * np.sqrt(np.einsum("zp,pym->zym", M, infl))


def block(R, i, j):
    """Sampling correlation between parameters PARS[i] and PARS[j]: (Y, 12, Z, Z), moved to (Z, Z, Y, 12)."""
    Z = len(ZONES)
    return np.moveaxis(R[:, :, i * Z:(i + 1) * Z, j * Z:(j + 1) * Z], (0, 1), (2, 3))


# --- estimators ---------------------------------------------------------------------------------------------------

def net_var(d, se):
    """Per-unit variance of the true departure, mean d^2 - mean se^2 over the trailing axes. d, se (U, ...) -> (U,)."""
    ax = tuple(range(1, d.ndim))
    return np.nanmean(d**2, ax) - np.nanmean(se**2, ax)


def kurtosis(d, se):
    """Excess kurtosis of t = d / sqrt(se^2 + s2_u) pooled over rows (mean t^4 / (mean t^2)^2 - 3), and of the true
    change a: with Gaussian noise, t = sqrt(w) a' + sqrt(1 - w) e', w = s2_u / (s2_u + se^2), so the excess
    kurtosis of t is kurt_a mean(w^2) and kurt_a = kurt_t / mean(w^2). d, se (U, ...) -> (kurt_t, kurt_a)."""
    s2 = np.maximum(net_var(d, se), 0).reshape((-1,) + (1,) * (d.ndim - 1))
    t2 = d**2 / (se**2 + s2)
    ok = np.isfinite(t2)
    kt = np.mean(t2[ok] ** 2) / np.mean(t2[ok]) ** 2 - 3
    w = (s2 / (s2 + se**2))[ok]
    return kt, kt / np.mean(w**2)


def standardised(d, se):
    """t = d / sqrt(se^2 + s2_u), flattened, finite values only."""
    s2 = np.maximum(net_var(d, se), 0).reshape((-1,) + (1,) * (d.ndim - 1))
    t = (d / np.sqrt(se**2 + s2)).ravel()
    return t[np.isfinite(t)]


def annual(d, se):
    """Annual means A (U, Y) of monthly departures (U, Y, 12) and their noise variance mean se^2 / 12 (U, Y)."""
    return np.nanmean(d, 2), np.nanmean(se**2, 2) / np.sum(np.isfinite(d), 2)


def centred_var(A, nv):
    """Net variance over years of each unit's centred annual means: mean A_c^2 - mean nv (1 - 1/Y). (..., U, Y) ->
    (..., U)."""
    A = A - A.mean(-1, keepdims=True)
    return (A**2).mean(-1) - nv.mean(-1) * (1 - 1 / A.shape[-1])


def lag_corr(A, lags=LAGS):
    """Lag-k correlation over years of annual means A (..., U, Y): per unit, centred, mean_y A_y A_(y+k) / mean_y A_y^2,
    averaged over units (each zone weighted equally, so one zone with a large drift does not dominate). Noise in A
    pulls it towards 0; lag_sim includes that noise, so the comparison with simulated values accounts for it.
    Returns (..., len(lags))."""
    Ac = A - A.mean(-1, keepdims=True)
    den = (Ac**2).mean(-1)
    return np.stack([((Ac[..., :-k] * Ac[..., k:]).mean(-1) / den).mean(-1) for k in lags], -1)


def unit_corr(A, nv):
    """Correlation between units of annual means over years, net of noise (taken as independent across units at
    annual level), pooled over unit pairs: sum cov_uv / sum sqrt(s2_u s2_v), s2 = centred_var clipped at 0.
    A, nv (U, Y)."""
    Ac = A - A.mean(1, keepdims=True)
    s2 = np.maximum(centred_var(A, nv), 0)
    cov = Ac @ Ac.T / A.shape[1]
    i, j = np.triu_indices(len(A), 1)
    return np.sum(cov[i, j]) / np.sum(np.sqrt(s2[i] * s2[j]))


PHI_GRID = np.linspace(-0.6, 1.0, 81)   # phi = 1: random walk over the years


def lag_sim(phis, s2, c, nv, n_sim, rng, lags=LAGS):
    """Parametric bootstrap of lag_corr at each AR(1) coefficient in phis (G,), the same random draws for every phi:
    true annual offsets a_y = phi a_(y-1) + sqrt(1 - phi^2) e_y (stationary start; phi = 1: random walk
    a_y = a_(y-1) + e_y), innovations e equicorrelated across units with correlation c, each unit scaled so that
    the expected centred variance over the years is s2 (U,); plus Gaussian noise of variance nv (U, Y).
    Returns r* (G, n_sim, len(lags))."""
    U, Y = nv.shape
    c = np.clip(c, 0, 0.999)
    e = np.sqrt(c) * rng.standard_normal((n_sim, Y, 1)) + np.sqrt(1 - c) * rng.standard_normal((n_sim, Y, U))
    noise = np.sqrt(nv) * rng.standard_normal((n_sim, U, Y))
    phi = np.asarray(phis, float)[:, None, None]
    scale = np.where(phi < 1, np.sqrt(np.maximum(1 - phi**2, 0)), 1.0)
    a = np.empty((len(phi), n_sim, Y, U))
    a[:, :, 0] = e[:, 0]
    for y in range(1, Y):
        a[:, :, y] = phi * a[:, :, y - 1] + scale * e[:, y]
    a = np.swapaxes(a, 2, 3)                                                # (G, n_sim, U, Y)
    a = a - a.mean(-1, keepdims=True)                                       # centring is undone by lag_corr anyway
    a = a / np.sqrt((a**2).mean((1, 2, 3), keepdims=True))
    x = a * np.sqrt(np.maximum(s2, 0))[:, None] + noise
    return lag_corr(x, lags)


def lag_models(A, nv, n_sim, rng, lags=LAGS):
    """Lag correlations of annual means A (U, Y) (noise variances nv (U, Y)) and what an AR(1) over the years
    gives with this many years and units (lag_sim on PHI_GRID, between-unit correlation from unit_corr).
    phi_hat solves E r_1*(phi) = raw r_1 (the bias-corrected lag-1 correlation; 1 if raw r_1 is above what any
    stationary AR(1) gives); [lo, hi] solve E r_1*(phi) = raw r_1 -/+ sd r_1*(phi_hat).
    Returns dict: raw (K,), se (K,) = sd r*(phi_hat), indep (K,) = E r* at phi = 0, walk (K,) = E r* at phi = 1,
    fit (K,) = E r* at phi_hat, phi, lo, hi, c."""
    raw = lag_corr(A, lags)
    c = unit_corr(A, nv)
    sim = lag_sim(PHI_GRID, centred_var(A, nv), c, nv, n_sim, rng, lags)   # (G, n_sim, K)
    m, sd = sim.mean(1), sim.std(1, ddof=1)
    m1 = np.maximum.accumulate(m[:, 0])                                     # monotone in phi up to MC noise
    inv = lambda r: float(np.interp(r, m1, PHI_GRID))                        # clipped to the grid at both ends
    phi = inv(raw[0])
    at = lambda v: np.array([np.interp(phi, PHI_GRID, v[:, i]) for i in range(len(lags))])
    s = at(sd)
    return dict(raw=raw, se=s, indep=m[np.argmin(np.abs(PHI_GRID))], walk=m[-1], fit=at(m), phi=phi,
                lo=inv(raw[0] - s[0]), hi=inv(raw[0] + s[0]), c=c)


def net_corr(d1, d2, se1, se2, c12):
    """Correlation of the true departures of two series in the same unit, net of correlated sampling noise:
    per unit (mean d1 d2 - mean c12 se1 se2) / sqrt(s2_1 s2_2), averaged over units with both s2 > 0.
    All (U, ...). Returns (net, ignoring c12)."""
    ax = tuple(range(1, d1.ndim))
    prod = np.nanmean(d1 * d2, ax)
    samp = np.nanmean(c12 * se1 * se2, ax)
    s1, s2 = net_var(d1, se1), net_var(d2, se2)
    ok = (s1 > 0) & (s2 > 0)
    den = np.sqrt(s1[ok] * s2[ok])
    return np.mean((prod - samp)[ok] / den), np.mean(prod[ok] / den)


def zone_corr(d, se, Rzz):
    """Correlation between zones of same-month-year departures, net of correlated sampling noise: per zone pair
    (mean d_u d_v - mean c_uv se_u se_v) / sqrt(s2_u s2_v), averaged over pairs with both s2 > 0.
    d, se (Z, Y, 12); Rzz (Z, Z, Y, 12) sampling correlations. Returns (net, ignoring sampling correlation)."""
    i, j = np.triu_indices(len(d), 1)
    return net_corr(d[i], d[j], se[i], se[j], Rzz[i, j])


def annual_corr(d1, d2):
    """Correlation over years of two series' annual-mean departures in the same unit, centred per unit, averaged
    over units (noise not netted: it is averaged over 12 months). d1, d2 (U, Y, 12)."""
    A1, A2 = np.nanmean(d1, 2), np.nanmean(d2, 2)
    A1, A2 = A1 - A1.mean(1, keepdims=True), A2 - A2.mean(1, keepdims=True)
    return np.mean((A1 * A2).sum(1) / np.sqrt((A1**2).sum(1) * (A2**2).sum(1)))


# --- reference step: sd of the one-year change ----------------------------------------------------------------------

STEP_HEADING = "## Reference step: sd of the one-year change (experiments/departures.py)"
STEP_PARS = ["b", "log_s", "rho", "inv_nu_k", "inv_nu"]
PERIODS = {"month": [str(m) for m in range(1, 13)], "season": ["winter", "spring", "summer", "autumn"]}


def step_terms(v, se):
    """Per unit and pair of consecutive years: sum over periods of (v_y - v_(y-1))^2 - se_y^2 - se_(y-1)^2, and the
    number of finite terms. v, se (U, Y, M) -> q, c (U, Y-1). Var(d_y - d_(y-1)) = sigma_D^2 + se_y^2 + se_(y-1)^2
    with independent sampling errors, so q / c estimates sigma_D^2; a smooth seasonal curve cancels in the
    difference."""
    t = np.diff(v, axis=1) ** 2 - se[:, 1:] ** 2 - se[:, :-1] ** 2
    ok = np.isfinite(t)
    return np.where(ok, t, 0).sum(2), ok.sum(2)


def step_var(q, c, pairs=None):
    """sigma_D^2 per unit, sum q / sum c over the year pairs (all, or the index array pairs (..., K) of a resample).
    q, c (U, Y-1) -> (U,) or (..., U)."""
    if pairs is None:
        return q.sum(1) / c.sum(1)
    return np.moveaxis(q[:, pairs].sum(-1) / c[:, pairs].sum(-1), 0, -1)


def step_boot(q, c, n_boot, rng):
    """Bootstrap of sigma_D^2: units and year pairs resampled together (the same pairs for every unit, so that the
    correlation between units in a year is kept). Returns per-unit replicates (B, U) (pairs resampled only) and
    pooled replicates (B,) = mean over resampled units, and the unit indices (B, U)."""
    U, K = q.shape
    pi = rng.integers(0, K, size=(n_boot, K))
    ui = rng.integers(0, U, size=(n_boot, U))
    s2b = step_var(q, c, pi)                                                # (B, U)
    return s2b, np.take_along_axis(s2b, ui, 1), ui


def period_arrays(par, grouping, block, p, units, years):
    """Estimates and se of parameter p as arrays (U, Y, M) from params.parquet (M = 12 months or 4 seasons)."""
    x = par[(par.grouping == grouping) & (par.block == block) & (par.parameter == p)]
    x = x.set_index(["zone", "year", "period"]).sort_index()
    idx = pd.MultiIndex.from_product([units, years, PERIODS[grouping]])
    shape = (len(units), len(years), len(PERIODS[grouping]))
    return x.value.reindex(idx).to_numpy().reshape(shape), x.se.reindex(idx).to_numpy().reshape(shape)


def year_net_var(v, se):
    """sigma_yr^2 per unit: variance over years of each (unit, period) estimate around its mean over years
    (ddof 1), minus mean se^2; averaged over periods. v, se (U, Y, M) -> (U,)."""
    n = np.sum(np.isfinite(v), 1)
    dev = v - np.nanmean(v, 1, keepdims=True)
    return np.nanmean(np.nansum(dev**2, 1) / (n - 1), 1) - np.nanmean(se**2, (1, 2))


def scales(errors, grouping, block):
    """Typical error sd and load (MW) per zone: rms over period-year cells of the within-cell error sd, mean load.
    Returns (sd (Z,), load (Z,))."""
    e = errors
    if block != "all":
        e = e[(e.t.dt.hour // 4) == BLOCK_IDX[block]]
    per = e.t.dt.month.map(SEASON) if grouping == "season" else e.t.dt.month
    g = e.assign(per=per, year=season_year(e.t)).groupby(["zone", "year", "per"])
    cell = g.error.std().pow(2).groupby("zone").mean().pow(0.5)
    return cell.reindex(ZONES).to_numpy(), e.groupby("zone").actual.mean().reindex(ZONES).to_numpy()


BLOCK_IDX = {"0-3": 0, "4-7": 1, "8-11": 2, "12-15": 3, "16-19": 4, "20-23": 5}


def step_sizes(par, dep, errors, tail, n_boot, seed):
    """sigma_D (sd of the one-year change, same zone and period, net of sampling noise) per (grouping, block,
    parameter, unit) with year-pair bootstrap se, and pooled over units (rms of sigma_D^2, equal weights; zones and
    year pairs resampled), median unit, and pooled without MHKVL, with sigma_yr and conversions to MW / % of load.
    Returns a tidy DataFrame."""
    rng = np.random.default_rng(seed)
    years = np.sort(par.year.unique())
    pair_names = [f"{ZONES[i]}|{ZONES[j]}" for i, j in PAIRS]
    keep = np.array([z != "MHKVL" for z in ZONES])
    rows = []
    for grouping in ("month", "season"):
        for block in ["all"] + list(BLOCK_IDX):
            sd, load = scales(errors, grouping, block)
            nu_tab = tail[(tail.grouping == "season") & (tail.period == "year") & (tail.block == block)].set_index("zone").value
            for p in STEP_PARS:
                units = pair_names if p == "rho" else ZONES
                v, se = period_arrays(par, grouping, block, p, units, years)
                q, c = step_terms(v, se)
                s2 = step_var(q, c)
                s2b, s2p, ui = step_boot(q, c, n_boot, rng)
                if grouping == "month" and p != "inv_nu":
                    a = dep[(dep.block == block) & (dep.parameter == p)].set_index(["zone", "year", "month"]).sort_index()
                    ix = pd.MultiIndex.from_product([units, years, range(1, 13)])
                    sh = (len(units), len(years), 12)
                    yv = net_var(a.departure.reindex(ix).to_numpy().reshape(sh), a.se.reindex(ix).to_numpy().reshape(sh))
                else:
                    yv = year_net_var(v, se)
                se_cell = np.sqrt(np.nanmean(se**2))
                zone_sd, zone_load = (sd, load) if p != "rho" else (np.full(len(units), np.nan),) * 2

                def add(unit, s2_, s2r, yv_, w_sd2, w_pct2, u0):
                    """One row: s2_ estimate, s2r its bootstrap replicates; w_sd2, w_pct2 the per-unit factors that
                    turn sigma_D^2 into MW^2 and (% of load)^2 (pooled: the mean of s2_u times them)."""
                    sig = np.sqrt(max(s2_, 0))
                    s2_se = np.std(s2r, ddof=1)
                    r = dict(grouping=grouping, block=block, parameter=p, unit=unit, s2=s2_, s2_se=s2_se, sigma=sig,
                             se=np.std(np.sqrt(np.maximum(s2r, 0)), ddof=1),
                             upper=np.sqrt(max(s2_ + 1.645 * s2_se, 0)), separable=bool(s2_ > 2 * s2_se),
                             sigma_yr=np.sqrt(max(yv_, 0)), se_cell=se_cell, n_pairs=len(years) - 1,
                             mw=np.nan, mw_se=np.nan, pct_load=np.nan, pct_se=np.nan, nu0=np.nan, nu_lo=np.nan,
                             nu_hi=np.nan, seed=seed, n_boot=n_boot)
                    if p in ("b", "log_s"):
                        f_mw, f_pct = np.sqrt(w_sd2), np.sqrt(w_pct2)
                        r.update(mw=sig * f_mw, mw_se=r["se"] * f_mw, pct_load=sig * f_pct, pct_se=r["se"] * f_pct)
                    if p in ("inv_nu", "inv_nu_k") and np.isfinite(u0):
                        r.update(nu0=1 / u0, nu_lo=1 / (u0 + sig), nu_hi=1 / (u0 - sig) if u0 > sig else np.inf)
                    rows.append(r)

                # b: sigma_D in MW = sigma_D(b) * sd; % of load = sigma_D(b) * sd / load. log_s: change of sd in %
                # (100 sigma_D, first order) and in MW (sigma_D * sd).
                pct = (lambda s, l: 100 * s / l) if p == "b" else (lambda s, l: np.full_like(s, 100.0))
                for u, name in enumerate(units):
                    u0 = nu_tab.get(name, np.nan) if p != "rho" else np.nan
                    add(name, s2[u], s2b[:, u], yv[u], zone_sd[u] ** 2, pct(zone_sd, zone_load)[u] ** 2, u0)
                u0 = nu_tab.get("all", np.nan)
                w_sd2, w_pct2 = zone_sd**2, pct(zone_sd, zone_load) ** 2
                # pooled over units: sigma^2 = mean s2_u; MW per unit of sigma: rms of sd_u weighted by max(s2_u, 0)
                for name, sel in [("pooled", slice(None)), ("pooled_no_MHKVL", keep if p != "rho" else None)]:
                    if sel is None:
                        continue
                    s2u, ws, wp = s2[sel], w_sd2[sel], w_pct2[sel]
                    sub = s2b[:, sel]
                    rb = sub[np.arange(len(sub))[:, None], rng.integers(0, sub.shape[1], size=sub.shape)]
                    pooled_ = s2u.mean()
                    wt = np.maximum(s2u, 0)
                    fs = np.sum(wt * ws) / np.sum(wt) if wt.sum() > 0 else np.nan
                    fp = np.sum(wt * wp) / np.sum(wt) if wt.sum() > 0 else np.nan
                    add(name, pooled_, rb.mean(1), np.mean(yv[sel]), fs, fp, u0)
                med = np.median(s2)
                add("median", med, np.median(s2p, 1), np.median(yv),
                    np.median(w_sd2), np.median(w_pct2), u0)
    return pd.DataFrame(rows)


def fmt_phys(r, p):
    """Physical-unit translation of one step_sizes row (parameter p), as text."""
    if p == "b":
        return f"{r.mw:.0f} ± {r.mw_se:.0f} MW; {r.pct_load:.2f} ± {r.pct_se:.2f}% of load"
    if p == "log_s":
        return f"sd changes {100 * np.expm1(r.sigma):.1f}% ± {r.pct_se:.1f}%; {r.mw:.0f} ± {r.mw_se:.0f} MW of sd"
    if p == "rho":
        return f"{r.sigma:.3f} (absolute correlation)"
    if np.isfinite(r.nu0):
        hi = "∞" if not np.isfinite(r.nu_hi) else f"{r.nu_hi:.1f}"
        return f"{r.sigma:.3f} in 1/ν; ν {r.nu0:.1f} → {r.nu_lo:.1f} to {hi}"
    return ""


def write_step_summary(st):
    names = {"b": "b (bias/sd)", "log_s": "log s", "rho": "rho", "inv_nu_k": "1/ν (kurtosis)", "inv_nu": "1/ν (MLE)"}
    g = st.set_index(["grouping", "block", "parameter", "unit"])
    s0 = st.iloc[0]
    L = [STEP_HEADING, "",
         "sigma_D = sd of the change of a parameter from one year to the next, same zone (pair for rho) and same "
         "calendar month (or season), net of sampling noise: sigma_D^2 = mean over (period, year pair) of "
         "(v_y - v_(y-1))^2 - se_y^2 - se_(y-1)^2, se the autocorrelation-based se of each period-year (params.parquet). "
         f"{int(s0.n_pairs)} year pairs. Pooled: sigma_D^2 averaged over zones (pairs) with equal weight; median: "
         "the median zone. se: bootstrap over year pairs (all zones the same pairs) and, for pooled, also over zones "
         f"(pairs for rho) ({int(s0.n_boot)} replicates, seed {int(s0.seed)}; overlapping pairs share a year, so "
         "resampling pairs as independent slightly understates the se). sigma_yr: sd of the departures over years "
         "(month: from the seasonal curve, as in the section above; season: from each zone-season's mean over "
         "years), net of noise. If years were independent sigma_D = sqrt(2) sigma_yr; a ratio below 1.41 means the "
         "parameter drifts slowly, so last year's value is a better guide than the long-run mean. "
         "Physical units use each zone's typical error sd (rms of the within-cell sd, MW) and mean load: bias change "
         "in MW = sigma_D(b) x sd and as % of load; log s: sd changes by exp(sigma_D) - 1 (about sigma_D), in MW = "
         "sigma_D x sd; pooled conversions weight zones by their sigma_D^2. 1/ν: ν range = 1/(1/ν0 ± sigma_D) around "
         "the zone's 1/ν0 pooled over all years (tail_pooled.parquet; pooled row: all zones). "
         "'not separable': sigma_D^2 < 2 se(sigma_D^2); then the bound is the one-sided 95% upper bound "
         "sqrt(sigma_D^2 + 1.645 se(sigma_D^2)).", "",
         "**Whole day.** Month and season rows, pooled over zones (median zone in brackets).", "",
         "| parameter | period | sigma_D ± se (median zone) | sigma_yr | sigma_D / sigma_yr | se of one period-year | physical units (pooled) |",
         "|---|---|---|---|---|---|---|"]
    for p in STEP_PARS:
        for grp in ("month", "season") if p != "inv_nu" else ("season",):
            r = g.loc[(grp, "all", p, "pooled")]
            m = g.loc[(grp, "all", p, "median")]
            rows_ = [("", r)]
            if p == "b":
                rows_.append((" without MHKVL", g.loc[(grp, "all", p, "pooled_no_MHKVL")]))
            for tag, rr in rows_:
                est = (f"{rr.sigma:.3f} ± {rr.se:.3f} ({m.sigma:.3f})" if rr.separable else
                       f"not separable: ≤ {rr.upper:.3f} (estimate {rr.sigma:.3f} ± {rr.se:.3f})")
                ratio = rr.sigma / rr.sigma_yr if rr.sigma_yr > 0 else np.nan
                L.append(f"| {names[p]}{tag} | {grp} | {est} | {rr.sigma_yr:.3f} | {ratio:.2f} | {rr.se_cell:.3f} | "
                         f"{fmt_phys(rr, p) if rr.separable or p.startswith('inv') else ''} |")
    mo = g.loc[("month", "all", "inv_nu", "pooled")]
    L += ["", f"1/ν (MLE) at month level is left out: its sigma_D^2 = {mo.s2:+.4f} ± {mo.s2_se:.4f} is below zero, i.e. "
          "the month-year se (MLE near the boundary 1/ν = 0) exceeds the observed spread; the season rows use "
          "season-year MLEs, whose se may be overstated for the same reason (a lower bound of 0 is then all the "
          "data give).", "",
          "**Per 4-h block** (month rows; 1/ν MLE season rows), pooled over zones: sigma_D ± se (sigma_yr); "
          "'≤' marks an upper bound where sigma_D is not separable from noise.", "",
          "| parameter | " + " | ".join(["all"] + list(BLOCK_IDX)) + " |", "|---" * 8 + "|"]
    for p in STEP_PARS:
        grp = "season" if p == "inv_nu" else "month"
        cells = []
        for blk in ["all"] + list(BLOCK_IDX):
            r = g.loc[(grp, blk, p, "pooled")]
            cells.append((f"{r.sigma:.3f} ± {r.se:.3f}" if r.separable else f"≤ {r.upper:.3f}") + f" ({r.sigma_yr:.3f})")
        L.append(f"| {names[p]} | " + " | ".join(cells) + " |")
    L += ["", "**Bias per zone, whole day, month rows**: sigma_D(b) ± se (year pairs), sigma_yr, and in MW and % of "
          "load.", "", "| zone | sigma_D | sigma_yr | MW | % of load |", "|---|---|---|---|---|"]
    for z in ZONES:
        r = g.loc[("month", "all", "b", z)]
        L.append(f"| {z} | {r.sigma:.3f} ± {r.se:.3f} | {r.sigma_yr:.3f} | {r.mw:.0f} ± {r.mw_se:.0f} | "
                 f"{r.pct_load:.2f} ± {r.pct_se:.2f} |")
    L.append("")
    replace_section(STEP_HEADING, L)


def replace_section(heading, L):
    """Replace (or append) the summary.md section that starts with heading."""
    path = OUT / "summary.md"
    text = path.read_text()
    if heading in text:
        start = text.index(heading)
        nxt = text.find("\n## ", start + len(heading))
        rest = text[nxt:].lstrip("\n") if nxt >= 0 else ""
        text = text[:start] + "\n".join(L) + "\n" + ("\n" + rest if rest else "")
    else:
        text = text.rstrip("\n") + "\n\n" + "\n".join(L) + "\n"
    path.write_text(text)
    print("\n".join(L))


# --- homogeneity of the one-year change across zones, hour blocks, months and seasons ---------------------------------

HOM_HEADING = "## Is the one-year change the same across zones, hours, months and seasons? (experiments/departures.py)"
HOM_PARS = ["b", "b_own", "log_s", "rho", "inv_nu_k"]   # b: block estimates rescaled to the whole-day sd; b_own: own sd
HOM_PROBS = np.r_[0.005, 0.01, 0.025, np.linspace(0.05, 0.95, 19), 0.975, 0.99, 0.995]


def sd_ratio(errors, grouping, n_boot=400, seed=None):
    """Per (zone, year, period, block) cell, indexed so, a DataFrame with
      ratio   sd of the hourly error in the block over the sd of the whole-day cell; block b = bias / sd_block
              times ratio = bias_block / sd_day puts the blocks on the whole-day sd scale, and the whole-day b is
              then (up to unequal hour counts) the mean of the six block values;
      se_fix  se of bias_block / sd_day over se of (bias_block / sd_block) x ratio, both from one 1-day Poisson
              bootstrap (n_boot replicates, seeded). The block se in params.parquet includes the noise of the
              block's own sd, which is larger than that of sd_day and enters through b (z^2 - 1)/2 with |b| ~ 1;
              scaling that se by ratio overstates the noise of bias_block / sd_day by about 20% (rms), and
              sigma_D of the rescaled blocks came out below the whole-day sigma_D although the whole day is their
              mean. The autocorrelation factor of the block se is kept (its tau_int is that of the own-sd b)."""
    rng = np.random.default_rng(seed)
    e = errors.assign(year=season_year(errors.t), date=errors.t.dt.normalize(), blk=errors.t.dt.hour // 4,
                      period=(errors.t.dt.month.map(SEASON) if grouping == "season" else errors.t.dt.month.astype(str)),
                      e2=errors.error**2)
    g = e.groupby(["zone", "year", "period", "date", "blk"])
    s = pd.DataFrame({"n": g.error.size(), "s1": g.error.sum(), "s2": g.e2.sum()}).unstack("blk").fillna(0)
    names = {v: k for k, v in BLOCK_IDX.items()}
    rows = []
    for key, c in s.groupby(level=["zone", "year", "period"]):
        n, s1, s2 = (c[k].to_numpy() for k in ("n", "s1", "s2"))                          # (d, 6)
        W = np.vstack([np.ones(len(c)), rng.poisson(1.0, (n_boot, len(c)))])             # row 0: the estimate
        N, S1, S2 = W @ n, W @ s1, W @ s2                                                # (B + 1, 6)
        with np.errstate(invalid="ignore", divide="ignore"):
            mk, sdk = S1 / N, np.sqrt(S2 / N - (S1 / N) ** 2)
            md = S1.sum(1) / N.sum(1)
            sdd = np.sqrt(S2.sum(1) / N.sum(1) - md**2)
            r = sdk[0] / sdd[0]
            fix = np.std(mk[1:] / sdd[1:, None], 0, ddof=1) / np.std(mk[1:] / sdk[1:] * r, 0, ddof=1)
        rows += [key + (names[k], r[k], fix[k]) for k in range(6)]
    return pd.DataFrame(rows, columns=["zone", "year", "period", "block", "ratio", "se_fix"]).set_index(
        ["zone", "year", "period", "block"])


def hom_arrays(par, ratio, grouping, block, p, years, drop=()):
    """Estimates and se (U, Y, M) for parameter p (b_own = b on the block's own sd; b = b times sd_block / sd_day),
    units = zones (pairs for rho) not containing a zone in drop. Returns v, se, units."""
    units = ([f"{ZONES[i]}|{ZONES[j]}" for i, j in PAIRS] if p == "rho" else ZONES)
    units = [u for u in units if not any(z in u.split("|") for z in drop)]
    v, se = period_arrays(par, grouping, block, "b" if p.startswith("b") else p, units, years)
    if p == "b" and block != "all":
        idx = pd.MultiIndex.from_product([units, years, PERIODS[grouping], [block]])
        rr = ratio[grouping].reindex(idx)
        r, f = (rr[k].to_numpy().reshape(v.shape) for k in ("ratio", "se_fix"))
        v, se = v * r, se * r * f
    return v, se, units


def perm_test(z, n_perm, rng):
    """Permutation test of equal variance across levels: z (L, R, M) standardised one-year changes (unit variance
    under the null), R strata (year pairs), M values kept together (all zones and periods of the stratum). T = sum_l (mean z^2_l - mean over
    levels)^2; the null permutes the level labels within each stratum. Only non-overlapping year pairs may share a
    test: consecutive pairs share a year, their noise is correlated, and permuting them makes the test liberal
    (simulated: 8-10% rejections at 5%; non-overlapping pairs: 5-6%). Returns T, p."""
    z2 = z**2
    L, R = z.shape[:2]

    def stat(x):
        m = np.nanmean(x, tuple(range(2, x.ndim)))
        return np.sum((m - m.mean(-1, keepdims=True)) ** 2, -1)
    T = stat(z2[None])[0]
    perm = np.argsort(rng.random((n_perm, L, R)), axis=1)
    Tb = stat(z2[perm, np.arange(R)[None, None, :]])
    return T, (1 + np.sum(Tb >= T)) / (n_perm + 1)


def perm_test2(z, n_perm, rng):
    """Zone x season interaction: z (S, Z, K, 1) standardised changes. Table m (S, Z) of mean z^2; T = sum of squared
    residuals after removing row and column means. Null: season labels permuted within each (zone, year pair) -
    zone effects kept, season effects and interaction removed (the statistic ignores the main effects). Returns T, p."""
    z2 = z[..., 0] ** 2
    S, Z, K = z2.shape

    def stat(x):
        m = np.nanmean(x, -1)
        r = m - m.mean(-1, keepdims=True) - m.mean(-2, keepdims=True) + m.mean((-1, -2), keepdims=True)
        return np.sum(r**2, (-1, -2))
    T = stat(z2)
    perm = np.argsort(rng.random((n_perm, S, Z, K)), axis=1)
    Tb = stat(np.take_along_axis(np.broadcast_to(z2, (n_perm, S, Z, K)), perm, 1))
    return T, (1 + np.sum(Tb >= T)) / (n_perm + 1)


def exkurt(z, ax=None):
    """Excess kurtosis mean z^4 / (mean z^2)^2 - 3 over finite values (over axes ax, keeping the others)."""
    z2 = np.where(np.isfinite(z), z**2, np.nan)
    return np.nanmean(z2**2, ax) / np.nanmean(z2, ax) ** 2 - 3


def partition_data(par, ratio, p, years, drop):
    """Levels of each partition as (names, v, se) with v, se (L, U, Y, M): zone (L = units, U = 1, months), block
    (month cells of each block), month (whole day, one month), season (season-year cells of one season)."""
    out = {}
    v, se, units = hom_arrays(par, ratio, "month", "all", p, years, drop)
    out["zone" if p != "rho" else "pair"] = (units, v[:, None], se[:, None])
    blocks = [hom_arrays(par, ratio, "month", b, p, years, drop)[:2] for b in BLOCK_IDX]
    out["block"] = (list(BLOCK_IDX), np.stack([b[0] for b in blocks]), np.stack([b[1] for b in blocks]))
    if p != "b_own":
        out["month"] = (PERIODS["month"], np.moveaxis(v, -1, 0)[..., None], np.moveaxis(se, -1, 0)[..., None])
        vs, ss, _ = hom_arrays(par, ratio, "season", "all", p, years, drop)
        out["season"] = (PERIODS["season"], np.moveaxis(vs, -1, 0)[..., None], np.moveaxis(ss, -1, 0)[..., None])
    else:
        del out["zone"]
    return out


def within_se(par, ratio, p, years, drop):
    """rms sampling se of one month-year and one season-year estimate per level of each partition:
    {partition: (se_month (L,), se_season (L,))} (for a calendar month, the season containing it)."""
    _, sem, _ = hom_arrays(par, ratio, "month", "all", p, years, drop)
    _, ses, _ = hom_arrays(par, ratio, "season", "all", p, years, drop)
    rms = lambda x, ax: np.sqrt(np.nanmean(x**2, ax))
    bm = np.array([rms(hom_arrays(par, ratio, "month", b, p, years, drop)[1], None) for b in BLOCK_IDX])
    bs = np.array([rms(hom_arrays(par, ratio, "season", b, p, years, drop)[1], None) for b in BLOCK_IDX])
    sidx = [PERIODS["season"].index(SEASON[m]) for m in range(1, 13)]
    return {"zone": (rms(sem, (1, 2)), rms(ses, (1, 2))), "pair": (rms(sem, (1, 2)), rms(ses, (1, 2))),
            "block": (bm, bs), "month": (rms(sem, (0, 1)), rms(ses, (0, 1))[sidx]),
            "season": (rms(ses, (0, 1)), rms(ses, (0, 1)))}


def step_homogeneity(par, errors, n_boot, seed):
    """Per partition (zone, or zone pair for rho; 4-h block; calendar month; season) and level: sigma_D (net of
    noise, as step_sizes; pooled over zones with equal weights) ± bootstrap se (year pairs, and zones for pooled
    levels); the within-period se of one month-year / season-year; a permutation test of equal sigma_D across the
    levels on each set of non-overlapping year pairs (perm_test); the between-level sd of sigma_D net of its se;
    the excess kurtosis and quantiles of the standardised one-year changes per level; a zone x season interaction
    test. With and without MHKVL. Returns a tidy DataFrame (kind: sigma, test, test2, kurt, qq)."""
    rng = np.random.default_rng(seed)
    years = np.sort(par.year.unique())
    K = len(years) - 1
    ratio = {g: sd_ratio(errors, g, seed=seed + i) for i, g in enumerate(("month", "season"), 1)}
    halves = {"even": np.arange(0, K, 2), "odd": np.arange(1, K, 2)}       # non-overlapping year pairs
    rows = []
    for drop, tag in [((), "with"), (("MHKVL",), "without")]:
        for p in HOM_PARS:
            wse = within_se(par, ratio, p, years, drop)
            pi = rng.integers(0, K, size=(n_boot, K))
            for part, (names, v, se) in partition_data(par, ratio, p, years, drop).items():
                L, U = v.shape[:2]
                D = np.diff(v, axis=2)                                         # (L, U, K, M)
                N = se[:, :, 1:] ** 2 + se[:, :, :-1] ** 2
                t = D**2 - N
                ok = np.isfinite(t)
                q, c = np.where(ok, t, 0).sum(-1), ok.sum(-1)                   # (L, U, K)
                s2lu = q.sum(-1) / c.sum(-1)                                    # (L, U)
                s2lub = q[..., pi].sum(-1) / c[..., pi].sum(-1)                 # (L, U, B)
                ui = rng.integers(0, U, size=(n_boot, U))
                s2l = s2lu.mean(1)
                s2lb = np.take_along_axis(s2lub, ui.T[None], 1).mean(1).T       # (B, L), zones resampled
                sig = np.sqrt(np.maximum(s2l, 0))
                sig_b = np.sqrt(np.maximum(s2lb, 0))
                sig_se = sig_b.std(0, ddof=1)
                se_m, se_s = wse[part]
                for l, name in enumerate(names):
                    rows.append(dict(kind="sigma", mhkvl=tag, parameter=p, partition=part, level=name, estimate=sig[l],
                                     se=sig_se[l], s2=s2l[l], s2_se=s2lb[:, l].std(ddof=1), se_month=se_m[l],
                                     se_season=se_s[l], ratio_month=sig[l] / se_m[l], ratio_season=sig[l] / se_s[l]))
                # test: standardise by the unit's sigma_D^2 pooled over levels (zone partition: the pooled value)
                s2u = np.maximum(s2lu.mean(0) if L > 1 and U > 1 else np.full(U, s2l.mean()), 1e-6)
                s2u = np.full(U, max(s2l.mean(), 1e-6)) if U == 1 else s2u
                z0 = D / np.sqrt(s2u[None, :, None, None] + N)                  # (L, U, K, M)
                ps, Ts = {}, {}
                for h, kk in halves.items():
                    # strata = year pairs, all zones permuted together: the zones of one year move together
                    # (common weather), so permuting level labels per zone separately would make the test liberal
                    zz = np.moveaxis(z0[:, :, kk], 2, 1).reshape(L, len(kk), -1)
                    Ts[h], ps[h] = perm_test(zz, n_boot, rng)
                between = np.sqrt(max(np.var(sig, ddof=1) - np.mean(sig_se**2), 0))
                rows.append(dict(kind="test", mhkvl=tag, parameter=p, partition=part, level="",
                                 estimate=np.sqrt(max(s2l.mean(), 0)), stat=Ts["even"], p=ps["even"], p_odd=ps["odd"],
                                 lo=sig.min(), hi=sig.max(), between_sd=between,
                                 note=f"permutation test on non-overlapping year pairs (even: {years[0]}-{years[1]}, {years[2]}-{years[3]}, ...; "
                                      f"odd: {years[1]}-{years[2]}, ...); between_sd = sd of level sigma_D net of their se"))
                # shape: one-year changes standardised by the level's own sigma_D^2 (times the unit's relative factor)
                rel = s2u / s2u.mean()
                zl = D / np.sqrt(np.maximum(s2l, 0)[:, None, None, None] * rel[None, :, None, None] + N)
                for l, name in enumerate(names):
                    z = zl[l]
                    kb = exkurt(z[:, pi].swapaxes(0, 1).reshape(n_boot, -1), 1)
                    rows.append(dict(kind="kurt", mhkvl=tag, parameter=p, partition=part, level=name, estimate=exkurt(z),
                                     se=np.nanstd(kb, ddof=1)))
                    zf = z[np.isfinite(z)]
                    for pr, qv in zip(HOM_PROBS, np.quantile(zf, HOM_PROBS, method="hazen")):
                        rows.append(dict(kind="qq", mhkvl=tag, parameter=p, partition=part, level=name, prob=pr,
                                         estimate=qv))
            if p not in ("rho", "b_own"):
                names, v, se = partition_data(par, ratio, p, years, drop)["season"]       # (S, U, Y, 1)
                D = np.diff(v, axis=2)
                N = se[:, :, 1:] ** 2 + se[:, :, :-1] ** 2
                t = D**2 - N
                s2u = np.maximum(np.nanmean(t, (0, 2, 3)), 1e-6)
                z = D / np.sqrt(s2u[None, :, None, None] + N)
                res = [perm_test2(z[:, :, kk], n_boot, rng) for kk in halves.values()]
                rows.append(dict(kind="test2", mhkvl=tag, parameter=p, partition="zone x season", level="",
                                 stat=res[0][0], p=res[0][1], p_odd=res[1][1],
                                 note="interaction of mean z^2 (zone x season); season labels permuted within zone-pair"))
    out = pd.DataFrame(rows)
    out["seed"], out["n_boot"] = seed, n_boot
    return out


def write_hom_summary(h):
    names = {"b": "b (whole-day sd units)", "b_own": "b (block's own sd)", "log_s": "log s", "rho": "rho",
             "inv_nu_k": "1/ν (kurtosis)"}
    t = h[h.kind == "test"].set_index(["mhkvl", "parameter", "partition"])
    t2 = h[h.kind == "test2"].set_index(["mhkvl", "parameter"])
    L = [HOM_HEADING, "",
         "sigma_D per level of each partition, as in the section above: zone (rho: zone pair) = whole day, month "
         "cells of that unit; block = month cells of that 4-h block; month = whole day, that calendar month; season = "
         "season-year cells of that season; pooled levels average sigma_D^2 over zones with equal weight. b in blocks: "
         "bias / block sd times sd_block / sd_day of the same zone-period-year (hourly errors), i.e. bias in units "
         "of the whole-day sd, so blocks share one scale; this is the version tested. Its se is the block se times "
         "sd_block / sd_day times the ratio of 1-day-bootstrap se of bias_block / sd_day to that of the rescaled "
         "own-sd b (400 replicates per cell, seeds " + f"{int(h.seed.iloc[0]) + 1} month, {int(h.seed.iloc[0]) + 2} season): "
         "the block's own sd is noisier than sd_day, and without this the se was about 20% too large. "
         "'b (block's own sd)' is shown "
         f"for comparison only. se of sigma_D: bootstrap over the {len(YEARS) - 1} year pairs (and zones for pooled levels), "
         f"{int(h.n_boot.iloc[0])} replicates, seed {int(h.seed.iloc[0])}. "
         "Test of equal sigma_D across the levels: one-year changes standardised by sqrt(sigma_D^2 + se_y^2 + "
         "se_(y-1)^2) with a common sigma_D (per zone for pooled levels), T = spread of the levels' mean z^2, null "
         "by permuting level labels within each year pair (all zones together, as zones of one year move together). Consecutive year pairs share a year and "
         "their noise is correlated, which makes that permutation liberal (simulation: 8-10% rejections at 5%), so "
         f"the test is run on non-overlapping pairs: p (even: {YEARS[0]}-{YEARS[1]}, {YEARS[2]}-{YEARS[3]}, ...) and p (odd: {YEARS[1]}-{YEARS[2]}, ...); "
         "both halves are calibrated in simulation (5-6% at 5%). between sd: sd of the level sigma_D net of their "
         "bootstrap se (0 = no spread beyond noise). Zone x season: interaction of the mean z^2 table, season labels "
         "permuted within each zone and year pair.", "",
         "**Tests.** range: smallest to largest level sigma_D (noise included; 0 = net variance below zero).", "",
         "| parameter | partition | pooled sigma_D | range | between sd | p even / odd | without MHKVL: between sd | p even / odd |",
         "|---|---|---|---|---|---|---|---|"]
    for p in HOM_PARS:
        for part in ["zone", "pair", "block", "month", "season"]:
            if ("with", p, part) not in t.index:
                continue
            a, b = t.loc[("with", p, part)], t.loc[("without", p, part)]
            L.append(f"| {names[p]} | {part} | {a.estimate:.3f} | {a.lo:.3f}–{a.hi:.3f} | {a.between_sd:.3f} | "
                     f"{a.p:.3f} / {a.p_odd:.3f} | {b.between_sd:.3f} | {b.p:.3f} / {b.p_odd:.3f} |")
        if ("with", p) in t2.index:
            a, b = t2.loc[("with", p)], t2.loc[("without", p)]
            L.append(f"| {names[p]} | zone x season | | | | {a.p:.3f} / {a.p_odd:.3f} | | {b.p:.3f} / {b.p_odd:.3f} |")
    for p in ["b", "log_s", "rho"]:
        L += ["", f"**{names[p]}, per level** (with MHKVL): sigma_D ± se; rms se of one month-year and one season-year "
              "estimate; sigma_D / se (season-year); excess kurtosis of the one-year changes standardised by the "
              "level's sigma_D, ± se (bootstrap over year pairs; Gaussian 0, noise included).", "",
              "| partition | level | sigma_D ± se | se month-year | se season-year | sigma_D / se season-year | excess kurtosis |",
              "|---|---|---|---|---|---|---|"]
        sel = h[(h.mhkvl == "with") & (h.parameter == p)]
        kk = sel[sel.kind == "kurt"].set_index(["partition", "level"])
        for _, r in sel[(sel.kind == "sigma") & (sel.partition != "pair")].iterrows():
            k = kk.loc[(r.partition, r.level)]
            L.append(f"| {r.partition} | {r.level} | {r.estimate:.3f} ± {r.se:.3f} | {r.se_month:.3f} | "
                     f"{r.se_season:.3f} | {r.ratio_season:.2f} | {k.estimate:+.2f} ± {k.se:.2f} |")
        if p == "rho":
            pr = sel[(sel.kind == "sigma") & (sel.partition == "pair")]
            L.append(f"| pair | 55 pairs: median (range) | {pr.estimate.median():.3f} ({pr.estimate.min():.3f}–"
                     f"{pr.estimate.max():.3f}) | {pr.se_month.median():.3f} | {pr.se_season.median():.3f} | "
                     f"{pr.ratio_season.median():.2f} | |")
    L.append("")
    replace_section(HOM_HEADING, L)


def run_homogeneity(n_boot):
    par = pd.read_parquet(OUT / "params.parquet")
    errors = load_errors()
    h = step_homogeneity(par, errors, n_boot, SEED + 4)
    h.to_parquet(OUT / "step_homogeneity.parquet")
    write_hom_summary(h)


def run_steps(n_boot):
    par = pd.read_parquet(OUT / "params.parquet")
    dep = pd.read_parquet(OUT / "departures.parquet")
    errors = load_errors()
    tail = pd.read_parquet(OUT / "tail_pooled.parquet")
    st = step_sizes(par, dep, errors, tail, n_boot, SEED + 3)
    st.to_parquet(OUT / "step_sizes.parquet")
    write_step_summary(st)


# --- main ---------------------------------------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=1000, help="year-bootstrap and parametric-bootstrap replicates")
    ap.add_argument("--day-boot", type=int, default=200, help="1-day bootstrap replicates per month-year cell")
    ap.add_argument("--steps-only", action="store_true", help="only the reference-step section (step_sizes.parquet)")
    ap.add_argument("--homogeneity-only", action="store_true", help="only the homogeneity section (step_homogeneity.parquet)")
    args = ap.parse_args()
    if args.steps_only:
        run_steps(args.boot)
        return
    if args.homogeneity_only:
        run_homogeneity(args.boot)
        return
    dep = pd.read_parquet(OUT / "departures.parquet")
    d, se, years = load(dep)
    Y = len(years)

    df = load_errors()
    days, n, pw, A, C = daily_sums(df)
    R, sd, sdp = sampling_corr(days, n, pw, A, C, years, args.day_boot, np.random.default_rng(SEED))
    add_rho_z(d, se, sd, sdp)
    Z = len(ZONES)
    # check: the 1-day bootstrap sd against params' se_iid (same estimator, different seed)
    par = pd.read_parquet(OUT / "params.parquet")
    par = par[(par.grouping == "month") & (par.block == "all") & (par.parameter == "b")]
    se_iid = par.set_index(["zone", "year", "period"]).se_iid
    mine = np.moveaxis(sd[..., :Z], 2, 0)
    ref = se_iid.reindex(pd.MultiIndex.from_product([ZONES, years, [str(m) for m in range(1, 13)]])).to_numpy()
    sd_ratio = np.sqrt(np.nanmean(mine.ravel() ** 2) / np.nanmean(ref**2))

    import scipy.stats
    rows, qq_rows, ann_rows = [], [], []
    idx = np.random.default_rng(SEED + 1).integers(0, Y, size=(args.boot, Y))   # year bootstrap
    rng_s = np.random.default_rng(SEED + 2)                                      # parametric bootstrap of the lags
    dist_pars = ["b", "log_s", "rho", "inv_nu_k"]

    def row(kind, p, p2="", lag=0, estimate=np.nan, raw=np.nan, se=np.nan, lo=np.nan, hi=np.nan, sampling=np.nan, n=0,
            note=""):
        rows.append(dict(kind=kind, parameter=p, parameter2=p2, lag=lag, estimate=estimate, raw=raw, se=se, lo=lo,
                         hi=hi, sampling=sampling, n=n, note=note))

    # 1. distribution
    for p in dist_pars:
        kt, ka = kurtosis(d[p], se[p])
        bt = np.array([kurtosis(d[p][:, ix], se[p][:, ix]) for ix in idx])
        row("kurtosis_t", p, estimate=kt, se=bt[:, 0].std(ddof=1), n=d[p].size, note="excess kurtosis of t (noise in)")
        row("kurtosis_true", p, estimate=ka, se=bt[:, 1].std(ddof=1), n=d[p].size,
            note="excess kurtosis of the true change, Gaussian noise removed, zones weighted equally")
        t = standardised(d[p], se[p])
        tb = [standardised(d[p][:, ix], se[p][:, ix]) for ix in idx]
        qb = np.array([np.quantile(x, QQ_PROBS, method="hazen") for x in tb])
        qq_rows.append(pd.DataFrame({"parameter": p, "prob": QQ_PROBS, "normal": scipy.stats.norm.ppf(QQ_PROBS),
                                     "empirical": np.quantile(t, QQ_PROBS, method="hazen"), "se": qb.std(0, ddof=1)}))
        row("tail", p, estimate=np.mean(np.abs(t) > 2.5), raw=2 * scipy.stats.norm.sf(2.5),
            se=np.std([np.mean(np.abs(x) > 2.5) for x in tb], ddof=1), n=t.size,
            note="fraction |t| > 2.5 (raw: Gaussian value)")
        s2u = net_var(d[p], se[p])
        row("sigma_yr", p, estimate=np.sqrt(np.mean(np.maximum(s2u, 0))), raw=np.sqrt(np.median(np.maximum(s2u, 0))),
            se=np.sqrt(np.mean(se[p] ** 2)), n=len(s2u), note="rms over units; raw: median unit; se: rms sampling se")

    # 2. correlation over years of annual means
    series = {p: annual(d[p], se[p]) for p in dist_pars + ["rho_z"]}
    keep = [z != "MHKVL" for z in ZONES]
    series["b_no_MHKVL"] = tuple(x[keep] for x in series["b"])
    for p, (Aa, nv) in series.items():
        r = lag_models(Aa, nv, args.boot, rng_s)
        for i, k in enumerate(LAGS):
            row("lag", p, lag=k, estimate=r["raw"][i], se=r["se"][i], n=len(Aa),
                note="raw lag-k correlation of annual means; se = sd under the fitted AR(1)")
            row("lag_indep", p, lag=k, estimate=r["indep"][i], n=len(Aa), note="expected raw value, independent years")
            row("lag_walk", p, lag=k, estimate=r["walk"][i], n=len(Aa), note="expected raw value, random walk")
            row("lag_fit", p, lag=k, estimate=r["fit"][i], n=len(Aa), note="expected raw value at phi_hat")
        row("ar1_phi", p, lag=1, estimate=r["phi"], raw=r["raw"][0], lo=r["lo"], hi=r["hi"], n=len(Aa),
            note="bias-corrected lag-1 correlation (AR(1) phi; 1 = random walk); lo, hi from raw -/+ se")
        row("annual_units", p, estimate=r["c"], n=len(Aa), note="mean between-unit correlation of annual means")
        if p in dist_pars + ["rho_z"]:
            units = ZONES if p != "rho" else [f"{ZONES[i]}|{ZONES[j]}" for i, j in PAIRS]
            for u, name in enumerate(units):
                ann_rows.append(pd.DataFrame({"parameter": p, "unit": name, "year": years, "value": Aa[u],
                                              "noise_var": nv[u]}))

    # 3. between zones, same month-year (zone means of rho share pairs, so their correlation is built in: left out)
    for p in ["b", "log_s", "inv_nu_k"]:
        Rzz = block(R, PARS.index(p), PARS.index(p))
        net, raw = zone_corr(d[p], se[p], Rzz)
        bb = np.array([zone_corr(d[p][:, ix], se[p][:, ix], Rzz[:, :, ix])[0] for ix in idx])
        row("zones", p, estimate=net, raw=raw, se=bb.std(ddof=1), sampling=np.nanmean(Rzz[np.triu_indices(Z, 1)]),
            n=Z * (Z - 1) // 2, note="mean over zone pairs, same month-year, net of sampling corr; raw ignores it")

    # 4. between parameters, same zone-month-year
    for p1, p2 in PAR_PAIRS:
        c12 = np.einsum("zzym->zym", block(R, PARS.index(p1), PARS.index(p2)))      # same zone
        net, raw = net_corr(d[p1], d[p2], se[p1], se[p2], c12)
        bb = np.array([net_corr(d[p1][:, ix], d[p2][:, ix], se[p1][:, ix], se[p2][:, ix], c12[:, ix])[0] for ix in idx])
        row("params", p1, p2, estimate=net, raw=raw, se=bb.std(ddof=1), sampling=np.nanmean(c12), n=d[p1].size,
            note="same zone-month-year, mean over zones, net of sampling corr; raw ignores it")
        ra = annual_corr(d[p1], d[p2])
        rb = np.array([annual_corr(d[p1][:, ix], d[p2][:, ix]) for ix in idx])
        row("params_annual", p1, p2, estimate=ra, se=rb.std(ddof=1), n=Z * Y,
            note="annual means, centred per zone, mean over zones (noise not netted)")

    out = pd.DataFrame(rows)
    out.to_parquet(OUT / "departure_corr.parquet")
    pd.concat(qq_rows, ignore_index=True).to_parquet(OUT / "departure_qq.parquet")
    pd.concat(ann_rows, ignore_index=True).to_parquet(OUT / "departure_annual.parquet")
    write_summary(out, args, sd_ratio, Y)
    run_steps(args.boot)
    run_homogeneity(args.boot)


def write_summary(out, args, sd_ratio, Y):
    g = out.set_index(["kind", "parameter", "parameter2", "lag"])

    def v(kind, p, p2="", k=0, col="estimate"):
        return g.loc[(kind, p, p2, k), col]

    L = [HEADING, "",
         f"Whole day; departures d of the month-year estimates from the seasonal curve (departures.parquet), {Y} years. "
         "sigma_yr^2 per zone (pair) = mean d^2 - mean se^2. Statistics are averaged over zones (pairs) with equal "
         "weight. se: bootstrap over whole years "
         f"({args.boot} replicates, seed {SEED + 1}) unless stated. Sampling-error correlations between estimates of the "
         f"same month-year: 1-day Poisson bootstrap of each cell ({args.day_boot} replicates, seed {SEED}; its sd of b "
         f"is {sd_ratio:.2f} times params' se_iid), taken to be unchanged by the day-to-day autocorrelation. "
         "rho (zone mean) = mean of a zone's 10 pair correlations. inv_nu_k has sigma_yr below its one-month se, so its "
         "rows are mostly noise; 1/nu by maximum likelihood is left out (no year-to-year variation above noise at "
         "month level).", "",
         "**Shape of the year-to-year change.** t = d / sqrt(se^2 + sigma_yr^2), pooled over zones (pairs), months "
         "and years; Gaussian: excess kurtosis 0 and 1.24% of |t| > 2.5. 'True change': the excess kurtosis of t "
         "divided by mean(w^2), w = sigma_yr^2 / (sigma_yr^2 + se^2) the share of a row's variance that is true "
         "change (Gaussian sampling noise assumed). sigma_yr: rms over zones (median zone).", "",
         "| parameter | sigma_yr (median zone) | se (one month) | excess kurtosis of t | excess kurtosis of true change | "
         "fraction abs(t) > 2.5 | rows |", "|---|---|---|---|---|---|---|"]
    for p in ["b", "log_s", "rho", "inv_nu_k"]:
        L.append(f"| {NAMES[p]} | {v('sigma_yr', p):.3f} ({v('sigma_yr', p, col='raw'):.3f}) | "
                 f"{v('sigma_yr', p, col='se'):.3f} | {v('kurtosis_t', p):+.2f} ± {v('kurtosis_t', p, col='se'):.2f} | "
                 f"{v('kurtosis_true', p):+.2f} ± {v('kurtosis_true', p, col='se'):.2f} | "
                 f"{100 * v('tail', p):.2f}% ± {100 * v('tail', p, col='se'):.2f}% | {int(v('tail', p, col='n'))} |")
    L += ["", "**Correlation of a zone's annual-mean departure between years k apart** (55 pairs for rho). Raw: "
          "centred per zone, correlation per zone averaged over zones (noise included; the simulations include it too). "
          f"With {len(YEARS)} season-years the raw value is biased low "
          f"(centring alone gives about -1/{len(YEARS)}, more with persistence), so the table also gives the raw value expected "
          "from the same estimator on simulated data with the measured spreads, noise and between-zone correlation "
          f"(parametric bootstrap, {args.boot} replicates, seed {SEED + 2}): years independent; AR(1) with phi_hat; "
          "a random walk over the years. phi_hat: the AR(1) coefficient whose expected raw lag-1 value equals the "
          "observed one (the bias-corrected lag-1 correlation; implied lag 2 = phi_hat^2), in brackets the phi for "
          "raw -/+ se; 1.00 = at or beyond a random walk. se of raw: sd under the fitted AR(1).", "",
          "| parameter | k=1 raw ± se | k=1 if independent / random walk | k=2 raw ± se | k=2 if independent / fitted AR(1) / random walk | "
          "k=3 raw ± se | phi_hat [range] | between-zone corr of annual means |", "|---|---|---|---|---|---|---|---|"]
    for p in ["b", "b_no_MHKVL", "log_s", "rho", "rho_z", "inv_nu_k"]:
        L.append(f"| {NAMES.get(p, 'b without MHKVL')} | {v('lag', p, k=1):+.2f} ± {v('lag', p, k=1, col='se'):.2f} | "
                 f"{v('lag_indep', p, k=1):+.2f} / {v('lag_walk', p, k=1):+.2f} | "
                 f"{v('lag', p, k=2):+.2f} ± {v('lag', p, k=2, col='se'):.2f} | "
                 f"{v('lag_indep', p, k=2):+.2f} / {v('lag_fit', p, k=2):+.2f} / {v('lag_walk', p, k=2):+.2f} | "
                 f"{v('lag', p, k=3):+.2f} ± {v('lag', p, k=3, col='se'):.2f} | "
                 f"{v('ar1_phi', p, k=1):.2f} [{v('ar1_phi', p, k=1, col='lo'):.2f}, {v('ar1_phi', p, k=1, col='hi'):.2f}] | "
                 f"{v('annual_units', p):+.2f} |")
    L += ["", "**Between zones, same month-year**: mean over the 55 zone pairs of the correlation of the true "
          "departures, net of the correlated sampling errors; 'ignoring' leaves the sampling correlation in.", "",
          "| parameter | net ± se | ignoring sampling corr | mean sampling-error corr |", "|---|---|---|---|"]
    for p in ["b", "log_s", "inv_nu_k"]:
        L.append(f"| {NAMES[p]} | {v('zones', p):+.2f} ± {v('zones', p, col='se'):.2f} | {v('zones', p, col='raw'):+.2f} | "
                 f"{v('zones', p, col='sampling'):+.2f} |")
    L += ["", "**Between parameters, same zone-month-year**, mean over zones, net of the sampling-error correlation "
          "between the two estimates; annual means: correlation over years of the two annual-mean departures, "
          "centred per zone, mean over zones (noise mostly averaged out, not netted).", "",
          "| pair | net ± se | ignoring sampling corr | mean sampling-error corr | annual means ± se |",
          "|---|---|---|---|---|"]
    for p1, p2 in PAR_PAIRS:
        L.append(f"| {NAMES[p1]} – {NAMES[p2]} | {v('params', p1, p2):+.2f} ± {v('params', p1, p2, col='se'):.2f} | "
                 f"{v('params', p1, p2, col='raw'):+.2f} | {v('params', p1, p2, col='sampling'):+.2f} | "
                 f"{v('params_annual', p1, p2):+.2f} ± {v('params_annual', p1, p2, col='se'):.2f} |")
    L.append("")
    path = OUT / "summary.md"
    text = path.read_text()
    if HEADING in text:
        start = text.index(HEADING)
        nxt = text.find("\n## ", start + len(HEADING))
        rest = text[nxt:].lstrip("\n") if nxt >= 0 else ""
        text = text[:start] + "\n".join(L) + "\n" + ("\n" + rest if rest else "")
    else:
        text = text.rstrip("\n") + "\n\n" + "\n".join(L) + "\n"
    path.write_text(text)
    print("\n".join(L))


if __name__ == "__main__":
    main()
