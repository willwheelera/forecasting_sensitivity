"""Hour-to-hour autocorrelation of NYISO day-ahead forecast errors, with homogeneity tests and the pooling rule.

Deviation d = error minus the mean of its (zone, season, 4-h block, season-year) cell, the block taken at the
deviation's own hour, so the correlation is not the cell bias. Two correlations, each per (zone, season, block of t,
season-year), over the season-years in the data up to last_year and last_year alone (nothing from the target season-year
enters):
  lag1  r1   = corr(d_t, d_(t-1))
  da    r_DA = corr(d at hour h of day D, d at hour 23 of day D-2)
Information rule (period.dayahead_lag): the forecast for D uses errors through the end of D-2 only, so the lead of hour h is
25 + h hours (NYISO issues at ~07:30 on D-1; the full-day D-2 rule is conservative and shared with forecast_gas/forecast_lag).
Correlation of a set of pairs = sum(d d') / sqrt(sum d^2 sum d'^2) (means are already removed within cells).
Homogeneity, as in step_by_period.py: for each factor (year, zone, season, block) r per level (pooled over the other
factors), chi2 = sum_k (r_k - r_pooled)^2 / se_k^2 on K - 1 df; se from a circular block bootstrap of consecutive days,
stratified by (season, season-year), blocks of BLOCK_DAYS days, B resamples, seed SEED + kind index (0 lag1, 1 da).
BLOCK_DAYS = 4 from the autocorrelation of d at day lags 1, 2, 3, 4 (all zones and years pooled, season-years through
2025): NYISO 0.37, 0.12, 0.03, 0.00; ERCOT 0.26, 0.06, 0.02, 0.03. Dependence is gone by 3 days, so 4-day blocks keep it
within blocks. Pool a factor if p >= P_POOL; if years are not homogeneous use the last year's value.
"""
import numpy as np
import pandas as pd
import scipy.stats

from experiments.dataset import NAME, PARAMS_DIR, TOTAL, ZONES, load_errors
from experiments.period import BLOCKS, SEASONS, dayahead_lag, season_of, season_year

P_POOL = 0.01
SEED = 20261118
BLOCK_DAYS = 4
FACTORS = ["year", "zone", "season", "block"]       # axes 3, 0, 1, 2 of the (Z, S, K, Y) arrays: see AXIS
AXIS = {"zone": 0, "season": 1, "block": 2, "year": 3}


def deviations(errors, last_year):
    """Hourly grid d (Z, T) of deviations (NaN where the hour is absent, e.g. DST days), the grid times (T,) and the
    season-year of each time. errors: DataFrame t, zone, error with season-years <= last_year only."""
    e = errors[errors.zone.isin(ZONES)]
    e = e[season_year(e.t) <= last_year].copy()
    e["sy"], e["season"], e["blk"] = season_year(e.t), season_of(e.t), e.t.dt.hour // 4
    e["d"] = e.error - e.groupby(["zone", "sy", "season", "blk"]).error.transform("mean")
    grid = pd.date_range(e.t.min(), e.t.max(), freq="h")
    d = e.pivot(index="zone", columns="t", values="d").reindex(index=ZONES, columns=grid).to_numpy()
    return d, grid


def pair_stats(d, grid, kind):
    """Cross-product sums per (zone, hour): xy = d_t d_ref, xx = d_t^2, yy = d_ref^2, all (Z, T) with 0 where either is
    missing; ref is t - 1 h (kind 'lag1'), k hours (kind = int k) or hour 23 of day D-2 (kind 'da', lag 25 + h)."""
    lag = {"lag1": np.ones(len(grid), int), "da": dayahead_lag(grid.hour.to_numpy())}.get(kind, np.full(len(grid), kind))
    ref = np.arange(len(grid)) - lag
    ok = ref >= 0
    y = np.where(ok, d[:, np.clip(ref, 0, None)], np.nan)
    good = np.isfinite(d) & np.isfinite(y)
    x, y = np.where(good, d, 0), np.where(good, y, 0)
    return np.stack([x * y, x * x, y * y])                                   # (3, Z, T)


def cell_days(d, grid, kind):
    """Daily sums per stratum: dict (season, season-year) -> array (n_days, Z, K, 3) of [xy, xx, yy] summed over the
    hours of each 4-h block of t."""
    s = pair_stats(d, grid, kind)
    day = grid.normalize()
    sea, sy, blk = season_of(grid), season_year(grid), grid.hour.to_numpy() // 4
    out = {}
    for si, season in enumerate(SEASONS):
        for y in np.unique(sy):
            m = (sea == season) & (sy == y)
            dates, di = np.unique(day[m], return_inverse=True)
            a = np.zeros((len(dates), len(ZONES), len(BLOCKS), 3))
            for k in range(len(BLOCKS)):
                mk = blk[m] == k
                np.add.at(a[:, :, k, :], di[mk], np.moveaxis(s[:, :, m][:, :, mk], 0, -1).transpose(1, 0, 2))
            out[(si, int(y))] = a
    return out


def block_weights(rng, n, n_boot, block=BLOCK_DAYS):
    """Circular block bootstrap counts (B, n): each resample joins ceil(n / L) blocks of L = min(block, n) consecutive
    days (indices mod n) with uniform starts, truncated to n days; entry [b, i] = times day i is drawn (all zero if n = 0)."""
    if n == 0:
        return np.zeros((n_boot, 0))
    L = min(block, n)
    nb = -(-n // L)
    idx = ((rng.integers(0, n, size=(n_boot, nb))[:, :, None] + np.arange(L)) % n).reshape(n_boot, -1)[:, :n]
    flat = (np.arange(n_boot)[:, None] * n + idx).ravel()
    return np.bincount(flat, minlength=n_boot * n).reshape(n_boot, n).astype(float)


def to_cells(strata, years, rng=None, n_boot=0):
    """Sufficient-stat array (3, Z, S, K, Y), or (B, 3, Z, S, K, Y) with a block bootstrap of consecutive days
    (block_weights) stratified by (season, year)."""
    shape = (3, len(ZONES), len(SEASONS), len(BLOCKS), len(years))
    out = np.zeros((n_boot,) + shape) if n_boot else np.zeros(shape)
    for (si, y), a in strata.items():
        yi = years.index(y)
        if n_boot:
            w = block_weights(rng, len(a), n_boot)                                                   # (B, n)
            out[:, :, :, si, :, yi] = np.einsum("bn,nzkc->bczk", w, a)
        else:
            out[:, :, si, :, yi] = np.einsum("nzkc->czk", a)
    return out


def corr(c):
    """r = xy / sqrt(xx yy) from sufficient stats c (3, ...) = [sum d d', sum d^2, sum d'^2]."""
    return c[0] / np.sqrt(c[1] * c[2])


def homogeneity(point, boot):
    """Per factor: levels' r (pooled over the other factors), their bootstrap se, the pooled r, chi2, df, p.
    point (3, Z, S, K, Y), boot (B, 3, Z, S, K, Y). Returns (rows for the level table, rows for the test table)."""
    lv, tests = [], []
    pooled_r = corr(point.sum((1, 2, 3, 4)))     # (3,) -> scalar
    for f in FACTORS:
        ax = AXIS[f]
        other = tuple(a + 1 for a in range(4) if a != ax)
        r = corr(point.sum(other))                                              # (K_f,)
        bb = boot.sum(tuple(a + 1 for a in other))                              # (B, 3, K_f)
        rb = bb[:, 0] / np.sqrt(bb[:, 1] * bb[:, 2])                            # (B, K_f)
        se = rb.std(0, ddof=1)
        chi = np.sum(((r - pooled_r) / se) ** 2)
        df = len(r) - 1
        tests.append(dict(factor=f, chi2=chi, df=df, p=scipy.stats.chi2.sf(chi, df), r_pooled=pooled_r,
                          r_min=r.min(), r_max=r.max()))
        lv += [dict(factor=f, level=i, r=r[i], se=se[i]) for i in range(len(r))]
    return pd.DataFrame(lv), pd.DataFrame(tests)


def final_r(point, years, tests):
    """r per retained cell after the pooling rule: sum the sufficient stats over every factor with p >= P_POOL; if year is
    not pooled keep only the last year. Returns an array (Z, S, K, 1) broadcastable over (Z, S, K, Y_last), the
    list of pooled factors, and the cell array's year axis reduced."""
    pooled = [f for f in FACTORS if tests.set_index("factor").p[f] >= P_POOL]
    c = point.copy()
    if "year" not in pooled:
        c = c[..., -1:]                              # last year (years sorted)
    axes = tuple(AXIS[f] + 1 for f in pooled)
    c = c.sum(axes, keepdims=True) if axes else c
    return c[0] / np.sqrt(c[1] * c[2]), pooled


def estimate_kind(d, grid, last_year, kind, seed, n_boot):
    """dict(levels, tests, r, pooled, r_year (Z,), r_all (Z,)) for one lag kind: r_year / r_all per zone from the
    last year alone / all years, pooled over season and block."""
    strata = cell_days(d, grid, kind)
    years = sorted({y for _, y in strata})          # season-years present in d (all <= last_year by deviations())
    point = to_cells(strata, years)
    boot = to_cells(strata, years, np.random.default_rng(seed), n_boot)
    lv, tests = homogeneity(point, boot)
    r, pooled = final_r(point, years, tests)
    return dict(levels=lv, tests=tests, r=r, pooled=pooled, r_year=corr(point[..., -1].sum((2, 3))),
                r_all=corr(point.sum((2, 3, 4))), r_zones_year=corr(point[..., -1].sum((1, 2, 3))),
                r_zones_all=corr(point.sum((1, 2, 3, 4))))


def estimate(errors, last_year, n_boot):
    """Everything for both kinds. Returns {kind: dict(levels, tests, r (Z,S,K,1 or broadcastable), pooled)} ."""
    d, grid = deviations(errors, last_year)
    return {kind: estimate_kind(d, grid, last_year, kind, SEED + ki, n_boot) for ki, kind in enumerate(("lag1", "da"))}
