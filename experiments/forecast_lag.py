"""How much do recent load-forecast errors predict the current hour's error, as a function of the age k of the latest usable error?

Causal standardized residual (Y-1 cell, as in forecast_holdout): for every hour t of season-year Y, zone z,
    r_t = (e_t - b sd0) / sd0,   sd0 = forecast_test.base_sd(F, b, log_s),   (b, log_s, 1/nu) of the (zone, season, 4-h block) cell of Y-1.
r lives on a continuous hourly grid per zone (season-years FIRST_TRAIN..LAST_Y are contiguous); missing hours (DST gaps, NaN rows)
stay NaN and are neither filled nor shifted.

1. lag correlation corr(r_t, r_{t-k}), k = 1..168, pooled over zones and test years FIRST..LAST_Y (finite pairs), per-year
   correlations and their se across years; partial correlation k = 1..48 by Durbin-Levinson from the pooled autocorrelations.
2. m_t(k, H) = EWMA of r over hours <= t-k, half-life H h (pandas ewm, adjust=True, ignore_na=False: missing hours carry no
   weight but time still passes). corr(r_t, m_t(k, H)); same for |r| vs EWMA of |r| (spread persistence).
3. Predictive t density (nu of the cell) with mean sd0 (b + beta m_t(k,H)) and sd = sd0 exp(gamma (A_t(k,H) - Abar)), A the
   EWMA of |r| ending t-k, clipped at its 99.9% quantile over the training rows (so exp(gamma (A - Abar)) cannot blow up),
   Abar = mean of the clipped A over training rows (m = 0, A = Abar where the EWMA is undefined). Each H has its own Abar.
   Age k is a constant (24, 36, 48 h) or, 'k25h', the day-ahead age k(h) = 25 + h for hour h (0..23) of day D, i.e. the
   newest error is D-2 23:00 (period.dayahead_lag), the same information as gas_both. k = 24 and 36 use errors of day D-1, which arrive after the
   forecast is issued: they are an oracle age, not available day-ahead; k = 48 and k25h are available.
   'beta': gamma = 0;  'beta_gamma': both. (beta, gamma) by ML on rows of years <= Y-1 (ML on r computed with their own
   Y'-1 cells), H chosen on the same rows by grid; test year Y scored with mean log density per zone-hour (per MW).
   beta = gamma = 0 is the default score exactly. Compared with default and gas_both (results/<dataset>_forecast_gas).
   diff = variant minus reference, paired by year, se = sd/sqrt(n years); years better = years with a higher score.
Time: errors.parquet 't' is naive local clock time (hour-beginning); the two DST-change days of each year are absent
entirely (all hours NaN), so lags are counted in clock hours on the naive grid and the gap stays NaN. Lags across a DST
day differ from elapsed time by 1 h only there; the 'D-2 23:00' cutoff rule (not NYISO's issue time) is itself a clock-time rule, so this is kept.
se in all tables = spread of the yearly values across years (sd/sqrt(n years)); the dataset's zones are highly cross-correlated, so
the pooled series is effectively one series and the se does not shrink with zones.
No randomness. OPF solves: 0.

Run:  OMP_NUM_THREADS=4 uv run python experiments/forecast_lag.py [--zones ZONES...] [--years 2023 2024 2025]
"""
import argparse

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from experiments.dataset import ZONES
from experiments.period import dayahead_lag
from experiments import forecast_test as ft
from lmpsens import scoring

OUT = ft.ROOT / f"{ft.NAME}_forecast_lag"
FIRST_TRAIN, FIRST, LAST_Y = ft.FIRST_TRAIN, ft.FIRST, ft.LAST_Y
HALF_LIVES = [3, 6, 12, 24, 48, 168, 720]
LAGS_CORR = [1, 6, 12, 24, 36, 48, 72]


def build_grid(wide, zones):
    """Dict of (T, Z) arrays on the continuous hourly grid from the first day of FIRST_TRAIN: x (error, MW), sd0, b, u, year; NaN where the hour is missing.
    Also 'index' (T,) times and 'r' = (x - b sd0)/sd0."""
    parts = []
    for y in range(FIRST_TRAIN, LAST_Y + 1):
        r = ft.target_rows(y)
        r = r[r.zone.isin(zones)]
        b, ls, u = ft.prediction_params(wide, {**ft.DEFAULT}, r, y)
        parts.append(pd.DataFrame(dict(t=r.t.to_numpy(), zone=r.zone.to_numpy(), x=r.error.to_numpy(),
                                       sd0=ft.base_sd(r.forecast, b, ls), b=b, u=u, year=float(y))))
    d = pd.concat(parts, ignore_index=True)
    idx = pd.date_range(d.t.min(), d.t.max(), freq="h")
    out = {"index": idx}
    for k in ["x", "sd0", "b", "u", "year"]:
        out[k] = d.pivot(index="t", columns="zone", values=k).reindex(index=idx, columns=zones).to_numpy()
    out["r"] = (out["x"] - out["b"] * out["sd0"]) / out["sd0"]
    return out


def lag_pairs(r, k):
    """Pairs (r_t, r_{t-k}) as two (T-k, Z) arrays (NaN kept)."""
    return r[k:], r[:-k]


def corr_by_year(a, b, year):
    """Pearson correlation of finite pairs of (a, b) (same shape), pooled and per season-year. Returns (pooled, dict year -> corr)."""
    ok = np.isfinite(a) & np.isfinite(b)

    def c(m):
        x, y = a[m], b[m]
        return np.corrcoef(x, y)[0, 1]
    return c(ok), {y: c(ok & (year == y)) for y in np.unique(year[np.isfinite(year)]) if y >= FIRST}


def season_lag_table(r, year, index, lags, hours=None, within=False):
    """Lag correlation corr(r_t, r_{t-k}) per meteorological season of the target hour t (winter Dec-Feb, spring Mar-May, summer Jun-Aug, autumn Sep-Nov),
    pooled over zones and test years, with the per-year values. r, year (T, Z) on the hourly grid `index` (T,); hours: local hours of day of t kept (None = all).
    within=False: r as is, so a season-year's level shift of r (the Y-1 parameters do not track it) is part of the correlation.
    within=True: r minus its mean over the (season-year, season, hour of day, zone) cell, and both r_t and r_{t-k} must lie in the same season of the
    same season-year, i.e. the correlation of two errors of one season whose parameters are fixed (as experiments.daylag_corr).
    Returns (table with columns season, hours, within, lag_h, corr, corr_year_mean, se_years, n_years, n_pairs; dict (season, hours, lag, within) -> {year: corr}).
    corr = pooled over years; corr_year_mean = mean of the per-year correlations; se_years = sd of those / sqrt(n years)."""
    from experiments.period import SEASONS, season_of
    sea = season_of(index)
    hr = np.ones(len(index), bool) if hours is None else np.isin(index.hour.to_numpy(), hours)
    label = "all" if hours is None else f"{min(hours)}-{max(hours)}"
    rr = r
    if within:
        keys = [pd.Series(year[:, 0]), pd.Series(sea), pd.Series(index.hour.to_numpy())]
        rr = r - pd.DataFrame(r).groupby(keys).transform("mean").to_numpy()
    rows, per_year = [], {}
    for sname in SEASONS:
        m = ((sea == sname) & hr)[:, None]
        for k in lags:
            a, b = lag_pairs(rr, k)
            ok = m[k:]
            if within:
                ok = ok & (sea[:-k] == sname)[:, None] & (year[k:] == year[:-k])
            a = np.where(ok, a, np.nan)   # the season and hour cell select the target t; r_{t-k} may lie in any season unless within
            pooled, per = corr_by_year(a, b, year[k:])
            v = np.array(list(per.values()))
            per_year[(sname, label, k, within)] = per
            rows.append((sname, label, within, k, pooled, v.mean(), v.std(ddof=1) / np.sqrt(len(v)), len(v), int((np.isfinite(a) & np.isfinite(b)).sum())))
    return pd.DataFrame(rows, columns=["season", "hours", "within", "lag_h", "corr", "corr_year_mean", "se_years", "n_years", "n_pairs"]), per_year


def paired_diff(per_a, per_b):
    """Mean and se (sd / sqrt(n years)) of the per-year differences per_a - per_b (dicts year -> corr), paired by year."""
    d = np.array([per_a[y] - per_b[y] for y in per_a if y in per_b])
    return d.mean(), d.std(ddof=1) / np.sqrt(len(d))


def pacf(rho):
    """Partial autocorrelations (K,) at lags 1..K from autocorrelations rho (K,) at lags 1..K, Durbin-Levinson."""
    K = len(rho)
    out = np.zeros(K)
    phi = np.zeros(K)
    for k in range(K):
        num = rho[k] - phi[:k] @ rho[:k][::-1]
        den = 1 - phi[:k] @ rho[:k]
        out[k] = num / den
        phi[:k] = phi[:k] - out[k] * phi[:k][::-1]
        phi[k] = out[k]
    return out


def ewma(v, half_life, k):
    """EWMA (T, Z) of v (T, Z, NaN allowed) over hours <= t-k at hour t; NaN until a finite value exists.
    k an int, or (T,) ints (age per hour t, e.g. 25 + hour of day). Weights 0.5^(age/H), missing hours get no weight
    (pandas ewm adjust=True, ignore_na=False)."""
    m = pd.DataFrame(v).ewm(halflife=half_life, adjust=True, ignore_na=False).mean().to_numpy()
    out = np.full_like(m, np.nan)
    idx = np.arange(len(m)) - k
    ok = idx >= 0
    out[ok] = m[idx[ok]]
    return out


def logscore(x, sd0, b, u, m, a, abar, beta, gamma):
    """Log density (n,) of the t(u) law with mean sd0 (b + beta m), sd sd0 exp(gamma (a - abar)); m, a (n,) finite."""
    return scoring.t_logpdf(x, sd0 * (b + beta * m), sd0 * np.exp(gamma * (a - abar)), u)


class Fast:
    """Mean log density of rows, with the t constant (scoring.t_unit_logconst) precomputed (rows (n,)); equals scoring.t_logpdf."""

    def __init__(self, x, sd0, b, u):
        self.x, self.sd0, self.b, self.g = x, sd0, b, u > 0
        nu = 1 / np.where(self.g, u, 0.25)
        self.nu2 = nu - 2
        self.k1 = (nu + 1) / 2
        self.c = np.where(self.g, scoring.t_unit_logconst(nu),
                          -0.5 * np.log(2 * np.pi))

    def ll(self, m, a, beta, gamma):
        sd = self.sd0 * np.exp(gamma * a)
        z2 = ((self.x - self.sd0 * (self.b + beta * m)) / sd) ** 2
        return self.c - np.where(self.g, self.k1 * np.log1p(z2 / self.nu2), 0.5 * z2) - np.log(sd)


def fit_params(f, m, a, use_gamma, x0):
    """ML (beta[, gamma]) maximizing the mean log density of the rows of Fast f; returns (params, mean ll)."""
    def nll(t):
        return -f.ll(m, a, t[0], t[1] if use_gamma else 0.0).mean()
    res = minimize(nll, x0, method="L-BFGS-B", bounds=[(-2, 2)] * len(x0))
    return res.x, -res.fun


def features(g, k):
    """For each half-life H: flattened-ready (m, a) arrays (T, Z) with NaN -> 0 (m) and abar-centred a (NaN -> 0 after centring) built later."""
    return {H: (ewma(g["r"], H, k), ewma(np.abs(g["r"]), H, k)) for H in HALF_LIVES}


def run_year(g, feats, Y, use_gamma):
    """Select H on rows of years <= Y-1, fit (beta, gamma), score year Y. Returns (best H, params, test logscore, default logscore, n)."""
    ok = np.isfinite(g["x"])
    tr, te = ok & (g["year"] <= Y - 1), ok & (g["year"] == Y)
    ftr = Fast(*(g[k][tr] for k in ("x", "sd0", "b", "u")))
    fte = Fast(*(g[k][te] for k in ("x", "sd0", "b", "u")))
    best = None
    for H, (m, a) in feats.items():
        mm = np.nan_to_num(m[tr])
        cap = np.nanquantile(a[tr], 0.999)
        abar = np.minimum(a[tr], cap)[np.isfinite(a[tr])].mean()
        aa = np.where(np.isfinite(a[tr]), np.minimum(a[tr], cap) - abar, 0.0)
        p, s = fit_params(ftr, mm, aa, use_gamma, np.zeros(2 if use_gamma else 1))
        if best is None or s > best[0]:
            best = (s, H, p, cap, abar)
    _, H, p, cap, abar = best
    m, a = feats[H]
    mm = np.nan_to_num(m[te])
    aa = np.where(np.isfinite(a[te]), np.minimum(a[te], cap) - abar, 0.0)
    z = np.zeros_like(mm)
    return H, p, fte.ll(mm, aa, p[0], p[1] if use_gamma else 0.0).mean(), fte.ll(z, z, 0.0, 0.0).mean(), int(te.sum())


def summarise(a, ref):
    """Table over variants of paired differences to column `ref` of the (years, variants) frame a."""
    d = a.sub(a[ref], axis=0)
    return pd.DataFrame({"diff": d.mean(), "se": d.std(ddof=1) / np.sqrt(d.count()), "years_better": (d > 0).sum(), "n_years": d.count()})


def main(zones, years, gas_path):
    OUT.mkdir(parents=True, exist_ok=True)
    g = build_grid(ft.load_params(), zones)
    test = (g["year"] >= FIRST)
    r = np.where(test, g["r"], np.nan)
    md = [f"# Lag structure of {ft.REGION} load-forecast errors (standardized residual r)\n",
          f"Zones {zones}; test years {years}; r = (e - b sd0)/sd0 with the Y-1 cell, units of the cell sd. Statistics pool the "
          f"season-years {FIRST}..{LAST_Y} where the lagged value is finite; per-year se = sd over years / sqrt(n years). OPF solves: 0.\n"]
    # 1. lag correlation and PACF
    rows, rho = [], []
    for k in range(1, 169):
        a, b = lag_pairs(r, k)
        pooled, per = corr_by_year(a, b, g["year"][k:])
        v = np.array(list(per.values()))
        rho.append(pooled)
        rows.append((k, pooled, v.std(ddof=1) / np.sqrt(len(v)), np.nanmin(v), np.nanmax(v)))
    lc = pd.DataFrame(rows, columns=["lag_h", "corr", "se_years", "min_year", "max_year"])
    lc["pacf"] = np.r_[pacf(np.array(rho[:48])), np.full(120, np.nan)]
    lc.to_parquet(OUT / "lag_corr.parquet")
    pick = lc[lc.lag_h.isin([1, 2, 3, 6, 12, 18, 24, 36, 48, 72, 96, 120, 144, 168])]
    md.append("## 1. Lag correlation corr(r_t, r_(t-k)); pacf from Durbin-Levinson on the pooled acf, k <= 48\n\n" + pick.round(3).to_markdown(index=False) + "\n")
    # 1b. by season (pooled rows above unchanged); hours 16-19 = the battery runs' hour cell
    parts, py = [], {}
    for w in (False, True):
        for h, lags in ((None, [1, 24, 48, 168]), ([16, 17, 18, 19], [24, 48])):
            t_, p_ = season_lag_table(r, g["year"], g["index"], lags, hours=h, within=w)
            parts.append(t_)
            py.update(p_)
    st = pd.concat(parts, ignore_index=True)
    st.to_parquet(OUT / "lag_corr_season.parquet")
    dl = []
    for w in (False, True):
        for h in ("all", "16-19"):
            for k in (24, 48):
                dd, se = paired_diff(py[("summer", h, k, w)], py[("winter", h, k, w)])
                dl.append((w, h, k, dd, se, dd / se))
    dl = pd.DataFrame(dl, columns=["within", "hours", "lag_h", "summer_minus_winter_yearmean", "se_paired_years", "diff_in_se"])
    md.append("## 1b. Lag correlation by season of the target hour t (winter Dec-Feb, spring Mar-May, summer Jun-Aug, autumn Sep-Nov), pooled over test years "
              "and zones; corr = pooled pairs, corr_year_mean = mean of the per-year correlations, se = sd of those over season-years / sqrt(n years); hours = local hour of day of t "
              "('all' or 16-19, the battery runs' cell). within = False: r as in section 1 (a season-year's level shift of r counts as correlation); within = True: r minus its "
              "(season-year, season, hour, zone) mean and both errors in the same season of the same season-year, the day-to-day correlation for fixed season parameters\n\n"
              + st.round(3).to_markdown(index=False) + "\n\nSummer minus winter, mean over years of the per-year differences (paired by year, so it is the difference of the corr_year_mean values, not of corr)\n\n" + dl.round(3).to_markdown(index=False) + "\n")
    print(st[(st.lag_h == 24) & st.season.isin(['summer', 'winter'])].round(3).to_string()); print(dl.round(3).to_string())
    # 2. EWMA correlations
    rec = []
    for k in LAGS_CORR:
        for H, (m, a) in features({**g, "r": r}, k).items():
            for what, x, y in (("r", r, m), ("|r|", np.abs(r), a)):
                pooled, per = corr_by_year(x, y, g["year"])
                v = np.array(list(per.values()))
                rec.append((what, k, H, pooled, v.std(ddof=1) / np.sqrt(len(v))))
    ec = pd.DataFrame(rec, columns=["target", "k", "H", "corr", "se_years"])
    ec.to_parquet(OUT / "ewma_corr.parquet")
    for what in ("r", "|r|"):
        t = ec[ec.target == what].pivot(index="k", columns="H", values="corr")
        md.append(f"## 2. corr({what}_t, EWMA of {what} ending k h back), rows k, columns half-life H (h)\n\n" + t.round(3).to_markdown() + "\n")
    # 3. combined forecast
    recs = []
    ages = {"k25h (day-ahead, age 25+h)": dayahead_lag(g["index"].hour.to_numpy()),
            "k=48 (day-ahead)": 48, "k=24 oracle age (not available day-ahead)": 24, "k=36 oracle age (not available day-ahead)": 36}
    for k, kv in ages.items():
        feats = features(g, kv)
        for name, ug in (("beta", False), ("beta_gamma", True)):
            for Y in years:
                H, p, s, s0, n = run_year(g, feats, Y, ug)
                recs.append((Y, k, name, H, p[0], p[1] if ug else np.nan, s, s0, n))
                print(recs[-1], flush=True)
    sc = pd.DataFrame(recs, columns=["year", "k", "variant", "H", "beta", "gamma", "logscore", "default_logscore", "n_hours"])
    sc.to_parquet(OUT / "scores.parquet")
    gas = pd.read_parquet(gas_path)
    gb = gas[gas.variant == "gas_both"].set_index("year").logscore
    gd = gas[gas.variant == "default"].set_index("year").logscore
    tabs = []
    for (k, name), s in sc.groupby(["k", "variant"]):
        s = s.set_index("year")
        a = pd.DataFrame({"var": s.logscore, "default": s.default_logscore, "gas_both": gb.reindex(s.index)})
        t1, t2 = summarise(a, "default").loc["var"], summarise(a, "gas_both").loc["var"]
        tabs.append((k, name, s.logscore.mean(), t1["diff"], t1.se, int(t1.years_better), t2["diff"], t2.se, int(t2.years_better),
                     s.H.mode().iloc[0], s.beta.mean(), s.gamma.mean(), (s.default_logscore - gd.reindex(s.index)).abs().max()))
    tt = pd.DataFrame(tabs, columns=["k", "variant", "mean_logscore", "diff_vs_default", "se_default", "years_better_default",
                                     "diff_vs_gas_both", "se_gas", "years_better_gas", "H_mode", "beta_mean", "gamma_mean", "check_default_vs_gas_file"])
    md.append("## 3. Combined forecast, headline = k25h (the day-ahead age, same information as gas_both; rows k=24, 36 are an oracle "
              "age, not available day-ahead). Mean log density per zone-hour; diff = variant minus reference; se = spread across years\n\n" + tt.round(4).to_markdown(index=False) + "\n")
    md.insert(1, ft.fallback_line() + "\n")
    (OUT / "summary.md").write_text("\n".join(md))
    print(tt.round(4).to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--zones", nargs="+", default=ZONES)
    ap.add_argument("--years", type=int, nargs="+", default=list(range(FIRST, LAST_Y + 1)))
    ap.add_argument("--gas", default=str(ft.ROOT / f"{ft.NAME}_forecast_gas" / "scores.parquet"), help="scores.parquet of forecast_gas.py (all test years)")
    a = ap.parse_args()
    main(a.zones, a.years, a.gas)
