"""Daily-cycle (Fourier) forecasts of the raw ISO day-ahead load-forecast error distribution, compared with the hour-block
forecasts (selected dataset, DATASET env var; experiments.dataset).

Predictive law of each zone-hour = Student-t with mean mu and sd sigma (MW); the tail 1/nu is the default cell's
(zone, season, 4-h block, season-year Y-1; forecast_test.prediction_params) in EVERY variant, so the variants differ only
in mean and sd (the same convention as forecast_gas / forecast_lag, which keep nu at the cell value).
  block     the default of forecast_test (baseline): mu = b sd0, sd0 = base_sd(F, b, log_s), (b, log_s) per 4-h block.
  harmonic  relative error y = e / F (F = the hour's own day-ahead forecast load, known at issue), profiles of hour h
            mu = F m(h), sigma = F exp(ls(h)), m with Km and ls with Ks daily harmonics (lmpsens.harmonic.fit_profile:
            WLS of the hour means and of 0.5 log mean squared deviation from m, weights = hour counts). The data feeding
            the coefficients:
    harm_season  the same cell as block (zone, season, season-year Y-1), all hours of a day pooled into one fit;
    harm_window  for day D the last W days with index <= D-2 (W days ending D-2), refitted daily;
    harm_ewma    days <= D-2 weighted 0.5^(age / H), age in days counted from D-2, refitted daily;
    harm_blend   m = w m_season + (1-w) m_recent, ls likewise (m_recent = harm_window or harm_ewma, whichever won the
                 selection), w in BLEND_W.
    block_recent  recency without cycle shape: 4-h hour-block mean and log-sd (lmpsens.harmonic.block_profile) from the
                 same recent weights (window W or EWMA half-life H, whichever scores best on prior years; same lag rule,
                 same tail u). harm_ewma and harm_window minus block_recent isolate the Fourier cycle shape from recency (same weights, same lag,
                 same tail, same selection). harm_blend minus block_recent does not: it also adds the season profile and the tuned w.
  A day whose window holds no data takes the block prediction (counted in the summary).
Information rule (period.dayahead_lag, user decision 2026-11-24): the forecast for day D uses errors through the end
of D-2 only. harm_season / block use season-year Y-1 only.
Log-sd bias: 0.5 log of a fitted mean square runs low (Jensen, E log v ~ log s^2 - 1/n_eff) and the mean fit absorbs
2Km+1 dof; weighted (EWMA) statistics carry no n_eff, so instead of an analytic correction a single scale factor c in
C_GRID multiplies every fitted sd (not the block fallback). (config, c) are selected jointly for every variant on the
same prior years by the pooled mean log density; the blend then picks (w, c) jointly given the season and recent configs,
which were chosen for their own standalone scores (so the blend is not tuned over its components' configs). cover90 at the
selected config with c = 1 is reported next to the final one. Hyperparameters (Km, Ks, W, H, w, c) are chosen per test season-year Y by the pooled mean log density over all zone-hours
of season-years FIRST_TRAIN..Y-1 (rolling origin, as forecast_lag chooses its half-life; no test-year data enters).
Km, Ks grids 0..12 for every harmonic variant; K = 12 = 24/2 is saturated (only the Nyquist cos(pi h) is added, 24
columns = a free value per hour), so a selection at 12 is a natural end of the grid, not a truncation.
Baseline series for forecast_gas (baseline_pred.parquet, BASELINE_VARS): per-row (mu, sd, u) over every season-year
y = FIRST_TRAIN..LAST_Y, year y predicted with the (config, c[, w]) selected for y on season-years FIRST_TRAIN..y-1 (the
same rolling-origin rule as test years, so the years forecast_gas trains (phi, alpha) on are out of sample too). FIRST_TRAIN
has no prior years: it takes FIRST_TRAIN+1's selection (made on FIRST_TRAIN itself, so in sample) and is BURN-IN only;
forecast_gas runs its filter through it but leaves its log density out of the fit objective. Selection therefore runs for
every year FIRST_TRAIN+1..LAST_Y even when --years is narrower (scores and tables still cover --years only). With 4
pre-test years (FIRST = FIRST_TRAIN + 4, both datasets; ERCOT FIRST_TRAIN = 2018) the earliest selections rest on 1-3
years, e.g. ERCOT 2019 is chosen on 2018 alone.
Score: mean log predictive density per zone-hour (per MW), zones pooled, per test year Y = FIRST..LAST_Y (forecast_test);
diff = variant minus reference, paired by year, se = sd over years / sqrt(n years) (headline, as in forecast_gas and
forecast_lag: within a year days are strongly autocorrelated, GAS phi_m ~ 0.99 per day, and zones move together, so the
year is the nearly independent unit). Check se: batch means of the pooled daily differences over BATCH_DAYS-day blocks
of the test days. Also rmse (MW) and 90% coverage.
No randomness (deterministic fits). OPF solves: 0.

Run order: this script first (writes baseline_pred.parquet), then experiments/forecast_gas.py (reads it).
Run:  OMP_NUM_THREADS=4 uv run python experiments/forecast_harmonic.py [--zones Z ...] [--years 2024 2025]
"""
import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats

from experiments import forecast_test as ft
from experiments.dataset import ZONES, load_errors
from experiments.period import SEASONS, YEARS, calendar, season_of, season_year
from lmpsens import harmonic, scoring

OUT = ft.ROOT / f"{ft.NAME}_forecast_harmonic"
FIRST_TRAIN, FIRST, LAST_Y = ft.FIRST_TRAIN, ft.FIRST, ft.LAST_Y
K_SEASON = range(0, harmonic.HOURS // 2 + 1)   # 0..12; K = 12 is saturated (a free value per hour)
K_RECENT = range(0, harmonic.HOURS // 2 + 1)
WINDOWS = [14, 28, 56, 112]
HALF_LIVES = [7, 14, 28, 56]
BLEND_W = [0.0, 0.25, 0.5, 0.75, 1.0]
C_GRID = [1.0, 1.05, 1.10, 1.15, 1.20, 1.25, 1.30, 1.35, 1.40]   # sd scale factor, selected on prior years (see docstring)
LAG_DAYS = 2
BATCH_DAYS = 28
BASELINE_VARS = ["harm_blend", "harm_ewma"]   # written to baseline_pred.parquet for forecast_gas
STATUS = None


def status(msg):
    """Print and append a status line (to --status file if given)."""
    print(msg, flush=True)
    if STATUS:
        with open(STATUS, "a") as f:
            f.write(f"{time.strftime('%H:%M:%S')} {ft.NAME} {msg}\n")


def load(zones):
    """Grid y (D, Z, 24) of relative errors e / F over season-years YEARS[0]..LAST_Y (NaN where missing), the day calendar,
    and scored rows of FIRST_TRAIN..LAST_Y (DataFrame: di, zi, h, year, season, x, F, block mu0, sd0, u) with the default
    (block) prediction from forecast_test."""
    days = calendar(range(YEARS[0], LAST_Y + 1))
    e = load_errors()
    e = e[e.zone.isin(zones) & (season_year(e.t) <= LAST_Y)].dropna(subset=["error", "forecast"]).reset_index(drop=True)
    e = e[e.t >= days[0]].reset_index(drop=True)
    di = ((e.t.dt.normalize() - days[0]).dt.days).to_numpy()
    zi = e.zone.map({z: i for i, z in enumerate(zones)}).to_numpy()
    h = e.t.dt.hour.to_numpy()
    y = np.full((len(days), len(zones), 24), np.nan)
    y[di, zi, h] = (e.error / e.forecast).to_numpy()
    e = e.assign(di=di, zi=zi, h=h, year=season_year(e.t), season=season_of(e.t), period_season=season_of(e.t),
                 period_month=e.t.dt.month.astype(str),
                 block4=pd.Categorical.from_codes(h // 4, ft.BLOCKS).astype(str))
    e = e[e.year >= FIRST_TRAIN].reset_index(drop=True)
    wide = ft.load_params()
    b, ls, u = np.empty(len(e)), np.empty(len(e)), np.empty(len(e))
    for Y in range(FIRST_TRAIN, LAST_Y + 1):
        s = (e.year == Y).to_numpy()
        b[s], ls[s], u[s] = ft.prediction_params(wide, {**ft.DEFAULT}, e[s], Y)
    sd0 = ft.base_sd(e.forecast.to_numpy(), b, ls)
    rows = pd.DataFrame(dict(di=e.di, zi=e.zi, h=e.h, year=e.year, season=e.season, date=e.t.dt.normalize(), t=e.t,
                             x=e.error.to_numpy(), F=e.forecast.to_numpy(), mu0=b * sd0, sd0=sd0, u=u))
    return y, days, rows


class Scorer:
    """Per-row log density of profile predictions with block fallback; yearly sums over the scored rows."""

    def __init__(self, rows):
        self.r = {k: rows[k].to_numpy() for k in rows.columns if k not in ("season", "date", "t")}
        self.yi = self.r["year"] - FIRST_TRAIN
        self.ny = LAST_Y - FIRST_TRAIN + 1
        self.n = np.bincount(self.yi, minlength=self.ny)
        u = self.r["u"]
        self.nu = 1 / np.where(u > 0, u, 0.25)
        self.kt = scoring.t_unit_logconst(self.nu)

    def predict(self, m, ls, cell=None):
        """(mu, sd, n_fallback) of each row from profiles m, ls (C, Z, 24) indexed by cell (n,) (default: day index)."""
        r = self.r
        c = r["di"] if cell is None else cell
        return self.predict_rows(m[c, r["zi"], r["h"]], ls[c, r["zi"], r["h"]])

    def predict_rows(self, mm, ll):
        """(mu, sd, bad) of each row from per-row profile values mm, ll (n,); non-finite rows take the block prediction."""
        r = self.r
        bad = ~(np.isfinite(mm) & np.isfinite(ll))
        mu = np.where(bad, r["mu0"], r["F"] * np.nan_to_num(mm))
        sd = np.where(bad, r["sd0"], r["F"] * np.exp(np.nan_to_num(ll)))
        return mu, sd, bad

    def ll(self, mu, sd):
        return scoring.t_logpdf(self.r["x"], mu, sd, self.r["u"])

    def _terms(self, mu, sd):
        """Pieces of the log density that do not depend on the scale factor: (x - mu)^2 / sd^2, log sd."""
        return ((self.r["x"] - mu) / sd) ** 2, np.log(sd)

    def _ll_scaled(self, z2, lsd, bad, c):
        """Log density (n,) of the same predictions with sd multiplied by c on non-fallback rows (same as ll, with the
        gamma-function constant cached)."""
        cc = np.where(bad, 1.0, c)
        z2 = z2 / cc ** 2
        lt = self.kt - (self.nu + 1) / 2 * np.log1p(z2 / (self.nu - 2))
        return np.where(self.r["u"] > 0, lt, -0.5 * np.log(2 * np.pi) - 0.5 * z2) - lsd - np.log(cc)

    def ll_c(self, mu, sd, bad, c):
        """Log density (n,) with sd scaled by c where ~bad."""
        return self._ll_scaled(*self._terms(mu, sd), bad, c)

    def yearly_by_c(self, mu, sd, bad):
        """Summed log density (len(C_GRID), n_years) for each scale factor in C_GRID."""
        z2, lsd = self._terms(mu, sd)
        return np.array([self.yearly(self._ll_scaled(z2, lsd, bad, c)) for c in C_GRID])

    def yearly(self, ll):
        """Summed log density (n_years,) per season-year FIRST_TRAIN..LAST_Y."""
        return np.bincount(self.yi, ll, minlength=self.ny)


def season_cells(days):
    """Cell index (D,) of each day = (season-year, season) code, and the code of the cell one season-year earlier."""
    sy, si = season_year(days), pd.Series(season_of(days)).map({s: i for i, s in enumerate(SEASONS)}).to_numpy()
    code = (sy - YEARS[0]) * 4 + si
    return code, code - 4


def season_stats(y, days):
    """Statistics (C, Z, 24, 3) summed over the days of each (season-year, season) cell; C = 4 * n season-years."""
    code, _ = season_cells(days)
    s = harmonic.day_stats(y)
    out = np.zeros((4 * (LAST_Y - YEARS[0] + 1),) + s.shape[1:])
    np.add.at(out, code, s)
    return out


def select(table, Y):
    """Config key with the highest pooled mean log density over season-years FIRST_TRAIN..Y-1. table: {key: (sum (ny,), n (ny,))}."""
    k = Y - FIRST_TRAIN
    return max(table, key=lambda c: table[c][0][:k].sum() / table[c][1][:k].sum())


def blend(a, b, w):
    """w a + (1-w) b where both are finite, else whichever is finite (NaN only if both are NaN); a, b same shape."""
    both = w * a + (1 - w) * b
    return np.where(np.isfinite(a) & np.isfinite(b), both, np.where(np.isfinite(a), a, b))


def main(zones, years):
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    y, days, rows = load(zones)
    sc = Scorer(rows)
    status(f"loaded {len(rows)} zone-hours, {len(zones)} zones, grid {y.shape}, {time.time() - t0:.0f} s")
    ll0 = sc.ll(rows.mu0.to_numpy(), rows.sd0.to_numpy())
    fam = {"harm_season": {}, "harm_window": {}, "harm_ewma": {}, "block_recent": {}}
    # (i) season cells of Y-1
    st_c = season_stats(y, days)
    _, prev = season_cells(days)
    cell_rows = prev[sc.r["di"]]
    def add(name, cfg, mu, sd, bad):
        """Store yearly log-density sums for every scale factor in C_GRID under key (cfg, c)."""
        ys = sc.yearly_by_c(mu, sd, bad)
        for c, y_ in zip(C_GRID, ys):
            fam[name][(cfg, c)] = (y_, sc.n, int(bad.sum()))

    ms = np.stack([harmonic.fit_mean(st_c, Km) for Km in K_SEASON])
    for Ks in K_SEASON:
        lss = harmonic.fit_logsd(st_c, ms, Ks)             # all Km at once (one factorisation per Ks)
        for Km, m, ls in zip(K_SEASON, ms, lss):
            mu, sd, bad = sc.predict(m, ls, cell_rows)
            add("harm_season", (Km, Ks), mu, sd, bad)
    status(f"harm_season grid done, {time.time() - t0:.0f} s")
    # (ii) recent windows
    s_day = harmonic.day_stats(y)
    for name, pars, f in (("harm_window", WINDOWS, harmonic.lagged_window), ("harm_ewma", HALF_LIVES, harmonic.lagged_ewma)):
        for p in pars:
            st = f(s_day, p, LAG_DAYS)
            ms = np.stack([harmonic.fit_mean(st, Km) for Km in K_RECENT])
            for Ks in K_RECENT:
                lss = harmonic.fit_logsd(st, ms, Ks)
                for Km, m, ls in zip(K_RECENT, ms, lss):
                    mu, sd, bad = sc.predict(m, ls)
                    add(name, (p, Km, Ks), mu, sd, bad)
            del ms, lss
            status(f"{name} {p} done, {time.time() - t0:.0f} s")
            mu, sd, bad = sc.predict(*harmonic.block_profile(st))
            add("block_recent", (name[5:], p), mu, sd, bad)

    def profiles(name, key):
        if name == "harm_season":
            m, ls = harmonic.fit_profile(st_c, *key)
            return m[cell_rows, sc.r["zi"], sc.r["h"]], ls[cell_rows, sc.r["zi"], sc.r["h"]]
        if name == "block_recent":
            f = harmonic.lagged_window if key[0] == "window" else harmonic.lagged_ewma
            m, ls = harmonic.block_profile(f(s_day, key[1], LAG_DAYS))
        else:
            f = harmonic.lagged_window if name == "harm_window" else harmonic.lagged_ewma
            m, ls = harmonic.fit_profile(f(s_day, key[0], LAG_DAYS), *key[1:])
        return m[sc.r["di"], sc.r["zi"], sc.r["h"]], ls[sc.r["di"], sc.r["zi"], sc.r["h"]]

    def cover(mu, sd, te):
        u, x = sc.r["u"][te], sc.r["x"][te]
        return float(np.mean((x >= scoring.t_ppf(0.05, mu[te], sd[te], u)) & (x <= scoring.t_ppf(0.95, mu[te], sd[te], u))))

    dims = {"harm_season": [("Km", K_SEASON), ("Ks", K_SEASON)],
            "harm_window": [("W", WINDOWS), ("Km", K_RECENT), ("Ks", K_RECENT)],
            "harm_ewma": [("H", HALF_LIVES), ("Km", K_RECENT), ("Ks", K_RECENT)]}

    def edge_hits(name, cfg):
        """Names of the parameters of cfg sitting at the min or max of their grid."""
        if name == "block_recent":
            kind, p = cfg
            g = WINDOWS if kind == "window" else HALF_LIVES
            return [f"{kind} {p}"] if p in (g[0], g[-1]) else []
        return [f"{lab} {v}" + (" (saturated)" if lab.startswith("K") and v == harmonic.HOURS // 2 else "")
                for (lab, g), v in zip(dims[name], cfg) if v in (min(g), max(g))]

    # selection per test year and per-row test predictions
    VARS = ["block", "harm_season", "harm_window", "harm_ewma", "harm_blend", "block_recent"]
    pred = {v: [np.full(len(rows), np.nan) for _ in range(3)] for v in VARS}   # mu, sd, ll on test rows
    pred["block"] = [rows.mu0.to_numpy(), rows.sd0.to_numpy(), ll0]
    chosen, cache, nfall, edges, cov1 = [], {}, {v: 0 for v in VARS}, [], []
    prof = lambda n, k: cache.setdefault((n, k), profiles(n, k))
    for Y in range(FIRST_TRAIN + 1, LAST_Y + 1):   # every year, for the baseline series; outputs use `years` only
        te = sc.r["year"] == Y
        fill = te | ((Y == FIRST_TRAIN + 1) & (sc.r["year"] == FIRST_TRAIN))   # FIRST_TRAIN: burn-in (see docstring)
        scored = Y in years
        k = Y - FIRST_TRAIN
        sel = {n: select(fam[n], Y) for n in fam}                      # (cfg, c) jointly
        rec = min(("harm_window", "harm_ewma"), key=lambda n: -fam[n][sel[n]][0][:k].sum())
        cs = {n: sel[n][1] for n in fam}
        for n in fam:
            mu, sd, bad = sc.predict_rows(*prof(n, sel[n][0]))
            l = sc.ll_c(mu, sd, bad, cs[n])
            pred[n][0][fill], pred[n][1][fill], pred[n][2][fill] = mu[fill], np.where(bad, sd, sd * cs[n])[fill], l[fill]
            if scored:
                cov1.append((Y, n, cover(mu, sd, te)))
                nfall[n] += int(bad[te].sum())
                edges += [(Y, n, h) for h in edge_hits(n, sel[n][0])]
                edges += [(Y, n, f"c {cs[n]}")] * (cs[n] in (min(C_GRID), max(C_GRID)))
        (ms, lss), (mr, lsr) = prof("harm_season", sel["harm_season"][0]), prof(rec, sel[rec][0])
        best = None
        for w in BLEND_W:
            mu, sd, bad = sc.predict_rows(blend(ms, mr, w), blend(lss, lsr, w))
            ys = sc.yearly_by_c(mu, sd, bad)
            tr = ys[:, :k].sum(1) / sc.n[:k].sum()
            ic = int(np.argmax(tr))
            if best is None or tr[ic] > best[0]:
                best = (tr[ic], w, C_GRID[ic], mu, sd, bad)
        _, w, cs["harm_blend"], mu, sd1, bad = best
        sd = np.where(bad, sd1, sd1 * cs["harm_blend"])
        pred["harm_blend"][0][fill], pred["harm_blend"][1][fill] = mu[fill], sd[fill]
        pred["harm_blend"][2][fill] = sc.ll_c(mu, sd1, bad, cs["harm_blend"])[fill]
        if not scored:
            continue
        cov1.append((Y, "harm_blend", cover(mu, sd1, te)))
        nfall["harm_blend"] += int(bad[te].sum())
        edges += [(Y, "harm_blend", f"w {w}")] * (w in (min(BLEND_W), max(BLEND_W)))
        edges += [(Y, "harm_blend", f"c {cs['harm_blend']}")] * (cs["harm_blend"] in (min(C_GRID), max(C_GRID)))
        chosen.append(dict(year=Y, **{n: str(sel[n][0]) for n in fam}, blend_recent=rec, blend_recent_cfg=str(sel[rec][0]),
                           blend_w=w, **{f"c_{n}": c for n, c in cs.items()}))
        status(f"Y={Y} selected {chosen[-1]}")
    chosen = pd.DataFrame(chosen)
    write_baseline(rows, pred, zones)
    te = np.isin(sc.r["year"], years)
    edges = pd.DataFrame(edges, columns=["year", "variant", "param"])
    cov1 = pd.DataFrame(cov1, columns=["year", "variant", "cover90_c1"])
    write_outputs(rows, te, pred, chosen, fam, nfall, zones, years, time.time() - t0, edges, cov1)


def write_baseline(rows, pred, zones):
    """baseline_pred.parquet: per-row predictive law (zone, t, year, variant, mu, sd MW, u) of BASELINE_VARS over every
    season-year FIRST_TRAIN..LAST_Y, each year y with the config selected for y on years < y (FIRST_TRAIN: FIRST_TRAIN+1's,
    burn-in only), for forecast_gas (GAS on top of the daily-cycle forecast)."""
    base = dict(zone=pd.Categorical(np.asarray(zones)[rows.zi.to_numpy()], categories=list(zones)), t=rows.t.to_numpy(),
                year=rows.year.to_numpy().astype(np.int16), u=rows.u.to_numpy())
    out = pd.concat([pd.DataFrame(dict(base, variant=v, mu=pred[v][0], sd=pred[v][1])) for v in BASELINE_VARS], ignore_index=True)
    assert np.isfinite(out[["mu", "sd"]].to_numpy()).all()
    out["variant"] = out.variant.astype("category")
    out.to_parquet(OUT / "baseline_pred.parquet")


def per_year(rows, te, ll):
    """Mean log density per test year (Series)."""
    return pd.Series(ll[te]).groupby(rows.year.to_numpy()[te]).mean()


def write_outputs(rows, te, pred, chosen, fam, nfall, zones, years, secs, edges, cov1):
    r = rows[te].reset_index(drop=True)
    x = r.x.to_numpy()
    tidy = []
    for v, (mu, sd, ll) in pred.items():
        mu, sd, ll = mu[te], sd[te], ll[te]
        lo, hi = scoring.t_ppf(0.05, mu, sd, r.u.to_numpy()), scoring.t_ppf(0.95, mu, sd, r.u.to_numpy())
        tidy.append(pd.DataFrame(dict(variant=v, year=r.year, zone=np.asarray(zones)[r.zi], date=r.date, hour=r.h,
                                      season=r.season, logscore=ll, sqerr=(x - mu) ** 2, cover90=((x >= lo) & (x <= hi)))))
    tidy = pd.concat(tidy, ignore_index=True)
    tidy["variant"] = tidy.variant.astype("category")
    nyr = tidy[tidy.variant == "block"].groupby("year").size()
    tidy["zone"] = tidy.zone.astype("category")
    tidy.to_parquet(OUT / "scores_hourly.parquet")
    g = tidy.groupby(["variant", "year"], observed=True)
    yr = pd.DataFrame({"logscore": g.logscore.mean(), "rmse": np.sqrt(g.sqerr.mean()), "cover90": g.cover90.mean()}).reset_index()
    yr.to_parquet(OUT / "scores.parquet")
    chosen.to_parquet(OUT / "selected.parquet")
    pd.DataFrame([(n, str(k), Y, v[0][Y - FIRST_TRAIN], v[1][Y - FIRST_TRAIN], v[2]) for n in fam for k, v in fam[n].items()
                  for Y in range(FIRST_TRAIN, LAST_Y + 1)],
                 columns=["family", "config", "year", "logscore_sum", "n_hours", "n_fallback_all_years"]).to_parquet(OUT / "config_scores.parquet")
    a = yr.pivot(index="year", columns="variant", values="logscore")[list(pred)]
    ref_cols = {}
    full = list(zones) == list(ZONES)
    if full:
        gp = ft.ROOT / f"{ft.NAME}_forecast_gas" / "scores.parquet"
        lp = ft.ROOT / f"{ft.NAME}_forecast_lag" / "scores.parquet"
        if gp.exists():
            gs = pd.read_parquet(gp).pivot(index="year", columns="variant", values="logscore")
            for c in ("gas_both", "gas_both_kalman"):
                if c in gs:
                    ref_cols[c] = gs[c]
            ref_cols["_gas_default"] = gs["default"]
        if lp.exists():
            lg = pd.read_parquet(lp)
            lg = lg[lg.k.str.startswith("k25h") & (lg.variant == "beta_gamma")].set_index("year")
            ref_cols["k25h"] = lg.logscore
            ref_cols["_k25h_default"] = lg.default_logscore
            ref_cols["_k25h_n"] = lg.n_hours
    # daily pooled diffs for batch-means se
    day_ll = tidy.groupby(["variant", "date"], observed=True).logscore.mean().unstack(0)

    def bm_se(d):
        d = d.dropna().to_numpy()
        nb = len(d) // BATCH_DAYS
        b = d[:nb * BATCH_DAYS].reshape(nb, BATCH_DAYS).mean(1)
        return b.std(ddof=1) / np.sqrt(nb)

    def diffs(ref):
        out = []
        for v in pred:
            d = a[v] - ref.reindex(a.index)
            d = d.dropna()
            bm = bm_se(day_ll[v] - day_ll[ref.name]) if ref.name in day_ll else np.nan
            out.append((v, d.mean(), d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else np.nan, int((d > 0).sum()), len(d), bm))
        return pd.DataFrame(out, columns=["variant", "diff", "se_years", "years_better", "n_years", "se_batch28"]).set_index("variant")

    blk = a["block"].rename("block")
    lines = [f"# Daily-cycle (Fourier) forecasts of raw {ft.REGION} day-ahead load-forecast errors vs hour blocks", "",
             f"Raw ISO forecast errors e = actual - forecast (MW). Zones: {len(zones)} ({', '.join(zones) if len(zones) < len(ZONES) else 'all'}); "
             f"test season-years {years[0]}..{years[-1]} ({len(years)}); {int(te.sum())} test zone-hours. Hyperparameters chosen per test "
             f"year Y on season-years {FIRST_TRAIN}..Y-1 (pooled mean log density). Information rule: day D uses errors through "
             "the end of D-2. Tail 1/nu = default block cell in every variant. Method: experiments/forecast_harmonic.py docstring. "
             f"No randomness. OPF solves: 0. Run time {secs:.0f} s.", "",
             "Score = mean log predictive density per zone-hour (per MW), zones pooled, mean over test years; diff = variant "
             "minus reference (positive = better), paired by year; se_years = sd over years / sqrt(n years) (headline: days "
             f"within a year are strongly autocorrelated and zones co-move); se_batch28 = batch-means se of the pooled daily "
             f"difference over {BATCH_DAYS}-day blocks of the test days (check).", "",
             "## Variants and parameters", "",
             "Mean/sd coefficients per fit (tail: 6 block values of 1/nu per zone and season in every variant). "
             "block: 12 per (zone, season, Y-1) = (b, log_s) x 6 blocks. harm_season: (2Km+1) + (2Ks+1) per (zone, season, Y-1). "
             "harm_window / harm_ewma: (2Km+1) + (2Ks+1) per (zone, day), refitted daily. harm_blend: both sets + w.", "",
             "| variant | mean logscore | rmse MW | cover90 | fallback zone-hours | selected (per year: mode, range) |", "|---|---|---|---|---|---|"]
    for v in pred:
        yv = yr[yr.variant == v]
        if v == "block":
            selt = "-"
        elif v == "harm_blend":
            selt = f"w {chosen.blend_w.mode().iloc[0]} (recent: {chosen.blend_recent.mode().iloc[0]} {chosen.blend_recent_cfg.mode().iloc[0]})"
        else:
            selt = f"{chosen[v].mode().iloc[0]} ({chosen[v].nunique()} distinct)"
        lines.append(f"| {v} | {yv.logscore.mean():.4f} | {yv.rmse.mean():.1f} | {yv.cover90.mean():.3f} | {nfall[v]} | {selt} |")
    c1 = cov1.groupby("variant").cover90_c1.mean()
    lines += ["", "cover90 at c = 1 (before the sd scale factor), mean over test years: " +
              ", ".join(f"{v} {c1[v]:.3f}" for v in c1.index if v in pred) + ". Selected c per year is in the selected table (columns c_*).", ""]
    lines += ["Config keys: harm_season (Km, Ks); harm_window (W days, Km, Ks); harm_ewma (H days, Km, Ks); config_scores keys are ((config), c).", ""]
    for name, ref in [("block", blk), ("block_recent", a["block_recent"].rename("block_recent"))] + [(k, v.rename(k)) for k, v in ref_cols.items() if not k.startswith("_")]:
        t = diffs(ref)
        if name == "block_recent":
            t = t.drop(index="block_recent")
        lines += [f"## Difference vs {name}", "", t.round(4).to_markdown(), ""]
        if name == "block_recent":
            lines += ["harm_ewma and harm_window minus block_recent isolate the Fourier cycle shape (same recent weights, lag, tail "
                      "and selection). harm_blend minus block_recent does not: it also adds the season profile and the tuned w.", ""]
    if "_gas_default" in ref_cols:
        chk = (a["block"] - ref_cols["_gas_default"].reindex(a.index)).abs().max()
        lines += [f"Baseline check: max |block - forecast_gas default| per-year logscore = {chk:.2e}.", ""]
    if "_k25h_default" in ref_cols:
        chk = (a["block"] - ref_cols["_k25h_default"].reindex(a.index)).abs().max()
        dn = (nyr - ref_cols["_k25h_n"].reindex(nyr.index)).abs().max()
        lines += [f"Row check (k25h from forecast_lag): max |block - forecast_lag default_logscore| per-year = {chk:.2e}; "
                  f"max |zone-hours per year - forecast_lag n_hours| = {dn}. (k25h is scored on the same rows if both are ~0.)", ""]
        print("k25h row check", chk, dn)
    lines += ["se_batch28 is NaN for gas/lag references: forecast_gas and forecast_lag save only yearly scores, no daily scores.", ""]
    nyrs = len(a)
    lines += [f"Years: {nyrs} test years, so se_years has {nyrs - 1} dof (95% t multiplier {scipy.stats.t.ppf(0.975, nyrs - 1):.2f}) and "
              f"years_better = {nyrs}/{nyrs} is the maximum possible" + (" (ERCOT has only 4 test years)." if nyrs <= 4 else "."), ""]
    eg = edges.groupby(["variant", "param"]).year.nunique().rename("years at edge").reset_index() if len(edges) else None
    lines += ["## Selected settings on a grid boundary (min or max of the grid; K = 0 is the lower edge of the K grids; K = 12 is saturated, a free value per hour, so the natural top rather than a truncation)", "",
              eg.to_markdown(index=False) if eg is not None else "None.", ""]
    # by hour of day and season vs block (paired by year)
    for key, lab in (("hour", "hour of day"), ("season", "season")):
        p = tidy.groupby(["variant", "year", key], observed=True).logscore.mean().unstack("variant")
        d = p.drop(columns="block").sub(p["block"], axis=0)
        gk = d.groupby(level=key)
        tab = gk.mean().round(4).astype(str) + " (" + (gk.std(ddof=1) / np.sqrt(gk.count())).round(4).astype(str) + ")"
        if key == "season":
            tab = tab.reindex([s for s in SEASONS if s in tab.index])
        lines += [f"## Diff vs block by {lab} (mean over years, se over years)", "", tab.to_markdown(), ""]
    lines += ["## Selected hyperparameters per test year", "", chosen.to_markdown(index=False), "",
              "Files: scores_hourly.parquet (variant, year, zone, date, hour, season, logscore, sqerr, cover90 per test zone-hour), "
              "scores.parquet (per variant and year), selected.parquet, config_scores.parquet (every grid config, every year), baseline_pred.parquet (harm_blend and harm_ewma "
              "predictive law on every row of every season-year, for forecast_gas)."]
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")
    status("done; " + " ".join(f"{v}={a[v].mean():.4f}" for v in pred))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--zones", nargs="+", default=ZONES)
    ap.add_argument("--years", type=int, nargs="+", default=list(range(FIRST, LAST_Y + 1)))
    ap.add_argument("--status", default=None)
    ap.add_argument("--out", default=None, help="output directory (default results/<dataset>_forecast_harmonic)")
    a = ap.parse_args()
    STATUS = a.status
    if a.out:
        OUT = Path(a.out)
    main(a.zones, a.years)
