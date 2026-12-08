"""Out-of-sample test of the error model of the selected dataset (DATASET env var; experiments.dataset): predict
season-year TARGET (one 12-month season-year, see period.YEAR_SPAN) from fits up to LAST = TARGET - 1.

For each hour of TARGET the predictive law is a Student-t (Gaussian if 1/nu = 0) with standard deviation
sigma = exp(log_s) * L and mean b * sigma (MW), where (b, log_s, inv_nu_k) are the cell's parameters from
PARAMS_DIR/params.parquet (b in units of sigma, log_s = log(sd / mean actual load)) and L is the load scale
(base_sd): the predicted actual load (MW), L = F + b sd with F the hour's own day-ahead forecast load (published at
issue), so L = F / (1 - exp(log_s) b) and no later forecast, TARGET error or actual load enters the prediction. Nothing is fitted on TARGET errors except the oracle variant (floor).

Default = zone-specific, season level, 4-hour blocks, last year (LAST). Variants change one factor:
  zones_nyca   one parameter set per (period, block, year) = mean over the dataset's zones of b, log_s, inv_nu_k (all
               three are scale-free: sigma-units, relative to load, and 1/nu), rescaled by each zone's own L
  month        calendar-month cells (season-year LAST, same month) instead of seasons
  allhours     the 'all' hour block
  mem3, memall mean of the parameters over the last 3 / all season-years up to LAST (nanmean over years present)
  tail_ml      1/nu from the ML fit (inv_nu) instead of the kurtosis (inv_nu_k)
  nobias       mean 0, sigma from last year = the ISO's own forecast;   oracle  TARGET's own fitted parameters (floor).
  default_step default with the bias step added to the interval: sd = sigma sqrt(1 + s_b^2), s_b = one-year step of b
               (sigma units) of the (zone, season, 4-h block), from season-year pairs up to LAST-1 -> LAST only
               (departures.period_arrays, step_by_period.period_terms; noise-corrected, clipped at 0)
  sameday      mean = last year's error on the same calendar day, same 4-h block (mean of that block), sd and 1/nu
               as default
  intraday, dayahead  default_step with mean mu + r (sd/sd_ref) (e_ref - mu_ref): e_ref the actual error at the last known
               hour (t-1 for intraday, an upper bound not available day-ahead; hour 23 of D-2 for
               dayahead), mu_ref and sd_ref the default predicted bias and sd of that hour, r from error_autocorr
               (deviations from cell means, season-years <= LAST, pooling rule); sd/sd_ref turns r into a regression
               slope in MW/MW. The reference hour may fall in the last days of the previous season-year (previous_tail);
               rows with no reference get no correction.
Strictly out of sample: every input comes from data before TARGET's first day. The LAST cell parameters are computed in
params.estimate from the cell's own days only (b = m1/sd, log_s, inv_nu_k from the cell moments; inv_nu with errors
standardised per cell in tail_loglik); no seasonal harmonics and no pooled tail enter params.parquet's point estimates
(those are separate outputs). The step uses year pairs <= LAST only. The forecast load F is a day-ahead input; L = F / (1 - exp(log_s) b).
Scores per zone and pooled over zones (all zone-hours): rmse (MW) of the residual actual - predicted mean; mean log
predictive density per hour (log per MW, so not comparable across zones); coverage of the 90% central interval.
se: circular block bootstrap over TARGET's days (error_autocorr.block_weights, BLOCK_DAYS-day blocks; 500 resamples,
seed SEED); *_diff = variant minus default, paired on the same resamples.

Run:  OMP_NUM_THREADS=4 uv run python experiments/forecast_test.py [--boot 500]
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from experiments.departures import PERIODS, period_arrays
from experiments import error_autocorr as autocorr
from experiments.dataset import NAME, PARAMS_DIR, TOTAL, ZONES, load_errors
from experiments.period import BLOCKS, SEASONS, YEARS, calendar, dayahead_lag, season_of, season_year
from lmpsens import scoring

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / f"{NAME}_forecast_test"
SEED = 20261118
FIRST_TRAIN, FIRST, LAST_Y = YEARS[1], YEARS[1] + 4, YEARS[-1]   # first season-year with prior-year params; first rolling-origin test year; last season-year (NYISO: 2006, 2010, 2025)
TARGET = LAST_Y
PARAMS = ["b", "log_s", "inv_nu_k", "inv_nu"]
DEFAULT = dict(zones="zone", level="season", blocks="4h", memory="last", tail="inv_nu_k", bias=True)
VARIANTS = {
    "default": {}, "zones_nyca": dict(zones="nyca"), "month": dict(level="month"), "allhours": dict(blocks="all"),
    "mem3": dict(memory="last3"), "memall": dict(memory="all"), "tail_ml": dict(tail="inv_nu"),
    "nobias": dict(bias=False), "oracle": dict(memory="oracle"), "default_step": dict(step=True),
    "sameday": dict(sameday=True),
    "intraday": dict(step=True, corr="lag1"), "dayahead": dict(step=True, corr="da"),
}
N_LAGS = 48                                            # largest lag (hours) of the lag sweep; sets the length of previous_tail
BLOCK_IDX = {b: i for i, b in enumerate(BLOCKS)}
LAST = TARGET - 1
REGION = NAME.split("_")[0].upper()                    # 'NYISO', 'ERCOT': prose label of the dataset
SPAN = calendar([TARGET])                              # days of the target season-year
SPAN_TXT = f"{SPAN[0]:%Y-%m-%d} .. {SPAN[-1]:%Y-%m-%d}"


FALLBACKS = {}   # (target, memory, level, period, block, zone) -> year used, for cells missing from the memory window (memory last / last3)


def fallback_line():
    """summary.md line: distinct (target, memory, level, period, block, zone) cells with a fallback, summed over targets and specs."""
    t = sorted({k[0] for k in FALLBACKS})
    span = f"{t[0]}..{t[-1]}" if t else "none"
    return (f"Cells using the most recent earlier year (cell missing from the memory window), summed over targets {span} "
            f"and all levels/specs: {len(FALLBACKS)}")


def load_params():
    """Wide parameter table indexed (grouping, period, block, zone, year) with columns b, log_s, inv_nu_k, inv_nu."""
    p = pd.read_parquet(PARAMS_DIR / "params.parquet")
    p = p[p.parameter.isin(PARAMS) & ~p.zone.str.contains(r"\|")]
    return p.pivot_table(index=["grouping", "period", "block", "zone", "year"], columns="parameter", values="value")


def prediction_params(wide, spec, rows, target=TARGET):
    """Parameters (b, log_s, u) (n,) for each row of `rows` (columns period_season, period_month, block4, zone) under
    spec: level / block / zone pooling / memory chosen as in the module docstring. For memory last / last3, a cell with no
    complete parameter row in the memory window takes the whole row of its most recent earlier year (raw, not pooled);
    cells used this way are recorded in FALLBACKS. With zones='nyca' the fallback is per zone, before the zone mean."""
    w = wide.reset_index()
    w = w[w.grouping == spec["level"]]
    key = ["period", "block", "zone"]
    last = target - 1
    mem, fb = spec["memory"], spec["memory"] in ("last", "last3")
    if spec["zones"] == "nyca" and not fb:
        w = w.groupby(["period", "block", "year"], as_index=False)[PARAMS].mean().assign(zone=TOTAL)
    sel = {"last": w.year == last, "last3": w.year.between(last - 2, last), "all": w.year <= last,
           "oracle": w.year == target, "others": w.year != target,
           "neighbours": w.year.isin([target - 1, target + 1])}[mem]
    m = w[sel].groupby(key, as_index=False)[PARAMS].mean()
    if fb:
        m = m.dropna(subset=PARAMS)
        ok = w[(w.year < target) & w[PARAMS].notna().all(axis=1)].sort_values("year")
        prev = ok.drop_duplicates(key, keep="last")[key + ["year"] + PARAMS]
        miss = prev.merge(m[key], on=key, how="left", indicator=True).query("_merge == 'left_only'")
        m = pd.concat([m, miss[key + PARAMS]], ignore_index=True)
        if spec["zones"] == "nyca":
            m = m.groupby(["period", "block"], as_index=False)[PARAMS].mean().assign(zone=TOTAL)
    r = pd.DataFrame({"period": rows["period_" + spec["level"]], "zone": rows.zone,
                      "block": rows.block4 if spec["blocks"] == "4h" else "all"})
    if spec["zones"] == "nyca":
        r["zone"] = TOTAL
    if fb:
        # record fallback cells that target rows use (nyca: any zone's fallback feeds the mean of its period, block)
        rc = r[["period", "block"]].drop_duplicates() if spec["zones"] == "nyca" else r[key].drop_duplicates()
        for c in miss.merge(rc, on=list(rc.columns)).itertuples():
            FALLBACKS[(target, mem, spec["level"], c.period, c.block, c.zone)] = int(c.year)
    got = r.merge(m, on=key, how="left")
    if got[PARAMS].isna().any().any():
        raise ValueError(f"missing parameters for {int(got[PARAMS].isna().any(axis=1).sum())} rows in {spec}")
    return got.b.to_numpy(), got.log_s.to_numpy(), got[spec["tail"]].to_numpy()


def target_rows(target=TARGET):
    """Hourly rows of season-year TARGET: zone, t, forecast, actual, error, day and zone indices, period and block keys,
    (the forecast F is known at issue; base_sd turns it into the load scale)."""
    e = load_errors()
    e = e[e.zone.isin(ZONES) & (season_year(e.t) == target)].dropna(subset=["error", "forecast"]).reset_index(drop=True)
    e["period_season"] = season_of(e.t)
    e["period_month"] = e.t.dt.month.astype(str)
    e["block4"] = pd.Categorical.from_codes(e.t.dt.hour.to_numpy() // 4, BLOCKS).astype(str)
    e["period_year"] = "all"
    e["day"] = pd.factorize(e.t.dt.normalize(), sort=True)[0]
    e["zi"] = e.zone.map({z: i for i, z in enumerate(ZONES)})
    return e


def base_sd(F, b, ls):
    """Predicted error sd (n,), MW, from the hour's day-ahead forecast F (n,) MW and cell (b, log_s) (n,): log_s is fitted
    as log(sd / mean actual load), so sd = exp(log_s) L with L = F + b sd the predicted actual load, solved in closed form
    sd = exp(log_s) F / (1 - exp(log_s) b). Use the cell b here even where the predicted mean is replaced downstream."""
    s = np.exp(ls)
    den = 1 - s * b
    if not np.all(den > 0.5):
        raise ValueError("1 - exp(log_s) b <= 0.5")
    return s * np.asarray(F, float) / den


def step_table():
    """One-year step of b (sigma units) per (zone, season, 4-h block) from season-year pairs up to LAST-1 -> LAST:
    sqrt(max(0, mean over pairs of (b_y - b_(y-1))^2 - se_y^2 - se_(y-1)^2)). Returns DataFrame (zone, period, block, step, n_pairs)."""
    par = pd.read_parquet(PARAMS_DIR / "params.parquet")
    par = par[par.year <= LAST]
    years = np.sort(par.year.unique())
    recs = []
    for blk in BLOCKS:
        v, se = period_arrays(par, "season", blk, "b", ZONES, years)            # (Z, Y, 4)
        t = np.diff(v, axis=1) ** 2 - se[:, 1:] ** 2 - se[:, :-1] ** 2          # (Z, Y-1, 4)
        ok = np.isfinite(t)
        s2 = np.where(ok, t, 0).sum(1) / ok.sum(1)                               # (Z, 4)
        for zi, z in enumerate(ZONES):
            recs += [(z, per, blk, np.sqrt(max(s2[zi, m], 0)), int(ok[zi, :, m].sum()))
                     for m, per in enumerate(PERIODS["season"])]
    return pd.DataFrame(recs, columns=["zone", "period", "block", "step", "n_pairs"])


def sameday_bias(rows):
    """Last year's mean error (n,) of the same zone, calendar day and 4-h block, for each row; uses errors from
    season-years before the rows' own (one season-year) only."""
    e = load_errors()
    e = e[e.zone.isin(ZONES) & (season_year(e.t) < season_year(rows.t).min())]
    e = e.assign(date=e.t.dt.normalize(), block=pd.Categorical.from_codes(e.t.dt.hour.to_numpy() // 4, BLOCKS).astype(str))
    m = e.groupby(["zone", "date", "block"], as_index=False).error.mean()
    key = pd.DataFrame({"zone": rows.zone, "block": rows.block4, "date": rows.t.dt.normalize() - pd.DateOffset(years=1)})
    got = key.merge(m, on=["zone", "date", "block"], how="left")
    # days absent from errors.parquet (e.g. NYISO's DST-change days): use the preceding day
    for back in (1, 2):
        miss = got.error.isna()
        alt = key[miss].assign(date=key.date[miss] - pd.Timedelta(days=back)).merge(m, on=["zone", "date", "block"], how="left")
        got.loc[miss, "error"] = alt.error.to_numpy()
    if got.error.isna().any():
        raise ValueError("missing same-day errors")
    return got.error.to_numpy()


def predict(wide, spec, rows, step=None, target=TARGET):
    """Predicted (mu, sd, u), each (n,), MW; sd = exp(log_s) L, mu = b sd (0 if spec['bias'] is False); with spec['step']
    sd *= sqrt(1 + s_b^2), s_b the (zone, season, block) step of b; with spec['sameday'] mu = last year's same-day block error."""
    spec = {**DEFAULT, **spec}
    b, ls, u = prediction_params(wide, spec, rows, target)
    sd = base_sd(rows.forecast, b, ls)
    mu = b * sd if spec["bias"] else np.zeros_like(sd)
    if spec.get("sameday"):
        mu = sameday_bias(rows)
    if spec.get("step"):
        k = pd.DataFrame({"zone": rows.zone, "period": rows.period_season, "block": rows.block4})
        sd = sd * np.sqrt(1 + k.merge(step, on=["zone", "period", "block"], how="left").step.to_numpy() ** 2)
    return mu, sd, u


def previous_tail(wide, target=TARGET, max_lag=N_LAGS):
    """Reference table (zone, t, e, mu, sd) of the last ceil(max_lag / 24) + 1 days of season-year target-1 (enough for every
    lag <= max_lag hours, the day-ahead lag 25 + h <= 48 included): actual error e (MW) and the default
    predicted bias mu and sd (MW) as predicted then (parameters from years <= target-2). Lets the first days of target
    use errors that are known at issue (D-2 23:00 reaches back into the previous season-year)."""
    days = int(np.ceil(max(max_lag, 48) / 24)) + 1
    p = target_rows(target - 1)
    p = p[p.t.dt.normalize() > p.t.dt.normalize().max() - pd.Timedelta(days=days)].reset_index(drop=True)
    mu, sd, _ = predict(wide, {}, p, target=target - 1)
    return pd.DataFrame({"zone": p.zone, "t": p.t, "e": p.error, "mu": mu, "sd": sd})


def correction(rows, mu0, sd0, kind, r, prev=None):
    """Mean shift (n,) MW = r (sd0 / sd_ref) (e_ref - mu_ref) of each row; 0 where the reference hour is in neither `rows` nor
    `prev` (previous_tail, the end of the previous season-year). mu0, sd0 (n,): default predicted bias and sd;
    r (Z, S or 1, K or 1, 1) from autocorr.estimate (S = K = 1 when pooled, e.g. lag_sweep)."""
    lag = {"lag1": 1, "da": dayahead_lag(rows.t.dt.hour.to_numpy())}.get(kind, kind)
    ref = pd.DataFrame({"zone": rows.zone, "t": rows.t - pd.to_timedelta(lag, unit="h")})
    tab = pd.DataFrame({"zone": rows.zone, "t": rows.t, "e": rows.error, "mu": mu0, "sd": sd0})
    if prev is not None:
        assert (prev.groupby("zone").t.max() < tab.groupby("zone").t.min()).all(), "prev and rows overlap in time"
        tab = pd.concat([prev, tab])
    got = ref.merge(tab, on=["zone", "t"], how="left")
    si = pd.Series(rows.period_season).map({s: i for i, s in enumerate(SEASONS)}).to_numpy()
    ki = rows.block4.map({b: i for i, b in enumerate(BLOCKS)}).to_numpy()
    rr = r[rows.zi.to_numpy(), si if r.shape[1] > 1 else 0, ki if r.shape[2] > 1 else 0, 0]
    shift = rr * sd0 / got.sd.to_numpy() * (got.e.to_numpy() - got.mu.to_numpy())
    return np.nan_to_num(shift)


def main(n_boot):
    OUT.mkdir(parents=True, exist_ok=True)
    ac = autocorr.estimate(load_errors(), LAST, n_boot)
    pd.concat([pd.concat([v["levels"].assign(kind=k) for k, v in ac.items()]).assign(table="levels"),
               pd.concat([v["tests"].assign(kind=k) for k, v in ac.items()]).assign(table="tests")]).to_parquet(OUT / "autocorr.parquet")
    wide, rows, step = load_params(), target_rows(), step_table()
    step.to_parquet(OUT / f"step_upto{TARGET - 2}_{TARGET - 1}.parquet")
    n_days, Z = rows.day.max() + 1, len(ZONES)
    x, day, zi = rows.error.to_numpy(), rows.day.to_numpy(), rows.zi.to_numpy()
    wts = autocorr.block_weights(np.random.default_rng(SEED), n_days, n_boot)       # (B, D), 4-day blocks
    boot, point, preds = {}, {}, {}
    prev = previous_tail(wide)
    for name, spec in VARIANTS.items():
        mu, sd, u = predict(wide, spec, rows, step)
        if "corr" in spec:
            mu0, sd0 = preds["default"][:2]                  # 'default' is the first variant
            mu = mu + correction(rows, mu0, sd0, spec["corr"], ac[spec["corr"]]["r"], prev)
        preds[name] = (mu, sd, u)
        sums, cnt = scoring.day_sums(x, mu, sd, u, day, zi, n_days, Z)
        sz = np.concatenate([sums, sums.sum(1, keepdims=True)], axis=1)               # (3, Z+1, D): last = pooled
        cz = np.concatenate([cnt, cnt.sum(0, keepdims=True)], axis=0)
        point[name] = np.stack(scoring.metrics(sz.sum(-1), cz.sum(-1)))               # (3, Z+1)
        boot[name] = np.stack(scoring.metrics(np.einsum("bd,kzd->kbz", wts, sz), np.einsum("bd,zd->bz", wts, cz)))  # (3, B, Z+1)
    names = ["rmse_MW", "logscore_per_h", "coverage90"]
    zones = ZONES + ["ALL"]
    recs = []
    for v in VARIANTS:
        for k, mname in enumerate(names):
            se = boot[v][k].std(0, ddof=1)
            recs += [(v, z, mname, point[v][k, i], se[i]) for i, z in enumerate(zones)]
            if v != "default" and mname != "coverage90":
                d = boot[v][k] - boot["default"][k]
                if mname == "rmse_MW":
                    pb = 100 * (boot[v][k] / boot["default"][k] - 1)
                    recs += [(v, z, "rmse_pct", 100 * (point[v][k, i] / point["default"][k, i] - 1), pb.std(0, ddof=1)[i])
                             for i, z in enumerate(zones)]
                recs += [(v, z, mname + "_diff", point[v][k, i] - point["default"][k, i], d.std(0, ddof=1)[i])
                         for i, z in enumerate(zones)]
    scores = pd.DataFrame(recs, columns=["variant", "zone", "metric", "value", "se"])
    scores.to_parquet(OUT / "scores.parquet")
    # hourly series of the default variant (band with step) for the focus zone, the whole season-year (figure input)
    lag_sweep(rows, preds["default"][0], preds["default"][1], wts, ac, point["default"][0], boot["default"][0], prev)
    mu, sd, _ = preds["default_step"]
    fz = focus_zone(rows)
    r = rows.assign(mu=mu, sd=sd)[rows.zone == fz]
    r[["t", "forecast", "actual", "error", "mu", "sd"]].to_parquet(OUT / f"hourly_{fz}_default.parquet")
    write_summary(scores, rows, step, ac, n_boot)



def focus_zone(rows):
    """Zone shown on its own: NYC if present (NYISO), else the zone with the largest mean actual load (MW)."""
    return "NYC" if "NYC" in ZONES else rows.groupby("zone").actual.mean().idxmax()


def lag_sweep(rows, mu0, sd0, wts, ac, rmse0, rmse0_boot, prev=None, n_lags=N_LAGS):
    """For lags k = 1..n_lags: per zone and pooled, the correlation at lag k (LAST alone / all years <= LAST, pooled over
    season and block; pooled-over-zones row is 'ALL'), the pooling-rule factors, and the TARGET RMSE (MW) with the lag-k
    correction and its % change vs default with the block-bootstrap se. Writes lags.parquet.
    Day-ahead availability (errors only through D-2 23:00): hour h needs k >= 25 + h, so every k <= 24 is an oracle lag
    for all hours, 25 <= k <= 47 is available for some hours only, and k >= 48 for all hours."""
    d, grid = autocorr.deviations(load_errors(), LAST)
    n_days, Z = rows.day.max() + 1, len(ZONES)
    x, day, zi = rows.error.to_numpy(), rows.day.to_numpy(), rows.zi.to_numpy()
    u = np.zeros_like(x)
    cnt = None
    recs = []
    for k in range(1, n_lags + 1):
        res = autocorr.estimate_kind(d, grid, LAST, k, autocorr.SEED + 100 + k, 500)
        mu = mu0 + correction(rows, mu0, sd0, k, res["r"], prev)
        sums, cnt = scoring.day_sums(x, mu, sd0, u, day, zi, n_days, Z)
        sq = np.concatenate([sums[0], sums[0].sum(0, keepdims=True)])                          # (Z+1, D)
        cz = np.concatenate([cnt, cnt.sum(0, keepdims=True)])
        rm = np.sqrt(sq.sum(-1) / cz.sum(-1))
        rb = np.sqrt(np.einsum("bd,zd->bz", wts, sq) / np.einsum("bd,zd->bz", wts, cz))
        pct, se = 100 * (rm / rmse0 - 1), (100 * (rb / rmse0_boot - 1)).std(0, ddof=1)
        names = ZONES + ["ALL"]
        r_y, r_a = np.append(res["r_year"], res["r_zones_year"]), np.append(res["r_all"], res["r_zones_all"])
        recs += [dict(lag=k, zone=z, r_2024=r_y[i], r_all=r_a[i], rmse_MW=rm[i], rmse_pct=pct[i], rmse_pct_se=se[i],
                      pooled_factors=",".join(res["pooled"]), n_hours=int(cz[i].sum()), seed=autocorr.SEED + 100 + k)
                 for i, z in enumerate(names)]
    pd.DataFrame(recs).to_parquet(OUT / "lags.parquet")


READING = {
    "default": "zone-specific, season, 4-hour blocks, last year", "zones_nyca": "one region-wide parameter set",
    "month": "month cells instead of season", "allhours": "no hour-of-day breakdown", "mem3": "mean of last 3 years",
    "memall": "mean of all past years", "tail_ml": "1/nu by ML instead of kurtosis",
    "nobias": "bias 0, sigma from last year (original forecast)", "default_step": "default, sd inflated by the b step",
    "sameday": "mean = last year's same-day block error", "intraday": "default_step + r1 x error at t-1 (upper bound)",
    "dayahead": "default_step + r_DA x error at hour 23 of D-2", "oracle": f"{TARGET}'s own fit (floor)",
}


def autocorr_lines(ac):
    """Summary lines: forecast vintage, homogeneity p-table, pooled r, pooled factors."""
    vintage = ("Vintage: errors.parquet holds the NYISO day-ahead forecast issued about 07:30 on D-1 for day D "
               "(data_prep/nyiso_download_errors.py), but simulations use only errors through the end of D-2 (hour 23 of D-2 is "
               "the newest known), a conservative full-day rule shared with forecast_gas and forecast_lag. Lead of hour h is 25 + h hours."
               if REGION == "NYISO" else
               f"Vintage: errors through the end of D-2 (lead 25 + h hours), the NYISO convention; not checked for {REGION}.")
    L = ["", "## Hour-to-hour error correction", "", vintage, "",
         f"r = correlation of deviations from the (zone, season, 4-h block, season-year) cell mean, season-years "
         f"{YEARS[0]}-{LAST}; homogeneity chi2 over factor levels (r pooled over the other factors), circular block "
         f"bootstrap of {autocorr.BLOCK_DAYS}-day blocks stratified by (season, year), "
         f"{len(ac['lag1']['levels'].groupby('factor'))} factors, seed {autocorr.SEED}; pool a factor if p >= {autocorr.P_POOL}. "
         "Zones share days, so chi2 is rough (as in step_by_period.py).", "",
         "| factor | r1 range | p (r1) | r_DA range | p (r_DA) |", "|---|---|---|---|---|"]
    for f in autocorr.FACTORS:
        a, b = (ac[k]["tests"].set_index("factor").loc[f] for k in ("lag1", "da"))
        L.append(f"| {f} | {a.r_min:.3f}-{a.r_max:.3f} | {a.p:.2g} | {b.r_min:.3f}-{b.r_max:.3f} | {b.p:.2g} |")
    L.append("")
    for k, name in (("lag1", "r1"), ("da", "r_DA")):
        t = ac[k]["tests"].iloc[0]
        r = ac[k]["r"]
        L.append(f"- {name}: pooled over all cells {t.r_pooled:.3f}; factors pooled by the rule: "
                 f"{', '.join(ac[k]['pooled']) or 'none'}; values used per kept cell range {r.min():.3f} to {r.max():.3f} "
                 f"(year not pooled: the {LAST} value).")
    L += ["", "Lag sweep (lags.parquet): lag k is available day-ahead for hour h only if k >= 25 + h, so k <= 24 is an oracle "
          "lag (needs errors of D-1 or D) for every hour, 25 <= k <= 47 is available for hours h <= k - 25 only, "
          "and k >= 48 is available for all hours."]
    return L


def write_summary(s, rows, step, ac, wts_n):
    """summary.md: pooled score table with se, paired differences from default, one-line reading per variant."""
    a = s[s.zone == "ALL"].set_index(["variant", "metric"])
    lines = [f"# {REGION} out-of-sample test, season-year {TARGET} ({SPAN_TXT})", "", fallback_line(), "",
             f"Predicted from fits up to {LAST}; seed {SEED}, {wts_n} circular {autocorr.BLOCK_DAYS}-day block-bootstrap resamples; {len(rows)} zone-hours, "
             f"{len(ZONES)} zones pooled. rmse in MW of actual - predicted mean (dominated by large zones); log score is the mean "
             "log density per hour (per MW); coverage of the nominal 90% interval. Differences are variant - default, "
             "paired se.", "",
             "| variant | rmse MW (se) | d rmse (se) | log score (se) | d log score (se) | cover 90% (se) | reading |",
             "|---|---|---|---|---|---|---|"]
    for v in VARIANTS:
        f = lambda m: f"{a.loc[(v, m), 'value']:.3f} ({a.loc[(v, m), 'se']:.3f})"
        d = lambda m: f"{a.loc[(v, m + '_diff'), 'value']:+.3f} ({a.loc[(v, m + '_diff'), 'se']:.3f})" if v != "default" else "-"
        lines.append(f"| {v} | {f('rmse_MW')} | {d('rmse_MW')} | {f('logscore_per_h')} | {d('logscore_per_h')} "
                     f"| {f('coverage90')} | {READING[v]} |")
    mean_load = rows.actual.mean()
    fz = focus_zone(rows)
    nyc = rows[rows.zone == fz].actual.mean()
    pct = lambda v, z: 100 * s[(s.variant == v) & (s.zone == z) & (s.metric == "rmse_MW")].value.iloc[0] / (nyc if z == fz else mean_load)
    n_days = rows.day.max() + 1
    lines += ["", "## RMSE as % of mean actual load (original = nobias, modified = default)", "",
              "| | original | modified |", "|---|---|---|",
              f"| pooled ({mean_load:.0f} MW mean per zone-hour) | {pct('nobias', 'ALL'):.2f}% | {pct('default', 'ALL'):.2f}% |",
              f"| {fz} ({nyc:.0f} MW) | {pct('nobias', fz):.2f}% | {pct('default', fz):.2f}% |",
              "", "## Strictly out of sample", "",
              f"- Params: each {LAST} cell uses only that cell's days (cell moments; ML 1/nu standardised per cell); harmonics, pooled tail and variation tables are not used.",
              f"- Step: year pairs up to {LAST - 1}->{LAST} only (mean {step.n_pairs.mean():.0f} pairs per cell, per zone x season x 4-h block, "
              f"median step {step.step.median():.2f} sigma, noise-corrected and clipped at 0). Only the bias step enters the interval.",
              f"- Same-day variant uses errors dated before {SPAN[0]:%Y-%m-%d} (a same-day date absent from errors.parquet uses the preceding day).",
              f"- Load scale (all variants): L = predicted actual load F / (1 - exp(log_s) b), F the hour's own {TARGET} day-ahead forecast load (known at issue).",
              f"- Hours per RMSE: {len(rows)} zone-hours pooled, {len(rows) // len(ZONES)} per zone ({n_days} of {len(SPAN)} days present).",
              "- Sign convention: error = actual - forecast; modified forecast = forecast + predicted bias.",
              *autocorr_lines(ac),
              "", "Per-zone scores: scores.parquet (variant, zone, metric, value, se)."]
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=500)
    main(ap.parse_args().boot)
