"""Joint errors of hours 16-19 (one block, one theta) for battery examples: measured lag-1 correlation and a small
nested example (case-neutral, --case ny|texas2k).

Lag-1 day correlation of the same normal scores: daylag_table (written by experiments/daylag_corr.py).
--measure-rho: lag-1 correlation of consecutive hours of the raw ISO forecast error (actual - forecast, MW) in summer
(Jun-Aug) days (--season winter: Dec-Feb), per zone and for the zone total, each from the pairs of hours (16,17), (17,18), (18,19): (ns) rank-based
normal scores per (season-year, hour, zone) cell, the scale of the copula's Z; (std) the error standardised by the cell mean
and sd. Writes results/joint_hours/rho_<dataset>.parquet. measured_rho gives the value used (mean over zones of ns, rounded); --season winter writes rho_<dataset>_winter.parquet.
Default run: theta0 and B draws of the tracker law (as results/*/strata_A_ml_inner_tracker: all six groups), blocks of H = 4 hours
by lmpsens.joint_hours, one OPF per hour through a (monitored) pool as the nested runs. --method plain: n blocks per draw; --method is:
the shared per-bus design of lmpsens.joint_hours.block_is_draw (proposal built at theta0 by inner_is.mix_bus_proposal, threshold c0 of
each price bus; --R and --alpha as experiments/nested.py: n0 = round(alpha R) blocks from p, R - n0 per bus). --check: theta0 only,
plain (--n blocks) against IS (--R) for the battery statistics. Price model as the nested runs (--scarcity iso, --fast-start-mw 6000
for texas2k): c0 = 0.9 quantile and spike = 0.99 quantile of the capped prices of that model's centre run (grid_cases.centre_tag,
theta0 samples). Per draw rows (mean and se per bus of P(no hour above c0), P(max > spike), E[mean_h lambda], rev = revenue of the
2 MWh / 1 MW rule, $) are saved after each draw to results/joint_hours/<case>_<method>[_tag]/draws.parquet with one progress line each.
Seeds (np.random.default_rng): theta draws [seed, 51], plain blocks of draw i (0 = theta0) [seed, 52, i], IS blocks [seed, 53, i],
proposal pilot [seed, 17, bus]; seed default grid_cases.CASES[case]["seed"]. Prices are min(LMP, VOLL), $/MWh; errors raw ISO
day-ahead forecast errors (actual - forecast), MW.
--midday (with --method is): battery examples over two afternoon charging hours and 16-19 in one run (results/joint_hours/<case>_is_battery[_tag]).
Every hour has its own operating point (grid_cases.load_network(hour=h): zone loads scaled by the mean day-ahead forecast of the season's months (Jul-Aug summer, Dec-Feb winter) of the hour over that of
HE17-20, Texas wind/solar capacity factors and commitment per hour; one Network per hour in every worker), and the evening blocks use these hourly states
(without --midday every hour is the snapshot). Charging hours = the two consecutive hour-starting hours of 10-15 with the lowest 2025 ERCOT RT hub price of the season's months,
(summer (10, 11), winter (14, 15); grid_cases.charging_hours, set from ERCOT Chicago-clock hours and applied as the local clock hours of both grids), the same for both grids. Afternoon block per draw: errors of the season's 12-15 fitted law, not the evening one. Centre theta0 =
the season's 12-15 cell's own fit (grid_cases.afternoon_model: bias, spread, tail, skew), draws from zone_theta with the 12-15 tracker law
(zth.tracker_law(cell="12_15")) at latent = 0.8 evening latent + 0.6 independent normal (stream [seed, 55]; same 0.8 for every group; the bus
correlation model of the draw, rho / nug, is the evening draw's); 2-hour block with the same AR(1) rho. Only the mean charging price is needed,
so the afternoon is plain sampling (--r-mid blocks, stream [seed, 54, i]; no proposal). Units: the model sd is a fraction of the SNAPSHOT zone load (sd_frac x load, MW);
the errors of an hour are multiplied by that hour's load ratio once (solve_h), so the sd is a fraction of that hour's load and is not scaled again.
Evening and afternoon blocks are independent given theta (two blocks, not one 6-hour AR(1)): every statistic is linear in the afternoon prices' expectation, so the
within-draw dependence does not enter. theta0 uses --r0-mult times more blocks (evening R and afternoon r-mid) for the reference choices.
Rules: battery_extra. Pair choice = pair of evening hours with the largest expected price sum; hold value V = rev / 2 (2 MWh rule) per MWh."""
import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from experiments import grid_cases as gc
from lmpsens import copula as cop
from lmpsens import dcopf
from lmpsens import joint_hours as jh
from lmpsens import opfpool
from lmpsens import zone_theta as zth

ROOT = Path(__file__).resolve().parents[1]
RHO_MONTHS = dict(summer=(6, 7, 8), winter=(12, 1, 2))  # months of the --measure-rho days (the season's error days)
HOURS = (16, 17, 18, 19)


def rho_file(dataset, season="summer"):
    """Path of the measured lag-1 table of the season (summer: rho_<dataset>.parquet, as before)."""
    return ROOT / "results" / "joint_hours" / f"rho_{dataset}{'' if season == 'summer' else '_' + season}.parquet"


def measured_rho(dataset, season="summer"):
    """Lag-1 correlation used by the runs: mean over zones of the 3-pair normal-score mean of rho_file(dataset, season), rounded to 3 decimals."""
    t = pd.read_parquet(rho_file(dataset, season))
    return float(round(t.drop(columns="TOTAL").loc[("ns", "mean")].mean(), 3))


def lag1_table(dataset, hours=HOURS, season="summer"):
    """DataFrame, rows (kind ns | std, pair 16-17 ... and mean), columns zones + TOTAL: lag-1 correlation of the season's errors (summer Jun-Aug, winter Dec-Feb;
    ERCOT winter excludes Winter Storm Uri 2021-02-09..26, as dataset.load_errors, from data/nyiso_errors.parquet or data/ercot_errors_inuse.parquet."""
    d = pd.read_parquet(ROOT / "data" / ("nyiso_errors.parquet" if dataset == "nyiso" else "ercot_errors_inuse.parquet"))
    d = d[d.t.dt.month.isin(RHO_MONTHS[season]) & d.t.dt.hour.isin(hours)]
    if season == "winter" and dataset == "ercot":
        d = d[~((d.t >= "2021-02-09") & (d.t < "2021-02-27"))]
    w = d.assign(yr=d.t.dt.year, day=d.t.dt.normalize(), h=d.t.dt.hour).pivot_table(index=["yr", "day", "h"], columns="zone", values="error")
    w["TOTAL"] = w.sum(axis=1, min_count=w.shape[1])
    cell = w.groupby(level=["yr", "h"])
    X = dict(ns=((cell.rank() - 0.5) / cell.transform("count")).apply(stats.norm.ppf), std=(w - cell.transform("mean")) / cell.transform("std"))
    rows = []
    for kind, x in X.items():
        for h in hours[:-1]:
            a, b = x.xs(h, level="h"), x.xs(h + 1, level="h")
            rows.append(pd.Series({z: a[z].corr(b[z]) for z in x.columns}, name=(kind, f"{h}-{h + 1}")))
    t = pd.DataFrame(rows)
    t.index = pd.MultiIndex.from_tuples(t.index, names=["kind", "pair"])
    means = pd.concat({k: t.loc[k].mean().to_frame("mean").T for k in ("ns", "std")}, names=["kind", "pair"])
    return pd.concat([t, means]).sort_index()


def daylag_table(dataset, hours=HOURS, season="summer", lag=1):
    """DataFrame (rows season-year, columns zones, no TOTAL): correlation between the rank-based normal score of the day-ahead error (as lag1_table's
    ns, one score per (season-year, hour, zone) cell) on day d and on day d + lag, same hour, over the consecutive calendar days of the season's months
    in that year, averaged over the hours (16-19). Same data and season filters as lag1_table. Attrition: Uri days dropped for ERCOT winter."""
    d = pd.read_parquet(ROOT / "data" / ("nyiso_errors.parquet" if dataset == "nyiso" else "ercot_errors_inuse.parquet"))
    d = d[d.t.dt.month.isin(RHO_MONTHS[season]) & d.t.dt.hour.isin(hours)]
    if season == "winter" and dataset == "ercot":
        d = d[~((d.t >= "2021-02-09") & (d.t < "2021-02-27"))]
    w = d.assign(yr=d.t.dt.year, day=d.t.dt.normalize(), h=d.t.dt.hour).pivot_table(index=["yr", "day", "h"], columns="zone", values="error")
    w = w.drop(columns="ERCOT", errors="ignore")  # the zone total column of the ERCOT file, as lag1_table's own TOTAL is dropped
    cell = w.groupby(level=["yr", "h"])
    ns = ((cell.rank() - 0.5) / cell.transform("count")).apply(stats.norm.ppf)
    nl = ns.copy()
    nl.index = nl.index.set_levels(nl.index.levels[1] + pd.Timedelta(days=lag), level="day")  # score of day d - lag, labelled d
    j = ns.join(nl.add_suffix("_lag"), how="inner")
    per = {z: j.groupby(level=["yr", "h"]).apply(lambda g, z=z: g[z].corr(g[z + "_lag"])) for z in ns.columns}
    return pd.DataFrame(per).groupby(level="yr").mean()


STATS = ("none", "spike", "mean", "rev")


def solve_blocks(pool, m, cols, x, hours=None, scale=None, chunk=None):
    """(n, H, len(cols)) capped prices $/MWh of the blocks x (n, H, k) MW, one OPF per hour through the pool (None: opfpool._W's own
    solver); also the solve time (s). hours (H,) hour-starting hours: hour index h is solved at that hour's operating point
    (opfpool.hour_states), with the errors x[:, h] multiplied by scale[h] (H, k) (the hour's load ratio at the loaded buses: the error
    sd is a fraction of the forecast load); None: every hour at the snapshot, as before."""
    from lmpsens import inner_is as iis

    n, H, k = x.shape
    t0 = time.perf_counter()
    if hours is None:
        lam = iis.solve_lam(pool, m, cols, x.reshape(n * H, k), chunk)[0]
        return dcopf.capped_lmp(lam, m["voll"]).reshape(n, H, -1), time.perf_counter() - t0
    lam = iis.solve_lam_hours(pool, m, cols, x * scale[None], hours, chunk)[0]
    return dcopf.capped_lmp(lam, m["voll"]), time.perf_counter() - t0


def draw_stats(lam, w, c0, spike):
    """Per price bus j (lam (n, H, L) prices, w (n,) weights, None = plain; c0, spike (L,)): dict '<stat>_<j>' and 'se_<stat>_<j>' for STATS
    (jh.battery_stats), mean and se of the plain mean or of mean(f w) (jh.weighted_mean_se)."""
    out = {}
    for j in range(lam.shape[2]):
        st = jh.battery_stats(lam[:, :, j], c0[j], spike[j])
        for key in STATS:
            f = st[key]
            mu, se = (f.mean(), f.std(ddof=1) / np.sqrt(len(f))) if w is None else jh.weighted_mean_se(f, w)
            out[f"{key}_{j}"], out[f"se_{key}_{j}"] = mu, se
    return out


DURS = (1, 2, 4)
EFF = 0.85


def within_sd(f, w):
    """sd of one block's f (n,) under p (weights w (n,) as in jh.weighted_mean_se, None: plain) and its se by the delta method:
    var = E_p[(f - mu)^2] with mu = E_p[f]; se = se(var) / (2 sd). Returns sd, se (both of f's unit)."""
    mu = jh.weighted_mean_se(f, w)[0]
    var, se_var = jh.weighted_mean_se((f - mu) ** 2, w)
    sd = np.sqrt(max(var, 0.0))
    return sd, (se_var / (2 * sd) if sd > 0 else 0.0)


def suffixed(d, sfx="_voll"):
    """dict d with sfx appended to every key."""
    return {f"{k}{sfx}": v for k, v in d.items()}


def battery_extra(lam, w, lam_m, wm, c0, voll, p0=None, eff=EFF, hours_m=(10, 11)):
    """Battery example quantities per price bus j of one draw (lam (n, 4, L) evening prices with IS weights w (n,), lam_m (n_m, 2, L)
    afternoon charging-hour prices (hours_m) with weights wm (n_m,) (None: plain sampling), c0 (L,), voll, p0 (L,) index into jh.PAIRS of the theta0 choice, None: this draw is theta0) -> dict. Keys (each with
    se_ for the mean): pm<h>_j evening hour mean (h = 16..19), mm<h>_j charging hour mean (h in hours_m), rev<d>_j / cost<d>_j / net<d>_j ($, d = 1, 2, 4:
    sales of the d MWh rule, purchase cost of d MWh at the mean price of the two charging hours / eff, net), net42_j (net4 - net2), spread_j (mean evening
    price - mean charging price / eff), V_j = rev2 / 2, pair_j (index of the pair with the largest expected evening price sum), dpair_j (expected sum of that
    pair minus that of p0, $) with se_dpair_j, mid_max_j and mid_cap_j (largest sampled midday price, IS-weighted share of midday prices at voll, the price
    level of lam: the cap or VOLL), sw_j (sd of one day's V = rev2 / 2 under the draw's law, $/MWh) with se_sw_j."""
    out = {}
    for j in range(lam.shape[2]):
        e, m_ = lam[:, :, j], lam_m[:, :, j]
        for h in range(4):
            out[f"pm{16 + h}_{j}"], out[f"se_pm{16 + h}_{j}"] = jh.weighted_mean_se(e[:, h], w)
        for h, hh in enumerate(hours_m):
            out[f"mm{hh}_{j}"], out[f"se_mm{hh}_{j}"] = jh.weighted_mean_se(m_[:, h], wm)
        revs = {}
        for d in DURS:
            r, cst = jh.duration_net(e, m_, c0[j], d, eff)
            revs[d] = r
            out[f"rev{d}_{j}"], out[f"se_rev{d}_{j}"] = jh.weighted_mean_se(r, w)
            out[f"cost{d}_{j}"], out[f"se_cost{d}_{j}"] = jh.weighted_mean_se(cst, wm)
            out[f"net{d}_{j}"] = out[f"rev{d}_{j}"] - out[f"cost{d}_{j}"]
            out[f"se_net{d}_{j}"] = np.hypot(out[f"se_rev{d}_{j}"], out[f"se_cost{d}_{j}"])
        r42, se42 = jh.weighted_mean_se(revs[4] - revs[2], w)
        c42, sc42 = jh.weighted_mean_se(2 * m_.mean(1) / eff, wm)
        out[f"net42_{j}"], out[f"se_net42_{j}"] = r42 - c42, np.hypot(se42, sc42)
        mm_mean, mm_se = jh.weighted_mean_se(m_.mean(1), wm)
        ev_mean, ev_se = jh.weighted_mean_se(e.mean(1), w)
        out[f"spread_{j}"], out[f"se_spread_{j}"] = ev_mean - mm_mean / eff, np.hypot(ev_se, mm_se / eff)
        out[f"V_{j}"] = out[f"rev2_{j}"] / 2
        out[f"sw_{j}"], out[f"se_sw_{j}"] = within_sd(revs[2] / 2, w)
        ps = np.array([jh.weighted_mean_se(c_, w)[0] for c_ in jh.pair_sums(e).T])
        pj = int(ps.argmax())
        q = pj if p0 is None else int(p0[j])
        out[f"pair_{j}"] = pj
        out[f"dpair_{j}"], out[f"se_dpair_{j}"] = jh.weighted_mean_se(jh.pair_sums(e)[:, pj] - jh.pair_sums(e)[:, q], w) if pj != q else (0.0, 0.0)
        out[f"mid_max_{j}"], out[f"mid_cap_{j}"] = m_.max(), float(((1.0 if wm is None else wm) * (m_ >= voll - 1e-6).mean(1)).mean())
    return out


def summarize_battery(r, grid=None, seed=0, n_boot=2000, sfx=""):
    """r: the per-draw table of a --midday run (row theta 0 = theta0 with its large-sample reference choices, then draws) -> dict j -> dict of
    statistics: mean / sd over draws / se of net1, net2, net4, net42, spread; share of draws whose best evening pair differs from the pair of theta0
    (bootstrap se over draws, [seed, 99]) and the number of those draws with dpair > 2 se_dpair; reversal curve (DataFrame K/V0, share, binomial
    se) on grid (default 0.5 to 1.5 step 0.05) of jh.reversal_share with V0 = V of theta0."""
    grid = np.round(np.arange(0.5, 1.5001, 0.05), 2) if grid is None else grid
    d0, d = r[r.theta == 0].iloc[0], r[r.theta > 0]
    rng, res = np.random.default_rng([seed, 99]), {}
    for j in sorted({int(c.split("_")[1]) for c in r.columns if c.startswith("net1_") and c.endswith(f"_{c.split('_')[1]}" + sfx)}):
        s = {k: dict(mean=d[f"{k}_{j}{sfx}"].mean(), sd=d[f"{k}_{j}{sfx}"].std(), se=d[f"{k}_{j}{sfx}"].std() / np.sqrt(len(d)))
             for k in ("net1", "net2", "net4", "net42", "spread")}
        diff = (d[f"pair_{j}{sfx}"] != d0[f"pair_{j}{sfx}"]).to_numpy()
        boot = diff[rng.integers(len(diff), size=(n_boot, len(diff)))].mean(1)
        s["pair"] = dict(share=diff.mean(), se=boot.std(), beyond2se=int((diff & (d[f"dpair_{j}{sfx}"] > 2 * d[f"se_dpair_{j}{sfx}"]).to_numpy()).sum()), n_diff=int(diff.sum()))
        sh = jh.reversal_share(d[f"V_{j}{sfx}"].to_numpy(), d0[f"V_{j}{sfx}"], grid * d0[f"V_{j}{sfx}"])
        s["curve"] = pd.DataFrame(dict(K_over_V0=grid, K=grid * d0[f"V_{j}{sfx}"], share=sh, se=np.sqrt(sh * (1 - sh) / len(d))))
        s["V0"], s["theta0_pair"] = d0[f"V_{j}{sfx}"], int(d0[f"pair_{j}{sfx}"])
        s["sw"], s["se_sw"] = d0[f"sw_{j}{sfx}"], d0[f"se_sw_{j}{sfx}"]
        s["mid_cap_max"], s["mid_max"] = r[f"mid_cap_{j}{sfx}"].max(), r[f"mid_max_{j}{sfx}"].max()
        res[j] = s
    return res


def theta_hash(th, th_mid=None):
    """sha1 hex of the theta draws (every ndarray value of the dicts th and th_mid, sorted by key); identifies the draws of a run."""
    h = hashlib.sha1()
    for dd in (th, th_mid or {}):
        for k_ in sorted(k for k, v in dd.items() if isinstance(v, np.ndarray)):
            h.update(k_.encode() + np.ascontiguousarray(dd[k_]).tobytes())
    return h.hexdigest()


def thresholds(a, spec, net, buses, pool=None, m=None, cols=None, seed=0, rho=0.0):
    """(c0, spike, c0_voll, spike_voll), each (L,): 0.9 and 0.99 quantiles of the prices min(lambda, a.cap) and of min(lambda, VOLL) of the centre run of the price model (theta0 samples).
    Season other than summer (no centre run): the same quantiles of a.n_thr plain theta0 snapshot samples of this season's model
    (one hour at the snapshot, rng [seed, 57]), solved through the pool."""
    if a.season != "summer":
        x = jh.block_errors(np.random.default_rng([seed, 57]), m, m["b"], 1.0, cop.shape_table(m["nu"], m["g"]), a.n_thr, 1, rho)
        lv = solve_blocks(pool, m, cols, x)[0][:, 0]
        return tuple(np.quantile(l_, q, axis=0) for l_ in (np.minimum(lv, a.cap), lv) for q in (0.9, 0.99))
    d = pd.read_parquet(ROOT / "results" / f"{a.case}_nested" / gc.centre_tag(a.scarcity or None, a.fast_start_mw) / "samples.parquet")
    lv = dcopf.capped_lmp(d[[f"lmp_{b}" for b in buses]].to_numpy(), net.voll)
    return tuple(np.quantile(l_, q, axis=0) for l_ in (np.minimum(lv, a.cap), lv) for q in (0.9, 0.99))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", choices=("ny", "texas2k"), default="ny")
    ap.add_argument("--measure-rho", action="store_true")
    ap.add_argument("--B", type=int, default=3, help="theta draws besides theta0")
    ap.add_argument("--n", type=int, default=300, help="plain: blocks per theta (--check: plain blocks at theta0)")
    ap.add_argument("--method", choices=("plain", "is"), default="plain")
    ap.add_argument("--check", action="store_true", help="theta0 only: plain (--n) against IS (--R), battery statistics with se")
    ap.add_argument("--R", type=int, default=300, help="IS: blocks per theta, n0 = round(alpha R) from p and R - n0 per price bus")
    ap.add_argument("--alpha", type=float, default=0.5, help="IS: share of blocks from p (the nested runs' --is-alpha)")
    ap.add_argument("--rho", type=float, default=None, help=f"lag-1 correlation (default: measured_rho of the season, results/joint_hours/rho_<dataset>[_winter].parquet)")
    ap.add_argument("--buses", default=None, help="comma-separated price buses (default the first two of CASES[case]['buses'])")
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--midday", action="store_true", help="battery examples: charging hours (HOURS_M) and 16-19 at hourly operating points (needs --method is), see the docstring")
    ap.add_argument("--r-mid", type=int, default=None, help="--midday: IS blocks per draw for the midday hours (default R // 2; plain sampling of the midday prices is too noisy: VOLL is reached)")
    ap.add_argument("--r0-mult", type=int, default=8, help="--midday: theta0 gets this many times the blocks (R and --n-mid)")
    ap.add_argument("--coupling", type=float, default=0.8, help="--midday: midday latent = coupling evening latent + sqrt(1 - coupling^2) independent")
    ap.add_argument("--season", default="summer", choices=tuple(gc.SEASONS), help="error-model cell, zone fits, hourly load ratio and wind/solar months (grid_cases.set_season); non-summer: the tag gets the suffix _<season> and the thresholds c0, spike come from plain theta0 snapshot samples (--n-thr)")
    ap.add_argument("--n-thr", type=int, default=4000, help="non-summer seasons: theta0 snapshot samples for c0 and spike")
    ap.add_argument("--cap", type=float, default=1000.0, help="price cap $/MWh: every statistic is computed at min(lambda, cap) (unsuffixed columns) and at VOLL (columns suffixed _voll) from the same solves")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--chunk", type=int, default=None, help="samples per pool task in the draw solves (default opfpool.IS_CHUNK = 250); scheduling only, so --resume ignores it")
    ap.add_argument("--tag", default="")
    ap.add_argument("--resume", action="store_true", help="continue a killed run: keep the rows of draws.parquet, check seed, settings and theta against meta.json, run the remaining draws")
    gc.add_price_model_args(ap)
    a = ap.parse_args(argv)
    gc.set_season(a.season)
    if a.season != "summer":
        a.tag = f"{a.tag}_{a.season}" if a.tag else a.season
    spec = gc.CASES[a.case]
    out = ROOT / "results" / "joint_hours"
    out.mkdir(parents=True, exist_ok=True)
    if a.measure_rho:
        t = lag1_table(spec["dataset"], season=a.season)
        t.to_parquet(rho_file(spec["dataset"], a.season))
        z = t.drop(columns="TOTAL")
        print(f"{spec['dataset']}: mean over zones\n{z.mean(axis=1).round(3).to_string()}\nTOTAL\n{t['TOTAL'].round(3).to_string()}\n"
              f"zone range of the 3-pair mean: ns {z.loc[('ns', 'mean')].min():.3f} {z.loc[('ns', 'mean')].max():.3f}")
        return
    from experiments import nested
    from lmpsens import inner_is as iis
    from lmpsens import monitored as lmon

    HOURS_M = gc.charging_hours()
    seed, rho, H = spec["seed"] if a.seed is None else a.seed, measured_rho(spec["dataset"], a.season) if a.rho is None else a.rho, len(HOURS)
    scarcity, fs = a.scarcity or None, a.fast_start_mw or None
    a.r_mid = a.R // 2 if a.r_mid is None else a.r_mid
    c, net, zone_all = gc.load_network(a.case, scarcity, fs)
    m, rc, _, _ = nested.band_setup(a.case, "skewt", c, zone_all)
    m["voll"] = net.voll
    rc["law"] = zth.tracker_law(a.case, m["zones"], season=gc.SEASONS[a.season]["track"])
    groups = nested.nested_groups("all", ["bias", "spread", "tail", "skew", "rho", "nug"])
    buses = tuple(int(b) for b in a.buses.split(",")) if a.buses else tuple(spec["buses"][:2])
    cols = np.array([int(np.flatnonzero(c.bus_ids == b)[0]) for b in buses])
    mon, pilot = opfpool.start_solver(net, c.pd, m, "monitored", seed)
    hrs = HOURS + HOURS_M if a.midday else None  # hourly operating points: one Network (and monitored set) per hour in every worker
    pool = opfpool.make_pool(gc.pool_source(a.case, scarcity, fs, hrs), a.workers, pilot["lines"], False)
    if pool is None:
        opfpool._W.update(net=net, face=None, pd=c.pd, mon=mon, init=None, faces=False)
        if hrs:
            opfpool._W["hours"] = opfpool.hour_states(gc.network_source(a.case, scarcity, fs, hrs)[2], mon, list(pilot["lines"]))
    c0, spike, c0v, spikev = thresholds(a, spec, net, buses, pool, m, cols, seed, rho)
    hsc = {h: gc.error_scale(a.case, h, c.bus_ids)[m["loaded"]] for h in hrs} if hrs else {}  # hour's load ratio at the loaded buses
    tab0, mod0 = cop.shape_table(m["nu"], m["g"]), (m["b"], 1.0, m["nu"], m["g"])
    print(f"{a.case} buses {buses}, cap {a.cap}, c0 {np.round(c0, 2).tolist()}, spike {np.round(spike, 2).tolist()} $/MWh (at VOLL {net.voll}: c0 {np.round(c0v, 2).tolist()}, spike {np.round(spikev, 2).tolist()}), rho {rho}, seed {seed}, "
          f"scarcity {scarcity}, fast-start {fs}, workers {a.workers}", flush=True)
    prop = None
    if a.method == "is" or a.check:
        prop = iis.mix_bus_proposal(pool, m, mon.P, pilot["lines"], cols, c0v, seed, a.alpha)  # c0v: the proposal of the VOLL-only runs (equal to c0 when c0 < cap)
        n0, ns = iis.mix_bus_counts(a.R, a.alpha, len(cols))
        print(f"IS: n0 {n0}, n_j {ns.tolist()} blocks per draw ({(n0 + ns.sum()) * H} solves), scan {prop['n_scan']} + pilot {prop['n_pilot']} "
              f"solves ({prop['t_scan'] + prop['t_pilot']:.0f} s), K per bus {[len(p_['names']) for p_ in prop['props']]}", flush=True)

    def is_blocks(i, mi, mod, tab, R=None, stream=53, H=H):
        n0, ns = iis.mix_bus_counts(a.R if R is None else R, a.alpha, len(cols))
        x, w, _ = jh.block_is_draw(np.random.default_rng([seed, stream, i]), mi, mod, tab, n0, ns, prop["props"], rho, H)
        return x, w

    def solve_h(x, hours):  # --midday: blocks at their hours' operating points; else every hour at the snapshot
        return solve_blocks(pool, m, cols, x, hours, np.array([hsc[h] for h in hours]), a.chunk) if a.midday else solve_blocks(pool, m, cols, x, chunk=a.chunk)

    if a.check:
        xp = jh.block_errors(np.random.default_rng([seed, 52, 0]), m, m["b"], 1.0, tab0, a.n, H, rho)
        lp = np.minimum(solve_h(xp, HOURS)[0], a.cap)  # --midday: at the hourly operating points
        sp = draw_stats(lp, None, c0, spike)
        xi, w = is_blocks(0, m, mod0, tab0)
        li = np.minimum(solve_h(xi, HOURS)[0], a.cap)
        si = draw_stats(li, w, c0, spike)
        np.savez(out / f"check_{a.case}{'_' + a.tag if a.tag else ''}.npz", seed=seed, plain=lp, IS=li, w=w, c0=c0, spike=spike)
        rows = [dict(bus=buses[j], stat=key, plain=sp[f"{key}_{j}"], se_plain=sp[f"se_{key}_{j}"], IS=si[f"{key}_{j}"], se_IS=si[f"se_{key}_{j}"],
                     z=(si[f"{key}_{j}"] - sp[f"{key}_{j}"]) / np.hypot(sp[f"se_{key}_{j}"], si[f"se_{key}_{j}"])) for j in range(len(cols)) for key in STATS]
        r = pd.DataFrame(rows)
        r["seed"] = seed
        r.to_parquet(out / f"check_{a.case}{'_' + a.tag if a.tag else ''}.parquet")
        print(f"theta0, plain {a.n} blocks ({a.n * H} solves) vs IS {len(w)} blocks ({len(w) * H} solves), ESS {w.sum() ** 2 / (w ** 2).sum():.0f}, "
              f"max w {w.max():.2f}, mean w {w.mean():.3f}\n{r.round(4).to_string(index=False)}")
        return
    cps = spec.get("corr_pairs", "")  # as the nested runs: same-zone groups drawn jointly with the measured r
    a.corr_r = nested.corr_pairs_setup(rc, spec, cps) if cps else {}
    if a.midday:
        assert a.method == "is", "--midday needs --method is"
        z_eve, th = zth.plain_latent([seed, 51], m, rc, groups, a.B, return_theta=True)  # th: the plain call, as without --midday
        gm = [g_ for g_ in groups if g_ not in ("rho", "nug")]  # the draw's bus correlation model is the evening one
        z_mid = jh.coupled_latent(np.random.default_rng([seed, 55]), z_eve[:, :zth.latent_dim(m, gm)], a.coupling)
        m_mid = gc.afternoon_model(m, a.case)  # theta0 of the afternoon = the 12-15 fit
        rc_mid = dict(rc, law=zth.tracker_law(a.case, m["zones"], cell="12_15", season=gc.SEASONS[a.season]["track"]))
        th_mid = zth.zone_theta(np.random.default_rng([seed, 56]), m_mid, rc_mid, gm, a.B, latent=z_mid)
        p0 = p0v = None
    else:
        th = zth.zone_theta(np.random.default_rng([seed, 51]), m, rc, groups, a.B)
    d = out / f"{a.case}_{a.method}{'_battery' if a.midday else ''}{'_' + gc.tagged(a.tag, scarcity, fs) if gc.tagged(a.tag, scarcity, fs) else ''}"
    d.mkdir(parents=True, exist_ok=True)
    rows, t0, T = [], time.perf_counter(), 0.0
    meta = dict(seed=seed, theta_hash=theta_hash(th, th_mid if a.midday else None),
                settings={k_: v for k_, v in vars(a).items() if k_ not in ("workers", "resume", "B", "chunk")})
    if a.resume:
        rows = pd.read_parquet(d / "draws.parquet").to_dict("records")
        assert [rw["theta"] for rw in rows] == list(range(len(rows))) and len(rows) <= a.B + 1, "draws.parquet is not a prefix of this run"
        if (d / "meta.json").is_file():
            old = json.loads((d / "meta.json").read_text())
            assert old == meta, f"meta.json differs from this invocation:\n{old}\n{meta}"
        else:  # runs from before meta.json: theta cannot be checked
            print("warning: no meta.json, seed, settings and theta of the existing rows are not verified", flush=True)
        if a.midday and rows:
            p0 = np.array([rows[0][f"pair_{j}"] for j in range(len(cols))])
            p0v = np.array([rows[0][f"pair_{j}_voll"] for j in range(len(cols))])
        print(f"resume: {len(rows)} of {a.B + 1} draws done", flush=True)
    (d / "meta.json").write_text(json.dumps(meta, default=str))
    k0 = len(rows)
    for i in range(k0, a.B + 1):  # i = 0: theta0; draw i - 1 of th otherwise
        if i == 0:
            mi, mod, tab = m, mod0, tab0
        else:
            mi = zth.theta_corr(m, th, i - 1)
            mod = zth.theta_model(mi, th, i - 1)
            tab = cop.shape_table(mod[2], mod[3])
        if a.method == "plain":
            x, w = jh.block_errors(np.random.default_rng([seed, 52, i]), mi, mod[0], mod[1], tab, a.n, H, rho), None
        else:
            x, w = is_blocks(i, mi, mod, tab, a.R * a.r0_mult if (a.midday and i == 0) else None)
        lamv, t = solve_h(x, HOURS)  # min(lambda, VOLL)
        lam = np.minimum(lamv, a.cap)
        T += t
        row = dict(theta=i, n_blocks=len(x), ess=1.0 * len(x) if w is None else w.sum() ** 2 / (w ** 2).sum(), max_w=1.0 if w is None else w.max(),
                   **draw_stats(lam, w, c0, spike), **suffixed(draw_stats(lamv, w, c0v, spikev)))
        if a.midday:
            if i == 0:
                mim, modm = m_mid, (m_mid["b"], 1.0, m_mid["nu"], m_mid["g"])
            else:
                mim = zth.theta_corr(m_mid, th, i - 1)
                modm = zth.theta_model(mim, {k_: v[i - 1:i] for k_, v in th_mid.items() if isinstance(v, np.ndarray)}, 0)
            nm = a.r_mid * (a.r0_mult if i == 0 else 1)
            xm = jh.block_errors(np.random.default_rng([seed, 54, i]), mim, modm[0], modm[1], cop.shape_table(modm[2], modm[3]), nm, len(HOURS_M), rho)
            lam_mv, tm = solve_h(xm, HOURS_M)
            T += tm
            row.update(n_mid=nm, ess_mid=float(nm), **battery_extra(lam, w, np.minimum(lam_mv, a.cap), None, c0, a.cap, p0, hours_m=HOURS_M),
                       **suffixed(battery_extra(lamv, w, lam_mv, None, c0v, net.voll, p0v, hours_m=HOURS_M)))
            if i == 0:
                p0 = np.array([row[f"pair_{j}"] for j in range(len(cols))])
                p0v = np.array([row[f"pair_{j}_voll"] for j in range(len(cols))])
            t += tm
            row["n_solves"] = len(x) * H + nm * len(HOURS_M)
        rows.append(row)
        pd.DataFrame(rows).to_parquet(d / "draws.parquet")
        el = time.perf_counter() - t0
        print(f"draw {i + 1}/{a.B + 1}: {len(x) * H + (nm * len(HOURS_M) if a.midday else 0)} solves, {t:.1f} s, elapsed {el:.0f} s, ETA {el / (i + 1 - k0) * (a.B - i):.0f} s", flush=True)
    r = pd.DataFrame(rows)
    n_setup = prop["n_scan"] + prop["n_pilot"] if a.method == "is" else 0
    n_solves = int(r.n_blocks.sum() * H + (r.n_mid.sum() * len(HOURS_M) if a.midday else 0)) + n_setup
    q = r[r.theta > 0].filter(regex=r"^(none|spike|mean|rev)_\d+(_voll)?$")
    qs = pd.DataFrame(dict(mean=q.mean(), sd_over_draws=q.std(), se_of_mean=q.std() / np.sqrt(len(q))))
    (d / "summary.md").write_text(
        f"# Joint hours {HOURS[0]}-{HOURS[-1]}, {a.case}, method {a.method}\n\nbuses {buses}, price cap {a.cap} $/MWh (statistics at min(lambda, cap); columns _voll: at VOLL {net.voll}, c0 {np.round(c0v, 3).tolist()}, spike {np.round(spikev, 3).tolist()}), c0 {np.round(c0, 3).tolist()}, spike {np.round(spike, 3).tolist()} $/MWh "
        f"({'centre run ' + gc.centre_tag(scarcity, fs) if a.season == 'summer' else 'plain theta0 snapshot samples, n ' + str(a.n_thr)}), rho {rho}, seed {seed}, {a.B} tracker-law draws plus theta0, "
        f"{'n ' + str(a.n) if a.method == 'plain' else 'R ' + str(a.R) + ', alpha ' + str(a.alpha)}; {n_solves} OPF solves ({n_setup} proposal scan and pilot), {T:.0f} s.\n\n"
        f"{'Afternoon charging hours ' + str(HOURS_M) + ' (2-hour block): ' + str(a.r_mid) + ' plain blocks per draw (12-15 law), hourly operating points (load, renewables, ' + ('the evening-peak commitment, the same set at every hour' if a.case == 'ny' and a.season != 'summer' else 'commitment per hour') + '; errors scaled by the hour load ratio), coupling ' + str(a.coupling) + ', theta0 x' + str(a.r0_mult) + '.' + chr(10) + chr(10) if a.midday else ''}"
        f"Outer law: same-zone groups drawn jointly with r = {a.corr_r} (as the nested runs).\n\n"
        f"{'NY winter commitment: one merit-order set (online Pmax >= ' + f'{gc.mp.ny_reserve_ratio():.3f}' + ' x load) at the evening-peak hour ' + str(gc.ny_peak_commitment_hour()) + ', used at the snapshot and every hour.' + chr(10) + chr(10) if a.case == 'ny' and a.season != 'summer' else ''}"
        f"Battery statistics over theta draws (theta0 excluded; sd over draws and se of the mean, each draw's own inner sampling error is in se_<stat>_<j>):\n\n{qs.round(4).to_string()}\n")
    if a.midday:
        txt = []
        for sfx in ("", "_voll"):
            res = summarize_battery(r, seed=seed, sfx=sfx)
            txt.append(f"\n## Battery examples at {'min(lambda, cap ' + str(a.cap) + ')' if not sfx else 'VOLL ' + str(net.voll)} (bus j; d MWh duration; eff {EFF}); V0 = hold value per MWh at theta0 ($), curve = share of draws whose hold/accept choice differs from theta0's\n")
            for j, sj in res.items():
                sj["curve"].assign(bus=buses[j]).to_parquet(d / f"reversal_curve_{j}{sfx}.parquet")
                txt.append(f"\n### bus {buses[j]} (j = {j}), V0 {sj['V0']:.2f}, theta0 best evening pair {jh.PAIRS[sj['theta0_pair']].tolist()} (0 = hour 16)\n\n"
                           + pd.DataFrame({k: sj[k] for k in ("net1", "net2", "net4", "net42", "spread")}).T.round(3).to_string()
                           + f"\n\npair differs from theta0 in {sj['pair']['share']:.4f} (bootstrap se {sj['pair']['se']:.4f}) of the draws, {sj['pair']['n_diff']} draws, {sj['pair']['beyond2se']} beyond 2 se of the pair difference.\n"
                           f"s_w (sd of one day's V at theta0): {sj['sw']:.2f} +- {sj['se_sw']:.2f} $/MWh.\n"
                           f"charging hours: largest price {sj['mid_max']:.2f}, largest (weighted) share at VOLL {sj['mid_cap_max']:.4f} (any draw).\n\n"
                           + sj["curve"].round(4).to_string(index=False))
        with open(d / "summary.md", "a") as f_:
            f_.write("".join(txt) + "\n")
    print(f"{n_solves} OPF solves, {T:.0f} s ({1000 * T / (n_solves - n_setup):.2f} ms per solve); wrote {d}")


if __name__ == "__main__":
    main()
