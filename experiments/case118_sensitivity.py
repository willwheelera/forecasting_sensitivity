"""Sensitivity of 118-bus price statistics to the error model's parameters, against Monte Carlo error.

Case and errors as experiments/case118_sampling.py (PGLib IEEE 118-bus, linear costs, VOLL and spill
1000 $/MWh; all k = 99 loaded buses uncertain, sd_i = 10% of the forecast load, MW). Two base models,
plain iid samples each, seeds SEED + m:
  gauss     independent Gaussian, cov diag(sd^2)                         (m = 0)
  tcopula   t marginals nu = 4 with sd sd_i, Gaussian copula R = I         (m = 1)
Price regions come from case118_sampling's Regions / Cache (one OPF solve per new region).

Statistics Q at MATPOWER buses 49 and 10: E[lambda], P(lambda > c), E[(lambda - c)^+], c = 30, 35, 100 $/MWh.

Part A (tcopula): Q = E[f 1_core] + E[f 1_far], core = price regions (LP bases) the gauss run visits.

Part B: likelihood-ratio derivatives dQ/dtheta = E[(f - Ef) s_theta] (lmpsens.estimators.score_function)
on the same samples, s_theta the closed-form score (`scores`), for
  b_i      bias of bus i in units of sd_i (mu_i = b_i sd_i), i = 1..99
  log s_i  log sd of bus i (fixed correlation, fixed nu)
  rho      equicorrelation (Gaussian copula correlation for tcopula), at rho = 0
  1/nu     tail weight at fixed sd (tcopula only)
each times a reference change Delta (one-year change sd from NYISO). Interval half-width for a group with
scaled derivatives g_j = dQ/dtheta_j Delta_j and changes equicorrelated at r across buses:
B^2 = (1 - r) sum g_j^2 + r (sum g_j)^2 (r = 0 independent, r = 1 common). Noise in g inflates B^2 by
(1 - r) sum var(g_j) + r var(sum g_j); B is reported with that subtracted. se(B) by the delta method on the
per-sample terms. Groups combine as B^2 = sum over groups (groups taken independent). Break-even sample
size n* = (sigma_Q / B)^2, sigma_Q the per-sample sd of f.

Writes results/case118_sensitivity/:
  samples.parquet      model, sample, region, basis_id, core, lmp_49, lmp_10 ($/MWh)
  derivatives.parquet  model, q, group, bus, delta, estimate (dQ/dtheta Delta), se
  intervals.parquet        model, q, group, corr, r, B, B_naive, se_B, sigma_Q, n_star, top_bus, top_share
  partA.parquet        q, Q, core, far, excess, se of each, B_far
  secant.parquet       model, param, sign, q, secant, se_secant, linear, se_linear, solves
  summary.md

With --base-bias the base mean is mu_i = b sd_i (common b from one NYISO season x hour-block cell, --bias-season /
--bias-block, default summer 16-19), log s is at fixed b, and everything is written to
results/case118_sensitivity_basebias/ (--out overrides the folder), with a comparison against the zero-bias run.

Run:  uv run python experiments/case118_sensitivity.py [--n 1000000] [--batch 2000] [--base-bias]   (~7 min, ~13 GB peak)
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")  # serial timing, before numpy loads

import argparse
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats

from experiments import case118_nested as cn
from experiments.case118_sampling import NU, SD_FRAC, Cache, Regions
from experiments.dataset import season_steps
from lmpsens.distributions import GaussianCopulaT, MvGaussian, _t_dnu_logpdf
from lmpsens.estimators import score_function
from lmpsens.matpower import PGLIB_TAG, pglib_case

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "case118_sensitivity"
OUT_BIAS = ROOT / "results" / "case118_sensitivity_basebias"
VARIATION_FILE = ROOT / "results" / "nyiso_params" / "variation.parquet"
ZONE_LOAD_FILE = ROOT / "results" / "nyiso_distance" / "zone_load.parquet"  # same source as case118_nested
SEED = 20261120
MODELS = ("gauss", "tcopula")
BUSES = (49, 10)
THRESH = (30.0, 35.0, 100.0)
STEP_FILE = ROOT / "results" / "nyiso_params" / "step_sizes.parquet"
STEP_PARAM = {"bias": "b", "logs": "log_s", "rho": "rho", "inv_nu": "inv_nu_k"}
GROUPS = ("bias", "logs", "rho", "inv_nu")


def scores(model, x, sd, nu=NU, b0=0.0):
    """Scores (n, 2k + 2) of log p at rho = 0 for errors x (n, k) MW CENTRED at the base mean mu_i = b0 sd_i (pass x - mu0),
    sd (k,) MW, b0 the common base bias in sd units; columns
    [b_1..b_k, log s_1..log s_k, rho, 1/nu].
    gauss, z = x / sd:  b: z;  log s at fixed b (mean b sd scales with sd): z^2 - 1 + b0 z;  rho: sum_{i<j} z_i z_j;  1/nu: 0.
    tcopula, y = x / scale, scale = sd sqrt((nu-2)/nu), psi(y) = (nu+1) y / (nu + y^2) = -d log t_nu / dy:
      b: psi sqrt(nu/(nu-2));  log s at fixed b: y psi - 1 + b0 sqrt(nu/(nu-2)) psi;  rho: sum_{i<j} z_i z_j with z_i = Phi^-1(T_nu(y_i));
      1/nu (fixed sd): -nu^2 sum_i [d_nu log t_nu(y_i) + (y_i psi_i - 1) / (nu (nu - 2))].
    At R = I the copula's own terms vanish (z = R^-1 z), so the marginals give every score but rho's."""
    n, k = x.shape
    out = np.empty((n, 2 * k + 2))
    if model == "gauss":
        z = x / sd
        out[:, :k], out[:, k:2 * k], out[:, -1] = z, z**2 - 1 + b0 * z, 0.0
    else:
        y = x / (sd * np.sqrt((nu - 2) / nu))
        psi = (nu + 1) * y / (nu + y**2)
        z = np.sign(y) * scipy.stats.norm.isf(scipy.stats.t.sf(np.abs(y), nu))
        out[:, :k] = psi * np.sqrt(nu / (nu - 2))
        out[:, k:2 * k] = y * psi - 1 + b0 * np.sqrt(nu / (nu - 2)) * psi
        out[:, -1] = -nu**2 * (_t_dnu_logpdf(y, nu) + (y * psi - 1) / (nu * (nu - 2))).sum(1)
    s = z.sum(1)
    out[:, 2 * k] = 0.5 * (s**2 - (z**2).sum(1))
    return out


def group_slices(k):
    return {"bias": slice(0, k), "logs": slice(k, 2 * k), "rho": slice(2 * k, 2 * k + 1),
            "inv_nu": slice(2 * k + 1, 2 * k + 2)}


def band(S, fc, delta, r, batch=100_000, blk=None, rb=None, moments=None):
    """Interval for one parameter group (or several pooled, labels blk and correlations rb), via the shared
    `case118_nested.band` so both scripts report the same se. S (n, P) scores, fc (n, Q) centred statistics (times
    n/(n-1)), delta the reference change(s) (scalar or (P,)), r the correlation of the changes within the group.
    P <= 300 here, so the chi-square term is exact. Returns the dict of `case118_nested.band` with infl (n, Q)."""
    return cn.band(lambda lo, hi: S[lo:hi], len(S), fc, np.broadcast_to(np.asarray(delta, float), (S.shape[1],)), r,
                   batch=batch, return_infl=True, blk=blk, rb=rb, moments=moments)


def statistics(lmp_b):
    """(n, Q) statistics of the LMPs (n, len(BUSES)) $/MWh and their names (Q,)."""
    cols, names = [], []
    for j, b in enumerate(BUSES):
        lam = lmp_b[:, j]
        cols.append(lam), names.append(f"E[λ{b}]")
        for c in THRESH:
            cols.append((lam > c).astype(float)), names.append(f"P(λ{b}>{c:g})")
        for c in THRESH:
            cols.append(np.maximum(lam - c, 0.0)), names.append(f"E[(λ{b}-{c:g})+]")
    return np.column_stack(cols), names


def exact_check(model, x, sd, j, S, b0=0.0):
    """LR derivatives of f = 1{x_j > 1.5 sd_j} (marginal of bus j) and, for gauss, of f = 1{sum x > 1.5 sd_T},
    against closed forms (x centred at the base mean b0 sd; log s at fixed b, so the 1.5 in the log s derivative becomes
    1.5 + b0 (single bus) and the sum gets pdf (b0 sd_j / sT + 1.5 sd_j^2 / sT^2); 1/nu by a central difference of scipy's t sf at fixed sd). Returns rows of
    (statistic, parameter, LR estimate, se, exact)."""
    k = x.shape[1]
    rows = []
    f = (x[:, j] > 1.5 * sd[j]).astype(float)
    est, se = score_function(f, S)
    exact = np.zeros(2 * k + 2)
    if model == "gauss":
        exact[j], exact[k + j] = scipy.stats.norm.pdf(1.5), (1.5 + b0) * scipy.stats.norm.pdf(1.5)
    else:
        c = np.sqrt(NU / (NU - 2))
        a = 1.5 * c
        exact[j], exact[k + j] = scipy.stats.t.pdf(a, NU) * c, scipy.stats.t.pdf(a, NU) * c * (1.5 + b0)

        def p(tau):
            nu = 1 / tau
            return scipy.stats.t.sf(1.5 * np.sqrt(nu / (nu - 2)), nu)
        h = 1e-5
        exact[-1] = (p(1 / NU + h) - p(1 / NU - h)) / (2 * h)
    names = [f"b{i}" for i in range(k)] + [f"logs{i}" for i in range(k)] + ["rho", "inv_nu"]
    rows += [("1{x_j > 1.5 sd_j}", nm, e, s, x_) for nm, e, s, x_ in zip(names, est[:, 0], se[:, 0], exact)]
    if model == "gauss":
        sT = np.sqrt((sd**2).sum())
        cT = 1.5 * sT
        f = (x.sum(1) > cT).astype(float)
        est, se = score_function(f, S)
        pdf = scipy.stats.norm.pdf(1.5)
        exact = np.concatenate([pdf * sd / sT, pdf * (b0 * sd / sT + 1.5 * sd**2 / sT**2),
                                [pdf * 1.5 * (sd.sum()**2 - (sd**2).sum()) / (2 * sT**2)], [0.0]])
        rows += [("1{sum x > 1.5 sd_T}", nm, e, s, x_) for nm, e, s, x_ in zip(names, est[:, 0], se[:, 0], exact)]
    return rows


def step_deltas():
    """Reference changes Δ {group: sd}: NYISO one-year change sd, season cells, all hours, pooled over zones
    (params.py step_sizes.parquet, the rows pjm5_steps.step_sizes and the slides use); bias in units of sd."""
    st = season_steps(STEP_FILE)
    return {g: float(st.loc[p, "sigma"]) for g, p in STEP_PARAM.items()}


def common_bias(var, zone_load, season="summer", block="16-19"):
    """Load-weighted mean over zones of the per-zone bias b (units of each zone's error sd; error = actual - raw ISO
    forecast) in one season x hour-block cell: sum_z L_z b_z / sum_z L_z, b_z = variation 'mean' of the
    grouping == 'season', parameter == 'b' row. var: DataFrame with grouping, period, block, zone, parameter, mean;
    zone_load: Series (zones,) MW indexed by zone. Returns a float (sd units; mu_i = b sd_i in MW at every bus)."""
    c = var[(var.grouping == "season") & (var.parameter == "b") & (var.period == season) & (var.block == block)]
    c = c.set_index("zone")["mean"]
    if c.isna().any():
        raise ValueError(f"NaN zone means in cell (season={season!r}, block={block!r}): {sorted(c.index[c.isna()])}")
    if len(c) == 0:
        raise ValueError(f"no season x hour-block cell (season={season!r}, block={block!r}, parameter 'b') in {VARIATION_FILE}")
    missing = set(c.index) - set(zone_load.index)
    if missing:
        raise ValueError(f"zones without load in {ZONE_LOAD_FILE}: {sorted(missing)}")
    w = zone_load.reindex(c.index).to_numpy()
    return float((w * c.to_numpy()).sum() / w.sum())


def load_common_bias(season, block):
    """common_bias from the results files; clear error if a file is missing (run experiments/params.py / distance.py)."""
    for f in (VARIATION_FILE, ZONE_LOAD_FILE):
        if not f.exists():
            raise FileNotFoundError(f"{f} is missing; regenerate it before using --base-bias")
    zl = pd.read_parquet(ZONE_LOAD_FILE).set_index("zone").load_mw
    return common_bias(pd.read_parquet(VARIATION_FILE), zl, season, block)


def zone_corr():
    """Between-zone correlation of NYISO departures (same month-year, net of sampling noise) for b and log_s."""
    d = pd.read_parquet(ROOT / "results" / "nyiso_params" / "departure_corr.parquet")
    d = d[d.kind == "zones"].set_index("parameter")
    return {"bias": float(d.estimate["b"]), "logs": float(d.estimate["log_s"])}, \
        {"bias": float(d.se["b"]), "logs": float(d.se["log_s"])}


def run(dist, seed, n, batch, table, keep_x=False):
    """n iid samples of dist from default_rng(seed) in batches; (x (n, k) or None, global region ids (n,), timing)."""
    rng = np.random.default_rng(seed)
    cache, first = Cache(table), {}
    t0 = time.perf_counter()
    xs, regs, t_sample = [], [], 0.0
    for s in range(0, n, batch):
        ts = time.perf_counter()
        x = dist.sample(min(batch, n - s), rng)
        t_sample += time.perf_counter() - ts
        regs.append(cache.assign(x, s, first))
        if keep_x:
            xs.append(x)
    t = dict(solves=len(cache.ids), t_solve=float(np.sum(cache.t_solve)), t_lookup=cache.t_lookup,
             t_sample=t_sample, t_sim=time.perf_counter() - t0)
    return (np.vstack(xs) if keep_x else None), np.concatenate(regs), t


def perturbed(model, sd, DELTA, mu0=None):
    """(name, sign, distribution) at the base parameters moved by one reference change, shared across buses:
    common bias +/- (added to the base mean mu0 (k,) MW, default 0), common log s +/- (at fixed b: the mean mu0 scales with sd), rho + (rho < 0 is not positive definite at k = 99), 1/nu +/- (tcopula)."""
    k = len(sd)
    mu0 = np.zeros(k) if mu0 is None else mu0

    def make(mu=None, ls=0.0, rho=0.0, inv_nu=1 / NU):
        s = sd * np.exp(ls)
        cov = np.outer(s, s) * ((1 - rho) * np.eye(k) + rho)
        mu = mu0 * np.exp(ls) if mu is None else mu  # log s at fixed b
        return MvGaussian(mu, cov) if model == "gauss" else GaussianCopulaT(mu, cov, 1 / inv_nu)

    out = []
    for sg in (1, -1):
        out.append(("bias common", sg, make(mu=mu0 + sg * DELTA["bias"] * sd)))
        out.append(("logs common", sg, make(ls=sg * DELTA["logs"])))
    out.append(("rho", 1, make(rho=DELTA["rho"])))
    if model == "tcopula":
        for sg in (1, -1):
            out.append(("inv_nu", sg, make(inv_nu=1 / NU + sg * DELTA["inv_nu"])))
    return out


def bias_comparison(bands, n):
    """Markdown lines comparing interval B (units of Q) in `intervals` (this run, raw-forecast base point) with the
    zero-bias run's intervals.parquet (results/case118_sensitivity); groups bias, logs, all at corr zone. n: samples per
    model of this run; the zero-bias run's n and seed are read from its samples.parquet and summary.md."""
    f0 = OUT / "bands.parquet"
    if not f0.exists():
        return ["", "## Comparison with the zero-bias run\n", f"{f0} not found; run case118_sensitivity first.\n"]
    z = pd.read_parquet(f0)
    n0 = pd.read_parquet(OUT / "samples.parquet", columns=["model"]).model.value_counts().to_dict()
    sm = re.search(r"seeds gauss (\d+)", (OUT / "summary.md").read_text())
    warn = [f"**Warning: n differs (zero-bias run {n0}, this run {n:,} per model); se are not comparable.**\n"] if set(n0.values()) != {n} else []
    keys = ["model", "q", "group", "corr"]
    m = bands.merge(z, on=keys, suffixes=("", "_zero"))
    m = m[(m["corr"] == "zone") & m.group.isin(["bias", "logs", "all"])]
    L = ["", "## Comparison with the zero-bias run\n",
         "B (units of Q; $/MWh or probability) at corr = zone, se in brackets. 'zero-bias' = bias-corrected (zero-bias) "
         "base point (results/case118_sensitivity); 'raw' = raw-forecast base point (bias b) (this run). "
         f"Zero-bias run: n per model {n0}, seed gauss {sm.group(1) if sm else 'unknown'}; this run: n {n:,}, seed gauss {SEED}. "
         "Log s is taken at fixed b in the raw run (mean scales with sd).\n", *warn,
         "| model | Q | group | B zero-bias | B raw | ratio raw / zero-bias | sigma_Q raw |", "|---|---|---|---|---|---|---|"]
    for r in m.itertuples():
        L.append(f"| {r.model} | {r.q} | {r.group} | {r.B_zero:.4g} ({r.se_B_zero:.2g}) | {r.B:.4g} ({r.se_B:.2g}) | "
                 f"{r.B / r.B_zero if r.B_zero > 0 else np.nan:.3g} | {r.sigma_Q:.4g} |")
    return L


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n", type=int, default=1_000_000)
    ap.add_argument("--batch", type=int, default=2000)
    ap.add_argument("--base-bias", action="store_true",
                    help="start at the raw-forecast base point mu_i = b sd_i (common b from one season x hour-block cell); "
                         "writes results/case118_sensitivity_basebias/")
    ap.add_argument("--bias-season", default="summer")
    ap.add_argument("--bias-block", default="16-19")
    ap.add_argument("--out", default=None, help="override the output folder (small test runs)")
    args = ap.parse_args()
    n = args.n
    b0 = load_common_bias(args.bias_season, args.bias_block) if args.base_bias else 0.0
    out = Path(args.out) if args.out else (OUT_BIAS if args.base_bias else OUT)
    DELTA = step_deltas()
    out.mkdir(parents=True, exist_ok=True)
    case, net = pglib_case()
    pd0 = case.pd
    loaded = np.flatnonzero(pd0 > 0)
    k = len(loaded)
    P = np.zeros((net.n_bus, k))
    P[loaded, np.arange(k)] = 1.0
    sd = SD_FRAC * pd0[loaded]
    bus_ids = case.bus_ids
    bidx = [int(np.flatnonzero(bus_ids == b)[0]) for b in BUSES]
    loaded_ids = bus_ids[loaded]
    mu0 = b0 * sd  # (k,) MW
    dist = {"gauss": MvGaussian(mu0, np.diag(sd**2)),
            "tcopula": GaussianCopulaT(mu0, np.diag(sd**2), NU)}
    table = Regions(net, pd0, P, {})
    table.add(np.zeros(k))
    rc, rc_se = zone_corr()
    corr_cases = {"indep": {"bias": 0.0, "logs": 0.0}, "zone": rc, "common": {"bias": 1.0, "logs": 1.0}}
    gs = group_slices(k)

    mean_z = {}
    res, samp_rows, deriv_rows, band_rows, checks, timing = {}, [], [], [], [], {}
    for m, name in enumerate(MODELS):
        x, region, timing[name] = run(dist[name], SEED + m, n, args.batch, table, keep_x=True)
        t0 = time.perf_counter()
        x -= mu0  # centred in place: scores of log p at the base point depend on the centred error
        mean_z[name] = float(np.abs(x.mean(0) / (sd / np.sqrt(n))).max())
        assert mean_z[name] < 5.5, f"{name}: sample mean differs from mu0 (max |z| = {mean_z[name]:.1f})"
        S = scores(name, x, sd, b0=b0)
        timing[name]["t_score"] = time.perf_counter() - t0
        lmp_b = np.array(table.lmp)[region][:, bidx]
        f, qnames = statistics(lmp_b)
        checks += [(name,) + r for r in exact_check(name, x, sd, int(np.flatnonzero(loaded_ids == 49)[0]), S, b0)]
        res[name] = dict(region=region, f=f, S=S)
        print(f"{name}: {timing[name]['solves']} solves, {timing[name]['t_sim']:.1f} s sampling + regions", flush=True)
        del x

    # secant check of the linear band: direct runs at theta0 +/- Delta, same uniforms (same seed) as the base run
    secant_rows = []
    for m, name in enumerate(MODELS):
        for pname, sign, dpert in perturbed(name, sd, DELTA, mu0):
            _, reg_p, tp = run(dpert, SEED + m, n, args.batch, table)
            fp, _ = statistics(np.array(table.lmp)[reg_p][:, bidx])
            diff = fp - res[name]["f"]
            secant_rows += [(name, pname, sign, q, diff[:, qi].mean(), diff[:, qi].std(ddof=1) / np.sqrt(n), tp["solves"])
                            for qi, q in enumerate(qnames)]
            print(f"  secant {name} {pname} {sign:+d}: {tp['solves']} new solves, {tp['t_sim']:.1f} s", flush=True)

    # basis ids: cache entries of one basis are one price region
    basis_id = pd.factorize(pd.Series([i["basis"] for i in table.info]))[0]
    core_bases = set(basis_id[res["gauss"]["region"]])
    se_G_by = {}
    t0 = time.perf_counter()
    for name in MODELS:
        r = res[name]
        f, S = r["f"], r["S"]
        r["core"] = np.isin(basis_id[r["region"]], list(core_bases))
        fc = (f - f.mean(0)) * n / (n - 1)
        sigma = f.std(0, ddof=1)
        r["sigma"] = sigma
        groups = GROUPS if name == "tcopula" else GROUPS[:3]
        UU = cn.score_moments(lambda lo, hi: S[lo:hi], n, fc, 100_000)  # once per model; sliced per group
        for corr_name, rr in corr_cases.items():
            for gname in groups:
                rg = rr.get(gname, 0.0)
                o = band(S[:, gs[gname]], fc, DELTA[gname], rg, moments=UU[:, gs[gname], gs[gname]])
                B, Bn, seB, g, se_g = o["B"], o["B_naive"], o["se_B"], o["g"], o["se_g"]
                if corr_name == "indep":
                    for qi, q in enumerate(qnames):
                        for j in range(g.shape[0]):
                            deriv_rows.append((name, q, gname, int(loaded_ids[j]) if g.shape[0] > 1 else -1,
                                               DELTA[gname], g[j, qi], se_g[j, qi]))
                if gname in ("bias", "logs") or corr_name == "indep":
                    share = g**2 / np.maximum((g**2).sum(0), 1e-300)
                    top = share.argmax(0)
                    for qi, q in enumerate(qnames):
                        band_rows.append((name, q, gname, corr_name, rg, B[qi], Bn[qi], seB[qi], sigma[qi],
                                          int(loaded_ids[top[qi]]) if g.shape[0] > 1 else -1, share[top[qi], qi]))
                se_G_by[(name, corr_name, gname)] = o["se_G"]
            # pooled over groups: one call with block-diagonal M keeps the cross-group covariance terms
            cols = np.concatenate([np.arange(S.shape[1])[gs[g_]] for g_ in groups])
            o = band(S[:, cols], fc, np.concatenate([np.full(gs[g_].stop - gs[g_].start, DELTA[g_]) for g_ in groups]),
                     None, blk=np.concatenate([np.full(gs[g_].stop - gs[g_].start, i) for i, g_ in enumerate(groups)]),
                     rb=np.array([rr.get(g_, 0.0) for g_ in groups]), moments=UU[:, cols[:, None], cols])
            Bt, B2n_tot, se_t = o["B"], o["B2_naive"], o["se_B"]
            for qi, q in enumerate(qnames):
                band_rows.append((name, q, "all", corr_name, np.nan, Bt[qi], np.sqrt(max(B2n_tot[qi], 0.0)), se_t[qi], sigma[qi],
                                  -1, np.nan))
        samp_rows.append(pd.DataFrame({"model": name, "sample": np.arange(n), "region": r["region"],
                                       "basis_id": basis_id[r["region"]], "core": r["core"],
                                       **{f"lmp_{b}": np.array(table.lmp)[r["region"], i] for b, i in zip(BUSES, bidx)}}))
    t_bands = time.perf_counter() - t0

    bands = pd.DataFrame(band_rows, columns=["model", "q", "group", "corr", "r", "B", "B_naive", "se_B", "sigma_Q",
                                             "top_bus", "top_share"])
    with np.errstate(divide="ignore"):
        bands["n_star"] = np.where(bands.B > 0, (bands.sigma_Q / bands.B) ** 2, np.inf)
    deriv = pd.DataFrame(deriv_rows, columns=["model", "q", "group", "bus", "delta", "estimate", "se"])
    pd.concat(samp_rows, ignore_index=True).to_parquet(out / "samples.parquet", index=False)
    deriv.to_parquet(out / "derivatives.parquet", index=False)
    sec = pd.DataFrame(secant_rows, columns=["model", "param", "sign", "q", "secant", "se_secant", "solves"])
    gmap = {"bias common": ("bias", "common"), "logs common": ("logs", "common"), "rho": ("rho", "indep"),
            "inv_nu": ("inv_nu", "indep")}
    lin = deriv.groupby(["model", "q", "group"]).estimate.sum()
    sec["linear"] = [sg * lin[(mo, q, gmap[pn][0])] for mo, q, pn, sg in zip(sec.model, sec.q, sec.param, sec.sign)]
    # se of sum_j g_j (not of B, which is NaN where B is clipped to 0); se_G_by[(model, corr, group)] is (Q,)
    qidx = {q: i for i, q in enumerate(qnames)}
    sec["se_linear"] = [se_G_by[(mo, "indep", gmap[pn][0])][qidx[q]] for mo, q, pn in zip(sec.model, sec.q, sec.param)]
    sec.to_parquet(out / "secant.parquet", index=False)
    bands.to_parquet(out / "bands.parquet", index=False)

    # ---- Part A: core / far split for tcopula
    r = res["tcopula"]
    f, c = r["f"], r["core"].astype(float)
    Qm, pc = f.mean(0), c.mean()
    fcore, ffar = f * c[:, None], f * (1 - c)[:, None]
    A_ = fcore.mean(0)
    excess = Qm - A_ / pc
    infl_ex = (f - Qm) - ((fcore - A_) / pc - A_ * (c[:, None] - pc) / pc**2)
    fc_far = (ffar - ffar.mean(0)) * n / (n - 1)
    S = r["S"]
    Bfar2 = sum(band(S[:, gs[g]], fc_far, DELTA[g], 0.0)["B"] ** 2 for g in GROUPS)
    partA = pd.DataFrame({"q": qnames, "Q": Qm, "se_Q": f.std(0, ddof=1) / np.sqrt(n),
                          "core": A_, "se_core": fcore.std(0, ddof=1) / np.sqrt(n),
                          "far": ffar.mean(0), "se_far": ffar.std(0, ddof=1) / np.sqrt(n),
                          "excess": excess, "se_excess": infl_ex.std(0, ddof=1) / np.sqrt(n),
                          "B_far": np.sqrt(Bfar2)})
    partA.to_parquet(out / "partA.parquet", index=False)
    chk = pd.DataFrame(checks, columns=["model", "stat", "param", "est", "se", "exact"])
    chk["z"] = (chk.est - chk.exact) / chk.se

    # ---- summary
    def fmt(v, s=None, d=4):
        if not np.isfinite(v):
            return "-"
        a = f"{v:.{d}g}" if abs(v) < 1e-3 and v != 0 else f"{v:.{d}f}" if abs(v) < 10 else f"{v:.2f}"
        return a if s is None else f"{a} ({s:.2g})"

    def nstar(v):
        return "∞" if not np.isfinite(v) else f"{v:.2g}"

    L = [
        "# Parameter sensitivity vs sampling error, PGLib IEEE 118-bus\n",
        *([f"**Base point: raw-forecast base point (bias b).** Every bus has mean error mu_i = b sd_i (MW; error = actual − "
           f"raw ISO forecast), b = {b0:+.4f} (units of sd), the load-weighted mean over NYISO zones of the per-zone b in the "
           f"season = {args.bias_season}, hour block = {args.bias_block} cell (results/nyiso_params/variation.parquet, "
           "grouping 'season', parameter 'b', column 'mean'; weights results/nyiso_distance/zone_load.parquet MW). "
           "The bias perturbation moves b by ±Δ_b from this value. Compare the existing run in results/case118_sensitivity "
           "(bias-corrected (zero-bias) base point, mu = 0); comparison table below.\n"] if args.base_bias else []),
        f"Case: PGLib-OPF {PGLIB_TAG} pglib_opf_case118_ieee.m, linear costs, VOLL and spill 1000 $/MWh, forecast = case Pd "
        f"({pd0.sum():.0f} MW). All {k} loaded buses uncertain, sd {SD_FRAC:.0%} of each forecast load "
        f"({sd.min():.1f} to {sd.max():.1f} MW). Models: gauss = independent Gaussian; tcopula = t marginals nu = {NU:g} "
        "with the same sd, Gaussian copula R = I. "
        f"{n:,} plain iid samples per model, seeds gauss {SEED}, tcopula {SEED + 1} (np.random.default_rng). "
        "Price regions (LP bases) cached as in case118_sampling; one OPF solve per new cache entry. "
        "Statistics Q at MATPOWER buses 49 and 10: E[λ] ($/MWh), P(λ > c), E[(λ − c)+] ($/MWh), c in $/MWh. "
        "Standard errors (iid) in brackets.\n",
        "Parameters and reference changes Δ (one-year change sd, NYISO season cells pooled over zones; "
        "results/nyiso_params/step_sizes.parquet): "
        f"bias b_i (mean shift in units of bus i's sd) {DELTA['bias']:.3f}; log s_i (log sd, at fixed correlation and ν; at fixed b, i.e. the mean b sd_i scales with sd, when b ≠ 0) "
        f"{DELTA['logs']:.3f}; equicorrelation ρ (Gaussian copula correlation for tcopula) {DELTA['rho']:.3f} at ρ = 0; "
        f"1/ν {DELTA['inv_nu']:.3f} at fixed sd (tcopula only). "
        "Derivatives by likelihood ratio on the same samples (lmpsens.estimators.score_function, closed-form scores "
        "`scores`, checked against lmpsens.distributions in tests/test_case118_sensitivity.py).\n",
        "Interval: B² = Σ_groups B_g², B_g² = (1 − r) Σ_j g_j² + r (Σ_j g_j)², g_j = ∂Q/∂θ_j · Δ_j. "
        "r across buses for bias and log s: indep r = 0; common r = 1 (one shared change); zone r = between-zone "
        f"correlation of NYISO departures, same month-year, net of sampling noise (results/nyiso_params/departure_corr.parquet, "
        f"kind 'zones'): bias {rc['bias']:.2f} ({rc_se['bias']:.2f}), log s {rc['logs']:.2f} ({rc_se['logs']:.2f}). "
        "This is the correlation of departures from the seasonal curve, used as a stand-in for the correlation of "
        "their one-year changes, which the file does not give. Groups are combined as independent (the NYISO "
        "b – log s correlation, about −0.46, is ignored). "
        "Noise in the 99 per-bus derivatives inflates Σ g_j² by Σ var(g_j); B is reported with that expected "
        "inflation subtracted (B_naive in intervals.parquet keeps it). se(B) by the delta method.\n",
        "n* = (σ_Q / B)², σ_Q the per-sample sd of the statistic: with more than n* plain samples the MC se of Q is "
        "below the interval B, so further sampling does not sharpen the answer. ∞ = no sample moved the statistic.\n",
        "The family choice (Gaussian vs t) is discrete and is compared separately (case118_sampling, Part A below); "
        "it is not part of B.\n",
        "## Check against exact derivatives\n",
        "LR estimates of the derivatives (per unit parameter) of f = 1{x_j > 1.5 sd_j} at bus 49 (closed-form "
        "marginal; 1/ν by central difference of scipy's t sf at fixed sd) and, for gauss, of f = 1{Σx > 1.5 sd_T}, "
        "over all 200 parameters (exact 0 for most):\n",
        "| model | statistic | max abs z over parameters | z for nonzero exact (param: est / exact) |",
        "|---|---|---|---|",
    ]
    for (mname, st), d in chk.groupby(["model", "stat"], sort=False):
        nz = d[d.exact != 0]
        if len(nz) > 4:
            nzs = f"{len(nz)} nonzero, max abs z {nz.z.abs().max():.2f}"
        else:
            nzs = "; ".join(f"{p}: {e:.4g} / {x_:.4g} (z {z:+.2f})" for p, e, x_, z in zip(nz.param, nz.est, nz.exact, nz.z))
        L.append(f"| {mname} | {st} | {d.z.abs().max():.2f} | {nzs} |")
    L.append(f"\nmax abs z over 200 parameters is the max of ~200 roughly normal z: about 2.5 to 3.5 expected.\n")

    for name in MODELS:
        b = bands[bands.model == name]
        r = res[name]
        groups = GROUPS if name == "tcopula" else GROUPS[:3]
        L += [f"## {name}: Q, interval B by group, break-even n*\n",
              "B by group (independent across buses for bias and log s); combined B for indep / zone / common; "
              "n* for indep / common. se in brackets; * = relative se of B > 20%.\n",
              "| Q | value (se) | σ_Q | " + " | ".join(f"B {g}" for g in groups) + " | B all indep | B all zone | B all common | n* indep / common |",
              "|---|---|---|" + "---|" * len(groups) + "---|---|---|---|"]
        for qi, q in enumerate(qnames):
            def cell(g, cn):
                row = b[(b.q == q) & (b.group == g) & (b["corr"] == cn)].iloc[0]
                flag = "*" if row.B > 0 and row.se_B > 0.2 * row.B else ""
                return fmt(row.B, row.se_B) + flag, row
            v, s_ = r["f"][:, qi].mean(), r["sigma"][qi] / np.sqrt(n)
            cells = [cell(g, "indep")[0] for g in groups]
            ci, ri = cell("all", "indep")
            cz, _ = cell("all", "zone")
            cc, rcm = cell("all", "common")
            L.append(f"| {q} | {fmt(v, s_)} | {fmt(r['sigma'][qi])} | " + " | ".join(cells)
                     + f" | {ci} | {cz} | {cc} | {nstar(ri.n_star)} / {nstar(rcm.n_star)} |")
        L += ["", "Bias and log s groups when the change is common (r = 1) or zone-correlated, and the bus with the "
              "largest share of Σ g_j² (independent case):\n",
              "| Q | B bias zone | B bias common | top bus (share) | B log s zone | B log s common | top bus (share) |",
              "|---|---|---|---|---|---|---|"]
        for q in qnames:
            def one(g, cn):
                return b[(b.q == q) & (b.group == g) & (b["corr"] == cn)].iloc[0]
            cells = []
            for g in ("bias", "logs"):
                z_, c_, i_ = one(g, "zone"), one(g, "common"), one(g, "indep")
                top = f"{i_.top_bus} ({i_.top_share:.2f})" if i_.B_naive > 0 else "-"
                cells += [fmt(z_.B, z_.se_B), fmt(c_.B, c_.se_B), top]
            L.append(f"| {q} | " + " | ".join(cells) + " |")
        L.append("")

    L += ["## Linearity check: one reference change made directly\n",
          "ΔQ from direct runs at the base parameters moved by +Δ / −Δ (bias and log s changed at every bus together, "
          f"ρ by +{DELTA['rho']:.3f} only, since ρ < 0 is not positive definite at k = 99), on the same uniforms as the base run "
          "(common random numbers; se of the paired difference), against the linear prediction ±Σ_j g_j. "
          "Linear = the derivative times Δ; the interval B uses these. Statistics that no run moved are left out. "
          "Where the direct ΔQ differs from the linear one by more than a few se, B is a local slope only: "
          f"a shared bias change of {DELTA['bias']:.3f} sd moves total load by {DELTA['bias']:.3f} Σ sd_i (MW), and "
          f"ρ = {DELTA['rho']:.3f} raises the total-load sd from sqrt(Σ sd_i²) to "
          f"sqrt(Σ sd_i² + {DELTA['rho']:.3f} ((Σ sd_i)² − Σ sd_i²)).\n"]
    for name in MODELS:
        sm = sec[sec.model == name]
        params = list(dict.fromkeys(sm.param))
        hdr = [h for pn in params for h in ([f"{pn} linear", f"{pn} +Δ"] + ([f"{pn} −Δ"] if (sm.param.eq(pn) & sm.sign.eq(-1)).any() else []))]
        L += [f"**{name}**\n", "| Q | " + " | ".join(hdr) + " |", "|---|" + "---|" * len(hdr)]
        for q in qnames:
            if (res[name]["sigma"][qnames.index(q)] == 0) and (sm[sm.q == q].secant.abs().max() == 0):
                continue
            cells = []
            for pn in params:
                d = sm[(sm.q == q) & (sm.param == pn)].set_index("sign")
                cells += [fmt(d.linear[1], d.se_linear[1]), fmt(d.secant[1], d.se_secant[1])]
                if -1 in d.index:
                    cells.append(fmt(d.secant[-1], d.se_secant[-1]))
            L.append(f"| {q} | " + " | ".join(cells) + " |")
        # band from the direct runs: per group the larger of |dQ(+)| and |dQ(-)|, combined in quadrature
        bs = sm.assign(a=sm.secant.abs()).groupby(["q", "param"]).a.max().groupby("q").apply(lambda v: np.sqrt((v**2).sum()))
        bl = bands[(bands.model == name) & (bands.group == "all") & (bands["corr"] == "common")].set_index("q")
        L += ["", "Combined interval with shared changes (common), linear vs from the direct runs (per group the larger "
              "of |ΔQ(+Δ)| and |ΔQ(−Δ)|), and n* from each:\n",
              "| Q | σ_Q | B common linear | B common direct | n* linear | n* direct |", "|---|---|---|---|---|---|"]
        for qi, q in enumerate(qnames):
            sg_ = res[name]["sigma"][qi]
            if sg_ == 0:
                continue
            L.append(f"| {q} | {fmt(sg_)} | {fmt(bl.B[q], bl.se_B[q])} | {fmt(bs[q])} | {nstar(bl.n_star[q])} | "
                     f"{nstar((sg_ / bs[q])**2 if bs[q] > 0 else np.inf)} |")
        L.append("\nOPF solves per direct run: " + ", ".join(
            f"{pn} {sg:+d} {v}" for (pn, sg), v in sm.groupby(["param", "sign"]).solves.first().items()) + ".\n")

    L += ["## Part A (tcopula): core vs far regions\n",
          f"Core = the {len(core_bases)} price regions (LP bases) the gauss run visits; far = the rest. "
          f"P(far) under tcopula = {1 - pc:.5f} ({np.sqrt(pc * (1 - pc) / n):.5f}). "
          "Q = core + far, with core = E[f 1_core], far = E[f 1_far]. Excess = Q − E[f | core]: how much the far "
          "regions move Q relative to spreading their mass like the core. B far = combined interval (independent, "
          "debiased) from the far part of the derivatives alone; compare with the total B above.\n",
          "| Q | Q (se) | core (se) | far (se) | excess (se) | B all indep | B far | far / se(Q) | far / B |",
          "|---|---|---|---|---|---|---|---|---|"]
    bt = bands[(bands.model == "tcopula") & (bands.group == "all") & (bands["corr"] == "indep")].set_index("q")
    for _, row in partA.iterrows():
        L.append(f"| {row.q} | {fmt(row.Q, row.se_Q)} | {fmt(row.core, row.se_core)} | {fmt(row.far, row.se_far)} | "
                 f"{fmt(row.excess, row.se_excess)} | {fmt(bt.B[row.q], bt.se_B[row.q])} | {fmt(row.B_far)} | "
                 f"{row.far / row.se_Q if row.se_Q > 0 else np.nan:.2g} | {row.far / bt.B[row.q] if bt.B[row.q] > 0 else np.nan:.2g} |")

    if args.base_bias:
        L += bias_comparison(bands, n)
    L += [f"\nSample-mean check (x.mean(0) vs mu0, max over buses of |z|, z = mean / (sd/sqrt(n))): "
          + ", ".join(f"{m} {v:.2f}" for m, v in mean_z.items()) + " (asserted < 5.5).\n"]
    L += ["", "## Timing (serial, one thread)\n",
          "| model | OPF solves (cache entries) | solve time | region look-up | sampling | scores (n × 200) |",
          "|---|---|---|---|---|---|"]
    for name in MODELS:
        t = timing[name]
        L.append(f"| {name} | {t['solves']} | {t['t_solve']:.1f} s | {t['t_lookup']:.1f} s | {t['t_sample']:.1f} s | {t['t_score']:.1f} s |")
    L += [f"\nBands, derivatives and Part A for both models: {t_bands:.1f} s.\n",
          "## Files\n",
          "`samples.parquet`: model, sample, region (cache entry), basis_id (price region), core (basis visited by gauss), "
          "lmp_49, lmp_10 ($/MWh). Errors and scores are not stored; they regenerate from the seeds.\n",
          "`derivatives.parquet`: model, q, group, bus (MATPOWER, -1 for rho and 1/ν), delta, estimate (∂Q/∂θ · Δ, "
          "units of Q), se.\n",
          "`intervals.parquet`: model, q, group (bias, logs, rho, inv_nu, all), corr (indep, zone, common), r, B, B_naive, "
          "se_B, sigma_Q, n_star, top_bus / top_share (bus with the largest share of Σ g_j²).\n",
          "`partA.parquet`: q, Q, core, far, excess, their se, B_far (tcopula).\n",
          "`secant.parquet`: model, param, sign, q, secant (ΔQ from the direct run, se_secant), linear (±Σ g_j, se_linear), solves (OPF solves of that run).\n"]
    (out / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
