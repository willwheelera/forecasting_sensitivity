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
each times a reference change Delta (one-year change sd from NYISO). Band half-width for a group with
scaled derivatives g_j = dQ/dtheta_j Delta_j and changes equicorrelated at r across buses:
B^2 = (1 - r) sum g_j^2 + r (sum g_j)^2 (r = 0 independent, r = 1 common). Noise in g inflates B^2 by
(1 - r) sum var(g_j) + r var(sum g_j); B is reported with that subtracted. se(B) by the delta method on the
per-sample terms. Groups combine as B^2 = sum over groups (groups taken independent). Break-even sample
size n* = (sigma_Q / B)^2, sigma_Q the per-sample sd of f.

Writes results/case118_sensitivity/:
  samples.parquet      model, sample, region, basis_id, core, lmp_49, lmp_10 ($/MWh)
  derivatives.parquet  model, q, group, bus, delta, estimate (dQ/dtheta Delta), se
  bands.parquet        model, q, group, corr, r, B, B_naive, se_B, sigma_Q, n_star, top_bus, top_share
  partA.parquet        q, Q, core, far, excess, se of each, B_far
  secant.parquet       model, param, sign, q, secant, se_secant, linear, se_linear, solves
  summary.md

Run:  uv run python experiments/case118_sensitivity.py [--n 1000000] [--batch 2000]   (~7 min, ~13 GB peak)
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")  # serial timing, before numpy loads

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats

from experiments.case118_sampling import NU, SD_FRAC, Cache, Regions
from lmpsens.distributions import GaussianCopulaT, MvGaussian, _t_dnu_logpdf
from lmpsens.estimators import score_function
from lmpsens.matpower import PGLIB_TAG, pglib_case

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "case118_sensitivity"
SEED = 20261120
MODELS = ("gauss", "tcopula")
BUSES = (49, 10)
THRESH = (30.0, 35.0, 100.0)
DELTA = {"bias": 0.34, "logs": 0.15, "rho": 0.11, "inv_nu": 0.035}  # one-year change sd (notes/slides.tex)
GROUPS = ("bias", "logs", "rho", "inv_nu")


def scores(model, x, sd, nu=NU):
    """Scores (n, 2k + 2) of log p at rho = 0 for errors x (n, k) MW, sd (k,) MW, columns
    [b_1..b_k, log s_1..log s_k, rho, 1/nu].
    gauss, z = x / sd:  b: z;  log s: z^2 - 1;  rho: sum_{i<j} z_i z_j;  1/nu: 0.
    tcopula, y = x / scale, scale = sd sqrt((nu-2)/nu), psi(y) = (nu+1) y / (nu + y^2) = -d log t_nu / dy:
      b: psi sqrt(nu/(nu-2));  log s: y psi - 1;  rho: sum_{i<j} z_i z_j with z_i = Phi^-1(T_nu(y_i));
      1/nu (fixed sd): -nu^2 sum_i [d_nu log t_nu(y_i) + (y_i psi_i - 1) / (nu (nu - 2))].
    At R = I the copula's own terms vanish (z = R^-1 z), so the marginals give every score but rho's."""
    n, k = x.shape
    out = np.empty((n, 2 * k + 2))
    if model == "gauss":
        z = x / sd
        out[:, :k], out[:, k:2 * k], out[:, -1] = z, z**2 - 1, 0.0
    else:
        y = x / (sd * np.sqrt((nu - 2) / nu))
        psi = (nu + 1) * y / (nu + y**2)
        z = np.sign(y) * scipy.stats.norm.isf(scipy.stats.t.sf(np.abs(y), nu))
        out[:, :k] = psi * np.sqrt(nu / (nu - 2))
        out[:, k:2 * k] = y * psi - 1
        out[:, -1] = -nu**2 * (_t_dnu_logpdf(y, nu) + (y * psi - 1) / (nu * (nu - 2))).sum(1)
    s = z.sum(1)
    out[:, 2 * k] = 0.5 * (s**2 - (z**2).sum(1))
    return out


def group_slices(k):
    return {"bias": slice(0, k), "logs": slice(k, 2 * k), "rho": slice(2 * k, 2 * k + 1),
            "inv_nu": slice(2 * k + 1, 2 * k + 2)}


def band(S, fc, delta, r):
    """Band half-width for one parameter group and each statistic.
    S (n, P) scores, fc (n, Q) centred statistics (times n/(n-1)), delta the reference change, r the
    correlation of the changes across the group's parameters. g = delta S^T fc / n (P, Q) and
    B^2 = (1 - r) |g|^2 + r (sum g)^2. Returns B debiased (Q,), B naive (Q,), se(B) (Q,), influence (n, Q)
    of B (delta method; zero where B = 0), g (P, Q)."""
    n = len(S)
    g = delta * S.T @ fc / n
    gs = g.sum(0)
    B2 = (1 - r) * (g**2).sum(0) + r * gs**2
    rs = delta * S.sum(1)
    # per-sample terms u_ij = delta fc_i S_ij: var of each and of their sum over j
    var_j = np.maximum(delta**2 * (S**2).T @ fc**2 / n - g**2, 0.0)  # (P, Q)
    var_sum_j = var_j.sum(0)
    var_tot = (rs[:, None] * fc).var(0)
    noise = ((1 - r) * var_sum_j + r * var_tot) / n
    B_naive = np.sqrt(B2)
    B = np.sqrt(np.maximum(B2 - noise, 0.0))
    ug = fc * (delta * S @ g)  # u_i . g
    with np.errstate(invalid="ignore", divide="ignore"):
        infl = np.where(B_naive > 0, ((1 - r) * ug + r * (rs[:, None] * fc) * gs - B2) / B_naive, 0.0)
    return B, B_naive, infl.std(0, ddof=1) / np.sqrt(n), infl, g, np.sqrt(var_j / n)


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


def exact_check(model, x, sd, j, S):
    """LR derivatives of f = 1{x_j > 1.5 sd_j} (marginal of bus j) and, for gauss, of f = 1{sum x > 1.5 sd_T},
    against closed forms (1/nu by a central difference of scipy's t sf at fixed sd). Returns rows of
    (statistic, parameter, LR estimate, se, exact)."""
    k = x.shape[1]
    rows = []
    f = (x[:, j] > 1.5 * sd[j]).astype(float)
    est, se = score_function(f, S)
    exact = np.zeros(2 * k + 2)
    if model == "gauss":
        exact[j], exact[k + j] = scipy.stats.norm.pdf(1.5), 1.5 * scipy.stats.norm.pdf(1.5)
    else:
        c = np.sqrt(NU / (NU - 2))
        a = 1.5 * c
        exact[j], exact[k + j] = scipy.stats.t.pdf(a, NU) * c, scipy.stats.t.pdf(a, NU) * a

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
        exact = np.concatenate([pdf * sd / sT, pdf * 1.5 * sd**2 / sT**2,
                                [pdf * 1.5 * (sd.sum()**2 - (sd**2).sum()) / (2 * sT**2)], [0.0]])
        rows += [("1{sum x > 1.5 sd_T}", nm, e, s, x_) for nm, e, s, x_ in zip(names, est[:, 0], se[:, 0], exact)]
    return rows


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


def perturbed(model, sd):
    """(name, sign, distribution) at the base parameters moved by one reference change, shared across buses:
    common bias +/-, common log s +/-, rho + (rho < 0 is not positive definite at k = 99), 1/nu +/- (tcopula)."""
    k = len(sd)

    def make(mu=None, ls=0.0, rho=0.0, inv_nu=1 / NU):
        s = sd * np.exp(ls)
        cov = np.outer(s, s) * ((1 - rho) * np.eye(k) + rho)
        mu = np.zeros(k) if mu is None else mu
        return MvGaussian(mu, cov) if model == "gauss" else GaussianCopulaT(mu, cov, 1 / inv_nu)

    out = []
    for sg in (1, -1):
        out.append(("bias common", sg, make(mu=sg * DELTA["bias"] * sd)))
        out.append(("logs common", sg, make(ls=sg * DELTA["logs"])))
    out.append(("rho", 1, make(rho=DELTA["rho"])))
    if model == "tcopula":
        for sg in (1, -1):
            out.append(("inv_nu", sg, make(inv_nu=1 / NU + sg * DELTA["inv_nu"])))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n", type=int, default=1_000_000)
    ap.add_argument("--batch", type=int, default=2000)
    args = ap.parse_args()
    n = args.n
    OUT.mkdir(parents=True, exist_ok=True)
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
    dist = {"gauss": MvGaussian(np.zeros(k), np.diag(sd**2)),
            "tcopula": GaussianCopulaT(np.zeros(k), np.diag(sd**2), NU)}
    table = Regions(net, pd0, P, {})
    table.add(np.zeros(k))
    rc, rc_se = zone_corr()
    corr_cases = {"indep": {"bias": 0.0, "logs": 0.0}, "zone": rc, "common": {"bias": 1.0, "logs": 1.0}}
    gs = group_slices(k)

    res, samp_rows, deriv_rows, band_rows, checks, timing = {}, [], [], [], [], {}
    for m, name in enumerate(MODELS):
        x, region, timing[name] = run(dist[name], SEED + m, n, args.batch, table, keep_x=True)
        t0 = time.perf_counter()
        S = scores(name, x, sd)
        timing[name]["t_score"] = time.perf_counter() - t0
        lmp_b = np.array(table.lmp)[region][:, bidx]
        f, qnames = statistics(lmp_b)
        checks += [(name,) + r for r in exact_check(name, x, sd, int(np.flatnonzero(loaded_ids == 49)[0]), S)]
        res[name] = dict(region=region, f=f, S=S)
        print(f"{name}: {timing[name]['solves']} solves, {timing[name]['t_sim']:.1f} s sampling + regions", flush=True)
        del x

    # secant check of the linear band: direct runs at theta0 +/- Delta, same uniforms (same seed) as the base run
    secant_rows = []
    for m, name in enumerate(MODELS):
        for pname, sign, dpert in perturbed(name, sd):
            _, reg_p, tp = run(dpert, SEED + m, n, args.batch, table)
            fp, _ = statistics(np.array(table.lmp)[reg_p][:, bidx])
            diff = fp - res[name]["f"]
            secant_rows += [(name, pname, sign, q, diff[:, qi].mean(), diff[:, qi].std(ddof=1) / np.sqrt(n), tp["solves"])
                            for qi, q in enumerate(qnames)]
            print(f"  secant {name} {pname} {sign:+d}: {tp['solves']} new solves, {tp['t_sim']:.1f} s", flush=True)

    # basis ids: cache entries of one basis are one price region
    basis_id = pd.factorize(pd.Series([i["basis"] for i in table.info]))[0]
    core_bases = set(basis_id[res["gauss"]["region"]])
    t0 = time.perf_counter()
    for name in MODELS:
        r = res[name]
        f, S = r["f"], r["S"]
        r["core"] = np.isin(basis_id[r["region"]], list(core_bases))
        fc = (f - f.mean(0)) * n / (n - 1)
        sigma = f.std(0, ddof=1)
        r["sigma"] = sigma
        groups = GROUPS if name == "tcopula" else GROUPS[:3]
        for corr_name, rr in corr_cases.items():
            infl_tot, B2_tot, B2n_tot = 0.0, 0.0, 0.0
            for gname in groups:
                rg = rr.get(gname, 0.0)
                B, Bn, seB, infl, g, se_g = band(S[:, gs[gname]], fc, DELTA[gname], rg)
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
                infl_tot = infl_tot + B * infl  # d(B_tot^2)/2 contributions, divided by B_tot below
                B2_tot, B2n_tot = B2_tot + B**2, B2n_tot + Bn**2
            Bt = np.sqrt(B2_tot)
            with np.errstate(invalid="ignore", divide="ignore"):
                se_t = np.where(Bt > 0, (infl_tot / np.where(Bt > 0, Bt, 1)).std(0, ddof=1) / np.sqrt(n), np.nan)
            for qi, q in enumerate(qnames):
                band_rows.append((name, q, "all", corr_name, np.nan, Bt[qi], np.sqrt(B2n_tot[qi]), se_t[qi], sigma[qi],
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
    pd.concat(samp_rows, ignore_index=True).to_parquet(OUT / "samples.parquet", index=False)
    deriv.to_parquet(OUT / "derivatives.parquet", index=False)
    sec = pd.DataFrame(secant_rows, columns=["model", "param", "sign", "q", "secant", "se_secant", "solves"])
    gmap = {"bias common": ("bias", "common"), "logs common": ("logs", "common"), "rho": ("rho", "indep"),
            "inv_nu": ("inv_nu", "indep")}
    lin = deriv.groupby(["model", "q", "group"]).estimate.sum()
    sec["linear"] = [sg * lin[(mo, q, gmap[pn][0])] for mo, q, pn, sg in zip(sec.model, sec.q, sec.param, sec.sign)]
    bse = bands.set_index(["model", "q", "group", "corr"]).se_B
    sec["se_linear"] = [bse[(mo, q) + gmap[pn]] for mo, q, pn in zip(sec.model, sec.q, sec.param)]
    sec.to_parquet(OUT / "secant.parquet", index=False)
    bands.to_parquet(OUT / "bands.parquet", index=False)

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
    Bfar2 = sum(band(S[:, gs[g]], fc_far, DELTA[g], 0.0)[0] ** 2 for g in GROUPS)
    partA = pd.DataFrame({"q": qnames, "Q": Qm, "se_Q": f.std(0, ddof=1) / np.sqrt(n),
                          "core": A_, "se_core": fcore.std(0, ddof=1) / np.sqrt(n),
                          "far": ffar.mean(0), "se_far": ffar.std(0, ddof=1) / np.sqrt(n),
                          "excess": excess, "se_excess": infl_ex.std(0, ddof=1) / np.sqrt(n),
                          "B_far": np.sqrt(Bfar2)})
    partA.to_parquet(OUT / "partA.parquet", index=False)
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
        f"Case: PGLib-OPF {PGLIB_TAG} pglib_opf_case118_ieee.m, linear costs, VOLL and spill 1000 $/MWh, forecast = case Pd "
        f"({pd0.sum():.0f} MW). All {k} loaded buses uncertain, sd {SD_FRAC:.0%} of each forecast load "
        f"({sd.min():.1f} to {sd.max():.1f} MW). Models: gauss = independent Gaussian; tcopula = t marginals nu = {NU:g} "
        "with the same sd, Gaussian copula R = I. "
        f"{n:,} plain iid samples per model, seeds gauss {SEED}, tcopula {SEED + 1} (np.random.default_rng). "
        "Price regions (LP bases) cached as in case118_sampling; one OPF solve per new cache entry. "
        "Statistics Q at MATPOWER buses 49 and 10: E[λ] ($/MWh), P(λ > c), E[(λ − c)+] ($/MWh), c in $/MWh. "
        "Standard errors (iid) in brackets.\n",
        "Parameters and reference changes Δ (one-year change sd, NYISO; notes/slides.tex 'Reference changes for Part I'): "
        "bias b_i (mean shift in units of bus i's sd) 0.34; log s_i (log sd, at fixed correlation and ν) 0.15; "
        "equicorrelation ρ (Gaussian copula correlation for tcopula) 0.11 at ρ = 0; 1/ν 0.035 at fixed sd (tcopula only). "
        "Derivatives by likelihood ratio on the same samples (lmpsens.estimators.score_function, closed-form scores "
        "`scores`, checked against lmpsens.distributions in tests/test_case118_sensitivity.py).\n",
        "Band: B² = Σ_groups B_g², B_g² = (1 − r) Σ_j g_j² + r (Σ_j g_j)², g_j = ∂Q/∂θ_j · Δ_j. "
        "r across buses for bias and log s: indep r = 0; common r = 1 (one shared change); zone r = between-zone "
        f"correlation of NYISO departures, same month-year, net of sampling noise (results/nyiso_params/departure_corr.parquet, "
        f"kind 'zones'): bias {rc['bias']:.2f} ({rc_se['bias']:.2f}), log s {rc['logs']:.2f} ({rc_se['logs']:.2f}). "
        "This is the correlation of departures from the seasonal curve, used as a stand-in for the correlation of "
        "their one-year changes, which the file does not give. Groups are combined as independent (the NYISO "
        "b – log s correlation, about −0.46, is ignored). "
        "Noise in the 99 per-bus derivatives inflates Σ g_j² by Σ var(g_j); B is reported with that expected "
        "inflation subtracted (B_naive in bands.parquet keeps it). se(B) by the delta method.\n",
        "n* = (σ_Q / B)², σ_Q the per-sample sd of the statistic: with more than n* plain samples the MC se of Q is "
        "below the band B, so further sampling does not sharpen the answer. ∞ = no sample moved the statistic.\n",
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
        L += [f"## {name}: Q, band B by group, break-even n*\n",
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
          "ρ by +0.11 only, since ρ < 0 is not positive definite at k = 99), on the same uniforms as the base run "
          "(common random numbers; se of the paired difference), against the linear prediction ±Σ_j g_j. "
          "Linear = the derivative times Δ; the band B uses these. Statistics that no run moved are left out. "
          "Where the direct ΔQ differs from the linear one by more than a few se, B is a local slope only: "
          "a shared bias change of 0.34 sd moves total load by 0.34 Σ sd_i (MW), and ρ = 0.11 raises the "
          "total-load sd from sqrt(Σ sd_i²) to sqrt(Σ sd_i² + 0.11 ((Σ sd_i)² − Σ sd_i²)).\n"]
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
        L += ["", "Combined band with shared changes (common), linear vs from the direct runs (per group the larger "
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
          "regions move Q relative to spreading their mass like the core. B far = combined band (independent, "
          "debiased) from the far part of the derivatives alone; compare with the total B above.\n",
          "| Q | Q (se) | core (se) | far (se) | excess (se) | B all indep | B far | far / se(Q) | far / B |",
          "|---|---|---|---|---|---|---|---|---|"]
    bt = bands[(bands.model == "tcopula") & (bands.group == "all") & (bands["corr"] == "indep")].set_index("q")
    for _, row in partA.iterrows():
        L.append(f"| {row.q} | {fmt(row.Q, row.se_Q)} | {fmt(row.core, row.se_core)} | {fmt(row.far, row.se_far)} | "
                 f"{fmt(row.excess, row.se_excess)} | {fmt(bt.B[row.q], bt.se_B[row.q])} | {fmt(row.B_far)} | "
                 f"{row.far / row.se_Q if row.se_Q > 0 else np.nan:.2g} | {row.far / bt.B[row.q] if bt.B[row.q] > 0 else np.nan:.2g} |")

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
          "`bands.parquet`: model, q, group (bias, logs, rho, inv_nu, all), corr (indep, zone, common), r, B, B_naive, "
          "se_B, sigma_Q, n_star, top_bus / top_share (bus with the largest share of Σ g_j²).\n",
          "`partA.parquet`: q, Q, core, far, excess, their se, B_far (tcopula).\n",
          "`secant.parquet`: model, param, sign, q, secant (ΔQ from the direct run, se_secant), linear (±Σ g_j, se_linear), solves (OPF solves of that run).\n"]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
