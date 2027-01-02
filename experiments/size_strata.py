"""Inner sizes R_h and outer allocation n_h of a stratified nested run (experiments/nested.py --R-strata-from), from a finished
plain run, with no OPF solves.

Rule (per grid, from its own plain run; strata and allocation exactly as nested.strata_setup), decided 2027-01-01 (the design of
2026-12-09, design A, is kept as choose_old for comparison):
1. Strata: K equal-probability strata on s = u.z, u the combined direction of nested.strata_basis.
2. No inner target. The nested estimator subtracts the inner noise from sigma_dist^2 and the reported 5-95% range is contracted for it,
   so inner noise only widens error bars; it biases nothing. R_h and the outer sizes n_h are chosen together to reach the se targets
   (rule 3) at the least predicted wall time. Candidates: R_h = max(R_FLOOR, c m_h) rounded up to a multiple of R_STEP (mix_bus with alpha
   0.5: even n0 and n_j, as the half-sample T needs), m_h = max over the rows of the R table (rows_n: E[λ], P(shed)) of median_h(s2) / sigma_dist^2
   (s2 / R is the inner variance of Qbar; Sun, Apley and Staum 2011: the best inner size for the variance of a conditional mean is about
   1 + inner variance / outer variance, so c near 1), c in C_GRID. For each c, n in N_SEARCH (1000 to 24000, step 500) with the
   cost-aware Neyman allocation (outer_strata.strata_design's, cost R_h). Where c m_h <= R_FLOOR for every c of a range, R_h is at the floor for all of them (sizing.md says 'R_h at floor').
3. Targets: se predicted by predict_se, a simulation of the strata run on the plain draws (resample n_h draws per stratum, add the inner
   noise of size R_h and an s2 estimate from R_h samples, apply the strata run's estimator; Gaussian noise, scaled Bernoulli noise for
   the P rows; the plain s2 is taken as the true inner variance; about 6% Monte Carlo error in each se). The search simulates each c
   once at n = N_REF and scales by sqrt(N_REF / n); the choice is re-simulated at its own n_h (REPS_CHECK replicates) and n raised
   if it misses. se(E)/|E| <= SE_MEAN and se(sigma_dist)/sigma_dist <= SE_SD on every row of u
   (E[λ], P(shed), T), except that the P(...) rows' se(sigma_dist)/sigma_dist target is PSHED_SD = 10% (--pshed-sd; P(shed) is
   small, so 10% of its spread is adequate; worst se(sigma) in the tried table is in units of the 5% target, P rows scaled). Rows whose sigma_dist^2 estimate is <= 0 are left out (NaN in sizing.md).
4. Wall time: predicted strata wall = SETUP_S[case] + (solves + DRAW_SOLVES n) / rate, rate = solves per second of the plain run's nested
   loop (last 'draws i/B, N solves, T s' line of its log, same workers), else RATE[case]. Only designs under TIME_FRAC of --timeout-s
   (the strata step's timeout) are eligible. Among those meeting the targets the cheapest is taken; if none does, the one with the
   smallest worst-row shortfall max(se(E)/E / SE_MEAN, se(sigma)/sigma / SE_SD) that fits, with a WARNING; if none fits, the cheapest
   design with two WARNINGs (the strata run will likely time out).
   Per-draw cost (measured 2027-01-01, TX winter, 1 worker, B = 20 draws at R = 52 and B = 2 at R = 600, under contention: load
   average about 25, three other jobs; only the ratio matters). The per-bus mixture scans and pilots (3886 + 8000 solves, about
   1 h) are run setup, not per draw. In the nested stage the wall time is the OPF time: R = 52: 1143 s for 2600 solves, of which
   OPF 1129 s; R = 600: 1336 s for 3000 solves, OPF 1335 s. Fitting wall = a*draws + b*solves to the two runs gives b = 0.446 s
   per solve and a = -0.9 s per draw, i.e. a/b = 0 within noise. The non-solve time (inner draws, bookkeeping) is 0.5 to 0.7 s per
   draw, about 1.5 solve equivalents, so DRAW_SOLVES = 1.5, as an upper bound. (The first version assumed no per-draw cost and
   argued that this pushes R_h to the floor; the sign was backwards: a fixed cost per draw pushes R_h up, and with it so small the
   choice of R_h is nearly unaffected.)
5. Stop: if any R_h exceeds the plain run's nominal R0, both files are still written, sizing.md and stdout get a STOP line naming
   each such stratum's driving row (median s2, sigma_dist^2, R needed at c = 1), and the script exits nonzero so the job_queue chain
   skips the strata step (user, 12-09: inflated inner sizes are decided by hand).
Writes strata_sizing.json and sizing.md into the plain run directory (or --out DIR); sizing.md names the row that drives R_h in every stratum.

    uv run python experiments/size_strata.py --case texas2k --from results/texas2k_nested/mixbus_T_B2000_ml
"""
import argparse
import json
import re
import warnings
from pathlib import Path

import numpy as np

INNER_FRAC = 0.1  # choose_old only: inner sd target, fraction of sigma_dist (E[λ] and P(shed) rows)
C_GRID = (0.0, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0)  # R_h = max(R_FLOOR, c m_h)
N_SEARCH = tuple(range(1000, 24001, 500))
N_REF, REPS_REF, REPS_CHECK = 4000, 120, 300  # search: se simulated at n = N_REF and scaled by sqrt(N_REF / n); the choice is re-simulated
DRAW_SOLVES = 1.5  # fixed cost per outer draw, in solve equivalents (module docstring, rule 4)
SE_MEAN, SE_SD = 0.02, 0.05  # se targets: se(E)/|E| and se(sigma_dist)/sigma_dist
PSHED_SD = 0.10  # se(sigma_dist)/sigma_dist target of the P(...) rows (user, 2027-01-02): None = SE_SD, a number, or NaN = no target (--pshed-sd)
R_FLOOR, R_STEP = 50, 4
N_GRID = (2000, 3000, 4000)
K = 4
TIME_FRAC = 0.8  # predicted wall must stay under this fraction of the strata timeout
RATE = {"texas2k": 3.0e6 / 11950, "ny": 1400.0}  # solves/s at 6 workers when the plain log is missing (TX mixbus_T_B2000; NY job_queue)
SETUP_S = {"texas2k": 1200.0, "ny": 300.0}  # strata-run setup before the nested loop (theta0, scan, pilot, strata_setup), s


def worst_sd(se, isP):
    """Worst se(sigma_dist)/sigma_dist of se (Q, 2) in units of SE_SD: the P rows (isP (Q,)) are divided by PSHED_SD / SE_SD (a NaN
    PSHED_SD drops them), so the common target is se <= SE_SD. NaN rows carry no target."""
    f = np.ones(len(se)) if PSHED_SD is None else np.where(isP, SE_SD / PSHED_SD, 1.0)
    return np.nanmax(se[:, 1] * f) if np.isfinite(f).any() and not np.isnan(se[:, 1] * f).all() else np.nan


def noisy_draws(y, s2, Rh, R0, isP, rng):
    """Draws as a run with inner size Rh would give them, from pilot draws y (rc, m, Q) (Qbar at R0) and s2 (rc, m, Q) (inner variance of
    one sample, Qbar's is s2 / R0): returns v (rc, m, Q) = y plus noise of variance s2 (1/Rh - 1/R0) (none if Rh >= R0) and s2hat
    (rc, m, Q), the estimate of s2 from Rh samples. Gaussian rows: normal noise, s2hat = s2 (1 + sqrt(2 / (Rh - 1)) N(0, 1)). Rows
    isP (Q,) bool (probabilities): the inner samples are a scaled Bernoulli a Bern(pi) with mean p = y, variance s2, a = (s2 + p^2) / p,
    pi = p / a, so noise = sqrt(1 - Rh / R0) (a / Rh) (k - Rh pi), s2hat = a^2 k (Rh - k) / (Rh (Rh - 1)), k ~ Binomial(Rh, pi); rows
    with y <= 0 or s2 <= 0 get no noise and s2hat = s2. NaN entries stay NaN."""
    dR = max(1 / Rh - 1 / R0, 0.0)
    v = y + np.sqrt(s2 * dR) * rng.standard_normal(y.shape)
    s2h = np.maximum(s2 * (1 + np.sqrt(2 / (Rh - 1)) * rng.standard_normal(y.shape)), 0)
    if isP.any():
        yp, sp = y[..., isP], s2[..., isP]
        ok = (yp > 0) & (sp > 0)
        p, q = np.where(ok, yp, 1.0), np.where(ok, sp, 1.0)
        a = (q + p**2) / p
        pi = p / a
        k = rng.binomial(Rh, pi)
        v[..., isP] = np.where(ok, yp + np.sqrt(max(1 - Rh / R0, 0.0)) * (a / Rh) * (k - Rh * pi), yp)
        s2h[..., isP] = np.where(ok, a**2 * k * (Rh - k) / (Rh * (Rh - 1)), sp)
    return v, s2h


def estimate(v, s2h, w, Rh_d):
    """The strata run's estimates (lmpsens.outer_is.targets with the stratum weights), NaN draws of a statistic dropped and the
    weights renormalised: v, s2h (rc, n, Q) draws and their s2 estimates, w (n,) weights W_h / n_h, Rh_d (n,) inner size of each draw.
    Returns mean (rc, Q) and sigma_dist^2 (rc, Q) = weighted var - weighted mean of s2hat / Rh."""
    ok = ~np.isnan(v)
    ww = w[None, :, None] * ok
    ww = ww / ww.sum(1, keepdims=True)
    m = (ww * np.where(ok, v, 0)).sum(1)
    wvar = (ww * np.where(ok, v - m[:, None, :], 0) ** 2).sum(1) / (1 - (ww**2).sum(1))
    return m, wvar - (ww * np.where(ok, s2h, 0) / Rh_d[None, :, None]).sum(1)


def predict_se(Y, S2, h, W, nh, Rh, R0, isP=None, reps=120, seed=0):
    """Predicted relative se (Q, 2) of the stratified mean and sigma_dist of each statistic for a design with nh (K,) draws and inner
    size Rh (K,) per stratum, by simulating the strata run on the plain draws: Y (B, Q) (Qbar at R0), S2 (B, Q) (s2, inner variance
    of one sample), h (B,) strata, W (K,) stratum probabilities. Each of reps replicates resamples nh_h plain draws with replacement
    in stratum h, adds the inner noise of size Rh_h and an estimate of s2 from Rh_h samples (noisy_draws; isP (Q,) marks probability
    rows, default none), and applies the strata run's estimator (estimate). The plain s2 is taken as the true inner variance. NaN
    entries of Y are left out per statistic. Returns columns sd over replicates of the mean / |mean of Y| and of sigma_dist^2 /
    (2 sigma_dist^2), sigma_dist^2 = var(Y) - mean(S2) / R0 of the plain draws (NaN if <= 0). Monte Carlo error of the se about
    1 / sqrt(2 reps) (6% at 120); seeded, so the same draws for every design (common random numbers)."""
    rng = np.random.default_rng(seed)
    Q, nh, Rh = Y.shape[1], np.asarray(nh), np.asarray(Rh)
    isP = np.zeros(Q, bool) if isP is None else np.asarray(isP, bool)
    pools = [np.flatnonzero(h == k) for k in range(len(W))]
    w = np.repeat(np.asarray(W) / nh, nh)
    Rh_d = np.repeat(Rh, nh).astype(float)
    rc = max(1, int(4e6 / (nh.sum() * Q)))
    ms, ss2 = [], []
    for lo in range(0, reps, rc):
        r = min(rc, reps - lo)
        vs, s2s = [], []
        for k in range(len(W)):  # K strata; replicates, draws and statistics are vectorised
            idx = pools[k][rng.integers(0, len(pools[k]), (r, nh[k]))]
            v, s2h = noisy_draws(Y[idx], S2[idx], int(Rh[k]), R0, isP, rng)
            vs.append(v), s2s.append(s2h)
        m, sg = estimate(np.concatenate(vs, 1), np.concatenate(s2s, 1), w, Rh_d)
        ms.append(m), ss2.append(sg)
    ms, ss2 = np.concatenate(ms), np.concatenate(ss2)
    sig2 = np.nanvar(Y, 0, ddof=1) - np.nanmean(S2, 0) / R0
    sig2 = np.where(sig2 > 0, sig2, np.nan)  # no outer spread above the inner noise: no sigma_dist target for the row
    return np.column_stack([ms.std(0, ddof=1) / np.abs(np.nanmean(Y, 0)), ss2.std(0, ddof=1) / (2 * sig2)])


def inner_parts(Y, S2, h, R0, K):
    """med (Q, K) median s2 per statistic and stratum, sig2 (Q,) sigma_dist^2 = var(Y) - mean(S2) / R0 (NaN if <= 0)."""
    sig2 = np.nanvar(Y, 0, ddof=1) - np.nanmean(S2, 0) / R0
    med = np.column_stack([np.nanmedian(S2[h == k], 0) for k in range(K)])
    return med, np.where(sig2 > 0, sig2, np.nan)


def inner_R(Y, S2, h, R0, K, frac=INNER_FRAC):
    """(Q, K) inner size per statistic and stratum at which the median inner sd sqrt(s2 / R) of the stratum's draws is frac sigma_dist,
    R = median_h(s2) / (frac sigma)^2, sigma^2 = var(Y) - mean(S2) / R0 (Y, S2 (B, Q), h (B,)); NaN for rows with sigma^2 <= 0."""
    med, sig2 = inner_parts(Y, S2, h, R0, K)
    return med / (frac**2 * sig2[:, None])


def driver_rows(R_rows, med, sig2, rows_n):
    """Per stratum, the row driving R_h (argmax over rows of R_rows (Q, K)): list of dict(row, R, med, sig2); row None if all NaN."""
    out = []
    for k in range(R_rows.shape[1]):
        col = R_rows[:, k]
        if np.all(np.isnan(col)):
            out.append(dict(row=None, R=np.nan, med=np.nan, sig2=np.nan))
            continue
        i = int(np.nanargmax(col))
        out.append(dict(row=rows_n[i], R=float(col[i]), med=float(med[i, k]), sig2=float(sig2[i])))
    return out


def stop_line(Rh, R0, drivers):
    """The STOP line if any R_h (K,) exceeds R0 (rule 5), else None."""
    bad = np.flatnonzero(np.asarray(Rh) > R0)
    if not len(bad):
        return None
    parts = [f"h{k}: R_h {Rh[k]} from {drivers[k]['row']} (median s2 {drivers[k]['med']:.4g}, sigma_dist^2 {drivers[k]['sig2']:.4g}, "
             f"R needed {drivers[k]['R']:.0f})" for k in bad]
    return f"STOP: size_strata: R_h > plain R0 = {R0} in " + "; ".join(parts) + ". Strata step not started; decide the design by hand."


def write_outputs(d, out, md, stop):
    """Write strata_sizing.json and sizing.md into d; then, if stop (str), print it and exit with status 2."""
    import sys
    (Path(d) / "strata_sizing.json").write_text(json.dumps(out, indent=1, ensure_ascii=False))
    (Path(d) / "sizing.md").write_text("\n".join(md))
    if stop:
        print(stop, flush=True)
        sys.exit(2)


def round_R(R, floor=R_FLOOR, step=R_STEP):
    """Inner sizes (K,): at least floor, rounded up to a multiple of step."""
    return (np.ceil(np.maximum(R, floor) / step) * step).astype(int)


def plain_arrays(per, rows):
    """Y (B, Q) Qbar and S2 (B, Q) s2 of the statistics rows, draws in order, and the plain run's R0 (one nominal R)."""
    piv = per.pivot(index="draw", columns="q", values=["Qbar", "s2"]).sort_index()
    R0 = per.R.unique()
    assert len(R0) == 1, "size_strata: the plain run must have one nominal R"
    return piv["Qbar"][rows].to_numpy(), piv["s2"][rows].to_numpy(), int(R0[0])


def fit_time(n_grid, met, wall, limit):
    """Rule 4: n (from n_grid, ascending) and the WARNING lines. met (len,) bool se targets met, wall (len,) predicted wall s,
    limit = TIME_FRAC timeout. The smallest n meeting the targets (else the largest n), unless its wall exceeds limit: then the
    largest n with wall <= limit, else the smallest n."""
    n_grid, met, wall = np.asarray(n_grid), np.asarray(met, bool), np.asarray(wall, float)
    i = int(np.argmax(met)) if met.any() else len(n_grid) - 1
    if wall[i] <= limit:
        return int(n_grid[i]), []
    warn = [f"WARNING: size_strata: n {n_grid[i]} predicts {wall[i] / 3600:.2f} h, over {limit / 3600:.2f} h "
            f"({TIME_FRAC:g} of the strata timeout); taking the largest n that fits"]
    ok = np.flatnonzero(wall <= limit)
    if len(ok):
        return int(n_grid[ok[-1]]), warn
    return int(n_grid[0]), warn + [f"WARNING: size_strata: no n of {n_grid.tolist()} fits ({wall[0] / 3600:.2f} h at n {n_grid[0]}); "
                                   "using it, the strata run will likely hit its timeout"]


def plain_rate(d, case, log=None):
    """Solves per second of the plain run in directory d: from the last 'draws i/B, N solves, T s' line of its log (default d.parent /
    (d.name + '.log'); the cluster's slurm output via --log), else RATE[case]. Returns (rate, source)."""
    log = Path(log) if log else Path(d).parent / f"{Path(d).name}.log"
    if log.exists():
        hits = re.findall(r"draws \d+/\d+, (\d+) solves, ([\d.]+) s", log.read_text())
        if hits and float(hits[-1][1]) > 0:
            return int(hits[-1][0]) / float(hits[-1][1]), str(log)
    return RATE[case], "RATE constant"


def choose_old(per, z, u, rows_u, rows_n, K=K, n_grid=N_GRID, wall_of=None, limit=np.inf):
    """The rule of 2026-12-09 as it was (inner target INNER_FRAC on the E[λ] and P(shed) rows; n from N_GRID; se now from the simulated predict_se) on the plain run per (latent z (B, D), direction u (D,)); wall_of(nh, Rh) predicted wall s,
    limit = TIME_FRAC timeout (rule 4). Returns dict(Rh, n, nh, W, cuts, met, R_rows (len(rows_n), K) inner sizes by row, se
    (len(rows_u), 2) at the choice, tried [(n, nh, worst se(E), worst se(sigma), wall s)], warn lines)."""
    from scipy import stats
    from experiments import outer_strata as es
    from lmpsens import outer_strata as os_
    h = os_.strata_of(z @ u, stats.norm.ppf(np.arange(1, K) / K))
    Yn, S2n, R0 = plain_arrays(per, rows_n)
    med, sig2 = inner_parts(Yn, S2n, h, R0, K)
    R_rows = med / (INNER_FRAC**2 * sig2[:, None])
    Rh = round_R(np.nanmax(R_rows, 0))  # every row of rows_n (E[λ], P(shed)) sets R_h, as on 2026-12-09
    Y, S2, _ = plain_arrays(per, rows_u)
    isP = np.array([q.startswith("P(") for q in rows_u])
    wall_of = wall_of or (lambda nh, Rh: 0.0)
    des, tried, mets = [], [], []
    for n in n_grid:  # every n: rule 4 may need a smaller or larger one than rule 3
        cuts, W, nh, _ = es.strata_design(per, z, u, K, n, Rh, rows_n, floor=min(50, n // (2 * K)))
        se = predict_se(Y, S2, h, W, nh, Rh, R0, isP)
        mets.append(bool(np.nanmax(se[:, 0]) <= SE_MEAN and worst_sd(se, isP) <= SE_SD))  # NaN rows (no spread) carry no target
        des.append((cuts, W, nh, se))
        tried.append((n, nh.tolist(), float(np.nanmax(se[:, 0])), float(worst_sd(se, isP)), float(wall_of(nh, Rh))))
    if not any(mets):
        warnings.warn(f"size_strata: se targets not met at n = {n_grid[-1]}")
    n, warn = fit_time(n_grid, mets, [t[4] for t in tried], limit)
    j = list(n_grid).index(n)
    cuts, W, nh, se = des[j]
    drv = driver_rows(R_rows, med, sig2, rows_n)
    return dict(Rh=Rh, n=n, nh=nh, W=W, cuts=cuts, met=mets[j], R_rows=R_rows, drivers=drv, stop=stop_line(Rh, R0, drv),
                se=se, tried=tried, R0=R0, warn=warn,
                wall=tried[j][4])


def neyman_nh(W, share, n, Rh):
    """Cost-aware Neyman allocation n_h (K,) of n draws (outer_strata.strata_design's), stratum probabilities W (K,), sd shares (K,), inner sizes Rh (K,)."""
    from lmpsens import outer_strata as os_
    return os_.neyman(W, share, int(n), cost=np.asarray(Rh, float), floor=min(50, int(n) // (2 * len(W))))


def design_table(per, z, u, K, c_grid, n_grid, Rh_of, rows_n, rows_u, h, Y, S2, R0, wall_of):
    """Every (c, n) candidate: arrays over (len(c_grid), len(n_grid)) of worst se(E)/|E|, worst se(sigma)/sigma, predicted wall s, with
    the (len(c_grid), K) inner sizes, the (len(c_grid), len(n_grid), K) allocations n_h, (K,) stratum probabilities W, cuts and the
    (K,) sd shares. The se of each c is simulated once (predict_se) at n = N_REF and scaled by sqrt(N_REF / n): the se of the mean and of
    sigma_dist^2 of a stratified sample fall as 1 / sqrt(n) at fixed allocation shares (the floor on n_h makes small n only approximate;
    choose re-simulates the choice)."""
    from experiments import outer_strata as es
    cuts, W, _, S = es.strata_design(per, z, u, K, 1, np.ones(K), rows_n)
    share = (S / S.sum(1, keepdims=True)).mean(0)
    isP = np.array([q.startswith("P(") for q in rows_u])
    C, N = len(c_grid), len(n_grid)
    Rh = np.array([Rh_of(c) for c in c_grid])
    nh = np.empty((C, N, K), int)
    wE, wS, wall = np.empty((C, N)), np.empty((C, N)), np.empty((C, N))
    for i in range(C):
        se = predict_se(Y, S2, h, W, neyman_nh(W, share, N_REF, Rh[i]), Rh[i], R0, isP, REPS_REF)
        for j, n in enumerate(n_grid):
            nh[i, j] = neyman_nh(W, share, n, Rh[i])
            wE[i, j], wS[i, j] = np.nanmax(se[:, 0]) * np.sqrt(N_REF / n), worst_sd(se, isP) * np.sqrt(N_REF / n)
            wall[i, j] = wall_of(nh[i, j], Rh[i])
    return Rh, nh, wE, wS, wall, W, cuts, share


def pick_design(wE, wS, wall, limit):
    """Rule 3 and 4 on (C, N) arrays: (i, j, met, warn lines). The cheapest (c, n) meeting both targets within limit; else the one
    fitting limit with the smallest worst-row shortfall max(wE / SE_MEAN, wS / SE_SD) (WARNING); else the cheapest overall (two WARNINGs)."""
    met, fit = (wE <= SE_MEAN) & (wS <= SE_SD), wall <= limit
    if (met & fit).any():
        i, j = np.unravel_index(np.argmin(np.where(met & fit, wall, np.inf)), wall.shape)
        return int(i), int(j), True, []
    short = np.maximum(wE / SE_MEAN, wS / SE_SD)
    if fit.any():
        i, j = np.unravel_index(np.argmin(np.where(fit, short, np.inf)), wall.shape)
        return int(i), int(j), False, [f"WARNING: size_strata: no design meets the se targets within {limit / 3600:.2f} h "
                                       f"({TIME_FRAC:g} of the strata timeout); taking the smallest worst-row shortfall that fits"]
    i, j = np.unravel_index(np.argmin(wall), wall.shape)
    return int(i), int(j), bool(met[i, j]), [f"WARNING: size_strata: no design fits {limit / 3600:.2f} h (cheapest {wall[i, j] / 3600:.2f} h); "
                                              "taking the cheapest, the strata run will likely hit its timeout",
                                              "WARNING: size_strata: se targets not met" if not met[i, j] else "WARNING: size_strata: over the time limit"]


def choose(per, z, u, rows_u, rows_n, K=K, n_grid=N_SEARCH, c_grid=C_GRID, wall_of=None, limit=np.inf):
    """The rule of the module docstring on the plain run per (latent z (B, D), direction u (D,)); wall_of(nh, Rh) predicted wall s,
    limit = TIME_FRAC timeout. The picked (c, n) is re-simulated at its own n_h (REPS_CHECK replicates, another seed); if it misses
    the targets, n moves to the smallest grid n >= n (worst shortfall)^2 that fits limit, up to 3 times, with a WARNING if still
    unmet. Returns dict(Rh, n, nh, W, cuts, met, c, m (K,), R_rows (len(rows_n), K) sizes at c = 1 by row, se (len(rows_u), 2) at the
    choice (the re-simulation), tried [(c, Rh, n, nh, worst se(E), worst se(sigma), wall s) the best n of each c], drivers, stop, warn, wall)."""
    from scipy import stats
    from lmpsens import outer_strata as os_
    h = os_.strata_of(z @ u, stats.norm.ppf(np.arange(1, K) / K))
    Yn, S2n, R0 = plain_arrays(per, rows_n)
    med, sig2 = inner_parts(Yn, S2n, h, R0, K)
    R_rows = med / sig2[:, None]
    m = np.nanmax(R_rows, 0)
    Y, S2, _ = plain_arrays(per, rows_u)
    isP = np.array([q.startswith("P(") for q in rows_u])
    wall_of = wall_of or (lambda nh, Rh: 0.0)
    Rh, nh, wE, wS, wall, W, cuts, share = design_table(per, z, u, K, c_grid, n_grid, lambda c: round_R(c * m), rows_n, rows_u, h, Y, S2, R0, wall_of)
    i, j, met, warn = pick_design(wE, wS, wall, limit)
    ok = (wE <= SE_MEAN) & (wS <= SE_SD) & (wall <= limit)
    short = np.maximum(wE / SE_MEAN, wS / SE_SD)
    best = [int(np.argmin(np.where(ok[a], wall[a], np.inf))) if ok[a].any() else int(np.argmin(short[a])) for a in range(len(c_grid))]
    tried = [(c_grid[a], Rh[a].tolist(), int(n_grid[best[a]]), nh[a, best[a]].tolist(), float(wE[a, best[a]]), float(wS[a, best[a]]),
              float(wall[a, best[a]])) for a in range(len(c_grid))]
    n, nh_j = int(n_grid[j]), nh[i, j]
    for it in range(4):  # check the choice at its own n_h; at most 3 corrections
        se = predict_se(Y, S2, h, W, nh_j, Rh[i], R0, isP, REPS_CHECK, seed=1)
        sf = max(np.nanmax(se[:, 0]) / SE_MEAN, worst_sd(se, isP) / SE_SD)
        if sf <= 1 or it == 3:
            break
        n_new = next((int(x) for x in n_grid if x >= n * sf**2), None)  # the se falls as 1 / sqrt(n)
        nh_new = neyman_nh(W, share, n_new, Rh[i]) if n_new else None
        if n_new is None or wall_of(nh_new, Rh[i]) > limit:
            break
        n, nh_j = n_new, nh_new
    met = bool(sf <= 1)
    if not met:
        warnings.warn("size_strata: se targets not met")
        warn = warn + [f"WARNING: size_strata: re-simulated se at n {n} is {sf:.2f} times the targets (worst row)"]
    elif wall_of(nh_j, Rh[i]) <= limit:
        warn = []
    drv = driver_rows(R_rows, med, sig2, rows_n)
    return dict(Rh=Rh[i], n=n, nh=nh_j, W=W, cuts=cuts, met=met, c=c_grid[i], m=m, R_rows=R_rows, drivers=drv,
                stop=stop_line(Rh[i], R0, drv), se=se, tried=tried, R0=R0, warn=warn, wall=float(wall_of(nh_j, Rh[i])))


def run_meta(d):
    """Seed and family of the plain run in directory d, read back from its summary.md."""
    txt = (Path(d) / "summary.md").read_text()
    return int(re.search(r"seed (\d+) \(np.random.default_rng\)", txt).group(1)), re.search(r"Family (\w+);", txt).group(1)


def c_label(c, m):
    """'R_h at floor' where R_FLOOR decides R_h in every stratum (c m_h <= R_FLOOR, m (K,) or None), else c."""
    return "R_h at floor" if m is not None and np.all(c * np.asarray(m) <= R_FLOOR) else f"c {c:g}"


def sizing_md(case, d, res, rows_u, rows_n, ratio):
    """Lines of sizing.md: the rule, the choice, the best n for each c, inner sizes by row at c = 1, the predicted se at the choice."""
    L = [f"# Stratum sizing for {case}, from {d}", "",
         f"Rule (experiments/size_strata.py, 2027-01-01): K = {K} equal-probability strata on s = u.z; no inner target; R_h = max({R_FLOOR}, c m_h) "
         f"rounded up to a multiple of {R_STEP}, m_h = largest over all rows of u of median s2 / sigma_dist^2 in stratum h, c in {list(C_GRID)}; n in "
         f"{N_SEARCH[0]} to {N_SEARCH[-1]} step {N_SEARCH[1] - N_SEARCH[0]} with cost-aware Neyman n_h. Cheapest (c, n) within {TIME_FRAC:g} of the timeout "
         f"whose simulated se(E)/|E| <= {SE_MEAN:.0%} and se(sigma_dist)/sigma_dist <= {SE_SD:.0%} on every row of u ({PSHED_SD:.0%} on the P rows). Plain run: nominal R0 = "
         f"{res['R0']}, {ratio:g} solves per unit R.", "",
         f"**Chosen: {c_label(res['c'], res.get('m'))}, R_h {res['Rh'].tolist()}, n {res['n']}, n_h {res['nh'].tolist()}, about {res['solves']:.3g} nested solves; "
         f"targets {'met' if res['met'] else 'NOT met'}; predicted wall {res['wall'] / 3600:.2f} h ({res['rate']:.0f} solves/s from "
         f"{res['rate_src']}, plus {res['setup']:.0f} s setup; strata timeout {res['timeout']:.0f} s, limit {TIME_FRAC:g} of it).**", ""]
    if res.get("old"):
        o = res["old"]
        L += [f"Old rule (inner sd 0.1 sigma_dist, n of {list(N_GRID)}): R_h {o['Rh'].tolist()}, n {o['n']}, n_h {o['nh'].tolist()}, "
              f"{o['solves']:.3g} solves, predicted wall {o['wall'] / 3600:.2f} h, targets {'met' if o['met'] else 'NOT met'}.", ""]
    L += ([f"**{res['stop']}**", ""] if res.get("stop") else []) + [f"**{w}**" for w in res["warn"]] + ([""] if res["warn"] else [])
    L += ["| stratum | R_h | driving row | R at c = 1 |", "|---|---|---|---|"]
    L += [f"| h{k} | {res['Rh'][k]} | {dv['row']} | {dv['R']:.0f} |" for k, dv in enumerate(res["drivers"])] + [""]
    L += ["| row | " + " | ".join(f"R at c = 1, h{k}" for k in range(K)) + " |", "|---|" + "---|" * K]
    L += [f"| {q} | " + " | ".join(f"{r:.0f}" for r in res["R_rows"][i]) + " |" for i, q in enumerate(rows_n)]
    L += ["", "| design | R_h | best n | n_h | worst se(E)/E | worst se(sigma)/sigma (P rows in units of the 5% target) | solves | wall h |", "|---|---|---|---|---|---|---|---|"]
    seen = set()
    tried = [t for t in res["tried"] if not (str((t[1], t[2], t[3])) in seen or seen.add(str((t[1], t[2], t[3]))))]  # one row per distinct design (c values at the floor coincide)
    L += [f"| {c_label(c, res.get('m'))} | {Rh} | {n} | {nh} | {a:.2%} | {b:.2%} | {ratio * np.dot(nh, Rh):.3g} | {t / 3600:.2f} |" for c, Rh, n, nh, a, b, t in tried]
    L += ["", "| row | se(E)/E | se(sigma)/sigma |", "|---|---|---|"]
    L += [f"| {q} | {a:.2%} | {b:.2%} |" for q, (a, b) in zip(rows_u, res["se"])]
    return L + [""]


def main(argv=None):
    global PSHED_SD
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--case", choices=("ny", "texas2k"), required=True)
    ap.add_argument("--from", dest="plain", required=True, help="finished plain run directory (nested.parquet, summary.md)")
    ap.add_argument("--out", default=None, help="directory for strata_sizing.json and sizing.md (default: the plain run directory)")
    ap.add_argument("--pshed-sd", type=float, default=PSHED_SD, help="se(sigma_dist)/sigma_dist target of the P(...) rows (default 10%%, relative to sigma_dist; the price rows keep 5%%); nan = no target")
    ap.add_argument("--timeout-s", type=float, default=21600, help="the strata step's timeout, s (rule 4)")
    ap.add_argument("--corr-pairs", default=None, help="as experiments/nested.py (default: the case's; 'none' = independent)")
    ap.add_argument("--log", default=None, help="the plain run's log with its 'draws i/B, N solves, T s' lines (default <dir>.log; the cluster's results/slurm/*.out)")
    ap.add_argument("--season", choices=("summer", "winter"), default="summer", help="season of the plain run (its zone fits, load level and commitment)")
    ap.add_argument("--scarcity", default=None, choices=(None, "iso"), help="price model of the plain run, as experiments/nested.py (reserve curve name)")
    ap.add_argument("--fast-start-mw", type=float, default=None, help="as experiments/nested.py: quick-start MW of the plain run's price model")
    args = ap.parse_args(argv)
    PSHED_SD = args.pshed_sd
    from experiments import grid_cases as gc
    from experiments import nested
    gc.set_season(args.season)
    d = Path(args.plain)
    if args.out:
        Path(args.out).mkdir(parents=True, exist_ok=True)
    seed, family = run_meta(d)
    spec = gc.CASES[args.case]
    c, net, zone_all = gc.load_network(args.case, args.scarcity or None, args.fast_start_mw or None)
    m, rc, _, _ = nested.band_setup(args.case, family, c, zone_all)
    cps = spec.get("corr_pairs", "") if args.corr_pairs is None else args.corr_pairs
    if cps and cps != "none":
        nested.corr_pairs_setup(rc, spec, cps)
    import pandas as pd
    per0 = pd.read_parquet(d / "nested.parquet", columns=["q"])
    e_rows = [q for q in dict.fromkeys(per0.q) if re.fullmatch(r"E\[λ\d+\]", q)]
    b = nested.strata_basis(d, m, rc, seed, e_rows)
    per = b["per"]
    ratio = float((per.n_inner / per.R).iloc[0]) if "n_inner" in per and per.n_inner.notna().any() else 1.0
    rate, src = plain_rate(d, args.case, args.log)
    setup = SETUP_S[args.case]
    wall_of = lambda nh, Rh: setup + (ratio * float(nh @ Rh) + DRAW_SOLVES * float(np.sum(nh))) / rate
    res = choose(per, b["z"], b["u"], b["rows_u"], b["rows_n"], wall_of=wall_of, limit=TIME_FRAC * args.timeout_s)
    old = choose_old(per, b["z"], b["u"], b["rows_u"], b["rows_n"], wall_of=wall_of, limit=TIME_FRAC * args.timeout_s)
    for r_ in (res, old):
        r_["solves"] = ratio * float(r_["nh"] @ r_["Rh"])
    from scipy import stats
    Yu, S2u, R0_ = plain_arrays(per, b["rows_u"])
    isPu = np.array([q.startswith("P(") for q in b["rows_u"]])
    hu = np.zeros(len(Yu), int)
    plain_se = predict_se(Yu, S2u, hu, np.ones(1), np.array([len(Yu)]), np.array([R0_]), R0_, isPu, REPS_CHECK, seed=1)  # the plain run alone: one stratum, B draws at R0
    for r_ in (res, old):  # P rows, simulated at the design's own n_h (P(shed) is the first P row)
        hh = __import__("lmpsens.outer_strata", fromlist=["x"]).strata_of(b["z"] @ b["u"], stats.norm.ppf(np.arange(1, K) / K))
        r_["se_P"] = predict_se(Yu, S2u, hh, r_["W"], r_["nh"], r_["Rh"], R0_, isPu, REPS_CHECK, seed=1)[isPu][0]
    res.update(rate=rate, rate_src=src, setup=setup, timeout=args.timeout_s, old=old)
    out = dict(case=args.case, seed=seed, family=family, corr_pairs=cps, plain=str(d), K=K, n=int(res["n"]), Rh=res["Rh"].tolist(),
               nh=res["nh"].tolist(), W=res["W"].tolist(), met=res["met"], solves=res["solves"], R0=res["R0"], c=res["c"],
               wall_s=res["wall"], rate=rate, timeout_s=args.timeout_s, warn=res["warn"],
               se=dict(zip(b["rows_u"], res["se"].tolist())), rule=dict(c_grid=list(C_GRID), n_search=[N_SEARCH[0], N_SEARCH[-1], N_SEARCH[1] - N_SEARCH[0]],
                                                                        se_mean=SE_MEAN, se_sd=SE_SD, R_floor=R_FLOOR, R_step=R_STEP,
                                                                        time_frac=TIME_FRAC, draw_solves=DRAW_SOLVES),
               plain_se_P=plain_se[isPu][0].tolist(), se_P=res["se_P"].tolist(), old_se_P=old["se_P"].tolist(), pshed_sd=args.pshed_sd,
               old=dict(Rh=old["Rh"].tolist(), n=old["n"], nh=old["nh"].tolist(), solves=old["solves"], wall_s=old["wall"], met=old["met"]))
    out.update(drivers=res["drivers"], stop=res["stop"])
    for w in res["warn"]:
        print(w, flush=True)
    print(f"size_strata {args.case}: c {res['c']:g}, R_h {out['Rh']}, n {out['n']}, n_h {out['nh']}, {out['solves']:.3g} solves, predicted wall "
          f"{res['wall'] / 3600:.2f} h at {rate:.0f} solves/s ({src}) + {setup:.0f} s setup (timeout {args.timeout_s / 3600:.1f} h); "
          f"targets {'met' if out['met'] else 'NOT met'}; worst se(E)/E {np.nanmax(res['se'][:, 0]):.2%} ({b['rows_u'][int(np.nanargmax(res['se'][:, 0]))]}), "
          f"se(sigma)/sigma {np.nanmax(res['se'][:, 1]):.2%} ({b['rows_u'][int(np.nanargmax(res['se'][:, 1]))]}); old rule R_h {old['Rh'].tolist()}, "
          f"n {old['n']}, {old['solves']:.3g} solves, wall {old['wall'] / 3600:.2f} h; "
          f"first P row: plain run alone se(E)/E {plain_se[isPu][0][0]:.2%} se(sigma)/sigma {plain_se[isPu][0][1]:.2%}, this design {res['se_P'][0]:.2%} / {res['se_P'][1]:.2%}, "
          f"old design {old['se_P'][0]:.2%} / {old['se_P'][1]:.2%}", flush=True)
    write_outputs(Path(args.out) if args.out else d, out, sizing_md(args.case, d, res, b["rows_u"], b["rows_n"], ratio), res["stop"])
    return out


if __name__ == "__main__":
    main()
