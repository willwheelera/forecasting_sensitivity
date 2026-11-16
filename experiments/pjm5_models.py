"""Model problems in 1, 2 and 3 dimensions on the PJM 5-bus system (Li 2007), and checks
that they are valid and reach a useful range of prices.

One network and one operating point per case (CASES below). The base case: Solitude offers $100/MWh
instead of Li's $30, and the forecast is 800 MW, 320/220/260 MW at buses B/C/D, which puts the
$84 and $120 regions at B about 2 and 3 sd away (3-D). Li's own operating point (900 MW, 300 at
each, Li's offers) is used only to check the network. The models differ only in which
load errors are uncertain:

    1-D: load B         2-D: loads B, D         3-D: loads B, C, D

Each bus error has standard deviation STD_FRAC of the bus load. In 2-D and 3-D the errors
are equicorrelated with correlation rho in RHOS, under three error models:
  - Gaussian
  - t: Student-t marginals (nu = NU) joined by a Gaussian copula with correlation rho, so
    at rho = 0 the errors are independent t
  - t elliptical (rho = 0 only): one chi^2 scale shared by all buses, so the errors are
    uncorrelated but dependent (large errors coincide)
In 1-D there is one error, Gaussian or t. The price of interest is the LMP at bus B, a
load-only bus.

Checks:
  - the OPF reproduces Li's published 900 MW case (also in tests/test_pjm5.py)
  - region boundaries: for each region met along the equal-split line of total load, the
    gradient (w.r.t. loads B, C, D) of every quantity whose bound ends the region, i.e.
    the boundary normals; they depend on the region, not on where the forecast is
  - distances from the forecast to the boundaries of its region, in standard deviations
    of the error, at Li's point, at 800 MW split equally, and at the chosen forecast
  - an operating-point scan over total load and the share of it at bus B (3-D Gaussian):
    how many regions and which LMP_B values are reached, and how often line A-B congests
  - the regions reached: LMP vector, marginal units and binding lines, and probability
    (exact in 1-D from the breakpoints; randomised quasi-Monte Carlo in 2-D and 3-D,
    with standard errors from independent scrambles)
  - E[LMP_B], the range of LMP_B reached, and P(any load < 0)

Writes results/pjm5_models/:
  regions.parquet  one row per (dim, family, rho, region): lmp at A-E, prob, se, marginal
                   units, binding lines, hits
  maps.parquet     LMP_B and region on 1 MW grids: 1-D line, the 2-D plane (xi_B, xi_D),
                   and 3-D slices of (xi_B, xi_D) at xi_C in SLICES
  normals.parquet  one row per (region, boundary quantity): gradient w.r.t. loads B, C, D
  headroom.parquet one row per (forecast, boundary quantity, bound): MW to the bound, sd
  scan.parquet     one row per (operating point, sample): LMP_B, A-B congested
  candidate_maps.parquet  LMP_B on the 2-D plane (xi_B, xi_D) at each of CANDIDATES
  summary.md

Run:  uv run python experiments/pjm5_models.py
"""

import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import qmc

from lmpsens.dcopf import PJM5_BUSES, pjm5bus
from lmpsens.distributions import Gaussian, GaussianCopulaT, MvGaussian, MvStudentT, StudentT
from lmpsens.exact1d import find_breakpoints

# Case: offers and forecast, chosen by the environment variable PJM5_CASE (default "base").
#   base         Solitude offers $100/MWh, forecast 320/220/260 MW at B/C/D: jumps at B to $84 about
#                2 sd and $120 about 3 sd from the forecast (3-D, independent Gaussian)
#   solitude30   the earlier setup: Solitude at $30, forecast 360/220/220 MW; prices at B stay below $34
# Results of a case other than base go to results/<experiment>_<case>/.
CASES = {"base": dict(forecast=(320.0, 220.0, 260.0), gen_cost=(14.0, 15.0, 100.0, 35.0, 10.0),
                      thresholds=(25.0, 50.0, 100.0)),
         "solitude30": dict(forecast=(360.0, 220.0, 220.0), gen_cost=None, thresholds=(25.0, 30.0, 35.0))}
CASE = os.environ.get("PJM5_CASE", "base")
if CASE not in CASES:
    raise ValueError(f"PJM5_CASE={CASE!r}; expected one of {sorted(CASES)}")


def results_dir(name):
    """results/<name> for the base case, results/<name>_<case> otherwise."""
    return Path(__file__).resolve().parents[1] / "results" / (name if CASE == "base" else f"{name}_{CASE}")


def network():
    """The PJM 5-bus network with the case's offers."""
    return pjm5bus(gen_cost=CASES[CASE]["gen_cost"])


OUT = results_dir("pjm5_models")
SEED = 20261029
FORECAST = np.array([0.0, *CASES[CASE]["forecast"], 0.0])  # MW at buses A-E
LI_900 = np.array([0.0, 300.0, 300.0, 300.0, 0.0])  # Li's operating point, for the network check
PRICE_BUS = 1  # bus B
UNCERTAIN = {1: (1,), 2: (1, 3), 3: (1, 2, 3)}  # bus indices whose load error is uncertain
STD_FRAC = 0.10  # error std as a fraction of bus load
NU = 4.0
RHOS = (0.0, 0.5, 0.9)  # correlation between bus errors, 2-D and 3-D
QMC_REPS, QMC_LOG2N = 16, 13  # 16 scrambles of 2^13 points per model
GRID = np.arange(-150.0, 150.5, 1.0)  # MW, error grid for the maps
# MW, 1-D breakpoint search: from zero load at B to past the start of load shedding, so the
# exact 1-D values include the VOLL region the t model reaches (~1e-5 probability, ~0.02 $/MWh)
BP_RANGE = (-400.0, 800.0)
SLICES = (-44.0, 0.0, 44.0)  # MW, xi_C for the 3-D slices (0 and +-2 sd)
SCAN_TOTALS = (630.0, 700.0, 750.0, 800.0, 900.0)  # MW, total forecast load
SCAN_SHARES_B = (1 / 3, 0.45, 0.55)  # share of it at bus B; C and D split the rest equally
SCAN_LOG2N = 13  # Gaussian 3-D samples per scanned operating point
NORMAL_TOTALS = np.arange(565.0, 1001.0, 10.0)  # MW, equal-split loads probed (off the breakpoints)
CANDIDATES = ({"900 MW, 300/300/300 (Li)": (300.0, 300.0, 300.0),
               "800 MW, 267/267/267": (800 / 3, 800 / 3, 800 / 3),
               "800 MW, 360/220/220 (chosen)": (360.0, 220.0, 220.0)} if CASE == "solitude30" else
              {"800 MW, 360/220/220": (360.0, 220.0, 220.0),
               "800 MW, 340/220/240": (340.0, 220.0, 240.0),
               "800 MW, 320/220/260 (chosen)": (320.0, 220.0, 260.0)})  # forecast at B, C, D
GEN_NAMES = ("Alta", "Park City", "Solitude", "Sundance", "Brighton")
LINE_NAMES = ("A-B", "A-D", "A-E", "B-C", "C-D", "D-E")

lines = []


def report(s=""):
    print(s)
    lines.append(s)


def error_models(dim):
    """[(family, rho, distribution)] for the dim-D model: std STD_FRAC * load, equicorrelated
    with correlation rho."""
    std = STD_FRAC * FORECAST[list(UNCERTAIN[dim])]
    out = []
    for rho in RHOS if dim > 1 else (0.0,):
        cov = np.outer(std, std) * ((1 - rho) * np.eye(dim) + rho)
        out += [("Gaussian", rho, MvGaussian(np.zeros(dim), cov)),
                (f"t{NU:g}", rho, GaussianCopulaT(np.zeros(dim), cov, NU))]
    if dim > 1:
        out.append((f"t{NU:g} elliptical", 0.0, MvStudentT(np.zeros(dim), np.diag(std**2), NU)))
    return out


def loads(dim, xi):
    """(n, dim) errors -> (n, 5) nodal loads."""
    L = np.tile(FORECAST, (len(xi), 1))
    L[:, list(UNCERTAIN[dim])] += xi
    return L


def describe(net, load):
    """Marginal units (strictly inside their limits) and binding lines at one load, as text."""
    r = net.solve(load)
    marg = [GEN_NAMES[g] for g in range(5) if 1e-6 < r.gen[g] < net.gen_pmax[g] - 1e-6]
    bind = [LINE_NAMES[l] for l in range(6) if abs(abs(r.flow[l]) - net.flow_limit[l]) < 1e-6]
    shed = ["shed"] if r.shed.sum() > 1e-6 else []
    return " + ".join(marg + shed) or "-", " + ".join(bind) or "-"


def split(total, share_b):
    """(5,) nodal forecast with share_b of total at B and the rest split equally over C, D."""
    return np.array([0.0, share_b * total, (1 - share_b) * total / 2, (1 - share_b) * total / 2, 0.0])


def boundary_normals(net, load, h=0.05):
    """Region at `load` and the gradients w.r.t. loads (B, C, D) of every quantity whose
    bound ends it: output of each marginal unit, and flow on each limited line not at its
    limit. Within a region dispatch is affine in load, so central differences are exact."""
    jac = []
    for k in (1, 2, 3):
        e = np.zeros(5)
        e[k] = h
        a, b = net.solve(load + e), net.solve(load - e)
        jac.append(np.r_[a.gen - b.gen, a.flow - b.flow] / (2 * h))
    jac = np.array(jac).T  # (5 gens + 6 lines, 3)
    r = net.solve(load)
    marg, bind = describe(net, load)
    rows = [(GEN_NAMES[g], jac[g]) for g in range(5) if 1e-6 < r.gen[g] < net.gen_pmax[g] - 1e-6]
    rows += [(f"line {LINE_NAMES[l]}", jac[5 + l]) for l in range(6)
             if np.isfinite(net.flow_limit[l]) and abs(abs(r.flow[l]) - net.flow_limit[l]) > 1e-6]
    # a quantity fixed within the region (e.g. a unit pinned by two binding lines) never ends it
    return r.lmp[PRICE_BUS], marg, bind, [(n, g) for n, g in rows if np.abs(g).max() > 1e-6]


def headroom(net, load):
    """For each quantity that can end the region at `load`: MW to each of its bounds, and
    that distance in standard deviations of the quantity's change a_q . xi under
    uncorrelated errors of std STD_FRAC * load at B, C, D."""
    r = net.solve(load)
    sd = STD_FRAC * load[1:4]
    out = []
    for q, a in boundary_normals(net, load)[3]:
        if q.startswith("line "):
            l = LINE_NAMES.index(q[5:])
            val, lo, hi = abs(r.flow[l]), 0.0, net.flow_limit[l]
        else:
            g = GEN_NAMES.index(q)
            val, lo, hi = r.gen[g], 0.0, net.gen_pmax[g]
        s_q = np.sqrt(((a * sd) ** 2).sum())
        for bound, dist in (("lower", val - lo), ("upper", hi - val)):
            out.append(dict(quantity=q, value=val, bound=bound, mw=dist, sd_q=s_q, n_sd=dist / s_q))
    return out


def solve_lmps(net, L):
    return np.array([net.solve(l).lmp for l in L])


def region_table(net, lmp, L, weights=None):
    """Group samples by LMP vector (rounded to 1e-3 $/MWh); one row per region."""
    key = np.round(lmp, 3)
    uniq, inv, hits = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    first = np.array([np.flatnonzero(inv == r)[0] for r in range(len(uniq))])
    desc = [describe(net, L[i]) for i in first]
    df = pd.DataFrame(uniq, columns=[f"lmp_{b}" for b in PJM5_BUSES])
    df["marginal"], df["binding"], df["hits"] = [d[0] for d in desc], [d[1] for d in desc], hits
    return df, inv.ravel()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    net = network()
    rng = np.random.default_rng(SEED)
    std_b = STD_FRAC * FORECAST[PRICE_BUS]

    report("# PJM 5-bus model problems (1-D, 2-D, 3-D): definition and validity checks\n")
    r = net.solve(LI_900)
    report("## Network check against Li (2007), 900 MW case\n")
    report(f"- dispatch (MW) {np.round(r.gen, 2).tolist()}  [Li: 40, 170, 0, 116.08, 573.92]")
    report(f"- LMP ($/MWh) {np.round(r.lmp, 4).tolist()}  [Li: 15.8256, 23.6798, 26.6985, 35.0000, 10.0000]")
    report(f"- line A-B flow {r.flow[0]:.2f} MW  [Li: 379.75]")
    m, b = describe(net, LI_900)
    report(f"- marginal units: {m}; binding lines: {b}\n")

    report(f"## Network data (Li 2007, with the offers of the {CASE} case)\n")
    report("| generator | bus | cost ($/MWh) | capacity (MW) |")
    report("|---|---|---|---|")
    for g in np.argsort(net.gen_cost):
        report(f"| {GEN_NAMES[g]} | {PJM5_BUSES[net.gen_bus[g]]} | {net.gen_cost[g]:g} | {net.gen_pmax[g]:g} |")
    report(f"\nLoad shedding at VOLL {net.voll:g} $/MWh.\n")
    report("| line | reactance (p.u.) | limit (MW) |")
    report("|---|---|---|")
    for l, (i, j) in enumerate(net.lines):
        report(f"| {PJM5_BUSES[i]}-{PJM5_BUSES[j]} | {net.reactance[l]:g} | {net.flow_limit[l]:g} |")
    report()

    report("## Models\n")
    report(f"Forecast load {'/'.join(f'{x:g}' for x in FORECAST[1:4])} MW at B/C/D. Price of interest: LMP at bus {PJM5_BUSES[PRICE_BUS]}. "
           f"Error std {STD_FRAC:.0%} of bus load ({std_b:.0f} MW at B). In 2-D and 3-D the errors are "
           f"equicorrelated with rho in {list(RHOS)}. Families: Gaussian; t{NU:g} = Student-t marginals "
           f"(nu = {NU:g}) joined by a Gaussian copula with correlation rho (independent t at rho = 0); "
           f"t{NU:g} elliptical (rho = 0 only) = one chi^2 scale shared by all buses, so uncorrelated "
           "but dependent.\n")
    for dim, buses in UNCERTAIN.items():
        report(f"- {dim}-D: uncertain loads at {', '.join(PJM5_BUSES[i] for i in buses)}")

    rows, maps = [], []
    # ---- 1-D: exact region probabilities from the breakpoints, plus a QMC check
    pc = find_breakpoints(lambda x: net.solve(loads(1, np.array([[x]]))[0]).lmp, *BP_RANGE, n_grid=1201)
    report(f"\n1-D breakpoints in the load-B error (MW): {np.round(pc.breakpoints, 2).tolist()}")
    report(f"in standard deviations: {np.round(pc.breakpoints / std_b, 2).tolist()}")
    uni = {"Gaussian": Gaussian(0.0, std_b), f"t{NU:g}": StudentT(0.0, std_b * np.sqrt((NU - 2) / NU), NU)}
    mids = np.concatenate([[pc.breakpoints[0] - 1.0], 0.5 * (pc.breakpoints[:-1] + pc.breakpoints[1:]),
                           [pc.breakpoints[-1] + 1.0]])
    desc1 = [describe(net, loads(1, np.array([[x]]))[0]) for x in mids]
    for fam, d in uni.items():
        prob = pc.region_probs(d)
        for k in range(len(prob)):
            rows.append(dict(dim=1, family=fam, rho=0.0, **{f"lmp_{bb}": pc.levels[k, j] for j, bb in enumerate(PJM5_BUSES)},
                             prob=prob[k], se=0.0, marginal=desc1[k][0], binding=desc1[k][1], hits=-1, method="exact"))
    x1 = GRID
    maps.append(pd.DataFrame({"dim": 1, "xi_B": x1, "xi_D": 0.0, "xi_C": 0.0, "lmp_B": pc(x1)[:, PRICE_BUS]}))

    # ---- all dims: randomised QMC, 16 independent scrambles
    report("\nRegion probabilities: 1-D exact; all dims also by randomised QMC "
           f"({QMC_REPS} scrambles x 2^{QMC_LOG2N} points; se from the spread of the scrambles).")
    e_lmp, p_neg, corr = {}, {}, {}
    for dim in UNCERTAIN:
        for fam, rho, d in error_models(dim):
            xi = np.concatenate([d.transform(qmc.Sobol(d.n_uniform, scramble=True, seed=rng).random_base2(QMC_LOG2N))
                                 for _ in range(QMC_REPS)])
            L = loads(dim, xi)
            lmp = solve_lmps(net, L)
            tab, inv = region_table(net, lmp, L)
            rep_id = np.repeat(np.arange(QMC_REPS), 2**QMC_LOG2N)
            frac = np.zeros((QMC_REPS, len(tab)))
            np.add.at(frac, (rep_id, inv), 1.0 / 2**QMC_LOG2N)
            tab["prob"], tab["se"] = frac.mean(0), frac.std(0, ddof=1) / np.sqrt(QMC_REPS)
            tab["dim"], tab["family"], tab["rho"], tab["method"] = dim, fam, rho, "qmc"
            rows += tab.to_dict("records")
            per_rep = lmp[:, PRICE_BUS].reshape(QMC_REPS, -1).mean(1)
            e_lmp[dim, fam, rho] = (per_rep.mean(), per_rep.std(ddof=1) / np.sqrt(QMC_REPS))
            p_neg[dim, fam, rho] = (L[:, 1:4] < 0).any(1).mean()
            c = np.corrcoef(xi.T) if dim > 1 else np.ones((1, 1))
            corr[dim, fam, rho] = c[np.triu_indices(dim, 1)].mean() if dim > 1 else np.nan

    reg = pd.DataFrame(rows)
    reg.to_parquet(OUT / "regions.parquet", index=False)

    # ---- maps: 2-D plane and 3-D slices
    XB, XD = np.meshgrid(GRID, GRID, indexing="ij")
    plane = np.column_stack([XB.ravel(), XD.ravel()])
    lam = solve_lmps(net, loads(2, plane))[:, PRICE_BUS]
    maps.append(pd.DataFrame({"dim": 2, "xi_B": plane[:, 0], "xi_D": plane[:, 1], "xi_C": 0.0, "lmp_B": lam}))
    for xc in SLICES:
        xi3 = np.column_stack([plane[:, 0], np.full(len(plane), xc), plane[:, 1]])  # order B, C, D
        lam = solve_lmps(net, loads(3, xi3))[:, PRICE_BUS]
        maps.append(pd.DataFrame({"dim": 3, "xi_B": plane[:, 0], "xi_D": plane[:, 1], "xi_C": xc, "lmp_B": lam}))
    pd.concat(maps, ignore_index=True).to_parquet(OUT / "maps.parquet", index=False)

    # ---- boundary normals of the regions met along the equal split
    nrows = []
    for tot in NORMAL_TOTALS:
        lam_b, marg, bind, quantities = boundary_normals(net, split(tot, 1 / 3))
        for name, g in quantities:
            nrows.append(dict(total=tot, lmp_B=lam_b, marginal=marg, binding=bind, quantity=name,
                              d_B=g[0], d_C=g[1], d_D=g[2],
                              angle=np.degrees(np.arccos(min(1.0, abs(g.sum()) / (np.sqrt(3) * np.linalg.norm(g)))))))
    normals = pd.DataFrame(nrows)
    normals.to_parquet(OUT / "normals.parquet", index=False)

    # ---- distances to the boundaries of the forecast region at each candidate point
    hrows = []
    for name, fb in CANDIDATES.items():
        load = np.array([0.0, *fb, 0.0])
        lam_b, marg, bind, _ = boundary_normals(net, load)
        hrows += [dict(point=name, lmp_B=lam_b, marginal=marg, binding=bind, **h) for h in headroom(net, load)]
    hr = pd.DataFrame(hrows)
    hr.to_parquet(OUT / "headroom.parquet", index=False)

    # ---- operating-point scan, 3-D Gaussian, the same standard normals at every point
    z = rng.standard_normal((2**SCAN_LOG2N, 3))
    scan = []
    for tot in SCAN_TOTALS:
        for sh in SCAN_SHARES_B:
            f = split(tot, sh)
            L = np.tile(f, (len(z), 1))
            L[:, 1:4] += STD_FRAC * f[1:4] * z
            res = [net.solve(l) for l in L]
            scan.append(pd.DataFrame({"total": tot, "share_B": sh, "sample": np.arange(len(z)),
                                      "lmp_B": [r_.lmp[PRICE_BUS] for r_ in res],
                                      "ab_congested": [abs(abs(r_.flow[0]) - net.flow_limit[0]) < 1e-6 for r_ in res]}))
    scan = pd.concat(scan, ignore_index=True)
    scan.to_parquet(OUT / "scan.parquet", index=False)

    # ---- 2-D maps at the candidate operating points
    cmaps = []
    for name, (fb, fc, fd) in CANDIDATES.items():
        f = np.array([0.0, fb, fc, fd, 0.0])
        L = np.tile(f, (len(plane), 1))
        L[:, 1] += plane[:, 0]
        L[:, 3] += plane[:, 1]
        cmaps.append(pd.DataFrame({"point": name, "f_B": fb, "f_C": fc, "f_D": fd,
                                   "xi_B": plane[:, 0], "xi_D": plane[:, 1],
                                   "lmp_B": solve_lmps(net, L)[:, PRICE_BUS]}))
    pd.concat(cmaps, ignore_index=True).to_parquet(OUT / "candidate_maps.parquet", index=False)

    # ---- summary
    report("\n## Region boundaries along the equal split\n")
    report("Each region ends where one of these quantities reaches a bound. Its boundary there is the plane "
           "with normal (dB, dC, dD), the quantity's gradient w.r.t. the loads at B, C, D (MW/MW). "
           "'angle' is the angle (deg) between the normal and (1, 1, 1), the direction of total load: "
           "0 means the boundary depends on total load only.\n")
    report("| total loads (MW) | LMP_B | marginal units | binding lines | quantity | (dB, dC, dD) | angle |")
    report("|---|---|---|---|---|---|---|")
    for (lam_b, marg, bind, q), d in normals.groupby(["lmp_B", "marginal", "binding", "quantity"], sort=False):
        g = d.iloc[0]
        report(f"| {d.total.min():.0f}-{d.total.max():.0f} | {lam_b:.2f} | {marg} | {bind} | {q} | "
               f"({g.d_B:+.2f}, {g.d_C:+.2f}, {g.d_D:+.2f}) | {g.angle:.0f} |")

    report("\n## Distance from the forecast to the boundaries of its region\n")
    report("For each quantity that ends the region: its value, MW to each bound, the std of its change "
           "under the errors (std 10% of each bus load), and the distance in those stds. "
           "Bounds more than 10 sd away are omitted.\n")
    for name, d in hr.groupby("point", sort=False):
        report(f"**{name}**: LMP_B {d.lmp_B.iloc[0]:.2f}, marginal {d.marginal.iloc[0]}, "
               f"binding {d.binding.iloc[0]}\n")
        report("| quantity | value (MW) | bound | MW to bound | std of change (MW) | distance (sd) |")
        report("|---|---|---|---|---|---|")
        for h in d[d.n_sd < 10].itertuples():
            report(f"| {h.quantity} | {h.value:.2f} | {h.bound} | {h.mw:.2f} | {h.sd_q:.1f} | {h.n_sd:.1f} |")
        report()

    report("\n## Operating-point scan (3-D Gaussian, std 10% of each bus load)\n")
    report(f"{2**SCAN_LOG2N} samples per point, the same standard normals at every point. "
           "Forecast: share_B of the total at B, the rest split equally over C and D.\n")
    report("| total (MW) | B / C / D (MW) | regions with P > 1% | largest P | LMP_B over them ($/MWh) | "
           "P(A-B congested) | sd LMP_B ($/MWh) |")
    report("|---|---|---|---|---|---|---|")
    for (tot, sh), d in scan.groupby(["total", "share_B"]):
        f = split(tot, sh)
        v, c = np.unique(np.round(d.lmp_B, 2), return_counts=True)
        p_ = c / len(d)
        k = p_ > 0.01
        report(f"| {tot:.0f} | {f[1]:.0f} / {f[2]:.0f} / {f[3]:.0f} | {k.sum()} | {p_.max():.2f} | "
               f"{', '.join(f'{x:g}' for x in v[k])} | {d.ab_congested.mean():.2f} | {d.lmp_B.std():.1f} |")

    report("\n## Regions reached (LMP at B; probability under each error model)\n")
    for dim in UNCERTAIN:
        for fam, rho, _ in error_models(dim):
            d = reg[(reg.dim == dim) & (reg.family == fam) & (reg.rho == rho)].sort_values("prob", ascending=False)
            for method in ("exact", "qmc") if dim == 1 else ("qmc",):
                dm = d[d.method == method]
                report(f"### {dim}-D, {fam}, rho {rho:g}, {method}: {len(dm)} regions, "
                       f"{(dm.prob > 1e-3).sum()} with probability > 0.001\n")
                report("| LMP_B | LMP A/B/C/D/E ($/MWh) | marginal units | binding lines | probability |")
                report("|---|---|---|---|---|")
                for r_ in dm.itertuples():
                    lmps = "/".join(f"{getattr(r_, f'lmp_{bb}'):.2f}" for bb in PJM5_BUSES)
                    pr = f"{r_.prob:.4f}" + (f" ± {r_.se:.4f}" if method == "qmc" else "")
                    report(f"| {r_.lmp_B:.2f} | {lmps} | {r_.marginal} | {r_.binding} | {pr} |")
                report()
    report("## Expected LMP at B, price range reached, negative loads\n")
    report("'corr' is the sample correlation of the errors (mean over bus pairs); for the t it is "
           "slightly below the copula's rho.\n")
    report("| model | family | rho | corr | E[LMP_B] ($/MWh) | largest P | LMP_B with P > 1% | "
           "LMP_B range over regions with P > 0.001 | P(any load < 0) |")
    report("|---|---|---|---|---|---|---|---|---|")
    for (dim, fam, rho), (m_, s_) in e_lmp.items():
        d = reg[(reg.dim == dim) & (reg.family == fam) & (reg.rho == rho) & (reg.method == "qmc")]
        big = d[d.prob > 0.01].sort_values("lmp_B")
        d = d[d.prob > 1e-3]
        report(f"| {dim}-D | {fam} | {rho:g} | {'-' if dim == 1 else f'{corr[dim, fam, rho]:.2f}'} | {m_:.3f} ± {s_:.3f} | {d.prob.max():.2f} | "
               f"{', '.join(f'{x:g}' for x in np.round(big.lmp_B, 2))} | {d.lmp_B.min():.2f}-{d.lmp_B.max():.2f} | "
               f"{p_neg[dim, fam, rho]:.1e} |")
    for fam, d in uni.items():
        report(f"\n1-D exact E[LMP_B], {fam}: {pc.expectation(d)[PRICE_BUS]:.3f}")
    report(f"\nSeed {SEED}. Regions are identified by their LMP vector rounded to 0.001 $/MWh.")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
