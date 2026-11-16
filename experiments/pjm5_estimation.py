"""Price risk under estimation error: the parameters' sensitivities on a common scale, PJM 5-bus 1-D to 3-D.

The derivatives of experiments/pjm5_risk.py (E, P(LMP_B > c), expected excess, CVaR) are per MW, per
unit log s, per unit rho, per degree of freedom. Each parameter is given a reference size: the standard
error with which it would be estimated from n days of errors (one independent draw per day) by maximum
likelihood within the model, Delta theta_j = sqrt((I^-1)_jj / n), I the Fisher information of one
observation (lmpsens.estimators.fisher_information, by sampling the model's scores). Then, for each
quantity Q with gradient g,
  contribution of j   |g_j| Delta theta_j             in the units of Q
  total               sqrt(g^T I^-1 g / n)            the delta-method sd of Q from estimating every parameter
Both shrink as 1/sqrt(n). For comparison, a misspecification marker: the change in Q from a bias of
BIAS_SD standard deviations at every uncertain bus at once (hodge2013: NYISO day-ahead bias -447 MW on
sigma 665 MW).

Simulation check (synthetic data): for FIT models, n days are drawn from the model (seeded), theta is
fitted by maximum likelihood (L-BFGS-B on the exact log-density), N_FIT times per n. The spread of the
fitted values is compared with Delta theta, and the spread of g . (theta_hat - theta_0) with the total
above (a linear propagation, testing the parameter estimates, not the curvature of Q in theta).

Run experiments/pjm5_risk.py first. Writes results/pjm5_estimation/:
  fisher.parquet   one row per (dim, model, i, j): I_ij and its se
  scale.parquet    one row per (dim, model, quantity, n, param): |g_j| Delta theta_j, and 'total'
  groups.parquet   one row per (dim, model, quantity, n, group): Q, and the sd of Q from estimating a group of
                   parameters, sqrt(g_J (I^-1)_JJ g_J / n) (the other parameters estimated too, not held fixed)
  fits.parquet     one row per (model, n, rep): fitted theta
  summary.md

Run:  uv run python experiments/pjm5_estimation.py [--workers N]
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")  # before numpy loads

import argparse
import multiprocessing
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.optimize

from experiments import default_workers
from experiments import pjm5_flux as fx
from experiments import pjm5_models as pm
from experiments import pjm5_risk as pr
from lmpsens.estimators import fisher_information

OUT = pm.results_dir("pjm5_estimation")
SEED = 202611031
N_FISHER = 2**18  # samples per Fisher information
N_DAYS = (30, 90, 365)
N_MAIN = 90  # days in the main table
BIAS_SD = 0.67  # misspecification marker: bias in sds at every uncertain bus
FIT = [(3, "Gaussian, rho 0.5"), (3, "t4, rho 0.5")]
N_FIT = 200  # fits per model and n
BOUNDS = {"log_s": (-3.0, 3.0), "rho": (-0.45, 0.99), "nu": (2.1, 200.0)}  # bias: unbounded
QUANTITIES_CHECKED = ("E", f"P(>{max(pr.THRESHOLDS):g})", f"excess>{max(pr.THRESHOLDS):g}", "CVaR0.99")
NU_GAUSS = 20.0  # fitted nu above this: effectively Gaussian
GROUPS = {"bias": ("bias_B", "bias_C", "bias_D"), "log_s": ("log_s",), "rho": ("rho",), "nu": ("nu",),
          "all": tuple(pr.PARAMS)}  # parameter groups of the sensitivity matrix
TAIL_DIM = 3  # the tail-index sweep (rho = 0) is reported in this dimension

lines = []


def report(s=""):
    print(s)
    lines.append(s)


def builder(dim, label):
    """(build, theta_0, names) for the full pjm5_flux parametrisation of a model."""
    _, std, _ = fx.setup(dim)
    for fam, rho, build, th0, names, _ in fx.models(dim, std):
        if f"{fam}, rho {rho:g}" == label:
            return build, th0, names
    raise KeyError(label)


def fit(dim, label, n, rep):
    """theta_hat from n draws of the model: maximum likelihood, started at theta_0."""
    build, th0, names = builder(dim, label)
    x = build(th0).sample(n, np.random.default_rng([SEED, dim, zlib.crc32(label.encode()), n, rep]))
    nll = lambda th: -build(th).logpdf(x).sum()  # noqa: E731
    bounds = [BOUNDS.get(p, (None, None)) for p in names]
    return scipy.optimize.minimize(nll, th0, method="L-BFGS-B", bounds=bounds).x


def fishers():
    rows, out = [], {}
    for d in pr.DIMS:
        for label, fam, rho, dist, tan, names in pr.model_list(d):
            I, se = fisher_information(dist, tan, N_FISHER, np.random.default_rng([SEED, d, zlib.crc32(label.encode())]))
            out[d, label] = I
            rows += [dict(dim=d, model=label, i=a, j=b, value=I[i, j], se=se[i, j])
                     for i, a in enumerate(names) for j, b in enumerate(names)]
    return out, pd.DataFrame(rows)


def group_sd(g, Ii, names, n):
    """{group: sqrt(g_J (I^-1)_JJ g_J / n)} over GROUPS present in names: the sd of a quantity with gradient
    g (P,) from the estimation error of the group's parameters J, Ii (P, P) the inverse Fisher information."""
    out = {}
    for grp, ps in GROUPS.items():
        j = [names.index(p) for p in ps if p in names]
        if j:
            out[grp] = np.sqrt(max(g[j] @ Ii[np.ix_(j, j)] @ g[j], 0.0) / n)
    return out


def tail_models():
    """Labels of the rho = 0 Gaussian and t copula models in TAIL_DIM, from light to heavy tails, with nu (inf: Gaussian)."""
    out = [(label, np.inf if fam == "Gaussian" else float(fam[1:])) for label, fam, rho, *_ in pr.model_list(TAIL_DIM)
           if rho == 0 and "elliptical" not in fam]
    return sorted(out, key=lambda m: -m[1])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--workers", type=int, default=default_workers())
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    est = pr.estimates()
    fis, fdf = fishers()
    fdf.to_parquet(OUT / "fisher.parquet", index=False)

    report("# Price risk under estimation error (PJM 5-bus)\n")
    report(f"Gradients from results/pjm5_risk (every saved block). Each parameter's reference size is its maximum-"
           f"likelihood standard error from n days of errors, sqrt((I^-1)_jj / n), I the Fisher information of one "
           f"day's error ({N_FISHER} samples of the model's scores). Main tables at n = {N_MAIN}; every entry scales "
           "as 1/sqrt(n).\n")
    report("## How to read this\n")
    report("- **Reference sizes**: the standard error of each fitted parameter, in its own units: MW for a bias, "
           "log units for the spread (0.1 is about 10%), correlation units for rho, degrees of freedom for nu.")
    report("- **Contribution of a parameter** to a quantity Q: |dQ/dtheta_j| x its reference size, in Q's units "
           "($/MWh for E, excess and CVaR; probability for P(>c)): how much Q moves under a change in that "
           "parameter as large as its estimation error.")
    report("- **total**: sqrt(g^T I^-1 g / n), the sd of Q when every parameter is estimated together (the "
           "parameters' estimates are correlated, so it is not the sum of the contributions). **rel**: total / |Q|.")
    report(f"- **bias {BIAS_SD} sd**: change in Q from a bias of {BIAS_SD} sd at every uncertain bus together, "
           "the size seen in real day-ahead load forecasts (hodge2013), against which estimation error is small.")
    report("- Derivatives come with Monte Carlo standard errors (results/pjm5_risk/summary.md); contributions of "
           "a few percent of the total are within that noise.\n")

    report(f"## Reference sizes: estimation standard errors of the parameters\n")
    report("| dim | model | " + " | ".join(f"n = {n}" for n in N_DAYS) + " |")
    report("|---|---|" + "---|" * len(N_DAYS))
    for d in pr.DIMS:
        for label, *_, names in pr.model_list(d):
            sd = np.sqrt(np.diag(np.linalg.inv(fis[d, label])))
            report(f"| {d} | {label} | " + " | ".join(
                ", ".join(f"{p} {s / np.sqrt(n):.3g}" for p, s in zip(names, sd)) for n in N_DAYS) + " |")
    report("")

    rows = []
    for d in pr.DIMS:
        _, std, _ = fx.setup(d)
        mods = pr.model_list(d)
        allp = max((m[5] for m in mods), key=len)
        report(f"## {d}-D, n = {N_MAIN}: contributions in the units of each quantity\n")
        report("| model | quantity | value | total | rel | " + " | ".join(allp) + f" | largest | bias {BIAS_SD} sd |")
        report("|---" * (6 + len(allp)) + "|")
        for label, *_, names in mods:
            Ii = np.linalg.inv(fis[d, label])
            ref = np.sqrt(np.diag(Ii))
            nb = sum(p.startswith("bias") for p in names)
            for q, (m_, _) in est[d, label][1].items():
                g = m_[1:]
                for n in N_DAYS:
                    c = np.abs(g) * ref / np.sqrt(n)
                    tot = np.sqrt(max(g @ Ii @ g, 0.0) / n)
                    rows += [dict(dim=d, model=label, quantity=q, n=n, param=p, value=v)
                             for p, v in zip(names + ["total"], np.r_[c, tot])]
                    if n == N_MAIN:
                        c_main, tot_main = c, tot
                bias = abs(g[:nb] @ (BIAS_SD * std))
                cells = [f"{c_main[names.index(p)]:.2g}" if p in names else "" for p in allp]
                rel = tot_main / abs(m_[0]) if m_[0] != 0 else np.nan
                report(f"| {label} | {q} | {m_[0]:.4g} | {tot_main:.2g} | {rel:.1%} | " + " | ".join(cells)
                       + f" | {names[int(np.argmax(c_main))] if tot_main > 0 else ''} | {bias:.2g} |")
        report("")
    pd.DataFrame(rows).to_parquet(OUT / "scale.parquet", index=False)

    rows = []
    for d in pr.DIMS:
        for label, *_, names in pr.model_list(d):
            Ii = np.linalg.inv(fis[d, label])
            for q, (m_, _) in est[d, label][1].items():
                rows += [dict(dim=d, model=label, quantity=q, n=n, group=grp, value=m_[0], sd=v)
                         for n in N_DAYS for grp, v in group_sd(m_[1:], Ii, names, n).items()]
    groups = pd.DataFrame(rows)
    groups.to_parquet(OUT / "groups.parquet", index=False)
    report(f"## Which statistic is sensitive to which parameter: {TAIL_DIM}-D, rho = 0, n = {N_MAIN}\n")
    report("The sd of each quantity from the estimation error of one group of parameters, sqrt(g_J (I^-1)_JJ g_J / n): "
           "**bias** the three biases together, **log_s**, **rho**, **nu** alone, **all** every parameter (= total "
           "above). The other parameters are estimated too (marginalised, not held fixed). In the units of the "
           "quantity: $/MWh for E, excess and CVaR, probability for P(>c). Models from light to heavy tails; "
           "**rel**: all / value.\n")
    report("| model | quantity | value | " + " | ".join(GROUPS) + " | rel |")
    report("|---" * (4 + len(GROUPS)) + "|")
    for label, _ in tail_models():
        g = groups[(groups.dim == TAIL_DIM) & (groups.model == label) & (groups.n == N_MAIN)]
        for q, gq in g.groupby("quantity", sort=False):
            sd = gq.set_index("group").sd
            value = gq.value.iloc[0]
            rel = f"{sd['all'] / value:.2g}" if value > 0 else ""
            report(f"| {label} | {q} | {value:.4g} | " + " | ".join(f"{sd[k]:.2g}" if k in sd else "" for k in GROUPS)
                   + f" | {rel} |")
    report("")

    report(f"## Relative sd of the tail quantities by parameter group: {TAIL_DIM}-D, rho = 0, n = {N_MAIN}\n")
    report("sd from each group's estimation error divided by the quantity's value (the figure's y-axis), at the three "
           f"thresholds c = {', '.join(f'{c:g}' for c in pr.THRESHOLDS)} $/MWh. **bias {BIAS_SD} sd**: the change from a "
           f"bias of {BIAS_SD} sd at every bus, over the value.\n")
    report("| model | quantity | " + " | ".join(GROUPS) + f" | bias {BIAS_SD} sd |")
    report("|---" * (3 + len(GROUPS)) + "|")
    _, std_t, _ = fx.setup(TAIL_DIM)
    for label in (l for l, nu in tail_models() if nu in (np.inf, 4.0)):
        names = next(m[5] for m in pr.model_list(TAIL_DIM) if m[0] == label)
        nb = sum(p.startswith("bias") for p in names)
        g = groups[(groups.dim == TAIL_DIM) & (groups.model == label) & (groups.n == N_MAIN)]
        for kind in ("P(>{c:g})", "excess>{c:g}"):
            for c in pr.THRESHOLDS:
                q = kind.format(c=c)
                sd = g[g.quantity == q].set_index("group").sd
                value = g[g.quantity == q].value.iloc[0]
                grad = est[TAIL_DIM, label][1][q][0][1:]
                bias = abs(grad[:nb] @ (BIAS_SD * std_t))
                report(f"| {label} | {q} | " + " | ".join(f"{sd[k] / value:.3g}" if k in sd else "" for k in GROUPS)
                       + f" | {bias / value:.3g} |")
    report("")

    # ---- simulation check: maximum-likelihood fits to synthetic days
    todo = [(d, label, n, r) for d, label in FIT for n in N_DAYS for r in range(N_FIT)]
    with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("spawn")) as ex:
        th = list(ex.map(fit, *zip(*todo), chunksize=8))
    fits = pd.DataFrame([dict(dim=d, model=label, n=n, rep=r, theta=t.tolist()) for (d, label, n, r), t in zip(todo, th)])
    fits.to_parquet(OUT / "fits.parquet", index=False)
    report("## Simulation check: maximum-likelihood fits to synthetic data\n")
    report(f"{N_FIT} data sets of n days per model, each drawn from the model and fitted by maximum likelihood. "
           "**sim / formula**: the standard deviation of the fitted values over the reference size; 1 means the "
           "formula is right. **Q**: the same for g . (theta_hat - theta_0), against the total. **nu 5-95%**: the range of "
           f"the fitted nu; **nu > {NU_GAUSS:g}**: the share of fits that make the errors effectively Gaussian (the "
           "likelihood is so flat there that the fit stops anywhere up to the bound).\n")
    for d, label in FIT:
        _, th0, names = builder(d, label)
        Ii = np.linalg.inv(fis[d, label])
        report(f"### {d}-D {label}\n")
        report("| n | " + " | ".join(names) + " | " + " | ".join(f"Q {q}" for q in QUANTITIES_CHECKED)
               + (" | nu 5-95% | nu > 20 |" if "nu" in names else " |"))
        report("|---" * (1 + len(names) + len(QUANTITIES_CHECKED) + 2 * ("nu" in names)) + "|")
        for n in N_DAYS:
            T = np.array(fits[(fits.model == label) & (fits.n == n)].theta.tolist()) - th0
            sim = T.std(0, ddof=1) / np.sqrt(np.diag(Ii) / n)
            qs = []
            for q in QUANTITIES_CHECKED:
                g = est[d, label][1][q][0][1:]
                tot = np.sqrt(max(g @ Ii @ g, 0.0) / n)
                qs.append(f"{(T @ g).std(ddof=1) / tot:.2f}" if tot > 0 else "")
            row = f"| {n} | " + " | ".join(f"{s:.2f}" for s in sim) + " | " + " | ".join(qs)
            if "nu" in names:
                nu = T[:, names.index("nu")] + th0[names.index("nu")]
                lo, hi = np.quantile(nu, [0.05, 0.95])
                row += f" | {lo:.1f}-{hi:.1f} | {np.mean(nu > NU_GAUSS):.1%}"
            report(row + " |")
        report("")
    (OUT / "summary.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
