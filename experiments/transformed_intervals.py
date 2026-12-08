"""Shifted-log and logit 5-95% intervals from the saved delta-method B, against the linear and nested ones; cost in solves
(no OPF solves; reads results/<case>_nested/<TAG>/ and results/<case>_nested/.../nstar.parquet of nstar_grids).

Per statistic q at each test bus (NY, Texas 2k; raw ISO forecast errors, variant 'all', theta0 values Q0, $/MWh or probability):
  linear      Q0 +- 1.645 B, B the linear sd in the summary.md convention (cross_group_effect.linear_B: signed B2 of bias, spread,
              tail, skew, rho, nug, plus the cross terms of the correlated pairs in NY). T rows have no delta rows: B is
              the gradient-cache B of the four groups (no rho, nug), so the T intervals are narrower than the others'.
  log         E[lam], excess, T: log(Q - floor), floor 0 (E, excess) or c (T); sd B / (Q0 - floor); lmpsens.transform.log_interval
  logit       P(lam > c), P(shed): sd B / (p0 (1 - p0)); lmpsens.transform.logit_interval
  nested      quantiles q05, q95 of the per-draw means Qbar_b over the outer draws (R inner samples each; they include
              the inner noise, so they are wider than the quantiles of the true Q(theta); se of each by bootstrap over draws).
  outside     share of the draws Qbar_b below lo / above hi of an interval (5% each if it matched the nested distribution).
Cost: OPF solves used and the relative se of the interval sd achieved with them, per method (no extrapolation). Local solves:
theta0 samples, paired nug solves and dual-face LPs (a fixed cost), reported separately. Local rel. se(B) = se(B2) / (2 B2) with
se(B2) the groups' se in quadrature: this ignores the correlation between groups (all use the same theta0 samples) and the cross
terms' se, so it is only indicative. Nested rel. se(sd) = se(var) / (2 var) from the deconvolved variance of nstar_grids.
Writes results/transformed_intervals/{intervals.parquet, cost.parquet, summary.md}. Seed [SEED, case index] for the bootstrap.
"""
import pathlib
import re

import numpy as np
import pandas as pd

from experiments import cross_group_effect, nstar_grids as ng
from lmpsens import transform

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "transformed_intervals"
SEED = 20261207
N_BOOT = 2000
ALL_GROUPS = ng.GROUPS + ("rho", "nug")


def kind_floor(q, c):
    """Statistic name q -> (kind 'log' / 'logit' / None, floor). T: floor c; E, excess: 0; P: logit; difference: none."""
    if q.startswith("T("):
        return "log", c
    if q.startswith("P("):
        return "logit", np.nan
    if "up−λ_dn" in q:  # B is NaN there too (nstar_grids): the difference has no delta rows
        return None, np.nan
    return "log", 0.0


def threshold(q, thr):
    """Name q -> the theta0 0.9-quantile threshold of its bus (nan if none)."""
    m = re.search(r"λ_?(?:up |dn )?(\d+)", q)
    return thr[m[1]] if m and m[1] in thr else np.nan


def bootstrap_q(x, rng, n_boot=N_BOOT):
    """(B,) draw means -> (q05, q95) and their bootstrap se over the draws."""
    i = rng.integers(0, len(x), (n_boot, len(x)))
    qs = np.quantile(x[i], [0.05, 0.95], axis=1)  # (2, n_boot)
    return np.quantile(x, [0.05, 0.95]), qs.std(axis=1, ddof=1)


def solve_counts(summary):
    """summary.md text -> dict of OPF solves: theta0 samples, paired nug solves, dual-face LP solves, nested (variant all)."""
    g = lambda pat: int(re.search(pat, summary)[1].replace(",", ""))
    return dict(theta0=g(r"theta0 run: n = ([\d,]+) samples"), nug=g(r"([\d,]+) extra OPF solves"),
                face=g(r"plus ([\d,]+) dual-face LP solves"), nested=g(r"### variant all \(([\d,]+) solves\)"))


def run_case(case, ci):
    """One case -> (intervals frame, cost frame)."""
    d = ROOT / "results" / f"{case}_nested" / ng.TAG[case]
    delta, nested, s, nst = (pd.read_parquet(d / f"{f}.parquet") for f in ("delta", "nested", "samples", "nstar"))
    buses = [c[4:] for c in s.columns if c.startswith("lmp_") and c[4:].isdigit()]
    thr = {b: np.quantile(s[f"lmp_{b}"].to_numpy(), 0.9) for b in buses}
    names = list(nst.quantity)
    Bl = cross_group_effect.linear_B(case, names, delta, ALL_GROUPS).B_corr
    rng = np.random.default_rng([SEED, ci])
    rows = []
    for r in nst.itertuples():
        q = r.quantity
        kind, floor = kind_floor(q, threshold(q, thr))
        B = Bl[q] if kind else np.nan
        x = nested[(nested.q == q) & nested.Qbar.notna()].Qbar.to_numpy()
        (n05, n95), (se05, se95) = bootstrap_q(x, rng)
        row = dict(case=case, quantity=q, kind=kind, floor=floor, Q0=r.Q0, B=B, lin_lo=r.Q0 - transform.Z90 * B, lin_hi=r.Q0 + transform.Z90 * B,
                   nested_lo=n05, nested_hi=n95, nested_lo_se=se05, nested_hi_se=se95, nested_mean=x.mean(), draws=len(x), seed=SEED)
        if kind and B > 0:
            lo, hi = (transform.log_interval([r.Q0], [B], floor) if kind == "log" else transform.logit_interval([r.Q0], [B]))
            row["tr_lo"], row["tr_hi"] = lo[0], hi[0]
        else:
            row["tr_lo"] = row["tr_hi"] = np.nan
        for k in ("lin", "tr", "nested"):
            ok = not np.isnan(row[f"{k}_lo"])  # no bound -> shares undefined, not 0
            row[f"{k}_below"] = (x < row[f"{k}_lo"]).mean() if ok else np.nan
            row[f"{k}_above"] = (x > row[f"{k}_hi"]).mean() if ok else np.nan
        row["lin_below_range"] = bool(row["lin_lo"] < (floor if kind == "log" else 0.0)) if kind else False
        rows.append(row)
    iv = pd.DataFrame(rows)
    sc = solve_counts((d / "summary.md").read_text())
    se_loc = np.sqrt((delta[delta.group.isin(ALL_GROUPS)].assign(v=lambda t: t.se_B2**2).groupby("q").v.sum())).reindex(names)
    loc_rel = se_loc / (2 * Bl**2)
    loc_rel[["up−λ_dn" in q for q in names]] = np.nan
    nest_rel = nst.set_index("quantity").se_var_nested / (2 * nst.set_index("quantity").var_nested)
    local_solves = sc["theta0"] + sc["nug"] + sc["face"]
    cost = pd.DataFrame(dict(case=case, quantity=names, local_solves=local_solves, nested_solves=sc["nested"],
                             local_rel_se=loc_rel.to_numpy(), nested_rel_se=nest_rel.to_numpy()))
    cost["theta0_samples"], cost["nug_solves"], cost["face_lps"] = sc["theta0"], sc["nug"], sc["face"]
    return iv, cost, sc


def main():
    ivs, costs, scs = zip(*(run_case(c, i) for i, c in enumerate(("ny", "texas2k"))))
    iv, cost = pd.concat(ivs), pd.concat(costs)
    OUT.mkdir(parents=True, exist_ok=True)
    iv.to_parquet(OUT / "intervals.parquet", index=False)
    cost.to_parquet(OUT / "cost.parquet", index=False)
    f = lambda x: "" if pd.isna(x) else f"{x:.3g}"
    L = ["# Transformed (shifted-log, logit) 5-95% intervals, linear and nested, NY and Texas 2k", "", __doc__.split("Writes")[0].strip(), "",
         "Units: E, excess, T in $/MWh; P unitless. Raw ISO forecast errors, variant all. 'tr' = transformed interval mapped back. "
         "'below / above' = share of the nested draw means outside (lo, hi) in that column's interval (expected 5% / 5%). "
         "A linear lower end below the statistic's range (0 for E, excess, P; c for T) is marked *.", ""]
    for case, g in iv.groupby("case", sort=False):
        L += [f"## {case}", "", "| statistic | Q0 | B | linear 5-95% | transformed 5-95% | nested 5-95% (se of ends) | linear below / above | transformed below / above |", "|---|---|---|---|---|---|---|---|"]
        for r in g.itertuples():
            star = "*" if r.lin_below_range else ""
            L.append(f"| {r.quantity} | {f(r.Q0)} | {f(r.B)} | {f(r.lin_lo)}{star} – {f(r.lin_hi)} | {f(r.tr_lo)} – {f(r.tr_hi)} | "
                     f"{f(r.nested_lo)} ({f(r.nested_lo_se)}) – {f(r.nested_hi)} ({f(r.nested_hi_se)}) | {f(r.lin_below)} / {f(r.lin_above)} | {f(r.tr_below)} / {f(r.tr_above)} |")
        L.append("")
    L += ["## Cost in OPF solves", "",
          "Local = theta0 run (n samples, all groups' B and every statistic from them) + paired nug solves + dual-face LPs (fixed cost); "
          "nested = the B x R solves of variant all. Each method's solves and the relative se of its interval sd achieved with them "
          "(local: groups' se in quadrature, ignoring correlation between groups, so indicative only).", ""]
    for case, sc in zip(("ny", "texas2k"), scs):
        L.append(f"{case}: theta0 samples {sc['theta0']}, paired nug solves {sc['nug']}, dual-face LPs {sc['face']}, nested {sc['nested']}.")
    L += ["", "| case | statistic | theta0 samples | paired nug solves | face LPs | local rel. se(B) | nested solves | nested rel. se(sd) |", "|---|---|---|---|---|---|---|---|"]
    for r in cost.itertuples():
        L.append(f"| {r.case} | {r.quantity} | {r.theta0_samples} | {r.nug_solves} | {r.face_lps} | {f(r.local_rel_se)} | {r.nested_solves} | {f(r.nested_rel_se)} |")
    (OUT / "summary.md").write_text("\n".join(L) + "\n")
    print(iv[["case", "quantity", "Q0", "lin_lo", "lin_hi", "tr_lo", "tr_hi", "nested_lo", "nested_hi"]].to_string(float_format=lambda x: f"{x:.3g}"))
    print(cost.to_string(float_format=lambda x: f"{x:.3g}"))


if __name__ == "__main__":
    main()
