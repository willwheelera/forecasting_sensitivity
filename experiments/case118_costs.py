"""Linear against quadratic generator costs on the PGLib IEEE 118-bus case, at the forecast load.

Our Network uses linear costs (the c1 term), so LMPs are piecewise constant in load. This checks how
far the full polynomial cost c0 + c1 p + c2 p^2 ($/h, p in MW) is from its linear part within each
generator's bounds: the marginal cost c1 + 2 c2 p over [pmin, pmax], and the dispatch and LMPs at the
forecast (the case's bus loads Pd) under the linear and under the full quadratic cost.

Two cost sets, both on PGLib's generator bounds and network:
  pglib          the case file's own gencost (PGLib v23.07). PGLib's "stat" cost model has already
                 replaced the IEEE costs by linear ones (c2 = 0 for every generator), so here the two
                 dispatches coincide by construction.
  ieee_original  the IEEE/MATPOWER case118 quadratic costs the file's notes record as replaced
                 ("Updated Generator Cost: <type> - c0 c1 c2 -> ..."), for scale. Every unit there has
                 c1 = 20 (40 for the zero-capacity synchronous condensers), so the linear part is one big
                 tie and its dispatch is not unique: only the quadratic solve is reported (linear columns NaN).

Solves use a fresh gurobipy B-theta model (no shedding; the forecast is feasible), independent of
lmpsens.dcopf.Network; its linear pglib solve is checked against Network.solve.

Writes results/case118_costs/:
  gens.parquet   one row per (cost_set, generator), see summary.md for the columns
  buses.parquet  one row per (cost_set, bus)
  summary.md

Run:  uv run python experiments/case118_costs.py
"""

import re
from pathlib import Path

import gurobipy as gp
import numpy as np
import pandas as pd
from gurobipy import GRB

from lmpsens.matpower import PGLIB_COMMIT, PGLIB_DIR, PGLIB_TAG, pglib_case

OUT = Path(__file__).resolve().parents[1] / "results" / "case118_costs"
FILE = "pglib_opf_case118_ieee.m"
_NOTE = re.compile(r"Updated Generator Cost:\s*(\w+)\s*-\s*(\S+)\s+(\S+)\s+(\S+)\s*->")


def original_costs(path):
    """(types (G,), (G, 3) original (c0, c1, c2)) from the file's 'Updated Generator Cost' notes, in gen order."""
    notes = _NOTE.findall(Path(path).read_text(encoding="ascii"))
    return np.array([n[0] for n in notes]), np.array([n[1:] for n in notes], dtype=float)


def dcopf_qp(net, load, c1, c2):
    """(gen (G,) MW, lmp (N,) $/MWh, cost $/h) of min sum c1 g + c2 g^2 s.t. DC balance, flow and gen limits."""
    N, L, G = net.n_bus, len(net.lines), len(net.gen_bus)
    m = gp.Model(env=gp.Env(params={"OutputFlag": 0}))
    g = m.addMVar(G, lb=net.gen_pmin, ub=net.gen_pmax)
    th = m.addMVar(N, lb=-np.inf)
    f = m.addMVar(L, lb=-net.flow_limit, ub=net.flow_limit)
    m.addConstr(th[net.ref_bus] == 0)
    inc = np.zeros((L, N))
    for l, (i, j) in enumerate(net.lines):
        inc[l, i], inc[l, j] = 1.0, -1.0
    gmap = np.zeros((N, G))
    gmap[net.gen_bus, np.arange(G)] = 1.0
    m.addConstr(f == (inc / net.reactance[:, None]) @ th)
    bal = m.addConstr(gmap @ g - inc.T @ f == load)
    m.setObjective(c1 @ g + g @ np.diag(c2) @ g, GRB.MINIMIZE)
    m.optimize()
    assert m.Status == GRB.OPTIMAL, m.Status
    return g.X, bal.Pi, m.ObjVal


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    case, net = pglib_case(FILE)
    load = case.pd
    types, orig = original_costs(PGLIB_DIR / FILE)
    assert len(types) == len(case.gen) and (case.gen[:, 7] > 0).all()
    ref = net.solve(load)
    gen_rows, bus_rows, solves = [], [], {}
    for name, coef in (("pglib", case.poly_cost()), ("ieee_original", orig)):
        c0, c1, c2 = coef.T
        quad = dcopf_qp(net, load, c1, c2)
        lin = dcopf_qp(net, load, c1, np.zeros_like(c2)) if name == "pglib" else None
        solves[name] = (lin, quad)
        if lin is not None:
            assert np.allclose(lin[1], ref.lmp, atol=1e-6) and np.allclose(lin[0], ref.gen, atol=1e-5)
        mc_lo, mc_hi = c1 + 2 * c2 * net.gen_pmin, c1 + 2 * c2 * net.gen_pmax
        with np.errstate(divide="ignore", invalid="ignore"):
            spread = np.where(net.gen_pmax > net.gen_pmin, (mc_hi - mc_lo) / mc_lo, np.nan)
        nan = np.full(len(c1), np.nan)
        gen_rows.append(pd.DataFrame(dict(
            cost_set=name, gen=np.arange(len(c1)), bus=case.bus_ids[net.gen_bus], type=types, c0=c0, c1=c1, c2=c2,
            pmin=net.gen_pmin, pmax=net.gen_pmax, mc_at_pmin=mc_lo, mc_at_pmax=mc_hi, mc_rel_spread=spread,
            p_linear=lin[0] if lin else nan, p_quadratic=quad[0])))
        bus_rows.append(pd.DataFrame(dict(
            cost_set=name, bus=case.bus_ids, pd=load, lmp_linear=lin[1] if lin else np.full(len(load), np.nan),
            lmp_quadratic=quad[1])))
    gens, buses = pd.concat(gen_rows, ignore_index=True), pd.concat(bus_rows, ignore_index=True)
    gens.to_parquet(OUT / "gens.parquet", index=False)
    buses.to_parquet(OUT / "buses.parquet", index=False)
    summarize(case, net, gens, buses, solves)


def summarize(case, net, gens, buses, solves):
    real = net.gen_pmax > net.gen_pmin
    pg, io = gens[gens.cost_set == "pglib"], gens[gens.cost_set == "ieee_original"]
    pb, ib = buses[buses.cost_set == "pglib"], buses[buses.cost_set == "ieee_original"]
    c1r = pg.c1[real].to_numpy()
    gap = np.diff(np.sort(c1r))
    lin = solves["pglib"][0]
    marg = real & (lin[0] > net.gen_pmin + 1e-6) & (lin[0] < net.gen_pmax - 1e-6)
    sp = io.mc_rel_spread[real]
    L = [
        "# Linear against quadratic generator costs, PGLib IEEE 118-bus, at the forecast load\n",
        f"Case: data/pglib/{FILE}, PGLib-OPF {PGLIB_TAG} (commit {PGLIB_COMMIT[:12]}). "
        f"{net.n_bus} buses, {(case.pd > 0).sum()} with load > 0 (forecast total {case.pd.sum():.0f} MW), "
        f"{len(net.lines)} branches (all limited, rate_a), {len(net.gen_bus)} generators of which "
        f"{real.sum()} have pmax > 0 (total {net.gen_pmax.sum():.0f} MW); the other {(~real).sum()} are synchronous "
        "condensers with pmin = pmax = 0 and c1 = 0. All pmin = 0. Deterministic: no random numbers.\n",
        "## PGLib costs (the case file)\n",
        f"- c2 = 0 and c0 = 0 for every generator: PGLib's costs are already linear, so the full polynomial and "
        f"its linear part are the same function, and the relative marginal-cost spread over [pmin, pmax] is 0 "
        f"for every unit (median 0, max {pg.mc_rel_spread[real].abs().max():.0f}).",
        f"- Quadratic (QP) against linear (LP) solve: max |LMP difference| "
        f"{np.abs(pb.lmp_quadratic - pb.lmp_linear).max():.1e} $/MWh, max |dispatch difference| "
        f"{np.abs(pg.p_quadratic - pg.p_linear).max():.1e} MW.",
        f"- Ties: no two units with pmax > 0 share c1 (smallest gap between sorted c1 {gap.min():.4f} $/MWh, "
        f"units at {pg.c1[real].to_numpy()[np.argsort(c1r)][np.argmin(gap)]:.4f} and "
        f"{pg.c1[real].to_numpy()[np.argsort(c1r)][np.argmin(gap) + 1]:.4f}; next smallest {np.sort(gap)[1]:.4f}). "
        f"The {(~real).sum()} zero-capacity condensers all tie at c1 = 0 but are fixed at 0 MW.",
        f"- Forecast dispatch (linear): {marg.sum()} marginal units, at buses "
        f"{', '.join(str(b) for b in pg.bus[marg])} with c1 {', '.join(f'{c:.2f}' for c in pg.c1[marg])} $/MWh; "
        f"LMPs {pb.lmp_linear.min():.2f} to {pb.lmp_linear.max():.2f} $/MWh "
        f"({len(np.unique(pb.lmp_linear.round(6)))} distinct values), "
        f"{int(np.sum(np.isclose(np.abs(net.solve(case.pd).flow), net.flow_limit)))} lines at their limit. "
        "Agrees with lmpsens.dcopf.Network.solve (asserted, 1e-6 $/MWh).\n",
        "## Original IEEE/MATPOWER quadratic costs (from the file's notes), on PGLib's bounds\n",
        f"- c1 = 20 $/MWh for all {real.sum()} units with pmax > 0; c2 from {io.c2[real].min():.4g} to "
        f"{io.c2[real].max():.4g} $/MW^2h. Relative spread (mc(pmax) - mc(pmin)) / mc(pmin) of the marginal cost "
        f"c1 + 2 c2 p over [0, pmax]: median {sp.median():.2f}, max {sp.max():.2f} "
        f"(min {sp.min():.2f}); mc(pmax) from {io.mc_at_pmax[real].min():.1f} to {io.mc_at_pmax[real].max():.1f} $/MWh.",
        f"- Quadratic dispatch at the forecast: LMPs {ib.lmp_quadratic.min():.2f} to {ib.lmp_quadratic.max():.2f} "
        f"$/MWh; against the PGLib linear LMPs, max |difference| "
        f"{np.abs(ib.lmp_quadratic.to_numpy() - pb.lmp_linear.to_numpy()).max():.2f} $/MWh, max |dispatch "
        f"difference| {np.abs(io.p_quadratic.to_numpy() - pg.p_linear.to_numpy()).max():.1f} MW. These are "
        "different cost data, not a linearisation error. The linear part (all c1 = 20) is a full tie, so its "
        "dispatch is not unique and is not reported.\n",
        "## Files\n",
        "`gens.parquet`, one row per (cost_set, generator):\n",
        "| column | meaning |",
        "|---|---|",
        "| cost_set | `pglib` (the case file's costs) or `ieee_original` (IEEE/MATPOWER quadratic costs) |",
        "| gen | generator index, file order (0-based) |",
        "| bus | MATPOWER bus number |",
        "| type | PGLib unit class from the notes: NG, COW, PEL, SYNC (condenser) |",
        "| c0, c1, c2 | cost = c0 + c1 p + c2 p^2: $/h, $/MWh, $/MW^2h |",
        "| pmin, pmax | MW (PGLib bounds for both cost sets) |",
        "| mc_at_pmin, mc_at_pmax | marginal cost c1 + 2 c2 p at pmin and pmax, $/MWh |",
        "| mc_rel_spread | (mc_at_pmax - mc_at_pmin) / mc_at_pmin; NaN where pmax = pmin |",
        "| p_linear | dispatch at the forecast with cost c1 p, MW (NaN for ieee_original) |",
        "| p_quadratic | dispatch at the forecast with the full polynomial, MW |",
        "",
        "`buses.parquet`, one row per (cost_set, bus):\n",
        "| column | meaning |",
        "|---|---|",
        "| cost_set | as above |",
        "| bus | MATPOWER bus number |",
        "| pd | forecast load, MW |",
        "| lmp_linear | LMP with linear costs, $/MWh (NaN for ieee_original) |",
        "| lmp_quadratic | LMP with the full polynomial costs, $/MWh |",
    ]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
