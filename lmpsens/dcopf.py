"""Small DC-OPF in B-theta form, solved with Gurobi, returning nodal LMPs.

Meant for toy systems where thousands of fast re-solves are needed; larger
systems go through Egret. The Gurobi model is built once per Network and each
solve only updates load and bounds, so it warm-starts from the previous basis.
LMPs are the duals of the nodal balance rows, i.e. the marginal cost of
serving one more MW of load at each bus.
"""

from dataclasses import dataclass

import gurobipy as gp
import numpy as np
from gurobipy import GRB

_env = None


def _gurobi_env():
    global _env
    if _env is None:
        _env = gp.Env(params={"OutputFlag": 0, "Threads": 1})  # tiny LPs; parallel runs use one process per core
    return _env


@dataclass
class OPFResult:
    lmp: np.ndarray  # $/MWh, per bus
    gen: np.ndarray  # MW, per generator
    flow: np.ndarray  # MW, per line (from -> to)
    shed: np.ndarray  # MW of unserved load, per bus
    cost: float


class Network:
    """DC network with linear generator costs, load shedding at VOLL and costly spill.

    Generator output lies in [gen_pmin, gen_pmax] (MW; pmin defaults to 0).

    Spill absorbs net load the network can't (e.g. total net load below zero), so the
    LP is feasible for any sample. It is a relief load at every bus costing spill_cost
    per MW, the mirror image of shedding, so the LMP where it is marginal is -spill_cost.
    """

    def __init__(self, n_bus, lines, reactance, flow_limit, gen_bus, gen_cost,
                 gen_pmax, voll=1000.0, spill_cost=None, ref_bus=0, gen_pmin=None):
        self.n_bus = n_bus
        self.lines = list(lines)
        self.reactance = np.asarray(reactance, dtype=float)
        self.flow_limit = np.asarray(flow_limit, dtype=float)
        self.gen_bus = np.asarray(gen_bus, dtype=int)
        self.gen_cost = np.asarray(gen_cost, dtype=float)
        self.gen_pmax = np.asarray(gen_pmax, dtype=float)
        self.gen_pmin = np.zeros(len(self.gen_pmax)) if gen_pmin is None else np.asarray(gen_pmin, dtype=float)
        self.voll = voll
        self.spill_cost = voll if spill_cost is None else spill_cost
        self.ref_bus = ref_bus

        N, L, G = n_bus, len(self.lines), len(self.gen_bus)
        incidence = np.zeros((L, N))  # +1 at from-bus, -1 at to-bus
        for l, (i, j) in enumerate(self.lines):
            incidence[l, i], incidence[l, j] = 1.0, -1.0
        gen_map = np.zeros((N, G))
        gen_map[self.gen_bus, np.arange(G)] = 1.0

        # variables: [g (G), shed (N), spill (N), theta (N), f (L)]
        self._sizes = (G, N, N, N, L)
        self._c = np.concatenate([self.gen_cost, np.full(N, voll),
                                  np.full(N, self.spill_cost), np.zeros(N + L)])
        balance = np.hstack([gen_map, np.eye(N), -np.eye(N), np.zeros((N, N)), -incidence.T])
        flow_def = np.hstack([np.zeros((L, G + 2 * N)),
                              -incidence / self.reactance[:, None], np.eye(L)])
        A_eq = np.vstack([balance, flow_def])

        lb = np.zeros(G + 3 * N + L)
        lb[:G] = self.gen_pmin
        ub = np.full(G + 3 * N + L, np.inf)
        ub[:G] = self.gen_pmax
        lb[G + 2 * N:G + 3 * N] = -np.inf  # theta free except at the reference bus
        lb[G + 2 * N + ref_bus] = ub[G + 2 * N + ref_bus] = 0.0
        lb[G + 3 * N:] = -self.flow_limit  # +-inf for unlimited lines
        ub[G + 3 * N:] = self.flow_limit
        self._model = gp.Model(env=_gurobi_env())
        self._x = self._model.addMVar(G + 3 * N + L, lb=lb, ub=ub)
        self._model.setObjective(self._c @ self._x, GRB.MINIMIZE)
        self._rows = self._model.addMConstr(A_eq, self._x, "=", np.zeros(N + L))

    def solve(self, load, pmax=None) -> OPFResult:
        """Dispatch for nodal net load `load` (MW); `pmax` overrides generator limits."""
        load = np.asarray(load, dtype=float)
        pmax = self.gen_pmax if pmax is None else np.asarray(pmax, dtype=float)
        G, N, _, _, L = self._sizes

        self._x[:G].UB = pmax
        self._x[G:G + N].UB = np.maximum(load, 0.0)  # shed
        self._rows[:N].RHS = load
        self._model.optimize()
        if self._model.Status != GRB.OPTIMAL:
            raise RuntimeError(f"DC-OPF failed: Gurobi status {self._model.Status}")
        x = self._x.X
        return OPFResult(
            lmp=self._rows[:N].Pi.copy(),
            gen=x[:G],
            flow=x[G + 3 * N:],
            shed=x[G:G + N],
            cost=self._model.ObjVal,
        )

    def region(self, load, pmax=None) -> "PriceRegion":
        """Solve at `load` and return the price region of the optimal basis, {l : G l <= h}.

        Within one basis the basic variables are affine in load, x_B(l) = x_B(l0) + J (l - l0)
        with J = B^-1 (dRHS/dl - N dx_N/dl), and the duals (LMPs) are constant; the region ends
        where a basic variable reaches a bound. With linear costs these are the only events,
        so no solves beyond this one are needed to describe the region. Shedding is bounded by
        max(load, 0), which is linear in load only while the load keeps its sign, so the region
        also ends where a bus load changes sign.
        """
        load = np.asarray(load, dtype=float)
        res = self.solve(load, pmax)
        G, N, _, _, L = self._sizes
        vb = np.asarray(self._x.VBasis)
        if (np.asarray(self._rows.CBasis) == 0).any() or (vb == -3).any():
            raise RuntimeError("degenerate or non-simplex basis")
        A = self._model.getA().toarray()
        lb, ub, x = self._x.LB, self._x.UB, self._x.X
        basic = np.flatnonzero(vb == 0)
        pos = load > 0  # shed's upper bound: the load where positive, else 0
        # dRHS/dl: the balance rows carry the load; dx_N/dl: shed held at its upper bound (= load)
        d_rhs = np.vstack([np.eye(N), np.zeros((L, N))])
        d_xn = np.zeros((len(vb), N))
        shed = np.arange(G, G + N)
        at_ub = shed[(vb[shed] == -2) & pos]
        d_xn[at_ub, at_ub - G] = 1.0
        nonbasic = np.flatnonzero(vb != 0)
        J = np.linalg.solve(A[:, basic], d_rhs - A[:, nonbasic] @ d_xn[nonbasic])
        rows, rhs, labels = [], [], []
        for jb, j in enumerate(basic):
            if np.abs(J[jb]).max() < 1e-9:
                continue  # fixed within the region, never ends it
            c = x[j] - J[jb] @ load  # x_j(l) = J_j l + c
            kind, idx = self._var_label(j)
            if np.isfinite(lb[j]):
                rows.append(-J[jb]), rhs.append(c - lb[j]), labels.append((kind, idx, "lower"))
            if kind == "shed" and pos[idx]:  # shed <= load at its bus
                e = np.zeros(N)
                e[idx] = 1.0
                rows.append(J[jb] - e), rhs.append(-c), labels.append((kind, idx, "upper"))
            elif np.isfinite(ub[j]):
                rows.append(J[jb]), rhs.append(ub[j] - c), labels.append((kind, idx, "upper"))
        for i in range(N):  # each load keeps its sign
            e = np.zeros(N)
            e[i] = 1.0
            rows.append(-e if pos[i] else e), rhs.append(0.0), labels.append(("load", i, "zero"))
        return PriceRegion(lmp=res.lmp, basis=tuple(basic), G=np.array(rows), h=np.array(rhs), labels=labels)

    def _var_label(self, j):
        """('gen' | 'shed' | 'spill' | 'theta' | 'flow', index) of LP variable j."""
        for kind, size in zip(("gen", "shed", "spill", "theta", "flow"), self._sizes):
            if j < size:
                return kind, j
            j -= size
        raise IndexError(j)


@dataclass
class PriceRegion:
    """Price region of one optimal basis: nodal loads l with G l <= h (G (m, n_bus), h (m,)).

    labels[i] = (kind, index, bound) names the basic variable whose bound row i is.
    """

    lmp: np.ndarray  # $/MWh, per bus, constant in the region
    basis: tuple
    G: np.ndarray
    h: np.ndarray
    labels: list


def three_bus() -> Network:
    """Classic congested 3-bus triangle.

    Bus 1: cheap gen ($20, 400 MW) and wind (50 MW, free). Bus 2: expensive gen
    ($50, 200 MW). Bus 3: load. Equal reactances, line 1-3 limited to 120 MW.
    With all load at bus 3, LMP at bus 3 as a function of load D is
        -spill cost (D < 0), 0 (0 <= D <= 50), 20 (50 < D <= 180), 80 (180 < D <= 280), VOLL (D > 280),
    where 80 = 2*50 - 20 is above every offer because of the loop flow.
    """
    return Network(
        n_bus=3,
        lines=[(0, 1), (0, 2), (1, 2)],
        reactance=[1.0, 1.0, 1.0],
        flow_limit=[np.inf, 120.0, np.inf],
        gen_bus=[0, 0, 1],
        gen_cost=[20.0, 0.0, 50.0],
        gen_pmax=[400.0, 50.0, 200.0],
        voll=1000.0,
    )


PJM5_BUSES = ("A", "B", "C", "D", "E")


def pjm5bus(gen_cost=None) -> Network:
    """PJM 5-bus system as modified by Li (2007, CLMP), buses A-E as indices 0-4.

    Generators: Alta (A, $14, 40 MW), Park City (A, $15, 170 MW), Solitude (C, $30,
    520 MW), Sundance (D, $35, 200 MW), Brighton (E, $10, 600 MW). Loads 300 MW at
    B, C, D in Li's base case. Lines A-B (limit 400 MW) and E-D (limit 240 MW) are
    the only limited ones. Reproduces Li's 900 MW case: dispatch 40, 170, 0, 116.08,
    573.92 MW; LMPs 15.83, 23.68, 26.70, 35.00, 10.00 $/MWh; A-B flow 379.75 MW; and
    critical system loads 600, 640, 711.81, 742.80, 963.94 MW (tests/test_pjm5.py).
    gen_cost (5,) $/MWh, in the order above, replaces Li's offers.
    """
    inf = np.inf
    return Network(
        n_bus=5,
        lines=[(0, 1), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4)],
        reactance=[0.0281, 0.0304, 0.0064, 0.0108, 0.0297, 0.0297],
        flow_limit=[400.0, inf, inf, inf, inf, 240.0],
        gen_bus=[0, 0, 2, 3, 4],
        gen_cost=[14.0, 15.0, 30.0, 35.0, 10.0] if gen_cost is None else list(gen_cost),
        gen_pmax=[40.0, 170.0, 520.0, 200.0, 600.0],
        voll=1000.0,
    )
