"""DC-OPF by constraint generation: PTDF form with only the monitored lines in the LP.

Same problem as lmpsens.dcopf.Network (units u: generators, shed at VOLL and spill at spill_cost at every bus, each
with injection sign s_u = +1, +1, -1), written in PTDF form. For net load d (N,) MW:

    min c.u  s.t.  sum_u s_u u = sum_i d_i                                   (balance, dual pi)
                   sum_u s_u PTDF_{k,bus(u)} u - f_k = PTDF_k . d,  |f_k| <= F_k   for monitored lines k (dual nu_k)
                   lb <= u <= ub, shed_i <= max(d_i, 0).

Gurobi's Pi is d(cost)/d(RHS), and d_i enters the balance RHS with weight 1 and line k's RHS with weight PTDF_{k,i},
so the LMP is lam_i = pi + sum_k nu_k PTDF_{k,i} (nu_k = -mu_k with mu_k the usual congestion multiplier).
The LP with a subset of lines is a relaxation of the full one, so a solution whose flows f = PTDF inj respect every
line limit is optimal for the full problem; otherwise the violated lines join the monitored set and that sample is
re-solved. A sample only changes the RHS and the shed bounds, so one Gurobi model is kept and warm-started.
"""

import time

import gurobipy as gp
import numpy as np
import scipy.sparse
from gurobipy import GRB

from lmpsens.dcopf import _gurobi_env
from lmpsens.pricecache import ptdf


class MonitoredOPF:
    """PTDF-form DC-OPF of a Network with a growing set of monitored lines (indices into net.lines).

    Line rows have one nonzero per unit (~G + 2N). Free bus-injection variables (N extra rows, line rows with <= N
    nonzeros) were tried and were slower on texas2k (5.40 vs 4.75 ms/sample, pilot-seeded, n=2000)."""

    def __init__(self, net, monitored=(), P=None):
        N, G = net.n_bus, len(net.gen_bus)
        self.net, self.N, self.G = net, N, G
        self.P = ptdf(net) if P is None else P  # (L, N)
        self.limited = np.flatnonzero(np.isfinite(net.flow_limit))
        self.unit_bus = np.r_[net.gen_bus, np.arange(N), np.arange(N)]  # (G + 2N,)
        self.unit_sign = np.r_[np.ones(G + N), -np.ones(N)]
        self.gen_map = scipy.sparse.csr_matrix((np.ones(G), (net.gen_bus, np.arange(G))), shape=(N, G))
        c = np.r_[net.gen_cost, np.full(N, net.voll), np.full(N, net.spill_cost)]
        lb = np.r_[net.gen_pmin, np.zeros(2 * N)]
        ub = np.r_[net.gen_pmax, np.full(2 * N, np.inf)]
        m = self._model = gp.Model(env=_gurobi_env())
        self._u = m.addMVar(G + 2 * N, lb=lb, ub=ub)
        m.setObjective(c @ self._u, GRB.MINIMIZE)
        self._uvars = self._u.tolist()
        self._bal = m.addLConstr(gp.LinExpr(self.unit_sign.tolist(), self._uvars), "=", 0.0)
        self.mon, self._rows = [], []
        self.add_lines(monitored)

    def add_lines(self, lines):
        """Add line rows sum_u s_u PTDF_{k,bus(u)} u - f_k = rhs (set per sample), f_k in [-F_k, F_k]."""
        for k in np.setdiff1d(np.asarray(lines, dtype=int), self.mon):
            a = self.unit_sign * self.P[k, self.unit_bus]
            nz = np.flatnonzero(a)
            F = self.net.flow_limit[k]
            f = self._model.addVar(lb=-F, ub=F)
            expr = gp.LinExpr(a[nz].tolist(), [self._uvars[j] for j in nz])
            self._rows.append(self._model.addLConstr(expr - f, "=", 0.0))
            self.mon.append(int(k))

    def _solve_one(self, d, Pd):
        """Solve at load d (N,) with line RHS Pd (K,); returns (x (G + 2N,), pi, nu (K,), cost)."""
        G, N = self.G, self.N
        self._u[G:G + N].UB = np.maximum(d, 0.0)
        self._bal.RHS = d.sum()
        if self._rows:
            self._model.setAttr("RHS", self._rows, Pd.tolist())
        self._model.optimize()
        if self._model.Status != GRB.OPTIMAL:
            raise RuntimeError(f"monitored DC-OPF failed: Gurobi status {self._model.Status}")
        nu = np.array(self._model.getAttr("Pi", self._rows)) if self._rows else np.zeros(0)
        return self._u.X, self._bal.Pi, nu, self._model.ObjVal

    def _solve_set(self, D, idx, out, cols):
        """Solve samples idx of D (n, N) in order, writing inj, shed, spill, cost and lmp (at cols) into out.
        Line RHS PTDF_mon D computed at once; lam = pi + nu PTDF_mon[:, cols] for the lines monitored now."""
        mon = np.array(self.mon, dtype=int)
        Pd = D[idx] @ self.P[mon].T if len(mon) else np.zeros((len(idx), 0))  # (m, K)
        G, N = self.G, self.N
        pi, nu = np.empty(len(idx)), np.empty((len(idx), len(mon)))
        for j, i in enumerate(idx):
            x, pi[j], nu[j], cost = self._solve_one(D[i], Pd[j])
            out["inj"][i] = self.gen_map @ x[:G] + x[G:G + N] - x[G + N:] - D[i]
            out["shed"][i], out["spill"][i], out["cost"][i] = x[G:G + N].sum(), x[G + N:].sum(), cost
        out["lmp"][idx] = pi[:, None] + nu @ self.P[np.ix_(mon, cols)]

    def violations(self, inj, tol=1e-6, chunk=2000):
        """For injections inj (n, N) MW: (n,) bool any unmonitored limited line with |PTDF inj| > F + tol (MW,
        absolute, about Gurobi's FeasibilityTol), and the set of such lines. Flows computed in chunks of samples."""
        lines = np.setdiff1d(self.limited, self.mon)
        bad, found = np.zeros(len(inj), bool), set()
        if len(lines) == 0:
            return bad, found
        Pl, thr = self.P[lines].T, self.net.flow_limit[lines] + tol
        for s in range(0, len(inj), chunk):
            over = np.abs(inj[s:s + chunk] @ Pl) > thr  # (c, L_unmon)
            bad[s:s + chunk] = over.any(1)
            found.update(lines[over.any(0)].tolist())
        return bad, found

    def solve_batch(self, D, lmp_cols=None, tol=1e-6, max_rounds=50, return_inj=False):
        """Solve every row of D (n, N) MW to full-network optimality by constraint generation.

        Returns dict: lmp (n, C) $/MWh at lmp_cols (all buses by default), shed (n,), spill (n,) MW, cost (n,) $/h,
        inj (n, N) MW net bus injections if return_inj, and counters: solves (first pass), resolves, rounds,
        lines_added, monitored (final count), t_solve, t_check, t_resolve (s)."""
        D = np.asarray(D, dtype=float)
        n, N = D.shape
        cols = np.arange(N) if lmp_cols is None else np.asarray(lmp_cols)
        out = {"inj": np.empty((n, N)), "shed": np.empty(n), "spill": np.empty(n), "cost": np.empty(n),
               "lmp": np.empty((n, len(cols)))}
        k0 = len(self.mon)
        t = time.perf_counter()
        self._solve_set(D, np.arange(n), out, cols)
        t_solve, t_check, t_resolve, resolves, rounds = time.perf_counter() - t, 0.0, 0.0, 0, 0
        todo = np.arange(n)
        while True:
            t = time.perf_counter()
            bad, found = self.violations(out["inj"][todo], tol)
            t_check += time.perf_counter() - t
            if not found:
                break
            if rounds == max_rounds:
                raise RuntimeError("constraint generation did not converge")
            todo = todo[bad]
            self.add_lines(sorted(found))
            t = time.perf_counter()
            self._solve_set(D, todo, out, cols)
            t_resolve += time.perf_counter() - t
            resolves += len(todo)
            rounds += 1
        if not return_inj:
            del out["inj"]
        out.update(solves=n, resolves=resolves, rounds=rounds, lines_added=len(self.mon) - k0,
                   monitored=len(self.mon), t_solve=t_solve, t_check=t_check, t_resolve=t_resolve)
        return out
