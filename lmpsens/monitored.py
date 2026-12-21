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

Bounding the monitored set. A heavily shedding sample can violate thousands of unmonitored lines; adding them all would make every
later solve (this batch and later ones) slow (LP rows 26 -> 4040 on texas2k: 138 vs 16 ms per sample). So a sample with more than
K violated lines (counted per sample, in the first pass and again in every later round) is solved directly with the full-network
net.solve, and its lines are not added to the monitored set; the other samples use constraint generation as above. At the end of a
batch, if the set has more than max_extra lines beyond the seeded set (the `monitored` argument of the constructor), it is reset to
the seeded set. Results agree with the full-network solve either way.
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

    K_DEFAULT = 50

    def __init__(self, net, monitored=(), P=None, K=K_DEFAULT, max_extra=None):
        """K: samples with more than K violated lines are solved directly (see module docstring); max_extra: reset to the seeded
        set after a batch that leaves more than this many lines beyond it (default 10 K)."""
        self.K, self.max_extra = K, 10 * K if max_extra is None else max_extra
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
        sc = self.sc = net.scarcity
        m = self._model = gp.Model(env=_gurobi_env())
        self._req = self._d = None
        if sc is not None and sc.has_reserve:  # as Network: reserve r_g, g + r_g <= pmax, sum r + sum d >= R
            ub[:G] = np.inf
            w, pr = np.array(sc.reserve_curve, dtype=float).T
            self._u = m.addMVar(G + 2 * N, lb=lb, ub=ub)
            r = m.addMVar(G, lb=0.0)
            self._d = m.addMVar(len(w), lb=0.0, ub=w)
            m.setObjective(c @ self._u + pr @ self._d, GRB.MINIMIZE)
            m.addConstr(self._u[:G] + r <= net.gen_pmax)
            self._req = m.addConstr(r.sum() + self._d.sum() >= sc.reserve_req)
        else:
            self._u = m.addMVar(G + 2 * N, lb=lb, ub=ub)
            m.setObjective(c @ self._u, GRB.MINIMIZE)
        self._uvars = self._u.tolist()
        self._bal = m.addLConstr(gp.LinExpr(self.unit_sign.tolist(), self._uvars), "=", 0.0)
        self._lw = np.array(sc.line_penalty, dtype=float).T if sc is not None and sc.has_line else None  # (2, K1)
        self.mon, self._rows, self._f, self._ex = [], [], [], []
        self.add_lines(monitored)
        self.n_seed = len(self.mon)

    def add_lines(self, lines):
        """Add line rows sum_u s_u PTDF_{k,bus(u)} u - f_k = rhs (set per sample), f_k in [-F_k, F_k]."""
        for k in np.setdiff1d(np.asarray(lines, dtype=int), self.mon):
            a = self.unit_sign * self.P[k, self.unit_bus]
            nz = np.flatnonzero(a)
            F = self.net.flow_limit[k]
            ex = []
            if self._lw is None:
                f = self._model.addVar(lb=-F, ub=F)
            else:  # |f| <= F + sum of slack segments, priced
                f = self._model.addVar(lb=-np.inf, ub=np.inf)
                sl = [self._model.addVar(lb=0.0, ub=w_, obj=p_) for w_, p_ in self._lw.T]
                ex = sl + [self._model.addLConstr(f - gp.quicksum(sl), "<", F), self._model.addLConstr(-f - gp.quicksum(sl), "<", F)]
            expr = gp.LinExpr(a[nz].tolist(), [self._uvars[j] for j in nz])
            self._rows.append(self._model.addLConstr(expr - f, "=", 0.0))
            self._f.append(f)
            self._ex.append(ex)
            self.mon.append(int(k))

    def reset_lines(self):
        """Drop every monitored line added after the seeded set (the first n_seed lines)."""
        for r_, f_, ex in zip(self._rows[self.n_seed:], self._f[self.n_seed:], self._ex[self.n_seed:]):
            self._model.remove(r_)
            self._model.remove(f_)
            for e_ in ex:
                self._model.remove(e_)
        del self._rows[self.n_seed:], self._f[self.n_seed:], self._ex[self.n_seed:], self.mon[self.n_seed:]
        self._model.update()

    def _solve_direct(self, D, idx, out, cols):
        """Full-network net.solve of samples idx of D (n, N), writing the same entries as _solve_set."""
        for i in idx:
            r = self.net.solve(D[i])
            out["lmp"][i], out["shed"][i], out["cost"][i], out["spill"][i] = r.lmp[cols], r.shed.sum(), r.cost, r.spill.sum()
            out["inj"][i] = self.gen_map @ r.gen + r.shed - r.spill - D[i]
            self._scarce_out(out, i, r.reserve_price, r.reserve_short, r.line_slack)

    def _scarce_out(self, out, i, rprice, rshort, lslack):
        """Scarcity diagnostics of sample i: reserve price ($/MW-h), shortage-curve MW, total line-limit slack (MW)."""
        if self.sc is not None:
            out["rprice"][i] = 0.0 if rprice is None else rprice
            out["rshort"][i] = 0.0 if rshort is None else rshort
            out["lslack"][i] = 0.0 if lslack is None else np.sum(lslack)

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
        self._last = (self._req.Pi if self._req is not None else None,
                      self._d.X.sum() if self._d is not None else None,
                      float(np.sum(self._model.getAttr("X", [v for ex in self._ex for v in ex[:len(self._lw.T)]]))) if self._lw is not None else None)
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
            self._scarce_out(out, i, *self._last)
        out["lmp"][idx] = pi[:, None] + nu @ self.P[np.ix_(mon, cols)]

    def violations(self, inj, tol=1e-6, chunk=2000, K=np.inf):
        """For injections inj (n, N) MW: (n,) int number of unmonitored limited lines with |PTDF inj| > F + tol (MW, absolute,
        about Gurobi's FeasibilityTol), and the set of violated lines of the samples with at most K of them. Flows computed in
        chunks of samples."""
        lines = np.setdiff1d(self.limited, self.mon)
        cnt, found = np.zeros(len(inj), int), set()
        if len(lines) == 0:
            return cnt, found
        Pl, thr = self.P[lines].T, self.net.flow_limit[lines] + tol
        for s in range(0, len(inj), chunk):
            over = np.abs(inj[s:s + chunk] @ Pl) > thr  # (c, L_unmon)
            cnt[s:s + chunk] = over.sum(1)
            found.update(lines[over[cnt[s:s + chunk] <= K].any(0)].tolist())
        return cnt, found

    def solve_batch(self, D, lmp_cols=None, tol=1e-6, max_rounds=50, return_inj=False, K=None):
        """Solve every row of D (n, N) MW to full-network optimality by constraint generation.

        K (default self.K): a sample with more than K violated lines in any round is solved directly (module docstring).
        Returns dict: lmp (n, C) $/MWh at lmp_cols (all buses by default), shed (n,), spill (n,) MW, cost (n,) $/h,
        inj (n, N) MW net bus injections if return_inj, and counters: solves (first pass), resolves (constraint-generation
        re-solves), direct (samples solved directly), rounds, lines_added (net change of the set over the batch),
        monitored (final count, after any reset), reset (bool), t_solve, t_check, t_resolve, t_direct (s)."""
        K = self.K if K is None else K
        D = np.asarray(D, dtype=float)
        n, N = D.shape
        cols = np.arange(N) if lmp_cols is None else np.asarray(lmp_cols)
        out = {"inj": np.empty((n, N)), "shed": np.empty(n), "spill": np.empty(n), "cost": np.empty(n),
               "lmp": np.empty((n, len(cols)))}
        if self.sc is not None:
            out.update(rprice=np.zeros(n), rshort=np.zeros(n), lslack=np.zeros(n))
        k0 = len(self.mon)
        t = time.perf_counter()
        self._solve_set(D, np.arange(n), out, cols)
        t_solve, t_check, t_resolve, t_direct, resolves, direct, rounds = time.perf_counter() - t, 0.0, 0.0, 0.0, 0, 0, 0
        todo = np.arange(n)
        while True:
            t = time.perf_counter()
            cnt, found = self.violations(out["inj"][todo], tol, K=K)
            t_check += time.perf_counter() - t
            big = cnt > K
            if big.any():
                t = time.perf_counter()
                self._solve_direct(D, todo[big], out, cols)
                t_direct += time.perf_counter() - t
                direct += int(big.sum())
            todo = todo[(cnt > 0) & ~big]
            if len(todo) == 0:
                break
            if rounds == max_rounds:
                raise RuntimeError("constraint generation did not converge")
            self.add_lines(sorted(found))
            t = time.perf_counter()
            self._solve_set(D, todo, out, cols)
            t_resolve += time.perf_counter() - t
            resolves += len(todo)
            rounds += 1
        added = len(self.mon) - k0
        reset = len(self.mon) > self.n_seed + self.max_extra
        if reset:
            self.reset_lines()
        if not return_inj:
            del out["inj"]
        out.update(solves=n, resolves=resolves, direct=direct, rounds=rounds, lines_added=added, monitored=len(self.mon),
                   reset=reset, t_solve=t_solve, t_check=t_check, t_resolve=t_resolve, t_direct=t_direct)
        return out
