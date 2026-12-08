"""Price-region cache for repeated DC-OPF solves: regions keyed on the price-determining part of the solution only.

lmpsens.dcopf.Network has units u (generators, plus shed at VOLL and spill at spill_cost at every bus, each a unit with
an injection sign s_u = +1, +1, -1) and lines with flows f = PTDF inj, inj = sum_u s_u u e_bus(u) - d (MW). At an
optimum with LMP vector lam ($/MWh) the reduced cost of unit u is rc_u = c_u - s_u lam_bus(u). KKT then reads

    rc_u > 0: u at its lower bound;  rc_u < 0: u at its upper bound (shed: max(d_i, 0));  rc_u = 0: u free in bounds
    line dual mu_l != 0: f_l = F_l dir_l;  mu_l = 0: |f_l| <= F_l;  sum inj = 0.

A price region is the key (free units, binding lines with direction), read from Gurobi's basis status and reduced
costs at the solve that found it; its duals are stored with it. For a new load d, the non-free units are fixed by the
sign of rc (a dual quantity, so the zero-load shed sign gap of lmpsens.basiscache does not arise: shed with rc < 0
sits at max(d_i, 0) whatever d_i's sign was when the region was found). The free outputs solve the small system

    A u = b(d),  A ((1 + B), M) = [s^T; PTDF[binding][:, bus(free)] s],  b = [balance rest; F dir - PTDF_B rest],

taken as the change from the stored solution, u = u_s + A^+ (b(d) - b(d_s)), then accepted only if A u = b holds,
every free unit is within its bounds and every limited line within its limit (tol MW). Free generators at one bus
(cost ties) enter as one unit with summed bounds, which is exact since only their sum moves injections. If A still
has dependent columns (ties across buses), the region instead keeps up to vmax systems in which only the units strictly
inside their bounds in a seen solve move (the other free units held at their seen values), then a minimum-norm system
in which all free units move; this test can miss members (a near miss costs a solve, never a wrong price).
A pass gives a primal point satisfying KKT with the stored duals, so lam is an optimal dual (an LMP vector) at d.
Under primal degeneracy (e.g. a line at its limit with zero dual) the duals are not unique: a direct solve at the
same d may return another optimal lam (Region.dual_unique, assign's dual_unique flag, PriceCache.dual_tie).
Memory per region: the key, lam (N,), the base flows (L_lim,), PTDF columns of the free units (L_lim, M) and A^+ (M, 1 + B); no polytope is stored.

The flows of the load, PTDF_lim d (L_lim, n), are shared by all regions and computed once per batch.
"""

import hashlib
import time

import numpy as np

from lmpsens.basiscache import lfu_admit


def ptdf(net):
    """(L, N) power transfer distribution factors of a Network: f = PTDF inj for balanced injections inj (MW),
    PTDF = diag(1/x) M Bred^-1 with M the (L, N) incidence and Bred the susceptance matrix without the ref bus."""
    L, N = len(net.lines), net.n_bus
    M = np.zeros((L, N))
    ij = np.array(net.lines)
    M[np.arange(L), ij[:, 0]], M[np.arange(L), ij[:, 1]] = 1.0, -1.0
    Bf = M / net.reactance[:, None]
    keep = np.flatnonzero(np.arange(N) != net.ref_bus)
    Bbus = M.T @ Bf
    out = np.zeros((L, N))
    out[:, keep] = np.linalg.solve(Bbus[np.ix_(keep, keep)], Bf[:, keep].T).T  # Bred symmetric
    return out


class _Units:
    """Unit arrays of a Network: bus, sign, cost, lower bound, upper bound (shed: inf here, max(d, 0) per load),
    kind (0 gen, 1 shed, 2 spill); all (G + 2N,)."""

    def __init__(self, net):
        G, N = len(net.gen_bus), net.n_bus
        self.G, self.N = G, N
        self.bus = np.concatenate([net.gen_bus, np.arange(N), np.arange(N)])
        self.sign = np.concatenate([np.ones(G + N), -np.ones(N)])
        self.cost = np.concatenate([net.gen_cost, np.full(N, net.voll), np.full(N, net.spill_cost)])
        self.lb = np.concatenate([net.gen_pmin, np.zeros(2 * N)])
        self.ub = np.concatenate([net.gen_pmax, np.full(2 * N, np.inf)])
        self.kind = np.repeat([0, 1, 2], [G, N, N])


class _System:
    """Free-unit system of one region for one choice of moving units `mov` (indices of units); the other free units
    are held at their values in the stored solution u_val (G + 2N,) at load d (N,) (any value in bounds keeps KKT,
    since their reduced cost is 0). Fixed injections: non-free generators at pmin / pmax, shed at max(d, 0) where
    its reduced cost is negative, spill at 0, plus the held units. group=True merges free generators at one bus."""

    def __init__(self, U, P, F, mov, held, upper, bnd, mu_sign, u_val, d, group=False):
        fixg = np.setdiff1d(np.flatnonzero(U.kind == 0), np.concatenate([mov, held]))
        val = np.concatenate([np.where(upper[fixg], U.ub[fixg], U.lb[fixg]), U.sign[held] * u_val[held]])
        inj0 = np.bincount(U.bus[np.concatenate([fixg, held])], val, minlength=U.N)
        self.shed_up = U.bus[np.flatnonzero((U.kind == 1) & upper)]  # (S,) buses
        hs = held[U.kind[held] == 1]
        self.hshed_bus, self.hshed_val = U.bus[hs], u_val[hs]  # held shed must stay <= max(d, 0)
        self.hshed_sum = u_val[hs].sum()
        self.hspill_sum = u_val[held[U.kind[held] == 2]].sum()
        self.s0, self.f0, self.bnd = inj0.sum(), P @ inj0, bnd  # f0 (L_lim,)
        self.PS = P[:, self.shed_up]  # (L_lim, S)
        self.PSB = self.PS[bnd]
        # group=True: free generators at one bus act as one unit with summed bounds; any split of a feasible sum
        # within the individual bounds gives the same injections, so the test stays exact under same-bus cost ties.
        lab = np.where(U.kind[mov] == 0, U.bus[mov], U.N + np.arange(len(mov))) if group else np.arange(len(mov))
        _, first, inv = np.unique(lab, return_index=True, return_inverse=True)
        m = len(first)
        fs = U.sign[mov][first]
        self.fbus, self.fkind = U.bus[mov][first], U.kind[mov][first]
        self.Pf = P[:, self.fbus] * fs  # (L_lim, m): flow per MW of each moving (group) unit
        self.lo, self.hi = np.bincount(inv, U.lb[mov], m), np.bincount(inv, U.ub[mov], m)
        self.Fdir = F[bnd] * mu_sign[bnd]
        self.A = np.vstack([fs[None], self.Pf[bnd]])  # (1 + B, m)
        self.K = np.linalg.pinv(self.A) if m else np.zeros((0, 1 + len(bnd)))
        self.primal_unique = (np.linalg.matrix_rank(self.A) == m) if m else True
        self.u_s = np.bincount(inv, u_val[mov], m)
        self.b_s = self._rhs(d[None], d.sum()[None], (P @ d)[:, None], np.zeros(1, int))[0][:, 0]
        self.mov = mov

    def _rhs(self, d, dsum, fd, idx):
        """b (1 + B, k) and positive shed loads pos (k, S) for samples idx (k,) of loads d (n, N), with row sums
        dsum (n,) and load flows fd = P d (L_lim, n)."""
        pos = np.maximum(d[np.ix_(idx, self.shed_up)], 0.0)
        top = dsum[idx] - self.s0 - pos.sum(1)
        rest = (self.Fdir - self.f0[self.bnd])[:, None] + fd[np.ix_(self.bnd, idx)] - self.PSB @ pos.T
        return np.vstack([top[None], rest]), pos

    def check(self, d, dsum, fd, idx, F, tol):
        """Samples idx (k,) of loads d (n, N) (row sums dsum (n,), load flows fd (L_lim, n)) -> ok (k,), shed (k,),
        spill (k,) MW totals. u = u_s + A^+ (b(d) - b(d_s)) (m, k); ok iff |A u - b| <= tol (1 + |A| |u|) (scaled
        by the moving units' MW, not total load), u within bounds and |f| <= F (tol MW). Line flows, the (L_lim, k)
        step, are computed only for samples passing the rest."""
        b, pos = self._rhs(d, dsum, fd, idx)
        u = self.u_s[:, None] + self.K @ (b - self.b_s[:, None])
        ok = (np.abs(self.A @ u - b) <= tol * (1.0 + np.abs(self.A) @ np.abs(u))).all(0)
        sh = self.fkind == 1
        hi = np.where(sh[:, None], np.maximum(d[np.ix_(idx, self.fbus)], 0.0).T, self.hi[:, None])
        ok &= ((u >= self.lo[:, None] - tol) & (u <= hi + tol)).all(0)
        if len(self.hshed_bus):
            ok &= (self.hshed_val <= np.maximum(d[np.ix_(idx, self.hshed_bus)], 0.0) + tol).all(1)
        s = np.flatnonzero(ok)
        if len(s):
            f = self.f0[:, None] - fd[:, idx[s]] + self.Pf @ u[:, s] + self.PS @ pos[s].T
            ok[s] = (np.abs(f) <= F[:, None] + tol).all(0)
        return ok, pos.sum(1) + u[sh].sum(0) + self.hshed_sum, u[self.fkind == 2].sum(0) + self.hspill_sum

    def nbytes(self):
        return int(sum(a.nbytes for a in (self.shed_up, self.hshed_bus, self.hshed_val, self.f0, self.bnd, self.PS,
                                           self.PSB, self.fbus, self.fkind, self.Pf, self.lo, self.hi, self.Fdir,
                                           self.A, self.K, self.u_s, self.b_s, self.mov)))


def region_key(U, rcu, vbu, rcf, rtol):
    """Region of a solve from Gurobi's unit reduced costs rcu (G + 2N,) $/MWh, unit VBasis vbu (G + 2N,) and
    limited-line flow reduced costs rcf (L_lim,): (key bytes, free units (M,), at-upper mask (G + 2N,), binding
    lines (B,), line dual signs (L_lim,) int8). One absolute rule, rtol $/MWh, for units and lines. Free: basic,
    or nonbasic with |rc| <= rtol; at upper: not free and rc < 0. Binding: |rcf| > rtol, direction -sign(rcf)
    (rc < 0: flow at +F)."""
    free_m = (vbu == 0) | (np.abs(rcu) <= rtol)
    free = np.flatnonzero(free_m)
    mu_sign = np.where(np.abs(rcf) > rtol, -np.sign(rcf), 0).astype(np.int8)
    bnd = np.flatnonzero(mu_sign)
    key = hashlib.blake2b(free.astype(np.int32).tobytes() + b"|" + bnd.astype(np.int32).tobytes()
                          + mu_sign[bnd].tobytes(), digest_size=16).digest()
    return key, free, ~free_m & (rcu < 0), bnd, mu_sign


def dual_unique(U, P, F, u_val, d, f, tol):
    """Whether the duals of a solve (unit values u_val (G + 2N,) at loads d (N,), limited-line flows f (L_lim,))
    are unique: lam = lam_ref 1 - P_act^T mu over the lines at their limit (act, whatever their dual), pinned by
    c_u = s_u lam_bus(u) at the units strictly inside their bounds; unique iff [1; P_act] over those units'
    columns has full row rank 1 + |act|."""
    hi = np.where(U.kind == 1, np.maximum(d[U.bus], 0.0), U.ub)
    ins = np.flatnonzero((u_val > U.lb + tol) & (u_val < hi - tol))
    act = np.flatnonzero(np.abs(f) >= F - tol)
    A = np.vstack([U.sign[ins][None], P[np.ix_(act, U.bus[ins])] * U.sign[ins]])
    return bool(len(ins)) and np.linalg.matrix_rank(A) == 1 + len(act)


class Region:
    """One price region: key (free units, binding lines with direction), the duals of the solve that found it
    (lam (N,) $/MWh, unit reduced costs rcu (G + 2N,), line reduced costs rcf (L_lim,)), and membership systems.
    exact (primal_unique): same-bus generator groups give A full column rank, one system decides membership.
    Otherwise: one system per solve seen with only the units strictly inside their bounds moving (at most `vmax`),
    then one with all free units moving (minimum-norm change). dual_unique: the found solve is primal nondegenerate
    in the sense of dual_unique, so lam was its only optimal dual; if not, other solves (same key or not) can
    return another optimal lam at the same load."""

    def __init__(self, U, P, F, lam, rcu, vbu, rcf, u_val, d, rtol, tol, vmax=4):
        self.key, self.free, self.upper, self.bnd, self.mu_sign = region_key(U, rcu, vbu, rcf, rtol)
        self.lam, self.rcu, self.rcf = lam, rcu, rcf
        self.U, self.P, self.F, self.tol, self.vmax = U, P, F, tol, vmax
        s0 = _System(U, P, F, self.free, self.free[:0], self.upper, self.bnd, self.mu_sign, u_val, d, True)
        self.exact = s0.primal_unique
        f = P @ (np.bincount(U.bus, U.sign * u_val, U.N) - d)
        self.dual_unique = dual_unique(U, P, F, u_val, d, f, tol)
        self.systems, self.last = [s0], None
        if not self.exact:
            self.systems = []
            self.add(u_val, d)
            if len(self.systems[0].mov) < len(self.free):
                self.last = _System(U, P, F, self.free, self.free[:0], self.upper, self.bnd, self.mu_sign, u_val, d)
        self.count = 0

    def add(self, u_val, d):
        """Add the interior-units system of a solve (u_val (G + 2N,) at d (N,)) unless exact, present or full."""
        U, f, tol = self.U, self.free, self.tol
        hi = np.where(U.kind[f] == 1, np.maximum(d[U.bus[f]], 0.0), U.ub[f])
        inside = (u_val[f] > U.lb[f] + tol) & (u_val[f] < hi - tol)
        mov, held = f[inside], f[~inside]
        if self.exact or len(self.systems) >= self.vmax or any(np.array_equal(s.mov, mov) for s in self.systems):
            return False
        self.systems.append(_System(U, self.P, self.F, mov, held, self.upper, self.bnd, self.mu_sign, u_val, d))
        return True

    def dual_obj(self, d):
        """Dual objective ($/h) of the stored duals at loads d (k, N) -> (k,): lam.d + sum over bounded variables of
        rc times the bound it sits at (gens pmin / pmax, shed max(d, 0), lines -/+F). Equals the optimal cost at d
        iff the stored duals are optimal there (weak duality; they are dual feasible at every d). At a member d this
        is the cost of the cache's primal point."""
        U, r = self.U, self.rcu
        g = U.kind == 0
        c0 = np.maximum(r[g], 0) @ U.lb[g] + np.minimum(r[g], 0) @ U.ub[g] - self.F @ np.abs(self.rcf)
        rs = np.minimum(r[U.kind == 1], 0)  # spill rc >= 0 and sits at 0; shed at max(d, 0) where rc < 0
        return d @ self.lam + np.maximum(d, 0.0) @ rs + c0

    def check(self, d, dsum, fd, idx, F, tol):
        """Samples idx (k,) of loads d (n, N) -> ok (k,), shed (k,), spill (k,): the first system that holds."""
        k = len(idx)
        ok, shed, spill = np.zeros(k, bool), np.zeros(k), np.zeros(k)
        todo = np.arange(k)
        for s in self.systems + ([self.last] if self.last is not None else []):
            if not len(todo):
                break
            o, sh, sp = s.check(d, dsum, fd, idx[todo], F, tol)
            hit = todo[o]
            ok[hit], shed[hit], spill[hit] = True, sh[o], sp[o]
            todo = todo[~o]
        return ok, shed, spill

    def nbytes(self):
        """Bytes held: duals, key arrays and the systems (the shared PTDF is not counted)."""
        return int(self.lam.nbytes + self.rcu.nbytes + self.rcf.nbytes + self.free.nbytes + self.upper.nbytes
                   + self.bnd.nbytes + self.mu_sign.nbytes
                   + sum(s.nbytes() for s in self.systems + ([self.last] if self.last is not None else [])))


class PriceCache:
    """Price-region look-up for loads d (n, N) MW on a Network, at most `cap` regions; Gurobi solve on a miss.

    Regions are tested in order of visit count, each against all still-unassigned samples of the batch at once. A
    sample held by none is solved (Network.solve, warm-started); its key comes from Gurobi's VBasis and reduced
    costs (region_key) and the region is built only if admitted (lmpsens.basiscache.lfu_admit); after an admission
    the rest of the batch is tested against it. Generator limits are the Network's own (no pmax override).
    Counters: hits, misses, near (miss whose key is cached), admitted, evicted, own_miss (admitted region failing
    its own sample), dual_tie (same key, lam differing by > 1e-6 $/MWh, but the cached duals' objective is within
    tie_tol $/h of the solve's cost: another optimal dual, not an error), conflict (same key, gap > tie_tol: cached
    duals not optimal at the sample), tie_gaps (list of those |dual objective - cost| gaps, $/h), variants
    (systems added to a non-exact region on near misses); t_solve, t_lookup, t_build (s)."""

    def __init__(self, net, cap=50, tol=1e-6, rtol=1e-6, tie_tol=1.0, keep=None):
        self.net, self.cap, self.tol, self.rtol, self.tie_tol = net, cap, tol, rtol, tie_tol
        self.tie_gaps = []
        self.keep = np.arange(net.n_bus) if keep is None else np.asarray(keep)
        self.U = _Units(net)
        self.lim = np.flatnonzero(np.isfinite(net.flow_limit))
        self.P = ptdf(net)[self.lim]  # (L_lim, N)
        self.F = net.flow_limit[self.lim]
        self.regions, self.ghost = {}, {}
        self.t_solve = self.t_lookup = self.t_build = 0.0
        self.hits = self.misses = self.near = self.admitted = self.evicted = self.own_miss = 0
        self.dual_tie = self.conflict = self.variants = 0

    def _test(self, reg, d, dsum, fd, todo, out):
        t0 = time.perf_counter()
        ok, sh, sp = reg.check(d, dsum, fd, todo, self.F, self.tol)
        hit = todo[ok]
        out["lmp"][hit], out["shed"][hit], out["spill"][hit] = reg.lam[self.keep], sh[ok], sp[ok]
        out["dual_unique"][hit] = reg.dual_unique
        out["cost"][hit] = reg.dual_obj(d[hit])
        reg.count += len(hit)
        self.ghost[reg.key] += len(hit)
        self.hits += len(hit)
        self.t_lookup += time.perf_counter() - t0
        return todo[~ok]

    def _solve(self, d):
        """Network.solve at d (N,): lam (N,), unit values, reduced costs, VBasis (G + 2N,), limited-line reduced
        costs and flows (L_lim,), cost $/h, shed and spill MW totals."""
        net, (G, N) = self.net, self.net._sizes[:2]
        res = net.solve(d)
        X, RC, VB = net._x.X, net._x.RC, np.asarray(net._x.VBasis)
        return (res.lmp.copy(), X[:G + 2 * N], RC[:G + 2 * N], VB[:G + 2 * N], RC[G + 3 * N:][self.lim],
                X[G + 3 * N:][self.lim], res.cost, res.shed.sum(), X[G + N:G + 2 * N].sum())

    def assign(self, d):
        """Loads d (n, N) MW -> dict lmp (n, len(keep)) $/MWh, shed (n,), spill (n,) MW totals, cost (n,) $/h
        (optimal dispatch cost: the region's dual objective on hits), solved (n,) bool, dual_unique (n,) bool (False:
        the sample's lam is one of several optimal duals, so only buses with unique duals and the cost are reliable;
        hits take their region's flag, solves the dual_unique test of that solve)."""
        d = np.asarray(d, float)
        n = len(d)
        t0 = time.perf_counter()
        fd, dsum = self.P @ d.T, d.sum(1)  # (L_lim, n), (n,): shared by all regions
        self.t_lookup += time.perf_counter() - t0
        out = dict(lmp=np.empty((n, len(self.keep))), shed=np.zeros(n), spill=np.zeros(n), cost=np.zeros(n),
                   solved=np.zeros(n, bool), dual_unique=np.zeros(n, bool))
        todo = np.arange(n)
        for reg in sorted(self.regions.values(), key=lambda r: -r.count):
            if not len(todo):
                break
            todo = self._test(reg, d, dsum, fd, todo, out)
        while len(todo):
            i, todo = todo[0], todo[1:]
            t0 = time.perf_counter()
            lam, uval, rcu, vbu, rcf, fl, cost, sh, sp = self._solve(d[i])
            self.t_solve += time.perf_counter() - t0
            self.misses += 1
            out["lmp"][i], out["shed"][i], out["spill"][i], out["solved"][i] = lam[self.keep], sh, sp, True
            out["cost"][i] = cost
            out["dual_unique"][i] = dual_unique(self.U, self.P, self.F, uval, d[i], fl, self.tol)
            key = region_key(self.U, rcu, vbu, rcf, self.rtol)[0]
            self.ghost[key] = self.ghost.get(key, 0) + 1
            if key in self.regions:
                reg = self.regions[key]
                if np.abs(reg.lam - lam).max() > 1e-6:
                    gap = abs(reg.dual_obj(d[i:i + 1])[0] - cost)
                    self.tie_gaps.append(gap)
                    tie = gap <= self.tie_tol
                    self.dual_tie += tie
                    self.conflict += not tie
                self.near += 1
                reg.count += 1
                t0 = time.perf_counter()
                self.variants += reg.add(uval, d[i])
                self.t_build += time.perf_counter() - t0
                continue
            admit, ev = lfu_admit(self.regions, self.ghost, self.cap, key)
            self.evicted += ev
            if not admit:
                continue
            t0 = time.perf_counter()
            reg = Region(self.U, self.P, self.F, lam, rcu, vbu, rcf, uval, d[i], self.rtol, self.tol)
            self.t_build += time.perf_counter() - t0
            reg.count = self.ghost[key]
            self.regions[key] = reg
            self.admitted += 1
            if not reg.check(d, dsum, fd, np.array([i]), self.F, self.tol)[0][0]:
                self.own_miss += 1
            if len(todo):
                todo = self._test(reg, d, dsum, fd, todo, out)
        return out

    def nbytes(self):
        """(n_regions,) bytes held per cached region."""
        return np.array([r.nbytes() for r in self.regions.values()], dtype=np.int64)
