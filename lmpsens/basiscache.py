"""Price-region cache for large networks: regions stored as LP bases, membership by solving the basis system.

lmpsens.dcopf.Network solves min c^T x s.t. A x = rhs(l), lb <= x <= ub(l), with rhs(l) = [l; 0] (balance rows
carry the nodal net load l, MW) and the shed bound ub = max(l, 0). An optimal basis B (m basic columns of [A I],
the I columns being slacks of equality rows, fixed at 0) stays optimal at another load l' when it is primal feasible
there: the basic solution

    x_B(l') = B^-1 (rhs(l') - A_N x_N(l')),   x_N = each nonbasic variable at its bound (shed at max(l', 0)),

lies within the basic variables' bounds. Dual feasibility (reduced-cost signs) does not depend on l', so primal
feasible => same basis optimal => same duals, i.e. the same LMPs. A region is then stored as its basis plus a sparse
LU of B (memory ~ nnz of the factors), never as a dense polytope. The load enters x_B through max(l, 0), so unlike
Network.region no split by load sign is needed.

BasisCache keeps at most `cap` regions, tests them in order of visit count and solves with Gurobi on a miss. The
same interface as experiments.case118_sampling.Cache (assign, t_solve, t_lookup, solve_sample, ids, and lmp / info
through .table).
"""

import hashlib
import time

import numpy as np
import scipy.sparse
import scipy.sparse.linalg


def lfu_admit(regions, ghost, cap, key, gmax=None):
    """LFU admission with ghost counts, shared by the region caches. regions: dict key -> region with .count;
    ghost: dict key -> visits of every key seen (already incremented for `key`). Admit while fewer than `cap` are
    cached, else only if ghost[key] exceeds the smallest cached count, which is evicted. The ghost table is bounded
    by gmax (default 20 cap): when over, the uncached keys with the fewest visits are dropped down to gmax / 2.
    Returns (admitted, evicted) bools."""
    gmax = 20 * cap if gmax is None else gmax
    if len(ghost) > gmax:
        out = [k for k in ghost if k not in regions and k != key]
        cnt = np.array([ghost[k] for k in out])
        for j in np.argsort(cnt, kind="stable")[:max(len(ghost) - gmax // 2, 0)]:
            del ghost[out[j]]
    if len(regions) < cap:
        return True, False
    low = min(regions, key=lambda k: regions[k].count)
    if ghost[key] <= regions[low].count:
        return False, False
    del regions[low]
    return True, True


def basis_status(net):
    """Basis of the last Network solve: (vb (n_var,), cb (m,)) int8, Gurobi VBasis / CBasis codes."""
    return (np.asarray(net._x.VBasis, dtype=np.int8), np.asarray(net._rows.CBasis, dtype=np.int8))


def basis_key(vb, cb):
    """16-byte digest identifying a basis."""
    return hashlib.blake2b(vb.tobytes() + cb.tobytes(), digest_size=16).digest()


class BasisRegion:
    """One LP basis of a Network: primal-feasibility test of loads, basic solution x_B affine in (l, max(l, 0)).

    A (m, n_var) sparse constraint matrix, lb / ub (n_var,) bounds at the solve (the shed bound is replaced per load),
    vb (n_var,) / cb (m,) Gurobi basis codes (0 basic, -1 at lower, -2 at upper; cb 0 = slack basic)."""

    def __init__(self, A, lb, ub, vb, cb, sizes, lmp_id):
        G, N = sizes[0], sizes[1]
        m = A.shape[0]
        if (vb == -3).any():
            raise RuntimeError("superbasic variable: not a simplex basis")
        basic, bslack = np.flatnonzero(vb == 0), np.flatnonzero(cb == 0)
        if len(basic) + len(bslack) != m:
            raise RuntimeError("basis has the wrong size")
        B = scipy.sparse.hstack([A[:, basic], scipy.sparse.identity(m, format="csc")[:, bslack]], format="csc")
        self.lu = scipy.sparse.linalg.splu(B)
        xn = np.where(vb == -1, lb, np.where(vb == -2, ub, 0.0))
        xn[basic] = 0.0
        shed = G + np.arange(N)
        self.shed_ub = vb[shed] == -2  # (N,) nonbasic at max(l, 0); its column is e_i in balance row i
        xn[shed] = 0.0
        xn[~np.isfinite(xn)] = 0.0  # free nonbasic (not expected) sits at 0
        self.r0 = -(A @ xn)  # (m,)
        self.lo = np.concatenate([lb[basic], np.zeros(len(bslack))])
        self.hi = np.concatenate([ub[basic], np.zeros(len(bslack))])
        bs = (basic >= G) & (basic < G + N)
        self.bshed_pos, self.bshed_bus = np.flatnonzero(bs), basic[bs] - G  # basic shed: ub = max(l, 0) per load
        self.bspill_pos = np.flatnonzero((basic >= G + N) & (basic < G + 2 * N))
        self.N, self.lmp_id, self.count = N, lmp_id, 0

    def check(self, load, tol):
        """load (n, N) MW -> ok (n,) bool (basis primal feasible within tol MW), shed (n,), spill (n,) MW totals."""
        pos = np.maximum(load, 0.0)
        R = np.repeat(self.r0[:, None], len(load), 1)
        R[:self.N] += (load - self.shed_ub * pos).T
        Y = self.lu.solve(R)  # (m, n)
        hi = np.repeat(self.hi[:, None], len(load), 1)
        hi[self.bshed_pos] = pos[:, self.bshed_bus].T
        ok = ((Y >= self.lo[:, None] - tol) & (Y <= hi + tol)).all(0)
        shed = Y[self.bshed_pos].sum(0) + (self.shed_ub * pos).sum(1)
        return ok, shed, Y[self.bspill_pos].sum(0)

    def nbytes(self):
        """Bytes held: LU factors (CSC data + indices + indptr), permutations and the bound / rhs vectors."""
        f = sum(M.data.nbytes + M.indices.nbytes + M.indptr.nbytes for M in (self.lu.L, self.lu.U))
        return int(f + self.lu.perm_r.nbytes + self.lu.perm_c.nbytes
                   + sum(a.nbytes for a in (self.r0, self.lo, self.hi, self.shed_ub, self.bshed_pos,
                                            self.bshed_bus, self.bspill_pos)))


class BasisCache:
    """Region look-up by stored LP bases, at most `cap` of them; Gurobi solve on a miss.

    Samples are errors x (n, k) MW at buses `idx` (k,) on top of the forecast pd0 (N,): load = pd0 + x at idx.
    Look-up: cached bases in order of visit count (re-sorted per assign call); each tests all still-unassigned
    samples of the batch at once (one LU solve with many right-hand sides). A sample held by none is solved
    (Gurobi, warm-started from the previous basis). Admission (LFU with a ghost count): every basis seen, cached
    or not, keeps a visit count by digest; a new basis is admitted while fewer than `cap` are cached, otherwise
    only if its count exceeds the smallest cached count, which is then evicted. After an admission the rest of
    the batch is tested against it. Region ids returned by assign index distinct LMP vectors (self.lmp, rounded
    to 1e-6 $/MWh for identification); several bases can share one. shed / spill (n,) of the last assign call are
    the MW totals per sample. `keep` (bus indices, default all) limits the stored
    LMP vectors to those buses: on large networks the table of distinct vectors can grow by one per sample. Counters: hits, misses, near (miss whose basis is cached: a tolerance edge),
    admitted, evicted, own_miss (admitted basis that failed its own sample's check)."""

    def __init__(self, net, pd0, idx, cap=50, tol=1e-6, keep=None):
        self.keep = np.arange(net.n_bus) if keep is None else np.asarray(keep)
        self.net, self.pd0, self.idx, self.cap, self.tol = net, np.asarray(pd0, float), np.asarray(idx), cap, tol
        assert net.scarcity is None, "BasisCache needs the plain model (no scarcity)"
        self.A = net._model.getA().tocsc()
        self.regions, self.ghost = {}, {}
        self.lmp, self.info, self._lmp_key = [], [], {}
        self.t_solve, self.t_lookup, self.t_factor, self.solve_sample, self.ids, self.tries = [], 0.0, 0.0, [], [], 0
        self.hits = self.misses = self.near = self.admitted = self.evicted = self.own_miss = 0
        self.table = self

    def _lmp_id(self, lmp, shed, spill):
        lmp = lmp[self.keep]
        key = hashlib.blake2b(np.round(lmp, 6).tobytes(), digest_size=16).digest()
        if key not in self._lmp_key:
            self._lmp_key[key] = len(self.lmp)
            self.lmp.append(lmp.copy())
            self.info.append(dict(shed_mw=shed, spill_mw=spill))
            self.ids.append(self._lmp_key[key])
        return self._lmp_key[key]

    def _admit(self, key):
        """Whether a basis with digest `key` (not cached) enters; evicts the least-visited one if full."""
        admit, ev = lfu_admit(self.regions, self.ghost, self.cap, key)
        self.evicted += ev
        return admit

    def _test(self, reg, load, out, shed, spill, todo):
        """Test samples todo against reg; fill out / shed / spill for those it holds; return the rest."""
        t0 = time.perf_counter()
        self.tries += len(todo)
        ok, sh, sp = reg.check(load[todo], self.tol)
        hit = todo[ok]
        out[hit], shed[hit], spill[hit] = reg.lmp_id, sh[ok], sp[ok]
        reg.count += len(hit)
        self.ghost[reg.key] += len(hit)
        self.t_lookup += time.perf_counter() - t0
        return todo[~ok], len(hit)

    def assign(self, x, offset, first):
        """(n,) LMP-vector id of samples x (n, k); `first` maps id -> first run-level sample index."""
        n = len(x)
        load = np.repeat(self.pd0[None], n, 0)
        load[:, self.idx] += x
        out, shed, spill = np.full(n, -1), np.zeros(n), np.zeros(n)
        todo = np.arange(n)
        for reg in sorted(self.regions.values(), key=lambda r: -r.count):
            if not len(todo):
                break
            todo, h = self._test(reg, load, out, shed, spill, todo)
            self.hits += h
        net, (G, N) = self.net, self.net._sizes[:2]
        while len(todo):
            i, todo = todo[0], todo[1:]
            t0 = time.perf_counter()
            res = net.solve(load[i])
            self.t_solve.append(time.perf_counter() - t0)
            self.solve_sample.append(offset + int(i))
            self.misses += 1
            X = net._x.X
            shed[i], spill[i] = res.shed.sum(), X[G + N:G + 2 * N].sum()
            out[i] = self._lmp_id(res.lmp, shed[i], spill[i])
            vb, cb = basis_status(net)
            key = basis_key(vb, cb)
            self.ghost[key] = self.ghost.get(key, 0) + 1
            if key in self.regions:
                self.near += 1
                self.regions[key].count += 1
                continue
            if not self._admit(key):
                continue
            t0 = time.perf_counter()
            reg = BasisRegion(self.A, np.asarray(net._x.LB), np.asarray(net._x.UB), vb, cb, net._sizes, out[i])
            self.t_factor += time.perf_counter() - t0
            reg.count = self.ghost[key]
            reg.key = key
            self.regions[key] = reg
            self.admitted += 1
            if not reg.check(load[i:i + 1], self.tol)[0][0]:
                self.own_miss += 1
            if len(todo):
                todo, h = self._test(reg, load, out, shed, spill, todo)
                self.hits += h
        for r, i in zip(*np.unique(out, return_index=True)):
            first.setdefault(int(r), offset + int(i))
        self.shed, self.spill = shed, spill
        return out

    def nbytes(self):
        """(n_regions,) bytes held per cached region."""
        return np.array([r.nbytes() for r in self.regions.values()], dtype=np.int64)
