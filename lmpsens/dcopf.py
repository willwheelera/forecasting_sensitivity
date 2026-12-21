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
    spill: np.ndarray = None  # MW of relief load (over-generation), per bus
    reserve_price: float = None  # $/MW-h, dual of the reserve requirement row (scarcity only)
    reserve: float = None  # MW of reserve cleared, sum of r_g (scarcity only)
    reserve_short: float = None  # MW of the requirement met by the shortage curve, sum of d_k (scarcity only)
    line_slack: np.ndarray = None  # MW of limit violated, per line (0 where unlimited), line-penalty only


@dataclass(frozen=True)
class Scarcity:
    """Optional ISO-style scarcity pricing of Network (both parts optional; the default Scarcity() changes nothing).

    line_penalty: stepped penalty curve ((width MW, price $/MWh), ...), one curve for all limited lines. Line l may carry
        |f_l| <= limit_l + sum_k s_lk with 0 <= s_lk <= width_k at price_k per MW (the last width may be inf), so its
        congestion shadow price never exceeds the top price.
    reserve_req, reserve_curve: system-wide reserve requirement R MW and stepped shortage curve ((width MW, price
        $/MWh), ...): reserve r_g >= 0 with g + r_g <= pmax_g, sum_g r_g + sum_k d_k >= R, 0 <= d_k <= width_k at price_k.
        Every generator counts (no commitment), so the spare capacity of the whole fleet is what meets R. The energy LMP
        includes the reserve price through the capacity coupling. Shedding stays at VOLL. Needs sum of widths >= R."""

    line_penalty: tuple = None
    reserve_req: float = 0.0
    reserve_curve: tuple = None

    @property
    def has_line(self):
        return bool(self.line_penalty)

    @property
    def has_reserve(self):
        return bool(self.reserve_curve) and self.reserve_req > 0


def capped_lmp(lmp, voll):
    """min(lmp, voll) $/MWh, any shape; the price used for every statistic.

    With shedding at VOLL the LMP is not unique where a bus sheds: the optimal duals form a face [lambda_dn, lambda_up]
    and the solver returns some vertex. At a bus i with shed_i > 0 the shed variable's reduced-cost condition makes
    every optimal dual satisfy lambda_i = VOLL + e_i with e_i >= 0 (the multiplier of shed_i <= load_i, positive only
    when the bus is fully shed, where e_i can be > 0). So lambda_dn >= VOLL there and the capped price is unique and
    equals min(lambda_dn, VOLL) = VOLL. Where shed_i = 0 (e.g. a bus with no sheddable load behind congestion) the cap is
    a price ceiling by definition; the argument above does not apply there."""
    return np.minimum(lmp, voll)


class Network:
    """DC network with linear generator costs, load shedding at VOLL and costly spill.

    Generator output lies in [gen_pmin, gen_pmax] (MW; pmin defaults to 0).

    Spill absorbs net load the network can't (e.g. total net load below zero), so the
    LP is feasible for any sample. It is a relief load at every bus costing spill_cost
    per MW, the mirror image of shedding, so the LMP where it is marginal is -spill_cost.
    """

    def __init__(self, n_bus, lines, reactance, flow_limit, gen_bus, gen_cost,
                 gen_pmax, voll=1000.0, spill_cost=None, ref_bus=0, gen_pmin=None, scarcity=None):
        self._kw = dict(n_bus=n_bus, lines=lines, reactance=reactance, flow_limit=flow_limit, gen_bus=gen_bus,
                        gen_cost=gen_cost, gen_pmax=gen_pmax, voll=voll, spill_cost=spill_cost, ref_bus=ref_bus,
                        gen_pmin=gen_pmin)
        self.scarcity = scarcity if scarcity is not None and (scarcity.has_line or scarcity.has_reserve) else None
        self.n_bus = n_bus
        self.lines = list(lines)
        self.reactance = np.asarray(reactance, dtype=float)
        self.flow_limit = np.asarray(flow_limit, dtype=float)
        self.gen_bus = np.asarray(gen_bus, dtype=int)
        self.gen_cost = np.asarray(gen_cost, dtype=float)
        self.gen_pmax = np.asarray(gen_pmax, dtype=float)
        self.gen_pmin = np.zeros(len(self.gen_pmax)) if gen_pmin is None else np.asarray(gen_pmin, dtype=float)
        self.voll = voll
        if self.scarcity is not None and self.scarcity.has_reserve:
            top = max(p_ for _, p_ in self.scarcity.reserve_curve)
            cap = voll - float(np.max(gen_cost)) - 1.0
            if top > cap:  # a shortage step at VOLL would make shedding load cheaper than holding the reserve
                raise ValueError(f"reserve shortage price {top:g} must be <= VOLL - max marginal cost - 1 = {cap:g} $/MWh, "
                                 "or the LP sheds load to hold reserve")
        self.spill_cost = voll if spill_cost is None else spill_cost
        self.ref_bus = ref_bus

        N, L, G = n_bus, len(self.lines), len(self.gen_bus)
        # sparse: dense (N + L, G + 3N + L) is ~2 GB on texas2k
        import scipy.sparse

        fr, to = np.asarray(self.lines, dtype=int).reshape(L, 2).T
        incidence = scipy.sparse.csr_matrix((np.r_[np.ones(L), -np.ones(L)], (np.r_[np.arange(L), np.arange(L)],
                                             np.r_[fr, to])), shape=(L, N))  # +1 at from-bus, -1 at to-bus
        gen_map = scipy.sparse.csr_matrix((np.ones(G), (self.gen_bus, np.arange(G))), shape=(N, G))

        # variables: [g (G), shed (N), spill (N), theta (N), f (L)]
        self._sizes = (G, N, N, N, L)
        self._c = np.concatenate([self.gen_cost, np.full(N, voll),
                                  np.full(N, self.spill_cost), np.zeros(N + L)])
        eye = scipy.sparse.identity
        balance = scipy.sparse.hstack([gen_map, eye(N), -eye(N), scipy.sparse.csr_matrix((N, N)), -incidence.T])
        flow_def = scipy.sparse.hstack([scipy.sparse.csr_matrix((L, G + 2 * N)),
                                        -scipy.sparse.diags(1.0 / self.reactance) @ incidence, eye(L)])
        A_eq = scipy.sparse.vstack([balance, flow_def]).tocsr()

        lb = np.zeros(G + 3 * N + L)
        lb[:G] = self.gen_pmin
        ub = np.full(G + 3 * N + L, np.inf)
        ub[:G] = self.gen_pmax
        lb[G + 2 * N:G + 3 * N] = -np.inf  # theta free except at the reference bus
        lb[G + 2 * N + ref_bus] = ub[G + 2 * N + ref_bus] = 0.0
        lb[G + 3 * N:] = -self.flow_limit  # +-inf for unlimited lines
        ub[G + 3 * N:] = self.flow_limit
        sc = self.scarcity
        self._cap = self._req = self._r = self._d = self._s = None
        nx0 = G + 3 * N + L
        if sc is not None:
            lim = np.flatnonzero(np.isfinite(self.flow_limit))
            c_ex, lb_ex, ub_ex = [], [], []  # extra columns after [g, shed, spill, theta, f]
            nlim, K1 = len(lim), (len(sc.line_penalty) if sc.has_line else 0)
            if sc.has_line:
                lb[nx0 - L + lim] = -np.inf  # limited lines: the limit moves into the rows below, plus slack
                ub[nx0 - L + lim] = np.inf
                w, pr = np.array(sc.line_penalty, dtype=float).T
                c_ex.append(np.tile(pr, nlim)), lb_ex.append(np.zeros(nlim * K1)), ub_ex.append(np.tile(w, nlim))
            if sc.has_reserve:
                ub[:G] = np.inf  # generator capacity moves into the rows g + r <= pmax
                w, pr = np.array(sc.reserve_curve, dtype=float).T
                assert w.sum() >= sc.reserve_req, "shortage curve widths must sum to at least the requirement"
                c_ex.append(np.zeros(G)), lb_ex.append(np.zeros(G)), ub_ex.append(np.full(G, np.inf))
                c_ex.append(pr), lb_ex.append(np.zeros(len(pr))), ub_ex.append(w)
            n_ex = sum(len(v) for v in c_ex)
            self._model = gp.Model(env=_gurobi_env())
            self._x = self._model.addMVar(nx0 + n_ex, lb=np.concatenate([lb, *lb_ex]), ub=np.concatenate([ub, *ub_ex]))
            self._c = np.concatenate([self._c, *c_ex])
            self._model.setObjective(self._c @ self._x, GRB.MINIMIZE)
            self._rows = self._model.addMConstr(scipy.sparse.hstack([A_eq, scipy.sparse.csr_matrix((N + L, n_ex))]).tocsr(),
                                                self._x, "=", np.zeros(N + L))
            o = nx0
            if sc.has_line:
                fcol = scipy.sparse.csr_matrix((np.ones(nlim), (np.arange(nlim), nx0 - L + lim)), shape=(nlim, nx0))
                slk = scipy.sparse.kron(scipy.sparse.identity(nlim), np.ones((1, K1)))  # (nlim, nlim K1): sum over segments
                pad = scipy.sparse.csr_matrix((nlim, n_ex - nlim * K1))
                A_lim = scipy.sparse.vstack([scipy.sparse.hstack([fcol, -slk, pad]), scipy.sparse.hstack([-fcol, -slk, pad])])
                self._lim_rows = self._model.addMConstr(A_lim.tocsr(), self._x, "<", np.r_[self.flow_limit[lim], self.flow_limit[lim]])
                self._s, o = self._x[o:o + nlim * K1], o + nlim * K1
                self._lim = lim
            if sc.has_reserve:
                self._r, o = self._x[o:o + G], o + G
                self._d = self._x[o:]
                self._cap = self._model.addConstr(self._x[:G] + self._r <= self.gen_pmax)
                self._req = self._model.addConstr(self._r.sum() + self._d.sum() >= sc.reserve_req)
        else:
            self._model = gp.Model(env=_gurobi_env())
            self._x = self._model.addMVar(nx0, lb=lb, ub=ub)
            self._model.setObjective(self._c @ self._x, GRB.MINIMIZE)
            self._rows = self._model.addMConstr(A_eq, self._x, "=", np.zeros(N + L))

    def solve(self, load, pmax=None, shed_cap=None) -> OPFResult:
        """Dispatch for nodal net load `load` (MW); `pmax` overrides generator limits; `shed_cap` (N,) MW overrides
        the shed bounds max(load, 0), e.g. to perturb only the balance rows (the derivative the LMP dual measures)."""
        load = np.asarray(load, dtype=float)
        pmax = self.gen_pmax if pmax is None else np.asarray(pmax, dtype=float)
        G, N, _, _, L = self._sizes

        if self._cap is None:
            self._x[:G].UB = pmax
        else:
            self._cap.RHS = pmax
        self._x[G:G + N].UB = np.maximum(load, 0.0) if shed_cap is None else shed_cap  # shed
        self._rows[:N].RHS = load
        self._model.optimize()
        if self._model.Status != GRB.OPTIMAL:
            raise RuntimeError(f"DC-OPF failed: Gurobi status {self._model.Status}")
        x = self._x.X
        extra = {}
        if self.scarcity is not None:
            if self._s is not None:
                slack = np.zeros(L)
                slack[self._lim] = self._s.X.reshape(len(self._lim), -1).sum(1)
                extra["line_slack"] = slack
            if self._req is not None:
                extra.update(reserve_price=float(self._req.Pi), reserve=float(self._r.X.sum()), reserve_short=float(self._d.X.sum()))
        return OPFResult(
            lmp=self._rows[:N].Pi.copy(),
            gen=x[:G],
            flow=x[G + 3 * N:G + 3 * N + L],
            shed=x[G:G + N],
            cost=self._model.ObjVal,
            spill=x[G + N:G + 2 * N],
            **extra,
        )

    def with_scarcity(self, scarcity) -> "Network":
        """A new Network of the same system with `scarcity` (a Scarcity, or None for none)."""
        return Network(**self._kw, scarcity=scarcity)

    def region(self, load, pmax=None) -> "PriceRegion":
        """Solve at `load` and return the price region of the optimal basis, {l : G l <= h}.

        Within one basis the basic variables are affine in load, x_B(l) = x_B(l0) + J (l - l0)
        with J = B^-1 (dRHS/dl - N dx_N/dl), and the duals (LMPs) are constant; the region ends
        where a basic variable reaches a bound. With linear costs these are the only events,
        so no solves beyond this one are needed to describe the region. Shedding is bounded by
        max(load, 0), which is linear in load only while the load keeps its sign, so the region
        also ends where a bus load changes sign.
        """
        assert self.scarcity is None, "region needs the plain model (no scarcity)"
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


class DualFace:
    """Range of the LMP at one bus over the optimal dual face of a Network's DC-OPF.

    The primal is min c^T x s.t. A x = b, l <= x <= u (b: nodal load on the balance rows, 0 on the flow rows; the
    shed bounds u = max(load, 0)). Its dual is max b^T y + l^T a - u^T e s.t. A^T y + a - e = c, a, e >= 0, with
    a_j = 0 where l_j = -inf and e_j = 0 where u_j = inf; y on the balance rows is the LMP (Gurobi Pi). Adding
    b^T y + l^T a - u^T e >= D* - tol (D* the dual optimum, = the primal C*) gives the optimal face; max / min of y_i over it are the
    right / left derivatives of C in the withdrawal at bus i (shed bounds fixed). One gurobipy model, separate from
    the Network's, so the Network's warm start is untouched; only the face row is replaced per call. The
    generator upper bounds are copied from the Network once, at construction (later pmax changes are not seen).
    """

    def __init__(self, net):
        assert net.scarcity is None, "DualFace needs the plain model (no scarcity)"
        net._model.update()
        G, N, _, _, L = net._sizes
        A = net._model.getA().tocsc()  # (N + L, nx)
        lb, ub = net._x.LB.copy(), net._x.UB.copy()
        ub[G:G + N] = 0.0  # shed bounds are finite and set per call (before any solve the model holds inf)
        nx = A.shape[1]
        self._N, self._G, self._nx, self._L = N, G, nx, L
        self._lb, self._ub = np.where(np.isfinite(lb), lb, 0.0), np.where(np.isfinite(ub), ub, 0.0)
        self._model = gp.Model(env=_gurobi_env())
        # the face row cuts at C* - tol with tol ~ 1e-9 |C*|: the dual LP's own residuals must be smaller than that
        self._model.Params.FeasibilityTol = self._model.Params.OptimalityTol = 1e-9
        self._model.Params.NumericFocus = 2
        self._y = self._model.addMVar(N + L, lb=-np.inf)
        self._a = self._model.addMVar(nx, ub=np.where(np.isfinite(lb), np.inf, 0.0))
        self._e = self._model.addMVar(nx, ub=np.where(np.isfinite(ub), np.inf, 0.0))
        self._rows = self._model.addConstr(A.T @ self._y + self._a - self._e == net._c)
        self._net, self._face = net, None

    def bounds(self, load, cost, i, tol=None, shed_cap=None, warm=False):
        """(up, dn, ok) $/MWh: max and min of the LMP at bus index i over duals with objective >= D* - tol, for nodal
        load (N,) MW with primal optimal cost `cost` $. D* is this model's own dual optimum (one extra LP): cutting at
        the primal C* instead makes the face empty for tol below ~1e-8 |C*| on large cases, since C* carries the
        primal solver's tolerances. tol defaults to 1e-9 max(1, |cost|). Because the cut admits duals up to tol below
        the optimum, up / dn are chord slopes of the cost over about tol / (change in slope) MW on each side, not
        exact one-sided derivatives; harmless unless another kink lies that close.
        ok is False if any LP is not solved to optimality (up / dn then +inf / -inf for unbounded or infeasible-or-
        unbounded, nan otherwise) or |D* - cost| > 1e-6 max(1, |cost|). After the call, self.n_lps is the number of
        LPs solved (1 if D* fails) and self.dstar_ok the |D* - cost| check.
        warm=True starts D* from the Network's current basis, so its last solve must have been at this load."""
        G, N, m = self._G, self._N, self._model
        load = np.asarray(load, dtype=float)
        tol = 1e-9 * max(1.0, abs(cost)) if tol is None else tol
        ub = self._ub.copy()
        ub[G:G + N] = np.maximum(load, 0.0) if shed_cap is None else shed_cap
        if self._face is not None:
            m.remove(self._face)
            self._face = None
        oy = np.zeros(N + self._L)
        oy[:N] = load
        self._y.Obj, self._a.Obj, self._e.Obj = oy, self._lb, -ub  # dual objective b^T y + l^T a - u^T e
        m.ModelSense = GRB.MAXIMIZE
        if warm:
            # the Network's optimal basis maps to a dual optimal basis: y basic on nonbasic (tight) rows, a_j basic for
            # x_j at its lower bound, e_j for x_j at its upper; cold, D* takes ~7000 iterations on texas2k
            m.update()  # a basis set with the face-row removal still pending is ignored
            vb, cb = np.asarray(self._net._x.VBasis), np.asarray(self._net._rows.CBasis)
            self._y.VBasis = np.where(cb == -1, 0, -1)
            self._a.VBasis, self._e.VBasis = np.where(vb == -1, 0, -1), np.where(vb == -2, 0, -1)
            self._rows.CBasis = np.full(self._nx, -1)
        m.optimize()
        self.n_lps, self.dstar_ok = 1, False
        if m.Status != GRB.OPTIMAL:
            return np.nan, np.nan, False
        d_star = m.ObjVal
        self.dstar_ok = abs(d_star - cost) <= 1e-6 * max(1.0, abs(cost))
        self._face = m.addConstr(oy @ self._y + self._lb @ self._a - ub @ self._e >= d_star - tol)
        oy[:] = 0.0
        oy[i] = 1.0
        self._y.Obj, self._a.Obj, self._e.Obj = oy, 0.0, 0.0
        out, ok = [], self.dstar_ok
        for sense, bad in ((GRB.MAXIMIZE, np.inf), (GRB.MINIMIZE, -np.inf)):
            m.ModelSense = sense
            m.optimize()
            self.n_lps += 1
            st = m.Status
            out.append(m.ObjVal if st == GRB.OPTIMAL else (bad if st in (GRB.UNBOUNDED, GRB.INF_OR_UNBD) else np.nan))
            ok = ok and st == GRB.OPTIMAL
        return out[0], out[1], ok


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
    520 MW), Sundance (D, $35, 200 MW), Brighton (E, $10, 600 MW); these are Li's
    offers, the default. The base case (experiments/pjm5_models.CASES["base"]) raises
    Solitude to $100/MWh, with loads 320/220/260 MW at B, C, D (800 MW); Li's own
    loads are 300 MW at each. Lines A-B (limit 400 MW) and E-D (limit 240 MW) are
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
