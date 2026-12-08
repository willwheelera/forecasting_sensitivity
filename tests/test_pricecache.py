"""PriceCache against direct Network.solve: LMPs ($/MWh) and shed / spill totals (MW) on every sample."""

import numpy as np

from lmpsens.dcopf import Network, three_bus
from lmpsens.matpower import pglib_case
from lmpsens.basiscache import lfu_admit
from lmpsens.pricecache import PriceCache, ptdf


def _direct(net, D):
    """Direct solves -> lmp (n, N), shed (n,), spill (n,), cost (n,) $/h; spill read from the LP variables
    [g, shed, spill, ...]."""
    G, N = len(net.gen_bus), net.n_bus
    lmp, shed, spill, cost = [], [], [], []
    for d in D:
        r = net.solve(d)
        lmp.append(r.lmp)
        shed.append(r.shed.sum())
        spill.append(net._x.X[G + N:G + 2 * N].sum())
        cost.append(r.cost)
    return np.array(lmp), np.array(shed), np.array(spill), np.array(cost)


def _check(net, D, cap, batch, lmp_buses=None):
    """Cache vs direct: shed, spill, cost on every sample; LMPs at lmp_buses (default all; where duals are not
    unique only the cost, i.e. the dual objective, certifies the cached duals as optimal)."""
    c = PriceCache(net, cap=cap)
    outs = [c.assign(D[s:s + batch]) for s in range(0, len(D), batch)]
    lmp, shed, spill, cost = (np.concatenate([o[k] for o in outs]) for k in ("lmp", "shed", "spill", "cost"))
    l, s, p, z = _direct(net, D)
    b = slice(None) if lmp_buses is None else lmp_buses
    assert np.abs(lmp[:, b] - l[:, b]).max() < 1e-6
    assert np.abs(shed - s).max() < 1e-6
    assert np.abs(spill - p).max() < 1e-6
    assert np.abs(cost - z).max() < 1e-6 * (1 + np.abs(z).max())
    assert c.own_miss == 0 and c.conflict == 0
    return c


def test_ptdf_matches_solved_flows():
    net = three_bus()
    inj = np.array([70.0, -20.0, -50.0])
    # f_l = (theta_i - theta_j) / x_l with B theta = inj, theta_ref = 0
    B = np.array([[2.0, -1, -1], [-1, 2, -1], [-1, -1, 2]])
    th = np.r_[0.0, np.linalg.solve(B[1:, 1:], inj[1:])]
    f = np.array([th[0] - th[1], th[0] - th[2], th[1] - th[2]])
    assert np.allclose(ptdf(net) @ inj, f)


def test_three_bus_all_regions():
    """Load at bus 3 across every breakpoint (spill, wind, cheap, congested, shed); buses 1, 2 have zero load."""
    rng = np.random.default_rng(0)
    D = np.zeros((400, 3))
    D[:, 2] = rng.uniform(-60.0, 340.0, 400)
    c = _check(three_bus(), D, cap=10, batch=100)
    assert c.misses <= 10 and c.near == 0


def test_same_bus_ties_are_exact():
    """Two equal-cost generators at bus 1: grouped, so the region test misses no member."""
    net = Network(n_bus=3, lines=[(0, 1), (0, 2), (1, 2)], reactance=[1.0, 1.0, 1.0],
                  flow_limit=[np.inf, 120.0, np.inf], gen_bus=[0, 0, 1], gen_cost=[20.0, 20.0, 50.0],
                  gen_pmax=[100.0, 100.0, 200.0])
    rng = np.random.default_rng(1)
    D = np.zeros((300, 3))
    D[:, 2] = rng.uniform(10.0, 170.0, 300)  # cheap region only: lam = 20 everywhere
    c = _check(net, D, cap=10, batch=100)
    assert c.misses == 1 and c.near == 0


def test_dual_degenerate_zero_load_bus():
    """Radial 0 - 1 - 2, both lines 100 MW, gen at 0, load at 2, bus 1 has zero load. Above 100 MW both lines bind
    and bus 2 sheds: lam_0 = 20, lam_2 = VOLL, lam_1 anywhere in [20, VOLL]. Only buses 0, 2 and the cost are
    unique."""
    net = Network(n_bus=3, lines=[(0, 1), (1, 2)], reactance=[1.0, 1.0], flow_limit=[100.0, 100.0],
                  gen_bus=[0], gen_cost=[20.0], gen_pmax=[400.0])
    rng = np.random.default_rng(3)
    D = np.zeros((300, 3))
    D[:, 2] = rng.uniform(50.0, 200.0, 300)
    c = _check(net, D, cap=10, batch=100, lmp_buses=[0, 2])
    assert any(not r.dual_unique for r in c.regions.values())


def test_cross_bus_ties_non_exact_paths():
    """Equal-cost generators at buses 0 and 1, no line limits: A = [1 1] has rank 1 < 2 free units, so regions
    are not exact and use the interior systems, variants and the minimum-norm system."""
    net = Network(n_bus=3, lines=[(0, 1), (0, 2), (1, 2)], reactance=[1.0, 1.0, 1.0],
                  flow_limit=[np.inf, np.inf, np.inf], gen_bus=[0, 1], gen_cost=[20.0, 20.0],
                  gen_pmax=[100.0, 100.0])
    rng = np.random.default_rng(4)
    D = np.zeros((300, 3))
    D[:, 2] = rng.uniform(10.0, 190.0, 300)
    c = _check(net, D, cap=10, batch=50)
    regs = list(c.regions.values())
    assert any(not r.exact for r in regs)
    assert any(r.last is not None or len(r.systems) > 1 for r in regs)


def test_cap_and_eviction():
    rng = np.random.default_rng(2)
    D = np.zeros((300, 3))
    D[:, 2] = rng.uniform(-60.0, 340.0, 300)
    c = _check(three_bus(), D, cap=2, batch=50)
    assert len(c.regions) <= 2


def test_case118_matches_direct():
    case, net = pglib_case()
    rng = np.random.default_rng(118)
    idx = np.flatnonzero(case.pd > 0)
    D = np.repeat(case.pd[None], 600, 0)
    D[:, idx] += rng.standard_normal((600, len(idx))) * 0.1 * case.pd[idx]
    c = _check(net, D, cap=50, batch=200)
    assert c.misses < 100


def _radial():
    """Radial 0 - 1 - 2 of test_dual_degenerate_zero_load_bus: lam_1 is not unique once bus 2 sheds."""
    return Network(n_bus=3, lines=[(0, 1), (1, 2)], reactance=[1.0, 1.0], flow_limit=[100.0, 100.0],
                   gen_bus=[0], gen_cost=[20.0], gen_pmax=[400.0])


def test_dual_unique_flag_and_unique_lmps():
    """Below 100 MW (no shedding) the duals are unique and every LMP equals the direct one; above, the flag is False
    on every sample, hits and solves alike."""
    net = _radial()
    D = np.zeros((200, 3))
    D[:, 2] = np.random.default_rng(5).uniform(20.0, 90.0, 200)
    c = PriceCache(net, cap=10)
    o = c.assign(D)
    assert o["dual_unique"].all() and all(r.dual_unique for r in c.regions.values())
    assert np.abs(o["lmp"] - _direct(net, D)[0]).max() < 1e-6
    D[:, 2] += 100.0
    o = c.assign(D)
    assert not o["dual_unique"].any() and (~o["solved"]).sum() > 0


def test_near_miss_tie_and_conflict():
    """Force near misses (the cached region's test fails) with a perturbed cached lam: moving lam at zero-load bus 1
    leaves the dual objective unchanged (dual_tie, gap 0); moving lam at load bus 2 changes it by 5 d_2 $/h
    (conflict)."""
    net = _radial()
    d = np.array([[0.0, 0.0, 150.0]])
    c = PriceCache(net, cap=10)
    c.assign(d)
    (reg,) = c.regions.values()
    reg.check = lambda d, dsum, fd, idx, F, tol: (np.zeros(len(idx), bool), np.zeros(len(idx)), np.zeros(len(idx)))
    lam0 = reg.lam.copy()
    reg.lam = lam0 + np.array([0.0, 7.0, 0.0])
    c.assign(d)
    assert (c.near, c.dual_tie, c.conflict) == (1, 1, 0) and c.tie_gaps[-1] < 1e-6
    reg.lam = lam0 + np.array([0.0, 0.0, 5.0])
    c.assign(d)
    assert (c.near, c.dual_tie, c.conflict) == (2, 1, 1) and abs(c.tie_gaps[-1] - 750.0) < 1e-6


def test_lfu_admit_ghost_pruning():
    """gmax = 4: with 5 ghost keys, uncached keys other than the one being admitted are dropped, fewest visits
    first, until gmax / 2 = 2 entries remain: all of b, c, d go, leaving cached a and the admitted e."""
    class R:
        count = 0
    regions = {"a": R()}
    regions["a"].count = 5
    ghost = {"a": 5, "b": 1, "c": 3, "d": 2, "e": 1}
    adm, ev = lfu_admit(regions, ghost, cap=1, key="e", gmax=4)
    assert set(ghost) == {"a", "e"}
    assert (adm, ev) == (False, False)
    ghost["e"] = 9
    assert lfu_admit(regions, ghost, cap=1, key="e", gmax=4) == (True, True) and "a" not in regions
