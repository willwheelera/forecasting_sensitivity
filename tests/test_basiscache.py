import numpy as np

from lmpsens.basiscache import BasisCache
from lmpsens.dcopf import three_bus
from lmpsens.matpower import pglib_case


def _direct(net, pd0, idx, x):
    """(n, N) LMPs, (n,) shed MW, (n,) cost from one Gurobi solve per sample."""
    out = []
    for xi in x:
        load = pd0.copy()
        load[idx] += xi
        r = net.solve(load)
        out.append((r.lmp, r.shed.sum(), r.cost))
    return (np.array([o[k] for o in out]) for k in range(3))


def test_three_bus_matches_direct_including_breakpoints():
    """Load at bus 3 over all five price regions, plus the breakpoints 0, 50, 180, 280 MW themselves (degenerate:
    two bases optimal, LMP not unique), with zero-load buses 1-2 (shed fixed at 0)."""
    net = three_bus()
    pd0, idx = np.zeros(3), np.array([2])
    rng = np.random.default_rng(0)
    d = np.concatenate([rng.uniform(-60, 340, 300), [0.0, 50.0, 180.0, 280.0] * 3])
    c = BasisCache(net, pd0, idx, cap=10)
    reg = np.concatenate([c.assign(d[s:s + 50, None], s, {}) for s in range(0, len(d), 50)])
    lmp_c, shed_c = np.array(c.lmp)[reg], c.shed  # shed of the last batch only
    lmp_d, shed_d, cost_d = _direct(net, pd0, idx, d[:, None])
    brk = np.isin(d, [0.0, 50.0, 180.0, 280.0])
    np.testing.assert_allclose(lmp_c[~brk], lmp_d[~brk], atol=1e-6)
    # at a breakpoint the cached price is one of the two adjacent region prices
    adj = {0.0: (-1000.0, 0.0), 50.0: (0.0, 20.0), 180.0: (20.0, 80.0), 280.0: (80.0, 1000.0)}
    for v, p in zip(d[brk], lmp_c[brk, 2]):
        assert np.isclose(p, adj[v]).any(), (v, p)
    np.testing.assert_allclose(shed_c, shed_d[-len(shed_c):], atol=1e-6)
    assert c.hits > 0.9 * len(d) and c.own_miss == 0


def test_cap_respected_and_evicts():
    net = three_bus()
    pd0, idx = np.zeros(3), np.array([2])
    rng = np.random.default_rng(1)
    c = BasisCache(net, pd0, idx, cap=2)
    for s in range(10):
        d = rng.uniform(-60, 340, (40, 1))
        reg = c.assign(d, 40 * s, {})
        assert len(c.regions) <= 2
        lmp_d, _, _ = _direct(net, pd0, idx, d)
        np.testing.assert_allclose(np.array(c.lmp)[reg], lmp_d, atol=1e-6)
    assert c.evicted > 0
    # the two kept are the most visited bases (ghost counts)
    top = sorted(c.ghost.values())[-2:]
    assert sorted(r.count for r in c.regions.values()) == top


def test_case118_matches_direct():
    case, net = pglib_case()
    pd0 = case.pd
    idx = np.flatnonzero(pd0 > 0)
    x = np.random.default_rng(2).standard_normal((300, len(idx))) * 0.1 * pd0[idx]
    c = BasisCache(net, pd0, idx, cap=5)
    reg = np.concatenate([c.assign(x[s:s + 100], s, {}) for s in range(0, 300, 100)])
    lmp_d, shed_d, _ = _direct(net, pd0, idx, x)
    assert np.abs(np.array(c.lmp)[reg] - lmp_d).max() < 1e-6
    assert len(c.regions) <= 5 and c.misses < 300 and c.own_miss == 0
