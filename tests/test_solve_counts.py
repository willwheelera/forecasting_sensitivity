"""Solve-count bookkeeping equals the number of Network.solve calls (counted by a wrapper on the class)."""

import numpy as np
import pytest

from lmpsens.dcopf import Network, pjm5bus
from lmpsens.regions import RayMap, explore


@pytest.fixture
def solve_calls(monkeypatch):
    calls = []
    orig = Network.solve

    def counting(self, load, pmax=None):
        calls.append(1)
        return orig(self, load, pmax)
    monkeypatch.setattr(Network, "solve", counting)
    return calls


def _setup():
    F = np.array([0.0, 360.0, 220.0, 220.0, 0.0])
    P = np.zeros((5, 2))
    P[1, 0] = P[3, 1] = 1.0
    return pjm5bus(), F, P


def test_raymap_solves_equals_network_solve_calls(solve_calls):
    net, F, P = _setup()
    rmap = RayMap(net, F, P)
    x = np.random.default_rng(1).normal(0, 60, (400, 2))
    rmap.assign(x)
    assert rmap.solves == len(solve_calls) >= 2
    n0 = len(solve_calls)
    rmap.assign(x)                                   # every point is in a known cell now: no new solves
    assert len(solve_calls) == n0 == rmap.solves


def test_explore_solves_equals_network_solve_calls(solve_calls):
    net, F, P = _setup()
    sd = np.array([36.0, 22.0])
    rm = explore(net, F, P, np.array([-8 * sd, 8 * sd]), lambda n, off: abs(off) / np.sqrt((n * sd) ** 2 @ np.ones(2)) < 4)
    assert rm.solves == len(solve_calls) >= 2


def test_case118_cache_solves_equals_network_solve_calls(solve_calls):
    from experiments.case118_sampling import Cache, Regions
    from lmpsens.matpower import pglib_case
    case, net = pglib_case()
    loaded = np.flatnonzero(case.pd > 0)
    P = np.zeros((net.n_bus, len(loaded)))
    P[loaded, np.arange(len(loaded))] = 1.0
    x = np.random.default_rng(3).standard_normal((200, len(loaded))) * 0.3 * case.pd[loaded]
    look = Cache(Regions(net, case.pd, P, {}))
    look.assign(x, 0, {})
    assert len(look.t_solve) == len(solve_calls) >= 3
