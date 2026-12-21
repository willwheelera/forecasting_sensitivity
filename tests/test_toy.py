import numpy as np
import pytest

from lmpsens.dcopf import three_bus
from lmpsens.distributions import Gaussian, StudentT
from scipy import stats

from lmpsens.estimators import (importance_weights, kl_worst_case, pareto_khat, reweighted_mean,
                                score_function)
from lmpsens.exact1d import find_breakpoints

DISTS = [Gaussian(0.3, 1.7), StudentT(-0.2, 1.3, 3.5)]


@pytest.fixture(scope="module")
def price_map():
    net = three_bus()
    return find_breakpoints(lambda xi: net.solve([0.0, 0.0, 200.0 + xi]).lmp, -400.0, 400.0, n_grid=161)


def test_three_bus_regions(price_map):
    # hand-derived: spill at -1000 $/MWh below D = 0, wind covers D <= 50, line 1-3 binds at 2D/3 = 120,
    # gen 2 maxes at D = 280
    np.testing.assert_allclose(200.0 + price_map.breakpoints, [0.0, 50.0, 180.0, 280.0], atol=1e-6)
    np.testing.assert_allclose(price_map.levels[:, 2], [-1000.0, 0.0, 20.0, 80.0, 1000.0], atol=1e-6)


def test_breakpoints_found_within_one_grid_cell():
    f = lambda x: np.array([np.searchsorted([0.10, 0.11, 0.12], x)], dtype=float)
    pc = find_breakpoints(f, -1.0, 1.0, n_grid=5)
    np.testing.assert_allclose(pc.breakpoints, [0.10, 0.11, 0.12], atol=1e-8)
    np.testing.assert_allclose(pc.levels[:, 0], [0, 1, 2, 3])


@pytest.mark.parametrize("dist", DISTS)
def test_score_matches_numerical_derivative(dist):
    x = np.linspace(-6, 6, 13)
    for k, name in enumerate(dist.param_names):
        h = 1e-6
        up = dist.with_params(**{name: dist.params[k] + h}).logpdf(x)
        dn = dist.with_params(**{name: dist.params[k] - h}).logpdf(x)
        np.testing.assert_allclose(dist.score(x)[:, k], (up - dn) / (2 * h), atol=1e-7)


@pytest.mark.parametrize("dist", DISTS)
def test_cdf_grad_matches_numerical_derivative(dist):
    x = np.linspace(-6, 6, 13)
    for k, name in enumerate(dist.param_names):
        h = 1e-5
        up = dist.with_params(**{name: dist.params[k] + h}).cdf(x)
        dn = dist.with_params(**{name: dist.params[k] - h}).cdf(x)
        np.testing.assert_allclose(dist.cdf_grad(x)[:, k], (up - dn) / (2 * h), atol=1e-7)


@pytest.mark.parametrize("dist", [Gaussian(0.0, 30.0), StudentT(5.0, 25.0, 4.0)])
def test_exact_gradient_is_boundary_flux(price_map, dist):
    grad = price_map.expectation_grad(dist)
    for k, name in enumerate(dist.param_names):
        h = 1e-4 * max(1.0, abs(dist.params[k]))
        up = price_map.expectation(dist.with_params(**{name: dist.params[k] + h}))
        dn = price_map.expectation(dist.with_params(**{name: dist.params[k] - h}))
        np.testing.assert_allclose(grad[k], (up - dn) / (2 * h), atol=1e-6)


def test_score_function_estimator_is_unbiased(price_map):
    dist = StudentT(0.0, 25.0, 4.0)
    x = dist.sample(400_000, np.random.default_rng(0))
    est, se = score_function(price_map(x)[:, 2], dist.score(x))
    exact = price_map.expectation_grad(dist)[:, 2]
    assert np.all(np.abs(est[:, 0] - exact) < 4 * se[:, 0])


def test_score_function_baseline_is_unbiased_at_tiny_n():
    # d/dmu E[x] = 1 under N(mu, 1); the sample-mean baseline alone would give (n-1)/n
    rng = np.random.default_rng(2)
    dist, n = Gaussian(0.0, 1.0), 3
    est = []
    for _ in range(40_000):
        x = dist.sample(n, rng)
        est.append(score_function(x, dist.score(x)[:, :1])[0][0, 0])
    assert abs(np.mean(est) - 1.0) < 4 * np.std(est) / np.sqrt(len(est))


@pytest.mark.parametrize("k", [0.2, 0.5, 0.9])
def test_pareto_khat_recovers_gpd_shape(k):
    # one fit has sd ~0.05 here, so average over seeds
    khats = [pareto_khat(1.0 + stats.genpareto.rvs(k, scale=2.0, size=50_000, random_state=np.random.default_rng(s)))
             for s in range(10)]
    assert np.mean(khats) == pytest.approx(k, abs=0.04)


def test_pareto_khat_flags_lighter_proposal():
    # weights p/q are bounded from a heavier-tailed proposal, unbounded from a lighter one
    rng = np.random.default_rng(4)
    target = StudentT(0.0, 30.0 * np.sqrt(0.5), 4.0)
    for proposal, ok in ((StudentT(0.0, 35.0, 3.0), True), (Gaussian(0.0, 30.0), False)):
        x = proposal.sample(5000, rng)
        khat = pareto_khat(importance_weights(x, target, proposal)[0])
        assert (khat < 0.5) if ok else (khat > 0.7)
    assert np.isnan(pareto_khat(np.ones(10)))


def test_reweighting_recovers_target_expectation(price_map):
    proposal, target = StudentT(0.0, 35.0, 3.0), Gaussian(10.0, 25.0)
    x = proposal.sample(200_000, np.random.default_rng(1))
    w, ess = importance_weights(x, target, proposal)
    est, se = reweighted_mean(price_map(x)[:, 2], w)
    assert abs(est[0] - price_map.expectation(target)[2]) < 4 * se[0]
    assert 0 < ess <= len(x)


def test_kl_worst_case_two_point():
    # values {0, 1} with P(1) = p: the sup is the q with KL(Bern(q) || Bern(p)) = eta
    p, q = 0.2, 0.45
    eta = q * np.log(q / p) + (1 - q) * np.log((1 - q) / (1 - p))
    assert kl_worst_case([0.0, 1.0], [1 - p, p], eta) == pytest.approx(q, abs=1e-8)
    assert kl_worst_case([0.0, 1.0], [1 - p, p], 0.0) == pytest.approx(p)
    assert kl_worst_case([0.0, 1.0], [1 - p, p], 10.0) == pytest.approx(1.0)
    assert kl_worst_case([0.0, 1.0], [1 - p, p], 10.0, upper=False) == pytest.approx(0.0)


def _three_bus_matpower(load3):
    # same system as lmpsens.dcopf.three_bus, for Egret; rateA = 0 means unlimited
    return f"""function mpc = three_bus
mpc.version = '2';
mpc.baseMVA = 100;
mpc.bus = [
1 3 0 0 0 0 1 1 0 230 1 1.1 0.9;
2 1 0 0 0 0 1 1 0 230 1 1.1 0.9;
3 1 {load3} 0 0 0 1 1 0 230 1 1.1 0.9;
];
mpc.gen = [
1 0 0 0 0 1 100 1 400 0 0 0 0 0 0 0 0 0 0 0 0;
1 0 0 0 0 1 100 1 50 0 0 0 0 0 0 0 0 0 0 0 0;
2 0 0 0 0 1 100 1 200 0 0 0 0 0 0 0 0 0 0 0 0;
];
mpc.branch = [
1 2 0 0.1 0 0 0 0 0 0 1 -360 360;
1 3 0 0.1 0 120 0 0 0 0 1 -360 360;
2 3 0 0.1 0 0 0 0 0 0 1 -360 360;
];
mpc.gencost = [
2 0 0 2 20 0;
2 0 0 2 0 0;
2 0 0 2 50 0;
];
"""


@pytest.mark.parametrize("load3", [30.0, 120.0, 200.0, 260.0])
def test_lmps_match_egret_dcopf(tmp_path, load3):
    pytest.importorskip("gurobipy")
    from egret.models.dcopf import solve_dcopf
    from egret.parsers.matpower_parser import create_ModelData

    case = tmp_path / "three_bus.m"
    case.write_text(_three_bus_matpower(load3))
    md = solve_dcopf(create_ModelData(str(case)), "gurobi_direct")
    egret_lmp = [md.data["elements"]["bus"][b]["lmp"] for b in ("1", "2", "3")]
    np.testing.assert_allclose(three_bus().solve([0.0, 0.0, load3]).lmp, egret_lmp, atol=1e-6)


def test_bootstrap_se_matches_sigma_over_sqrt_n():
    from lmpsens.estimators import bootstrap_se

    rng = np.random.default_rng(4)
    x = rng.normal(3.0, 2.0, size=(400, 2))
    se = bootstrap_se(x, rng, n_boot=4000)
    assert np.allclose(se, x.std(axis=0, ddof=1) / np.sqrt(400), rtol=0.05)


def test_capped_lmp_unique_where_shed():
    """3-bus triangle (VOLL 1000 $/MWh). Load [0, 560, 30] MW: bus 3 fully shed with a degenerate dual face
    [1000, 1980] $/MWh, so the raw LMP is a vertex choice but min(., VOLL) of every optimal dual is 1000. Load
    [0, 0, 300] MW: bus 3 partly shed (20 MW), raw LMP exactly VOLL. Load [0, 30, 300] MW: bus 3 shed too. Load [0, 0, 100] MW (after the loop): no shed, cap inactive."""
    from lmpsens.dcopf import DualFace, capped_lmp

    net = three_bus()
    face = DualFace(net)
    for load in ([0.0, 560.0, 30.0], [0.0, 0.0, 300.0], [0.0, 30.0, 300.0]):
        load = np.array(load)
        r = net.solve(load)
        shed = np.flatnonzero(r.shed > 1e-6)
        assert shed.size
        for i in shed:
            up, dn, ok = face.bounds(load, r.cost, i)
            assert ok and up >= net.voll - 1e-4 and dn >= net.voll - 1e-4  # face LPs are chords at tol ~1e-9 |C|
            assert capped_lmp(r.lmp[i], net.voll) == net.voll
            assert np.allclose(capped_lmp(np.array([up, dn]), net.voll), net.voll, rtol=0, atol=1e-4)
            if r.shed[i] < load[i] - 1e-6:  # partly shed
                assert r.lmp[i] == net.voll
    r = net.solve([0.0, 0.0, 100.0])
    assert np.array_equal(capped_lmp(r.lmp, net.voll), r.lmp)
    assert capped_lmp(np.full((2, 3), 1500.0), 1000.0).shape == (2, 3)
