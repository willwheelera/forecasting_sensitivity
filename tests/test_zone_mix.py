"""experiments/grid_cases zone-mixture shed proposal (no OPF): the mixture densities against the production common-mode
mixture, unbiasedness on synthetic events with closed forms (one of them out of reach of the common direction), the
pilot weight update (responsibilities, floor) and the two-stage balance-heuristic combination."""

import numpy as np
import pytest
import scipy.stats

from experiments import grid_cases as gc
from lmpsens import importance as li
from tests.test_grid_cases import toy_model
from lmpsens import inner_is as iis

S = np.array([0, 4])
LOC_C, SC_C = 3.0, 0.7


def model():
    """toy_model (9 buses, 3 zones) with heterogeneous skew-t shapes; zones named."""
    _, m = toy_model()
    nu = np.linspace(5.0, 20.0, 9)
    return {**m, "nu": nu, "g": 0.3 / nu * np.array([1, -1, 1, 1, -1, 1, -1, 1, 1]), "zones": np.array(["a", "b", "c"])}


def directions(m, zone_loc=4.3, zone_scale=0.7):
    """Common direction (loc 3, scale 0.7) plus the three zone directions, as mix_directions builds them."""
    P = dict(loc=LOC_C, scale=SC_C, pa=-10.0, pb=3.0)
    zs = gc.pd.DataFrame(dict(j=[0, 1, 2], zone=["a", "b", "c"], loc=zone_loc, scale=zone_scale, mass=[1e-5, 2e-5, 3e-5]))
    return iis.mix_directions(m, P, zs)


def events(m, x):
    """Synthetic events on the exact normal scores of x: A = s_c > 3 (common), B = s_z0 > 4 and s_c < 1 (zone 0 high while
    the total is ordinary; the common direction does not reach it), with exact probabilities."""
    zx = li.jf_parts((x - m["mu"]) / m["sd"], m["nu"], m["g"])[1]
    vc = iis.common_direction(m["sd"], m["R"])[0]
    v0 = iis.zone_direction(m, 0)[0]
    rho = v0 @ m["R"] @ vc
    pB = scipy.stats.norm.cdf(1.0) - scipy.stats.multivariate_normal([0, 0], [[1, rho], [rho, 1]]).cdf([4.0, 1.0])
    sc, s0 = zx @ vc, zx @ v0
    return zx, {"A": (sc > 3.0, scipy.stats.norm.sf(3.0)), "B": ((s0 > 4.0) & (sc < 1.0), pB)}


def draw(m, D, omega, n, seed):
    out = list(iis.sample_zone_mix_blocks(np.random.default_rng(seed), n, m, S, 4.0, D, omega, block=7000))
    return tuple(np.concatenate([o[j] for o in out]) for j in range(4))


def test_zone_mix_matches_common_mix_density():
    """With only the common direction, mix_log_w(zone_mix_log_parts) equals common_mix_log_w (same mixture) on its draws."""
    m = model()
    va = iis.common_direction(m["sd"], m["R"])
    x, lw, zp, _ = iis.sample_common_mix(np.random.default_rng(4), 3000, m, S, 4.0, LOC_C, SC_C, 0.5, va)
    D = dict(V=va[0][:, None], A=va[1][:, None], loc=np.array([LOC_C]), scale=np.array([SC_C]))
    L = iis.zone_mix_log_parts(x, zp, m, S, 4.0, D)
    assert np.allclose(iis.mix_log_w(L, np.array([0.5, 0.5])), lw, atol=1e-9)


def test_zone_mix_unbiased_and_reaches_zone_event():
    """Seeded (11, 12): the zone mixture (prod 0.5, common 0.25, zones 0.25 / 3) is unbiased for E_q[w] = 1, A, B and
    e_j > 4 at S (4 se); z_p are the exact normal scores; w <= 10. The production mixture (0.5 prod, 0.5 common)
    misses B: its se for B is over 5x larger (it has few or no B hits) while the zone mixture's is < 10% of P(B)."""
    m = model()
    D = directions(m)
    om = iis.seed_weights(D, "equal")
    assert np.allclose(om, [0.5, 0.25, 0.25 / 3, 0.25 / 3, 0.25 / 3])
    n = 40_000
    x, L, zp, comp = draw(m, D, om, n, 11)
    w = np.exp(iis.mix_log_w(L, om))
    zx, ev = events(m, x)
    assert np.allclose(zx, zp, atol=1e-6)
    ez = lambda j: scipy.stats.norm.sf(li.jf_parts(np.array([[4.0]]), m["nu"][j], m["g"][j])[1][0, 0])  # noqa: E731
    ev.update({f"e{j}>4": ((x[:, j] - m["mu"][j]) / m["sd"][j] > 4.0, ez(j)) for j in S})
    ev["1"] = (np.ones(n, bool), 1.0)
    se = {}
    for name, (f, exact) in ev.items():
        h = w * f
        se[name] = h.std(ddof=1) / np.sqrt(n)
        assert abs(h.mean() - exact) < 4 * se[name] + 1e-12, (name, h.mean(), se[name], exact)
    assert w.max() <= 1 / iis.DELTA_D + 1e-9
    assert np.allclose(np.bincount(comp, minlength=6) / n, np.r_[0.9 * om, 0.1], atol=0.01)
    assert se["B"] < 0.1 * ev["B"][1]
    va = iis.common_direction(m["sd"], m["R"])
    xo, lwo, _, _ = iis.sample_common_mix(np.random.default_rng(12), n, m, S, 4.0, LOC_C, SC_C, 0.5, va)
    fo = events(m, xo)[1]["B"][0]
    ho = np.exp(lwo) * fo
    se_old = ho.std(ddof=1) / np.sqrt(n)
    assert fo.sum() < 0.05 * ev["B"][0].sum()
    assert se_old > 5 * se["B"] or fo.sum() == 0


def test_responsibilities_and_floor():
    """Responsibilities sum to 1 per row and match omega_j q_j / sum omega q; the pilot update sums to 1, respects the
    floor (also for a component with no hits) and moves weight to the component that carries the hits."""
    m = model()
    D = directions(m)
    om = iis.seed_weights(D, "equal")
    x, L, zp, comp = draw(m, D, om, 5000, 13)
    r = iis.responsibilities(L, om)
    assert np.allclose(r.sum(1), 1.0)
    q = om * np.exp(L)
    assert np.allclose(r, q / q.sum(1, keepdims=True))
    zx, ev = events(m, x)
    f = ev["B"][0]
    om2 = iis.pilot_weights(L, iis.mix_log_w(L, om), f, om, floor=0.02)
    assert om2.sum() == pytest.approx(1.0) and (om2 >= 0.02 - 1e-15).all()
    assert om2[2] > 0.5  # zone a (column 2) carries B
    assert np.allclose(iis.pilot_weights(L, iis.mix_log_w(L, om), np.zeros(len(f), bool), om), om)
    with pytest.raises(ValueError):
        iis.floor_weights(np.full(5, 0.2), 0.2)
    sw = iis.seed_weights(D, "scan", floor=0.02)
    assert sw.sum() == pytest.approx(1.0) and sw[0] == 0.5 and (sw[1:] >= 0.02 - 1e-15).all()


def test_two_stage_combination():
    """combine_stages (the weighting step of zone_is): unchanged weights give the single-stage weights and omega_bar = omega;
    pilot_size refuses empty stages. Pilot (n1 = pilot_size(20000, 0.15) = 3000, seed 14) then main run (17000, seed 15)
    with the updated weights: the combined estimate of P(B) and the stage-2 estimate (lw2 = the main rows L[n1:]) are
    within 4 se of the exact value, the stage labels are 1 then 2, and the combined se is below the equal-weight
    single-stage se at the same total n (seed 11 run)."""
    m = model()
    D = directions(m)
    om = iis.seed_weights(D, "equal")
    for frac in (0.0, 1e-5, 1.0):
        with pytest.raises(ValueError):
            iis.pilot_size(20000, frac)
    n1 = iis.pilot_size(20000, 0.15)
    n2 = 20000 - n1
    assert n1 == 3000
    x1, L1, _, _ = draw(m, D, om, n1, 14)
    c0 = iis.combine_stages(L1, 1000, om, om)
    assert np.allclose(c0["omega_bar"], om) and np.allclose(c0["lw"], iis.mix_log_w(L1, om))
    assert np.allclose(c0["lw2"], c0["lw"][1000:])
    f1 = events(m, x1)[1]["B"][0]
    om2 = iis.pilot_weights(L1, iis.mix_log_w(L1, om), f1, om)
    x2, L2, _, _ = draw(m, D, om2, n2, 15)
    c = iis.combine_stages(np.r_[L1, L2], n1, om, om2)
    assert (c["stage"][:n1] == 1).all() and (c["stage"][n1:] == 2).all() and len(c["lw2"]) == n2
    assert np.allclose(c["lw2"], iis.mix_log_w(L2, om2))
    f, pB = events(m, np.r_[x1, x2])[1]["B"]
    h = np.exp(c["lw"]) * f
    se = h.std(ddof=1) / np.sqrt(len(h))
    assert abs(h.mean() - pB) < 4 * se
    h2 = np.exp(c["lw2"]) * f[n1:]
    assert abs(h2.mean() - pB) < 4 * h2.std(ddof=1) / np.sqrt(n2)
    xe, Le, _, _ = draw(m, D, om, n1 + n2, 11)
    he = np.exp(iis.mix_log_w(Le, om)) * events(m, xe)[1]["B"][0]
    assert se < he.std(ddof=1) / np.sqrt(n1 + n2)
