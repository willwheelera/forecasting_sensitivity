"""experiments/grid_cases (fractional-nugget bus model): the rho score (common logit-beta shift) and its dR against
finite differences of the log density (Gaussian and skew-t copula), a general direction with nonzero dmu, the equal-fit
nug curve scores (finite difference along the exact ridge, mean ~0 under seeded theta0 samples), the logit-beta step
(analytic slope, exact roots, unreachable-root warning), zone bias score, Gaussian parts."""

import numpy as np
import pandas as pd
import pytest
import scipy.stats

from experiments import buscorr as bcx
from experiments import grid_cases as gc
from lmpsens import buscorr as bc
from experiments import is_prod as isp
from experiments import nested as nest
from lmpsens import copula as cop
from lmpsens import estimators as lest
from lmpsens import inner_is as iis
from lmpsens import nested as lnest
from lmpsens import opfpool as opool
from lmpsens import zone_theta as zth

NU, G = np.repeat([6.0, 9.0, 12.0], 3), np.repeat([0.1, -0.05, 0.15], 3)


def toy_model(nug=0.5, seed=3):
    """Small fractional-nugget bus model: 9 buses in 3 zones, exponential kernel, scalar ell, per-zone beta."""
    rng = np.random.default_rng(seed)
    k, Z = 9, 3
    lat, lon = 40 + rng.uniform(0, 3, k), -75 + rng.uniform(0, 3, k)
    zone = np.repeat(np.arange(Z), 3)
    load = rng.uniform(20, 200, k)
    m = dict(km=bc.chord_km(lat, lon), load=load, zone=zone, Z=Z, sd_frac=np.array([0.04, 0.05, 0.06]),
             b_zone=np.array([0.3, -0.2, 0.5]))
    cp = dict(shape="exponential", ell=250.0, share=np.array([0.3, 0.45, 0.35]), nug=nug)
    return m, refresh(m, cp)


def refresh(m, cp):
    """m at cp: sd, R, G, Q, H, b, bias_scale, mu (gc.bus_params)."""
    bp = zth.bus_params(m["km"], m["load"], m["zone"], m["Z"], cp, m["sd_frac"], m["b_zone"])
    return {**m, **{k_: bp[k_] for k_ in ("sd", "R", "G", "Q", "H", "b", "bias_scale", "mu")}, "cp": cp,
            "nug": cp["nug"]}


def curve_cp(m, nug):
    """cp on the exact equal-fit ridge through m['cp'] (bcx.ridge_share; ell unchanged)."""
    c = m["cp"]
    return {**c, "nug": nug, "share": bcx.ridge_share(c["share"], c["nug"], nug, np.diag(m["Q"]), m["H"])}


def gauss_logp(mk, x):
    return scipy.stats.multivariate_normal(mk["mu"], mk["R"] * np.outer(mk["sd"], mk["sd"])).logpdf(x)


def skewt_logp(mk, x):
    """Copula log density sum_i [log f(T_i) + log(st_i / sd_i) - log phi(z_i)] + log N(z; 0, R),
    T_i = (x_i - mu_i) st_i / sd_i + m_i, z_i = Phi^-1(F(T_i))."""
    from lmpsens.distributions import _jf_ab, _jf_logf, _jf_normal_score, jf_moments

    a, b, _, _ = _jf_ab(NU, G)
    mj, st, _, _ = jf_moments(a, b)
    T = (x - mk["mu"]) * st / mk["sd"] + mj
    z = _jf_normal_score(T, a, b)
    return (np.sum(_jf_logf(T, a, b) + np.log(st / mk["sd"]) - scipy.stats.norm.logpdf(z), axis=1)
            + scipy.stats.multivariate_normal(np.zeros(len(mk["sd"])), mk["R"]).logpdf(z)), z, T


def parts_at(m, x, family):
    if family == "gauss":
        return zth.gauss_parts(x, m["mu"], m["sd"], m["R"])
    _, z, T = skewt_logp(m, x)
    return cop.copula_score_parts(z, T, m["R"], NU, G)


def logp_fn(family):
    return gauss_logp if family == "gauss" else (lambda mk, x: skewt_logp(mk, x)[0])


def beta_cp(m, t):
    import scipy.special

    return {**m["cp"], "share": scipy.special.expit(scipy.special.logit(m["cp"]["share"]) + t)}


def test_beta_derivs_match_finite_difference():
    m0, m = toy_model()
    d = zth.beta_derivs(m)
    h = 1e-5
    mp_, mm = (refresh(m0, beta_cp(m, s)) for s in (h, -h))
    np.testing.assert_allclose(d["dR"], (mp_["R"] - mm["R"]) / (2 * h), rtol=1e-6, atol=1e-12)
    # s_z, sd and the bus means do not move with beta (Q_zz is share-free)
    for k in ("sd", "mu"):
        np.testing.assert_allclose(mp_[k], m[k], rtol=1e-12)
    assert np.all(d["dls"] == 0) and np.all(d["dmu"] == 0)


@pytest.mark.parametrize("family", ["gauss", "skewt"])
def test_rho_score_matches_logpdf_derivative(family):
    m0, m = toy_model()
    x = m["mu"] + np.random.default_rng(5).standard_t(8, size=(4, 9)) * m["sd"]
    lp = logp_fn(family)
    h = 1e-5
    fd = (lp(refresh(m0, beta_cp(m, h)), x) - lp(refresh(m0, beta_cp(m, -h)), x)) / (2 * h)
    parts = parts_at(m, x, family)
    S = nest.group_scores({**m, "family": family}, parts, {"rho": zth.beta_derivs(m)})
    np.testing.assert_allclose(S["rho"][:, 0], fd, rtol=1e-5)


@pytest.mark.parametrize("family", ["gauss", "skewt"])
def test_dir_score_general_direction(family):
    """Random direction with nonzero dls, dmu (MW) and symmetric dR: dir_score against the derivative of the exact
    log density along the linear path (log sd, mu, R) + e d."""
    _, m = toy_model()
    rng = np.random.default_rng(13)
    x = m["mu"] + rng.standard_t(8, size=(4, 9)) * m["sd"]
    A = rng.normal(size=(9, 9)) * 0.1
    dR = A + A.T
    np.fill_diagonal(dR, 0.0)
    d = dict(dls=rng.normal(size=9) * 0.3, dmu=rng.normal(size=9) * m["sd"], dR=dR)
    lp = logp_fn(family)
    path = lambda e: {**m, "sd": m["sd"] * np.exp(e * d["dls"]), "mu": m["mu"] + e * d["dmu"],  # noqa: E731
                      "R": m["R"] + e * d["dR"]}
    h = 1e-5
    fd = (lp(path(h), x) - lp(path(-h), x)) / (2 * h)
    np.testing.assert_allclose(nest.dir_score(parts_at(m, x, family), m["sd"], d, np.linalg.inv(m["R"])), fd,
                               rtol=1e-5)
    # the bias term alone (dls = 0, dR = 0)
    d0 = dict(dls=np.zeros(9), dmu=d["dmu"], dR=np.zeros((9, 9)))
    path0 = lambda e: {**m, "mu": m["mu"] + e * d["dmu"]}  # noqa: E731
    fd0 = (lp(path0(h), x) - lp(path0(-h), x)) / (2 * h)
    np.testing.assert_allclose(nest.dir_score(parts_at(m, x, family), m["sd"], d0, np.linalg.inv(m["R"])), fd0,
                               rtol=1e-5)


def test_ridge_keeps_zone_corr():
    _, m = toy_model()
    for v in (0.3, 0.7):
        mv = refresh(m, curve_cp(m, v))
        np.testing.assert_allclose(bc.zone_corr(mv["G"]), bc.zone_corr(m["G"]), rtol=1e-12, atol=1e-14)
        assert np.all(curve_cp(m, v)["share"] <= 1)


@pytest.mark.parametrize("family", ["gauss", "skewt"])
def test_nug_curve_scores(family):
    """Tangent score (central difference of the 0.49 / 0.51 refits) against the finite difference of the exact log
    density along the curve; secant score against the derivative along the linear path in (log sd, mu, R)."""
    m0, m = toy_model()
    x = m["mu"] + np.random.default_rng(9).standard_t(8, size=(4, 9)) * m["sd"]
    lp = logp_fn(family)
    parts, Rinv = parts_at(m, x, family), np.linalg.inv(m["R"])
    tan = nest.curve_dir(m, curve_cp(m, 0.51), curve_cp(m, 0.49), 0.02)
    h = 1e-5
    fd = (lp(refresh(m0, curve_cp(m, 0.5 + h)), x) - lp(refresh(m0, curve_cp(m, 0.5 - h)), x)) / (2 * h)
    np.testing.assert_allclose(nest.dir_score(parts, m["sd"], tan, Rinv), fd, rtol=1e-3)
    sec = nest.curve_dir(m, curve_cp(m, 0.7), m["cp"], 1.0)
    path = lambda e: {**m, "sd": m["sd"] * np.exp(e * sec["dls"]), "mu": m["mu"] + e * sec["dmu"],  # noqa: E731
                      "R": m["R"] + e * sec["dR"]}
    fd_sec = (lp(path(h), x) - lp(path(-h), x)) / (2 * h)
    np.testing.assert_allclose(nest.dir_score(parts, m["sd"], sec, Rinv), fd_sec, rtol=1e-5)


@pytest.mark.parametrize("family", ["gauss", "skewt"])
def test_nug_curve_scores_mean_zero(family):
    _, m = toy_model()
    mk = {**m, "family": family, "nu": NU, "g": G if family == "skewt" else np.zeros(9)}
    _, parts = zth.sample(np.random.default_rng(11), mk, 20000)
    dirs = {"tan": nest.curve_dir(m, curve_cp(m, 0.51), curve_cp(m, 0.49), 0.02),
            "up": nest.curve_dir(m, curve_cp(m, 0.7), m["cp"], 1.0),
            "dn": nest.curve_dir(m, curve_cp(m, 0.3), m["cp"], 1.0),
            "rho": zth.beta_derivs(m)}
    Rinv = np.linalg.inv(m["R"])
    for g, d in dirs.items():
        s = nest.dir_score(parts, m["sd"], d, Rinv)
        assert abs(s.mean()) < 4 * s.std(ddof=1) / np.sqrt(len(s)), g


def test_zone_bias_score_matches_logpdf_derivative():
    """Bias score per zone: d log p / d b_z with b_i = b_z c_z on every bus of zone z (Gaussian)."""
    _, m = toy_model()
    x = m["mu"] + np.random.default_rng(8).normal(size=(4, 9)) * m["sd"]
    cov = m["R"] * np.outer(m["sd"], m["sd"])
    h = 1e-5
    fd = np.empty((4, m["Z"]))
    for z in range(m["Z"]):
        e = h * m["bias_scale"][z] * (m["zone"] == z)
        fd[:, z] = (scipy.stats.multivariate_normal((m["b"] + e) * m["sd"], cov).logpdf(x)
                    - scipy.stats.multivariate_normal((m["b"] - e) * m["sd"], cov).logpdf(x)) / (2 * h)
    parts = zth.gauss_parts(x, m["mu"], m["sd"], m["R"])
    S = nest.group_scores({**m, "family": "gauss"}, parts, {})
    np.testing.assert_allclose(S["bias"], fd, rtol=1e-6)


def test_beta_step_hits_delta_z():
    _, m = toy_model()
    ks = zth.beta_step(m, 0.05)
    z0 = zth.mean_zone_z(m, 0.0)
    assert ks["slope"] > 0 and ks["dt"] > 0 and ks["z0"] == pytest.approx(z0)
    # mean_zone_z(0) reproduces the model's own zone correlation
    i, j = np.triu_indices(m["Z"], 1)
    assert z0 == pytest.approx(np.mean(np.arctanh(bc.zone_corr(m["G"])[i, j])), rel=1e-12)
    assert ks["dt"] == pytest.approx(0.05 / ks["slope"])
    assert ks["t_up"] > 0 > ks["t_dn"]
    assert zth.mean_zone_z(m, ks["t_up"]) - z0 == pytest.approx(0.05, abs=1e-8)
    assert zth.mean_zone_z(m, ks["t_dn"]) - z0 == pytest.approx(-0.05, abs=1e-8)
    # exact shifted model agrees with mean_zone_z
    mt = refresh(toy_model()[0], beta_cp(m, ks["t_up"]))
    assert np.mean(np.arctanh(bc.zone_corr(mt["G"])[i, j])) - z0 == pytest.approx(0.05, abs=1e-8)
    assert ks["zmax_up"] > 0.05 and ks["zmax_dn"] < -0.05
    # analytic slope against a central difference of mean_zone_z
    h = 1e-5
    assert ks["slope"] == pytest.approx((zth.mean_zone_z(m, h) - zth.mean_zone_z(m, -h)) / (2 * h), rel=1e-7)


def test_beta_step_warns_when_unreachable():
    _, m = toy_model()
    zmax = zth.beta_step(m, 0.05)["zmax_dn"]
    with pytest.warns(UserWarning, match="not reachable"):
        ks = zth.beta_step(m, 1.1 * abs(zmax))
    assert np.isnan(ks["t_dn"])


def test_gauss_parts_match_scores():
    _, m = toy_model()
    x = m["mu"] + np.random.default_rng(6).normal(size=(5, 9)) * m["sd"]
    Sinv = np.linalg.inv(m["R"] * np.outer(m["sd"], m["sd"]))
    p = zth.gauss_parts(x, m["mu"], m["sd"], m["R"])
    np.testing.assert_allclose(p["bias"], lest.scores("bias", x, m["mu"], m["sd"], Sinv), rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(p["spread"], lest.scores("spread", x, m["mu"], m["sd"], Sinv), rtol=1e-10, atol=1e-12)


# Reproduction of the case118 path of experiments/case118_nested after the --case dispatch: a tiny gauss run with the
# NON-default flags --bias-model equi --no-tracked-rest (these pin the one-year-change model; defaults are the tracking model)
# (--B 8 --R 200 --toy-draws 200 --check-draws 20, default seed). The theta0 (delta-run) values were generated from the
# committed HEAD 07c44aa (git worktree in a scratch directory, results/ and data/ linked to this tree). The band B and
# nested Qbar values differ from HEAD because of uncommitted working-tree changes to case118_nested made before the
# --case work (season instead of month step sizes for the Deltas); they are from this tree, which matched its own
# pre-dispatch outputs file for file.
HEAD_Q0 = {"E[λ49]": 29.007012788386, "P(λ49>35)": 0.04375, "E[(λ49-35)+]": 0.042886454914,
           "E[(λ10-30)+]": 0.022242604545}
HEAD_SIGMA_Q = {"E[λ49]": 3.38036442152, "P(λ49>35)": 0.204602300362, "E[(λ49-35)+]": 0.200565417136,
                "E[(λ10-30)+]": 0.104020304279}
HEAD_LMP_SUMS = {"lmp_49": 46411.220461417, "lmp_10": 43790.356051911}
WT_B = {"bias": 1.15328584654, "spread": 0.211629406157, "rho": 0.002760450279, "spread_C": 0.119280846058,
        "all": 1.172545465841}
WT_QBAR = {("all", "E[λ49]"): 28.941285278389, ("all", "P(λ49>35)"): 0.04125,
           ("bias", "E[λ49]"): 29.352601789177, ("bias", "E[(λ10-30)+]"): 0.03844906005}


@pytest.mark.slow
def test_case118_nested_reproduces(tmp_path):
    import subprocess
    import sys

    import pandas as pd

    code = ("import sys; from experiments import case118_nested as cn, nested as nest; from pathlib import Path; "
            f"cn.OUT = Path({str(tmp_path)!r}); "
            "sys.argv = ['x', '--B', '8', '--R', '200', '--toy-draws', '200', '--check-draws', '20', '--bias-model', 'equi', '--no-tracked-rest']; nest.main()")
    subprocess.run([sys.executable, "-c", code], check=True, capture_output=True, env={**__import__("os").environ,
                                                                                      "MPLBACKEND": "Agg"})
    de = pd.read_parquet(tmp_path / "delta.parquet")
    q0 = de.groupby("q", sort=False)[["Q0", "sigma_Q"]].first()
    for q, v in HEAD_Q0.items():
        assert q0.Q0[q] == pytest.approx(v, rel=1e-9)
        assert q0.sigma_Q[q] == pytest.approx(HEAD_SIGMA_Q[q], rel=1e-9)
    s = pd.read_parquet(tmp_path / "delta_samples.parquet")
    for c, v in HEAD_LMP_SUMS.items():
        assert s[c].sum() == pytest.approx(v, rel=1e-12)
    B = de[de.q == "E[λ49]"].set_index("group").B
    for g, v in WT_B.items():
        assert B[g] == pytest.approx(v, rel=1e-9)
    ne = pd.read_parquet(tmp_path / "nested.parquet").groupby(["variant", "q"]).Qbar.mean()
    for k, v in WT_QBAR.items():
        assert ne[k] == pytest.approx(v, rel=1e-9)


@pytest.mark.parametrize("variant", ["skewt", "t", "no_common"])
def test_common_mix_is_unbiased_no_opf(variant):
    """Three-component mixture IS (0.1 nominal, prod, common t_5) on synthetic events with closed forms (no OPF):
    s = z_p v > 3 and > 1.5 (P = 1 - Phi(.), z_p recomputed exactly from x; common part centred at 3, scale 0.7),
    s < -2.5 and e_1 > 4 at a bus outside S (low-weight regions the defensive part keeps covered), e_j > 4 at the
    two buses of S (P = 1 - Phi(z_j(4)), own shapes), E_q[w] = 1, and the defensive bound w <= 1 / 0.1.
    Variants: heterogeneous skew-t shapes; t family (g = 0); alpha = 0.5 with loc = nan (no common part)."""
    import scipy.stats

    import lmpsens.importance as li

    _, m = toy_model()
    nu = np.linspace(5.0, 20.0, 9)
    g = 0.3 / nu * np.array([1, -1, 1, 1, -1, 1, -1, 1, 1]) if variant != "t" else np.zeros(9)
    m = {**m, "nu": nu, "g": g}
    S = np.array([0, 4])
    va = iis.common_direction(m["sd"], m["R"])
    v = va[0]
    loc = np.nan if variant == "no_common" else 3.0
    x, lw, zp, comp = iis.sample_common_mix(np.random.default_rng(21), 200_000, m, S, 4.0, loc, 0.7, 0.5, va)
    w = np.exp(lw)
    zx = li.jf_parts((x - m["mu"]) / m["sd"], m["nu"], m["g"])[1]
    assert np.allclose(zx, zp, atol=1e-6)
    ez = lambda j: scipy.stats.norm.sf(li.jf_parts(np.array([[4.0]]), nu[j], g[j])[1][0, 0])  # noqa: E731
    ev = {"s>3": (zx @ v > 3.0, scipy.stats.norm.sf(3.0)), "s>1.5": (zx @ v > 1.5, scipy.stats.norm.sf(1.5)),
          "s<-2.5": (zx @ v < -2.5, scipy.stats.norm.cdf(-2.5)),
          "e1>4": ((x[:, 1] - m["mu"][1]) / m["sd"][1] > 4.0, ez(1)), "1": (np.ones(len(w), bool), 1.0)}
    for j in S:
        ev[f"e{j}>4"] = ((x[:, j] - m["mu"][j]) / m["sd"][j] > 4.0, ez(j))
    for name, (f, exact) in ev.items():
        h = w * f
        se = h.std(ddof=1) / np.sqrt(len(h))
        assert abs(h.mean() - exact) < 4 * se + 1e-12, (name, h.mean(), se, exact)
    assert w.max() <= 1 / 0.1 + 1e-9
    frac = np.bincount(comp, minlength=3) / len(comp)
    assert np.allclose(frac, [0.9, 0.0, 0.1] if variant == "no_common" else [0.45, 0.45, 0.1], atol=0.01)
    if variant != "no_common":  # the common part carries the s-event: far rarer under the other parts
        assert (zx[comp == 1] @ v > 3.0).mean() > 0.3


def test_common_proposal_truncated_normal():
    """pi(s) = 1{s >= c}: phi pi is a normal truncated at c, mode c and sd sqrt(1 + c h - h^2), h = phi(c)/(1-Phi(c))
    (fine grid, so the grid sums approximate the integrals)."""
    import scipy.stats

    grid, c = np.linspace(-2.0, 9.0, 22001), 1.7
    loc, scale = iis.common_proposal(grid, (grid >= c).astype(float))
    h = scipy.stats.norm.pdf(c) / scipy.stats.norm.sf(c)
    assert loc == pytest.approx(c, abs=1e-3)
    assert scale == pytest.approx(np.sqrt(1 + c * h - h**2), rel=1e-2)
    assert np.isnan(iis.common_proposal(grid, np.zeros_like(grid))[0])


def test_probit_fit_recovers_parameters():
    """ML probit on outcomes simulated from Phi(-6 + 2 s) on a grid recovers (a, b) within 4 asymptotic se."""
    import scipy.stats

    rng = np.random.default_rng(3)
    s = np.repeat(np.arange(0.0, 6.0, 0.1), 200)
    y = rng.random(len(s)) < scipy.stats.norm.cdf(-6.0 + 2.0 * s)
    a, b, ok = iis.probit_fit(s, y)
    assert ok and abs(a + 6.0) < 0.6 and abs(b - 2.0) < 0.2
    assert np.isnan(iis.probit_fit(s, np.zeros(len(s), bool))[0])


@pytest.mark.parametrize("D, up, dn", [(30.0, 0.0, 0.0), (50.0, 20.0, 0.0), (180.0, 80.0, 20.0), (280.0, 1000.0, 80.0),
                                       (0.0, 0.0, -1000.0)])
def test_cost_slope_three_bus_kinks(D, up, dn):
    """One-sided cost derivatives (finite differences and the dual-face LP) at bus 3 of three_bus match the hand-derived LMP pieces (0 / 20 / 80 / VOLL, spill
    -1000 below 0 MW) on either side of each kink."""
    from lmpsens.dcopf import three_bus

    net = three_bus()
    load = np.array([0.0, 0.0, D])
    c0 = net.solve(load).cost
    u, ok_u, _ = nest.cost_slope(net, load, 2, c0, +1)
    d, ok_d, _ = nest.cost_slope(net, load, 2, c0, -1)
    assert ok_u and ok_d
    assert abs(u - up) < 1e-6 and abs(d - dn) < 1e-6
    from lmpsens.dcopf import DualFace

    eu, ed, ok = DualFace(net).bounds(load, c0, 2)
    assert ok and abs(eu - up) < 1e-3 and abs(ed - dn) < 1e-3
    net.solve(load)  # warm start reads the Network's basis at this load
    eu, ed, ok = DualFace(net).bounds(load, c0, 2, warm=True)
    assert ok and abs(eu - up) < 1e-3 and abs(ed - dn) < 1e-3


def test_dualface_shed_cap_binding_above_voll():
    """Meshed triangle, load [0, 560, 30] MW: bus 3 is fully shed (shed = cap) and bus 2 sits exactly at its shedding
    edge. A +1 MW unsheddable withdrawal at bus 3 must be served over the loop, shedding 2 MW at bus 2 for 1 MW of
    bus-1 gen ($20): lambda_up = 2 VOLL - 20 = 1980 > VOLL; lambda_dn = 1000. cost_slope finite differences at fixed
    h from 0.01 to 1 MW are exact on both sides (C piecewise linear) and are the reference."""
    from lmpsens.dcopf import DualFace, three_bus

    net, load = three_bus(), np.array([0.0, 560.0, 30.0])
    r = net.solve(load)
    assert abs(r.shed[2] - load[2]) < 1e-6
    face = DualFace(net)
    eu, ed, ok = face.bounds(load, r.cost, 2, warm=True)
    assert ok and face.dstar_ok and face.n_lps == 3
    for h in (0.01, 0.1, 1.0):
        u = nest.cost_slope(net, load, 2, r.cost, +1, h0=2 * h, floor=h)[0]
        d = nest.cost_slope(net, load, 2, r.cost, -1, h0=2 * h, floor=h)[0]
        assert abs(eu - u) < 1e-3 and abs(ed - d) < 1e-3
    assert abs(eu - 1980.0) < 1e-3 and abs(ed - 1000.0) < 1e-3


def test_solve_samples_bounds_gated():
    """Bounds only where shed > 0: D = 300 (shed 20 MW, unique 1000); D = -10 (spill only, not gated), D = 280
    (degenerate but no shed: not gated) get the Gurobi LMP for both."""
    from lmpsens.dcopf import three_bus

    net = three_bus()
    x = np.array([[300.0], [-10.0], [280.0], [100.0]])
    lmp, shed, _, bd = opool.solve_samples(net, np.zeros(3), np.array([2]), x, np.array([2]), target=2)
    assert bd["gated"].tolist() == [True, False, False, False]
    np.testing.assert_allclose(bd["up"][:1], [1000.0], atol=1e-2)
    np.testing.assert_allclose(bd["dn"][:1], [1000.0], atol=1e-2)
    np.testing.assert_array_equal(bd["up"][1:], lmp[1:, 0])
    np.testing.assert_array_equal(bd["dn"][1:], lmp[1:, 0])
    assert bd["ok"].all() and bd["solves"] == 3
    np.testing.assert_array_equal(opool.solve_samples(three_bus(), np.zeros(3), np.array([2]), x, np.array([2]))[0], lmp)
    # monitored (empty start): same gating and bounds; same LMPs except at D = 280, ungated but degenerate, where
    # either dual in [80, 1000] is valid; one line added, re-solves counted
    from lmpsens.monitored import MonitoredOPF

    lm, sm, st, bm = opool.solve_samples(net, np.zeros(3), np.array([2]), x, np.array([2]), target=2,
                                      mon=MonitoredOPF(net))
    u = [0, 1, 3]
    np.testing.assert_allclose(lm[u], lmp[u], atol=1e-6)
    assert 80.0 - 1e-6 <= lm[2, 0] <= 1000.0 + 1e-6
    np.testing.assert_allclose(sm, shed, atol=1e-6)
    assert bm["gated"].tolist() == bd["gated"].tolist() and bm["solves"] == 3
    np.testing.assert_allclose(bm["up"][:1], bd["up"][:1], atol=1e-6)
    np.testing.assert_allclose(bm["dn"][:1], bd["dn"][:1], atol=1e-6)
    assert st["lines"] == 1 and st["lp"] == 4 + st["resolves"] and st["resolves"] > 0 and st["basis"] == 1


@pytest.mark.parametrize("monitored", [None, []])
def test_solve_chunks_pool_matches_serial(monitored):
    """A 2-process pool gives exactly the serial per-sample results (chunks reset to a cold basis), in sample order,
    for direct solves and for MonitoredOPF from an empty set; an empty chunk stream returns empty arrays."""
    from lmpsens.dcopf import three_bus

    x = np.random.default_rng(0).uniform(-20.0, 320.0, (60, 1))  # spans spill, normal, congested and shed
    case, loaded, cols = (np.zeros(3), three_bus), np.array([2]), np.array([0, 2])
    chunks = lambda: (x[lo:lo + 7] for lo in range(0, len(x), 7))
    opool._pool_init(case, monitored=monitored)
    ref = opool.solve_chunks(None, chunks(), loaded, cols, 2)
    assert ref[2]["lp"] == 60 + ref[2]["resolves"] and len(ref[2]["t"]) == 9
    assert (ref[2]["lines"] == 1) if monitored is not None else (ref[2]["resolves"] == 0)
    pool = opool.make_pool(case, 2, monitored)
    try:
        par = opool.solve_chunks(pool, chunks(), loaded, cols, 2)
    finally:
        pool.terminate()
        opool._W.clear()  # module state, not for other tests
    for a_, b_ in ((ref[0], par[0]), (ref[1], par[1])):
        np.testing.assert_array_equal(a_, b_)
    for k_ in ("up", "dn", "gated", "ok", "dfail"):
        np.testing.assert_array_equal(ref[3][k_], par[3][k_])
    assert ref[3]["solves"] == par[3]["solves"] > 0 and ref[3]["gated"].any() and (~ref[3]["gated"]).any()
    e = opool.solve_chunks(None, iter(()), loaded, cols, 2)
    assert e[0].shape == (0, 2) and len(e[3]["up"]) == 0


def test_make_pool_waits_for_workers_and_serial_is_unchanged():
    """make_pool returns only after every worker is built (so start-up is outside later timers); workers <= 1: None."""
    from lmpsens.dcopf import three_bus

    assert opool.make_pool((np.zeros(3), three_bus), 1) is None
    pool = opool.make_pool((np.zeros(3), three_bus), 2)
    try:
        # sleeping tasks spread over both workers; each reports its pid and whether _pool_init filled its state
        res = pool.map(_worker_state, [0.3] * 8, chunksize=1)
        assert all(ok for _, ok in res) and len({pid for pid, _ in res}) == 2
    finally:
        pool.terminate()


def _worker_state(t):
    import os
    import time

    time.sleep(t)
    return os.getpid(), all(k in opool._W for k in ("net", "face", "pd", "mon"))


def test_pool_init_failure_aborts_barrier_and_clears_state():
    """A failing build aborts the barrier (so make_pool fails fast) and leaves no partial _W."""
    import threading

    def bad():
        raise RuntimeError("build failed")

    barrier = threading.Barrier(2)
    with pytest.raises(RuntimeError):
        opool._pool_init((np.zeros(3), bad), barrier)
    assert barrier.broken and not opool._W


def test_solve_times_batch_counters():
    """Per-chunk times summed, per-sample ms over all samples, counters passed through."""
    r = opool.solve_times(dict(t=np.array([1.0, 3.0]), lp=12, resolves=2, lines=5, basis=1), 10)
    assert r == dict(t_solve=4.0, ms=400.0, t_chunk_max=3.0, lp=12, resolves=2, direct=0, lines=5, basis=1, ms_warm=400.0, t_warm=0.0)


@pytest.mark.slow
@pytest.mark.parametrize("case", ["ny", "texas2k"])
def test_monitored_matches_direct_small_n(case):
    """MonitoredOPF (pilot-seeded, as in nested_main) and direct Network.solve on the same 300 skewt draws (seed
    20261130): equal shed and shed events, equal up / dn where gated (the dual face does not depend on the solver),
    and where the LMPs differ both lie in [dn, up] or the sample is ungated with a degenerate dual (counted, few)."""
    from lmpsens.dcopf import DualFace
    c, net, zone_all = gc.load_network(case)
    m = gc.build_model(case, "skewt", c, zone_all)
    x = zth.sample(np.random.default_rng(20261130), m, 300)[0]
    cols = np.array([int(np.flatnonzero(c.bus_ids == b)[0]) for b in gc.CASES[case]["buses"]])
    mon, pilot = opool.start_solver(net, c.pd, m, "monitored", 20261130)
    assert len(pilot["lines"]) > 0
    face = DualFace(net)
    ld, sd, _, bd = opool.solve_samples(net, c.pd, m["loaded"], x, cols, target=cols[0], face=face)
    lm, sm, st, bm = opool.solve_samples(net, c.pd, m["loaded"], x, cols, target=cols[0], face=face, mon=mon)
    assert st["lp"] == 300 + st["resolves"]
    np.testing.assert_allclose(sm, sd, atol=1e-3 * max(1.0, sd.max()))
    np.testing.assert_array_equal(sm > opool.SHED_TOL, sd > opool.SHED_TOL)
    g = bd["gated"] & bm["gated"] & bd["ok"] & bm["ok"]
    np.testing.assert_allclose(bm["up"][g], bd["up"][g], rtol=1e-4, atol=1e-2)
    np.testing.assert_allclose(bm["dn"][g], bd["dn"][g], rtol=1e-4, atol=1e-2)
    off = np.abs(lm - ld).max(1) > 1e-3 * np.maximum(1.0, np.abs(ld).max(1))
    assert off.mean() < 0.05, f"{off.sum()} of 300 samples with different LMPs"
    tol = 1e-3 * np.maximum(1.0, np.abs(bd["up"]))
    inside = lambda l_: (l_ >= bd["dn"] - tol) & (l_ <= bd["up"] + tol)
    assert (inside(lm[:, 0]) & inside(ld[:, 0]))[g].all()


@pytest.mark.slow
def test_is_main_serial_reuses_network_after_scan(monkeypatch, tmp_path):
    """The real serial path of is_main (ny, tiny n): the Network that ran the scan also solves the samples through
    _W; n < 2 is refused. Module _W is cleared afterwards."""
    import argparse

    import shutil

    out = tmp_path / "out"
    monkeypatch.setattr(opool, "_W", dict(opool._W))
    opool._W.clear()
    seen, orig = [], iis.scan_thresholds
    monkeypatch.setattr(iis, "scan_thresholds", lambda net, *a, **k: (seen.append(net), orig(net, *a, **k))[1])
    args = argparse.Namespace(case="ny", tag="pytest_tmp", n=40, n_plain=40, nu_q=4.0, workers=1, out=str(out), proposal="prod")
    with pytest.raises(ValueError):
        isp.is_main(argparse.Namespace(**{**vars(args), "n": 0}))
    try:
        r = isp.is_main(args)
        assert set(r["res"]) == {"IS t", "IS skewt", "plain skewt"}
        assert opool._W["net"] is not None and all(v["solves"] == 40 for v in r["res"].values())
        assert opool._W["net"] is seen[0]  # the scan's Network solves the samples
        assert (out / "summary.md").exists()
    finally:
        shutil.rmtree(out, ignore_errors=True)


def test_nug_paired_common_normals():
    """Arms sharing nug give identical errors and zero paired differences; arms differing in nug share the raw normals
    (same z, so only the R / sd / mu map differs)."""
    from experiments import nug_paired as npd

    (m, _), (m2, _) = toy_model(0.5), toy_model(0.5)
    mm = dict(b=np.zeros(9), sd=np.full(9, 10.0), R=np.eye(9), nu=np.repeat(8.0, 9), g=np.zeros(9))
    z = np.random.default_rng(1).standard_normal((50, 9))
    x1, x2 = npd.arm_errors(z, mm), npd.arm_errors(z, dict(mm))
    F = np.stack([x1[:, :2], x2[:, :2], x1[:, :2] + 1.0])
    means, rows = npd.paired_table(F)
    assert np.array_equal(x1, x2)
    (_, _, d01, p01, _), (_, _, d21, p21, _) = rows[0], rows[1]
    assert np.all(d01 == 0) and np.all(p01 == 0)
    assert np.allclose(d21, 1.0) and np.allclose(p21, 0.0)


def test_nug_paired_batches():
    """Batch normals depend only on (seed, batch index, size): reproducible, distinct across batches, and the batch
    layout covers n exactly."""
    from experiments import nug_paired as npd

    assert npd.batches(50, 20) == [(0, 20), (20, 20), (40, 10)]
    z0, z1 = npd.batch_normals(5, 0, 7, 4), npd.batch_normals(5, 1, 7, 4)
    assert np.array_equal(z0, npd.batch_normals(5, 0, 7, 4)) and not np.allclose(z0, z1)


def test_zone_shapes_groups():
    """groups="zone" reads each zone's own summer|16-19 row of tail_cells.parquet; None the shared ALL row; texas2k defaults
    to per-zone, ny to shared."""
    t = pd.read_parquet(gc.ROOT / "results" / "ercot_params" / "tail_cells.parquet")
    t = t[t.cell == "summer|16-19"].set_index(["zone", "parameter"]).value
    s = gc.zone_shapes("ercot", groups="zone")
    for z in s.index:
        np.testing.assert_allclose([s.nu[z], s.g[z]], [1 / t[z, "inv_nu"], t[z, "g"]])
    assert s.nu.nunique() > 1
    sh = gc.zone_shapes("ercot")
    np.testing.assert_allclose(sh.nu, 1 / t["ALL", "inv_nu"])
    assert gc.CASES["texas2k"]["shape_groups"] == "zone" and gc.CASES["ny"].get("shape_groups") is None


def test_common_mix_blocks_match_whole():
    """sample_common_mix_blocks reproduces the one-block draws to round-off (same seed; BLAS sums differ with row count), for block sizes that split n unevenly,
    and leaves the generator in the same state."""
    _, m = toy_model()
    nu = np.linspace(5.0, 20.0, 9)
    m = {**m, "nu": nu, "g": 0.3 / nu * np.array([1, -1, 1, 1, -1, 1, -1, 1, 1])}
    va = iis.common_direction(m["sd"], m["R"])
    r1, r2 = np.random.default_rng(5), np.random.default_rng(5)
    whole = iis.sample_common_mix(r1, 1003, m, np.array([0, 4]), 4.0, 3.0, 0.7, 0.5, va)
    parts = list(iis.sample_common_mix_blocks(r2, 1003, m, np.array([0, 4]), 4.0, 3.0, 0.7, 0.5, va, block=250))
    for j in range(4):
        assert np.allclose(np.concatenate([p[j] for p in parts]), whole[j], rtol=1e-10, atol=1e-10)
    assert r1.random() == r2.random()


def nested_toy():
    """One-bus gauss model on the three-bus OPF (shedding above an error of 280 MW, to 0.1): b_zone ~ N(b0, Delta^2)."""
    from lmpsens.dcopf import three_bus

    m = dict(sd=np.array([30.0]), R=np.eye(1), zone=np.array([0]), Z=1, bias_scale=np.ones(1), b_zone=np.array([250 / 30]),
             b=np.array([250 / 30]), nu=np.array([8.0]), g=np.zeros(1), family="gauss")
    rc = dict(delta=dict(bias=0.5), r={}, C=np.eye(1))
    return m, rc, (np.zeros(3), three_bus)


def run_nested_toy(B, R, seed):
    m, rc, case = nested_toy()
    loaded, cols = np.array([2]), np.array([0, 2])
    opool._pool_init(case)
    try:
        th = zth.zone_theta(np.random.default_rng([seed, 11, 0]), m, rc, ("bias",), B)
        thr = np.array([0.0, 0.0])
        Qb, S2, n = nest.nested_inner(None, m, th, ("bias",), [seed, 12, 0], R, thr, loaded, cols, 3)
    finally:
        opool._W.clear()
    return th, Qb, S2, n


def test_nested_toy_matches_exact_variance():
    """sigma_I^2 of P(shed) over b ~ N(b0, 0.5^2) (error 280 MW sheds, sd 30 MW) against Gauss-Hermite quadrature of
    Phi((b sd - c) / sd); draws reproduce theta0 mean and Delta."""
    B, R = 150, 100
    th, Qb, S2, n = run_nested_toy(B, R, 7)
    assert n == B * R and Qb.shape == (B, 10)
    assert th["b_zone"].std() == pytest.approx(0.5, rel=0.2)
    c, sd, b0, d = 280.05, 30.0, 250 / 30, 0.5
    xg, wg = np.polynomial.hermite_e.hermegauss(80)
    P = scipy.stats.norm.cdf((np.outer(b0 + d * xg, [1]) * sd - c) / sd)[:, 0]
    wg = wg / wg.sum()
    mean, var = wg @ P, wg @ P**2 - (wg @ P) ** 2
    v, se, _, _ = lnest.nested_variance(Qb[:, [4]], S2[:, [4]], R)
    assert abs(Qb[:, 4].mean() - mean) < 4 * Qb[:, 4].std() / np.sqrt(B)
    assert abs(v[0] - var) < 4 * se[0]
    assert var > 5 * se[0]  # the check has power: the exact variance is well above the se


def test_nested_toy_reproducible_and_zone_theta_cov():
    th1, Q1, S1, _ = run_nested_toy(6, 50, 3)
    th2, Q2, S2, _ = run_nested_toy(6, 50, 3)
    np.testing.assert_array_equal(Q1, Q2)
    np.testing.assert_array_equal(S1, S2)
    assert not np.array_equal(run_nested_toy(6, 50, 4)[1], Q1)
    # bias draws have covariance Delta^2 C
    m, rc = nested_toy()[:2]
    Z = 3
    C = np.array([[1, 0.6, 0.2], [0.6, 1, 0.3], [0.2, 0.3, 1.0]])
    m3 = dict(m, Z=Z, zone=np.arange(Z), nu=np.full(Z, 8.0), g=np.zeros(Z), b_zone=np.zeros(Z))
    th = zth.zone_theta(np.random.default_rng(1), m3, dict(rc, C=C), ("bias",), 40000)
    np.testing.assert_allclose(np.cov(th["b_zone"].T), 0.25 * C, atol=0.01)
    assert (th["log_s"] == 0).all()


@pytest.mark.parametrize("family", ["gauss", "skewt"])
def test_draw_errors_at_theta0_equals_sample(family):
    """With no group perturbed, draw_errors uses theta0 and reproduces sample()'s errors for the same normals."""
    m = {**toy_model()[1], "family": family, "nu": NU, "g": G if family == "skewt" else np.zeros(9)}
    th = zth.zone_theta(np.random.default_rng(0), m, dict(delta={}, r={}), (), 2)
    b, s, nu, g = zth.theta_model(m, th, 1)
    np.testing.assert_allclose(b, m["b"])
    tab = cop.shape_table(nu, g) if family == "skewt" else None
    x = zth.draw_errors(np.random.default_rng(4), m, b, s, tab, np.linalg.cholesky(m["R"]), 6)
    np.testing.assert_allclose(x, zth.sample(np.random.default_rng(4), m, 6)[0], rtol=1e-10)


def test_zone_theta_joint_spread_tail():
    m = dict(nested_toy()[0], Z=3, zone=np.arange(3), nu=np.full(3, 8.0), g=np.zeros(3), b_zone=np.zeros(3))
    rc = dict(delta=dict(spread=0.3, tail=0.05), r=dict(spread=0.4, tail=0.2), corr_pairs={("spread", "tail"): -0.45})
    th = zth.zone_theta(np.random.default_rng(3), m, rc, ("spread", "tail"), 60000)
    a, b = th["log_s"], th["inv_nu"] - 1 / 8.0
    np.testing.assert_allclose(np.cov(a.T), 0.09 * (0.6 * np.eye(3) + 0.4), atol=0.006)
    np.testing.assert_allclose(np.cov(b.T), 0.05**2 * (0.8 * np.eye(3) + 0.2), atol=0.0004)
    cross = np.cov(a.T, b.T)[:3, 3:]  # same zone -0.45 * 0.3 * 0.05, other zones 0
    np.testing.assert_allclose(cross, -0.45 * 0.3 * 0.05 * np.eye(3), atol=0.0004)
    ind = zth.zone_theta(np.random.default_rng(3), m, dict(rc, corr_pairs=None), ("spread", "tail"), 5)
    np.testing.assert_allclose(zth.zone_theta(np.random.default_rng(3), m, rc, ("spread", "tail"), 5)["log_s"], ind["log_s"])


def test_zone_theta_joint_bias_spread_tail():
    m = dict(nested_toy()[0], Z=3, zone=np.arange(3), nu=np.full(3, 8.0), g=np.zeros(3), b_zone=np.zeros(3))
    C = 0.5 * np.eye(3) + 0.5
    rc = dict(delta=dict(bias=0.4, spread=0.3, tail=0.05), r=dict(spread=0.4, tail=0.2), C=C,
              corr_pairs={("spread", "tail"): -0.45, ("bias", "tail"): -0.2})
    gr = ("bias", "spread", "tail")
    th = zth.zone_theta(np.random.default_rng(5), m, rc, gr, 80000)
    a, b, t = th["b_zone"], th["log_s"], th["inv_nu"] - 1 / 8.0
    cv = np.cov(np.hstack([a, b, t]).T)
    np.testing.assert_allclose(cv[:3, :3], 0.16 * C, atol=0.008)
    np.testing.assert_allclose(cv[3:6, 3:6], 0.09 * (0.6 * np.eye(3) + 0.4), atol=0.006)
    np.testing.assert_allclose(cv[6:, 6:], 0.05**2 * (0.8 * np.eye(3) + 0.2), atol=0.0004)
    np.testing.assert_allclose(cv[3:6, 6:], -0.45 * 0.3 * 0.05 * np.eye(3), atol=0.0004)
    np.testing.assert_allclose(cv[:3, 6:], -0.2 * 0.4 * 0.05 * np.eye(3), atol=0.0004)
    np.testing.assert_allclose(cv[:3, 3:6], 0, atol=0.006)
    ind = zth.zone_theta(np.random.default_rng(5), m, dict(rc, corr_pairs=None), gr, 5)
    cor = zth.zone_theta(np.random.default_rng(5), m, rc, gr, 5)
    np.testing.assert_allclose(cor["b_zone"], ind["b_zone"])
    np.testing.assert_allclose(cor["log_s"], ind["log_s"])
    bad = dict(rc, corr_pairs={("spread", "tail"): -1.2})
    with pytest.raises((AssertionError, np.linalg.LinAlgError)):
        zth.zone_theta(np.random.default_rng(5), m, bad, gr, 2)


def test_zone_theta_equicorrelated_cov_and_groups():
    m = dict(nested_toy()[0], Z=3, zone=np.arange(3), nu=np.full(3, 8.0), g=np.zeros(3), b_zone=np.zeros(3))
    rc = dict(delta=dict(spread=0.3, bias=0.5), r=dict(spread=0.4), C=np.eye(3))
    th = zth.zone_theta(np.random.default_rng(2), m, rc, ("spread",), 40000)
    np.testing.assert_allclose(np.cov(th["log_s"].T), 0.09 * (0.6 * np.eye(3) + 0.4), atol=0.006)
    assert (th["b_zone"] == 0).all()
    rc_t = dict(delta=dict(tail=0.07), r=dict(tail=-0.1))  # negative between-zone r, as ERCOT's tail row
    th = zth.zone_theta(np.random.default_rng(2), m, rc_t, ("tail",), 40000)
    np.testing.assert_allclose(np.cov((th["inv_nu"] - 1 / 8.0).T), 0.07**2 * (1.1 * np.eye(3) - 0.1), atol=0.0006)
    assert nest.nested_groups("all", ["bias", "spread", "rho"]) == ("bias", "spread", "rho")
    assert nest.nested_groups("all", ["bias", "nug", "rho_up"]) == ("bias", "nug")
    assert nest.VARIANT_IDS.index("all") == 4  # seed index of the existing 'all' runs
    with pytest.raises(AssertionError):
        nest.nested_groups("skew", ["bias", "spread", "tail"])


def test_excess_statistic_columns_and_score_gradient():
    """(lmp - c)^+ column is the last L of statistic_matrix(excess=True), existing columns unchanged; with lmp = x ~ N(mu, 1)
    the score estimate mean(f (x - mu)) of d E[(x - c)^+] / d mu matches the exact P(x > c) = 1 - Phi(c - mu)."""
    import scipy.stats
    rng = np.random.default_rng(5)
    n, c, mu = 400_000, 0.7, 0.2
    x = rng.normal(mu, 1.0, (n, 1))
    z, up = np.zeros(n), np.zeros(n)
    F0 = lnest.statistic_matrix(x, z, up, up, np.array([c]))
    F = lnest.statistic_matrix(x, z, up, up, np.array([c]), excess=True)
    assert F.shape[1] == F0.shape[1] + 1 and np.array_equal(F[:, :-1], F0)
    assert np.array_equal(F[:, -1], np.maximum(x[:, 0] - c, 0))
    grad = np.mean(F[:, -1] * (x[:, 0] - mu))
    exact = scipy.stats.norm.sf(c - mu)
    se = np.std(F[:, -1] * (x[:, 0] - mu), ddof=1) / np.sqrt(n)
    assert abs(grad - exact) < 4 * se


def zone_B_cp(m, t=0.0):
    """cp with a (Z, Z) cross-zone factor B (unit diagonal), arctanh B shifted by t."""
    B = np.array([[1, 0.5, 0.3], [0.5, 1, 0.6], [0.3, 0.6, 1.0]])
    off = ~np.eye(3, dtype=bool)
    B[off] = np.tanh(np.arctanh(B[off]) + t)
    return {**m["cp"], "share": B}


def test_zone_B_rho_direction_and_step():
    """(Z, Z) share (higham variant): dR and mean_zone_z / beta_step against finite differences and the exact shifted model."""
    m0, m = toy_model()
    m = refresh(m0, zone_B_cp(m))
    h = 1e-5
    mp_, mm = (refresh(m0, zone_B_cp(m, s)) for s in (h, -h))
    d = zth.beta_derivs(m)
    np.testing.assert_allclose(d["dR"], (mp_["R"] - mm["R"]) / (2 * h), rtol=1e-6, atol=1e-12)
    ks = zth.beta_step(m, 0.05)
    assert ks["slope"] == pytest.approx((zth.mean_zone_z(m, h) - zth.mean_zone_z(m, -h)) / (2 * h), rel=1e-7)
    assert zth.mean_zone_z(m, ks["t_up"]) - zth.mean_zone_z(m, 0.0) == pytest.approx(0.05, abs=1e-8)
    mt = refresh(m0, zone_B_cp(m, 0.2))
    z = lambda G: np.mean(np.arctanh(bc.zone_corr(G)[np.triu_indices(3, 1)]))  # noqa: E731
    assert zth.mean_zone_z(m, 0.2) == pytest.approx(z(mt["G"]), abs=1e-12)


def test_probit_fit_and_se_recover_truth():
    """Probit ML on seeded Bernoulli outcomes from Phi(-4 + 2 s): fit within 3 se of the truth."""
    rng = np.random.default_rng(1)
    s = np.repeat(np.arange(0.0, 4.5, 0.25), 300)
    y = rng.random(s.size) < scipy.stats.norm.cdf(-4 + 2 * s)
    a, b, ok = iis.probit_fit(s, y)
    sa, sb = iis.probit_se(s, y, a, b)
    assert ok and abs(a + 4) < 3 * sa and abs(b - 2) < 3 * sb


def rho_nug_toy(family="gauss"):
    """toy_model with the zone_theta fields (zones, shapes, family) and a case name for nug_grid."""
    m = toy_model(nug=0.2)[1]
    return {**m, "case": "toy", "zones": ["A", "B", "C"], "family": family, "nu": NU, "g": G * (family == "skewt")}


def test_rho_draws_moments_and_exact_shift():
    """rho draws: dz ~ N(0, rho_sd^2) (mean, sd within sampling error); t = rho_t(dz) is the exact root
    zbar(t) - zbar(0) = dz (beta_step's brentq roots at +/- rho_sd); the drawn share rebuilds a model with that dz;
    the other groups' draws are unchanged by adding rho."""
    m = rho_nug_toy()
    rc = dict(delta=dict(spread=0.3), r=dict(spread=0.4), C=np.eye(3), rho_sd=0.05)
    n = 20000
    th = zth.zone_theta(np.random.default_rng(5), m, rc, ("spread", "rho"), n)
    assert abs(th["dz"].mean()) < 4 * 0.05 / np.sqrt(n)
    assert th["dz"].std() == pytest.approx(0.05, rel=4 / np.sqrt(2 * n))
    np.testing.assert_array_equal(th["log_s"], zth.zone_theta(np.random.default_rng(5), m, rc, ("spread",), n)["log_s"])
    ks = zth.beta_step(m, 0.05)
    np.testing.assert_allclose(zth.rho_t(m, np.array([0.05, -0.05])), [ks["t_up"], ks["t_dn"]], atol=1e-4)
    z0 = zth.mean_zone_z(m, 0.0)
    for i in range(3):
        mi = zth.theta_corr(m, th, i)
        assert mi["nug"] == m["nug"] and mi["cp"]["ell"] == m["cp"]["ell"]
        np.testing.assert_allclose(mi["cp"]["share"], beta_cp(m, th["t"][i])["share"], rtol=1e-12)
        iu = np.triu_indices(3, 1)
        assert np.mean(np.arctanh(bc.zone_corr(mi["G"])[iu])) - z0 == pytest.approx(th["dz"][i], abs=2e-5)  # grid interpolation error, ~4e-4 of rho_sd
    assert zth.theta_corr(m, zth.zone_theta(np.random.default_rng(0), m, rc, ("spread",), 2), 0) is m


def test_nug_draws_uniform_and_on_curve():
    """nug draws: U(lo, hi) moments (mean (lo + hi) / 2, var (hi - lo)^2 / 12) and ell, share interpolated on the refit
    grid (a grid linear in nug interpolates exactly); at nug0 with t = 0 theta_corr reproduces m's R."""
    m = rho_nug_toy()
    lo, hi = 0.05, 0.35
    nugs = np.linspace(lo, hi, 7)
    grid = dict(nug=nugs, ell=250.0 + 10 * (nugs - 0.2), share=np.array([0.3, 0.45, 0.35]) + np.outer(nugs - 0.2, [0.1, -0.2, 0.3]),
                zones=["B", "A", "C"])
    grid["share"] = grid["share"][:, [1, 0, 2]]  # stored in grid zone order B, A, C
    rc = dict(delta={}, r={}, rho_sd=0.05, nug_range=(lo, hi), nug_grid=grid)
    n = 40000
    th = zth.zone_theta(np.random.default_rng(6), m, rc, ("nug",), n)
    assert th["nug"].min() >= lo and th["nug"].max() <= hi and (th["t"] == 0).all()
    assert th["nug"].mean() == pytest.approx((lo + hi) / 2, abs=4 * (hi - lo) / np.sqrt(12 * n))
    assert th["nug"].var() == pytest.approx((hi - lo) ** 2 / 12, rel=4 * np.sqrt(0.8 / n))
    np.testing.assert_allclose(th["ell"], 250.0 + 10 * (th["nug"] - 0.2), rtol=1e-12)
    np.testing.assert_allclose(th["share"], np.array([0.3, 0.45, 0.35]) + np.outer(th["nug"] - 0.2, [0.1, -0.2, 0.3]), atol=1e-12)
    th0 = dict(th, nug=np.array([0.2]), ell=np.array([250.0]), share=m["cp"]["share"][None])
    np.testing.assert_allclose(zth.theta_corr(m, th0, 0)["R"], m["R"], atol=1e-12)


def test_rho_dz_exact_on_drawn_nug_model():
    """With nug drawn, t is inverted on each draw's own model: at TX nug = 0.93 (far from nug0 = 0.5) the rebuilt
    model's zone-mean Fisher z change equals the drawn dz (theta0-model t under-draws it there)."""
    p = gc.ROOT / "results" / "texas2k_buscorr_frac_s1619" / "nug_grid.parquet"
    if not p.exists():
        pytest.skip("run buscorr --nug-grid first")
    m = gc.build_model("texas2k")
    rc = dict(delta={}, r={}, rho_sd=0.0276, nug_range=(0.93, 0.93), nug_grid=gc.nug_grid("texas2k"))
    th = zth.theta_corr_draws(np.random.default_rng(3), m, rc, ("rho", "nug"), 4)
    iu = np.triu_indices(m["Z"], 1)
    th0 = dict(th, share=zth.cp_at_nug(gc.nug_grid("texas2k"), th["nug"], m["zones"])[1], t=np.zeros(4))
    for i in range(4):
        z = lambda mm: np.mean(np.arctanh(bc.zone_corr(mm["G"])[iu]))  # noqa: E731
        assert z(zth.theta_corr(m, th, i)) - z(zth.theta_corr(m, th0, i)) == pytest.approx(th["dz"][i], abs=1e-9)


@pytest.mark.parametrize("case", ["ny", "texas2k"])
def test_nug_interpolation_matches_direct_refits(case):
    """cp_at_nug of the nug_grid refits against the direct refits at grid midpoints (check rows of nug_grid.parquet):
    ell, per-zone beta and the model zone correlations of G agree."""
    p = gc.ROOT / "results" / f"{case}_buscorr_frac_s1619" / "nug_grid.parquet"
    if not p.exists():
        pytest.skip("run buscorr --nug-grid first")
    m = gc.build_model(case)
    ck = pd.read_parquet(p).query("check")
    assert len(ck) >= 2
    ell, sh = zth.cp_at_nug(gc.nug_grid(case), ck.nug.to_numpy(), m["zones"])
    shd = ck[[f"share[{z}]" for z in m["zones"]]].to_numpy()
    np.testing.assert_allclose(ell, ck.ell, rtol=1e-3)
    np.testing.assert_allclose(sh, shd, atol=2e-3)
    r = lambda cp: bc.zone_corr(zth.bus_params(m["km"], m["load"], m["zone"], m["Z"], cp, m["sd_frac"], m["b_zone"])["G"])  # noqa: E731
    for j, nug in enumerate(ck.nug):
        np.testing.assert_allclose(r(dict(m["cp"], ell=ell[j], share=sh[j], nug=nug)),
                                   r(dict(m["cp"], ell=ck.ell.iloc[j], share=shd[j], nug=nug)), atol=1e-3)


@pytest.mark.parametrize("case", ["ny", "texas2k"])
def test_linear_nug_step_is_uniform_sd(case):
    """The linear nug Delta is the sd of nug uniform on the equal-fit range, (hi - lo) / sqrt(12)."""
    rc = gc.reference_changes(gc.CASES[case]["dataset"], case)
    lo, hi = gc.nug_cfg(case)[1]
    assert rc["delta"]["nug"] == pytest.approx((hi - lo) / np.sqrt(12), rel=1e-12)
    assert rc["nug_range"] == (lo, hi)


@pytest.mark.parametrize("family", ["gauss", "skewt"])
def test_arm_errors_match_sample(family):
    """arm_errors on the theta0 model with the same normals reproduces sample's errors exactly."""
    m = rho_nug_toy(family)
    x = zth.sample(np.random.default_rng(4), m, 50)[0]
    w = np.random.default_rng(4).standard_normal((50, len(m["sd"])))
    np.testing.assert_allclose(nest.arm_errors(w, m), x, rtol=1e-12, atol=1e-12)


def test_crn_band_slope_and_tail():
    """crn_band on paired statistics with a known slope: g = slope delta within its se, se = sd(noise) / sqrt(n) |delta / 2h|
    (paired: the common part cancels); with_tail T equals the exceeders' mean of lambda."""
    rng = np.random.default_rng(8)
    n, h, delta, slope = 40000, 0.1, 0.3, np.array([2.0, -1.0])
    common, eps = rng.normal(0, 5, (n, 2)), rng.normal(0, 0.2, (n, 2))
    Fd, Fu = common - h * slope, common + h * slope + eps
    r = nest.crn_band(Fd, Fu, h, delta)
    se = 0.2 / np.sqrt(n) * delta / (2 * h)
    np.testing.assert_allclose(r["se_G"], se, rtol=0.03)
    assert np.all(np.abs(r["G"] - slope * delta) < 4 * se)
    np.testing.assert_allclose(r["B2"], r["G"] ** 2 - r["se_G"] ** 2)
    lam = rng.exponential(10, (n, 1))
    c = np.quantile(lam, 0.9, axis=0)
    F = np.hstack([lam, (lam > c).astype(float), np.maximum(lam - c, 0)])
    Q, I = nest.with_tail(F, c, 1)
    assert Q[-1] == pytest.approx(lam[lam > c].mean(), rel=1e-12)
    assert np.allclose(I.mean(0), 0, atol=1e-12)


def test_rho_extreme_draws_clip_at_zbar_bound():
    """zbar(t) is bounded (beta -> 1 above, beta -> 0 below): at TX nug = 0.93 a dz beyond the bound gets t = +/-30 and
    rho_clip, its realised dz equals the bound; draws inside the bound are still exact; rho_t clips the same way."""
    p = gc.ROOT / "results" / "texas2k_buscorr_frac_s1619" / "nug_grid.parquet"
    if not p.exists():
        pytest.skip("run buscorr --nug-grid first")
    m = gc.build_model("texas2k")
    rc = dict(delta={}, r={}, rho_sd=0.15, nug_range=(0.93, 0.93), nug_grid=gc.nug_grid("texas2k"))
    th = zth.theta_corr_draws(np.random.default_rng(5), m, rc, ("rho", "nug"), 8)
    th0 = dict(th, share=zth.cp_at_nug(gc.nug_grid("texas2k"), th["nug"], m["zones"])[1], t=np.zeros(8))
    m0 = zth.theta_corr(m, th0, 0)
    z0 = zth.mean_zone_z(m0, 0.0)
    up, dn = zth.mean_zone_z(m0, 30.0) - z0, zth.mean_zone_z(m0, -30.0) - z0
    assert th["rho_clip"].any() and not th["rho_clip"].all()
    for i in range(8):
        mi = zth.theta_corr(m, th, i)
        dz = zth.mean_zone_z(mi, 0.0) - z0
        want = th["dz"][i] if not th["rho_clip"][i] else (up if th["dz"][i] > 0 else dn)
        assert dz == pytest.approx(want, abs=1e-9)
        assert th["rho_clip"][i] == (th["dz"][i] > up or th["dz"][i] < dn)
        assert np.linalg.eigvalsh(mi["R"]).min() > 0
    assert zth.zbar_shift(m0, 2 * up) == 30.0 and zth.zbar_shift(m0, 2 * dn) == -30.0
    np.testing.assert_allclose(zth.rho_t(m0, np.array([2 * up, 2 * dn])), [30.0, -30.0])


def test_nested_runs_killed_leaves_partial_rows(monkeypatch, tmp_path):
    """A nested run stopped after its first group of draws leaves nested_partial rows equal to the first draws of the
    full run (draw seeds are per draw); a full run's last partial save equals its nested table."""
    import argparse

    m, rc, case = nested_toy()
    m = dict(m, nug=0.0)
    loaded, cols, thr = np.array([2]), np.array([0, 2]), np.array([0.0, 0.0])
    names, delta = [f"q{i}" for i in range(10)], pd.DataFrame(dict(group=["bias"]))
    monkeypatch.setattr(lnest, "nested_stats", lambda *a, **k: None)  # needs a real delta table; not under test here
    path = tmp_path / "nested_partial.parquet"
    args = argparse.Namespace(B=8, R=40, workers=1, partial_path=path)
    opool._pool_init(case)
    try:
        got = nest.nested_runs(args, None, m, rc, delta, names, thr, loaded, cols, 5, ["bias"])["bias"]
        full = got[1]
        pd.testing.assert_frame_equal(pd.read_parquet(path), nest.to_f32(full))
        # solver counters reach args.nested_counts (summary line): one LP per sample with direct solves, no fallbacks
        assert args.nested_counts["lp"] >= got[2] and args.nested_counts["direct"] == 0
        path.unlink()
        orig = nest.save_partial

        def stop_after_first(*a):
            save = orig(*a)

            def cb(got):
                save(got)
                raise KeyboardInterrupt
            return cb
        monkeypatch.setattr(nest, "save_partial", stop_after_first)
        with pytest.raises(KeyboardInterrupt):
            nest.nested_runs(args, None, m, rc, delta, names, thr, loaded, cols, 5, ["bias"])
    finally:
        opool._W.clear()
    part = pd.read_parquet(path)
    assert sorted(part.draw.unique()) == [0, 1]  # group size 2 * workers
    pd.testing.assert_frame_equal(part, nest.to_f32(full[full.draw < 2].reset_index(drop=True)))


@pytest.mark.slow
def test_is_main_killed_keeps_finished_stages(monkeypatch, tmp_path):
    """is_main (ny, tiny n) stopped in the plain stage keeps the IS t and IS skewt rows and estimates in the partial
    files; they match the full run's samples.parquet, and the full run removes the partial files."""
    import argparse

    out = tmp_path / "out"
    monkeypatch.setattr(opool, "_W", dict(opool._W))
    opool._W.clear()
    args = argparse.Namespace(case="ny", tag="pytest_tmp", n=40, n_plain=40, nu_q=4.0, workers=1, out=str(out), proposal="prod")
    orig, calls = opool.solve_blocks, []

    def stop_third(*a, **k):  # IS t, IS skewt, then the plain stage
        calls.append(1)
        if len(calls) == 3:
            raise KeyboardInterrupt
        return orig(*a, **k)
    monkeypatch.setattr(opool, "solve_blocks", stop_third)
    with pytest.raises(KeyboardInterrupt):
        isp.is_main(args)
    part = pd.read_parquet(out / "samples_partial.parquet")
    est = pd.read_csv(out / "estimates_partial.csv", index_col=0)
    assert part.run.value_counts().to_dict() == {"IS t": 40, "IS skewt": 40} and set(est.index) == {"IS t", "IS skewt"}
    assert not (out / "samples.parquet").exists()
    monkeypatch.setattr(opool, "solve_blocks", orig)
    opool._W.clear()
    r = isp.is_main(args)
    full = pd.read_parquet(out / "samples.parquet")
    pd.testing.assert_frame_equal(full[full.run != "plain skewt"].reset_index(drop=True), part)
    assert est.loc["IS skewt", "est"] == pytest.approx(r["res"]["IS skewt"]["est"], rel=1e-12)
    assert not any((out / f).exists() for f in ("samples_partial.parquet", "estimates_partial.csv", "plain_partial.parquet"))


def test_monitored_reset_matches_no_reset_and_skips_without_init(monkeypatch):
    """_solve_chunk rebuilds a grown monitored set from the seed set (MON_RESET = 0 forces it each chunk) with solutions equal to a run
    that never resets; with init None (in-process callers) the caller's model is left alone."""
    from lmpsens.dcopf import three_bus

    x = np.random.default_rng(1).uniform(-20.0, 320.0, (60, 1))
    chunks = [(x[lo:lo + 10], np.array([2]), np.array([0, 2]), None) for lo in range(0, 60, 10)]

    def run(reset):
        monkeypatch.setattr(opool, "MON_RESET", reset)
        opool._pool_init((np.zeros(3), three_bus), monitored=[])
        mon0 = opool._W["mon"]
        out = [opool._solve_chunk(t) for t in chunks]
        rebuilt = opool._W["mon"] is not mon0
        opool._W.clear()
        return np.concatenate([o[0] for o in out]), np.concatenate([o[1] for o in out]), rebuilt

    a, b = run(10**6), run(0)
    assert not a[2] and b[2]
    np.testing.assert_allclose(a[0], b[0], atol=1e-6)
    np.testing.assert_allclose(a[1], b[1], atol=1e-6)
    monkeypatch.setattr(opool, "MON_RESET", 0)
    opool._pool_init((np.zeros(3), three_bus), monitored=[])
    opool._W["init"] = None
    mon0 = opool._W["mon"]
    opool._solve_chunk(chunks[0]), opool._solve_chunk(chunks[1])
    assert opool._W["mon"] is mon0
    opool._W.clear()


def test_capped_statistics_and_faces_off():
    """capped_statistics = statistic_matrix of the capped prices (VOLL 1000, some LMPs above); faces=False gives
    up = dn = the raw LMP column, 0 solves, ok all True; nested_inner with a finite voll caps E[lambda]."""
    from lmpsens.dcopf import capped_lmp, three_bus

    rng = np.random.default_rng(0)
    n, voll = 50, 1000.0
    lmp, up, dn = (rng.uniform(0, 2000, (n, 2)) for _ in range(3))
    shed, up, dn = rng.uniform(0, 5, n), up[:, 0], dn[:, 0]
    thr = np.array([500.0, 700.0])
    got = lnest.capped_statistics(lmp, shed, up, dn, thr, voll, excess=True)
    ref = lnest.statistic_matrix(np.minimum(lmp, voll), shed, np.minimum(up, voll), np.minimum(dn, voll), thr, True)
    np.testing.assert_array_equal(got, ref)
    assert got[:, 0].max() <= voll
    np.testing.assert_array_equal(lnest.capped_statistics(lmp, shed, up, dn, thr, np.inf, True),
                                  lnest.statistic_matrix(lmp, shed, up, dn, thr, True))

    net = three_bus()
    x = np.array([[300.0], [-10.0], [100.0]])
    lm, sh, _, bd = opool.solve_samples(net, np.zeros(3), np.array([2]), x, np.array([2]), target=2, faces=False)
    np.testing.assert_array_equal(bd["up"], lm[:, 0])
    np.testing.assert_array_equal(bd["dn"], lm[:, 0])
    assert bd["solves"] == 0 and bd["ok"].all()
    assert capped_lmp(lm[0, 0], 500.0) == 500.0 and lm[0, 0] == net.voll  # raw LMP kept

    m, rc, case = nested_toy()
    loaded, cols = np.array([2]), np.array([0, 2])
    opool._pool_init(case)
    try:
        th = zth.zone_theta(np.random.default_rng([1, 11, 0]), m, rc, ("bias",), 4)
        Qb = {}
        for v in (np.inf, 500.0):
            Qb[v] = nest.nested_inner(None, dict(m, voll=v), th, ("bias",), [1, 12, 0], 20, np.array([0.0, 0.0]), loaded, cols, 2)[0]
    finally:
        opool._W.clear()
    assert np.all(Qb[500.0][..., 1] <= 500.0 + 1e-9) and not np.allclose(Qb[500.0], Qb[np.inf])


def _tail_reps(R, reps, c, k, seed=20261208):
    """Exp(1) prices with weights w = lambda (target Gamma(2)): T = E[lambda | lambda > c] = (c^2 + 2c + 2) / (c + 1). Returns T, T_jk, v_jk (reps,)
    (draws with an undefined leave-one-out T dropped) from the k group sums."""
    lam = np.random.default_rng(seed).exponential(size=(reps, R, 1))
    SP, SL, NX = lnest.group_tail_sums(lam[..., 0], lam, np.array([c]), np.zeros(R, int), k)
    T, Tjk, v = lnest.jackknife_tail(SP, SL, NX)
    ok = np.isfinite(Tjk[:, 0])
    return T[ok, 0], Tjk[ok, 0], v[ok, 0]


@pytest.mark.slow
def test_jackknife_tail_removes_ratio_bias_and_v_matches():
    """The k = 10 jackknife removes the O(1/R) bias of the weighted ratio (about -0.06 at R = 60, c = 2, exact 10/3) and mean v_jk matches the
    variance of T_jk over replications."""
    T, Tjk, v = _tail_reps(60, 40000, 2.0, 10)
    exact = 10 / 3
    b_raw, b_jk = T.mean() - exact, Tjk.mean() - exact
    assert abs(b_raw) > 0.02 and abs(b_jk) < 0.25 * abs(b_raw), (b_raw, b_jk)
    assert abs(v.mean() / Tjk.var(ddof=1) - 1) < 0.15, (v.mean(), Tjk.var(ddof=1))


def test_jackknife_k2_reproduces_half_sample_correction():
    """k = 2: T_jk = 2 T - (T_h1 + T_h2) / 2 with T_h the ratio on the alternating halves (computed directly here)."""
    rng = np.random.default_rng(3)
    g, N, c = 50, 40, 1.0
    lam, W = rng.exponential(size=(g, N, 1)), rng.uniform(0.5, 2, size=(g, N))
    SP, SL, NX = lnest.group_tail_sums(W, lam, np.array([c]), np.zeros(N, int), 2)
    T, Tjk, v = lnest.jackknife_tail(SP, SL, NX)
    h = [(lambda m: (W[:, m, None] * lam[:, m] * (lam[:, m] > c)).sum(1) / (W[:, m, None] * (lam[:, m] > c)).sum(1))(np.arange(N) % 2 == i) for i in (0, 1)]
    np.testing.assert_allclose(Tjk, 2 * T - (h[0] + h[1]) / 2, rtol=1e-12)
    np.testing.assert_allclose(v, (h[0] - h[1]) ** 2 / 4, rtol=1e-10)


def test_recap_nested_uncapped_reproduces_saved_and_cap_lowers_mean():
    """recap_nested with voll = inf reproduces the saved NY nested table (raw prices); a cap at 40 $/MWh gives Qbar of E[lambda] <= the raw one."""
    import pathlib

    import numpy as np
    import pandas as pd

    d = pathlib.Path(__file__).resolve().parents[1] / "results/ny_nested/nested_all_T_corr3"
    if not (d / "nested_samples.parquet").exists():
        import pytest
        pytest.skip("saved NY nested samples not available")
    n, ns, s = (pd.read_parquet(d / f) for f in ("nested.parquet", "nested_samples.parquet", "samples.parquet"))
    buses = [c for c in s.columns if c.startswith("lmp_") and c[4:].isdigit()]
    thr = np.array([np.quantile(s[b].to_numpy(), 0.9) for b in buses])
    r = nest.recap_nested(n, ns, thr, np.inf)
    for c in ("Qbar", "s2"):
        np.testing.assert_allclose(r[c].to_numpy(float), n[c].to_numpy(float), rtol=1e-5, atol=1e-5, equal_nan=True)
    q0 = list(dict.fromkeys(n.q))[0]  # E[lambda] at the first bus
    m = (n.q == q0).to_numpy()
    rc = nest.recap_nested(n, ns, thr, 40.0)
    assert (rc.loc[m, "Qbar"].to_numpy() <= n.loc[m, "Qbar"].to_numpy() + 1e-9).all()
    assert (rc.loc[m, "Qbar"].to_numpy() < n.loc[m, "Qbar"].to_numpy() - 1e-6).any()


def mp_ny_snapshot_sum():
    """Total load (MW) of the NY summer snapshot file."""
    from lmpsens import matpower as mp
    return mp.read_matpower(mp.NY_ONPEAK).pd.sum()


def test_season_default_is_summer_and_restores():
    """The default season reproduces the summer settings; winter swaps them and set_season('summer') restores them."""
    snap = (gc.SEASON, dict(gc.CELL), gc.ZONE_FITS, gc.CF_FILE, {k: v["months"] for k, v in gc.HOURLY.items()}, gc.charging_hours())
    assert snap[0] == "summer" and snap[1]["period"] == "summer"
    assert snap[2].name == "zone_fits.parquet" and snap[3].name == "wind_solar_cf_julaug2025.parquet"
    assert snap[4]["ny"] == (6, 7, 8)
    assert gc.evening_factor("ny") is None and (gc.snapshot_scale("ny", gc._bus_ids("ny")) == 1).all()
    try:
        gc.set_season("winter")
        assert gc.ZONE_FITS.name == "zone_fits_winter.parquet" and gc.HOURLY["ny"]["months"] == (12, 1, 2)
        assert gc.charging_hours() == (14, 15)  # from the Dec-Feb 2025 prices; summer (10, 11)
        f = gc.evening_factor("ny")
        assert (f > 0).all() and f.mean() < 1  # winter evening load below the summer snapshot
        w = gc.load_network("ny")[0].pd.sum() / mp_ny_snapshot_sum()
        assert 0.7 < w < 1
    finally:
        gc.set_season("summer")
    assert (gc.SEASON, dict(gc.CELL), gc.ZONE_FITS, gc.CF_FILE, {k: v["months"] for k, v in gc.HOURLY.items()}, gc.charging_hours()) == snap


def test_ny_winter_one_commitment_for_snapshot_and_evening_hours():
    """Winter NY: the snapshot and hours 16-19 share one committed set; headroom at the snapshot is >= headroom at the peak hour."""
    import numpy as np
    from experiments import grid_cases as gc

    old = gc.SEASON
    gc.set_season("winter")
    try:
        sets, head = {}, {}
        for h in (None, *gc.EVENING):
            c, _, _ = gc.load_network("ny", hour=h)
            sets[h] = c.gen[:, 7] > 0
            head[h] = c.gen[c.gen[:, 7] > 0, 8].sum() - c.pd.sum()
        assert all((sets[h] == sets[None]).all() for h in gc.EVENING)
        assert (sets[None] == gc.ny_peak_commitment()).all()
        hpk = gc.ny_peak_commitment_hour()
        loads = {h: gc.load_network("ny", hour=h)[0].pd.sum() for h in gc.EVENING}
        assert hpk == max(loads, key=loads.get)
        from lmpsens import matpower as mp
        assert head[hpk] + loads[hpk] >= mp.ny_reserve_ratio() * loads[hpk] - 1e-6
        assert head[None] >= head[hpk] - 1e-6
    finally:
        gc.set_season(old)
