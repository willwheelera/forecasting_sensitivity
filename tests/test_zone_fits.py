"""experiments.zone_fits: maximum-likelihood recovery of known parameters; saved fits cover the zones of both cases."""
import numpy as np
import pytest

from experiments import family_paired as fp
from experiments import grid_cases as gc
from experiments import zone_fits as zf

TH = dict(skewt=np.array([0.1, 0.1, 1.5, -0.1]), t=np.array([0.1, 0.1, 1.5]), jsu=np.array([0.3, 0.2, 0.2, 0.1]), nig=np.array([0.7, 0.2, 0.1, 0.3]))


@pytest.mark.slow
@pytest.mark.parametrize("fam", zf.FAMS)
def test_fit_recovers_parameters(fam):
    """n = 20000 draws from the family at TH: the fitted distribution has quantiles within 0.1 of the true ones (sd ~ 1)."""
    x = fp.ppf_z(fam, TH[fam], np.random.default_rng(5).standard_normal(20000))  # inverse-cdf draws
    th, ll, status = zf.fit(fam, x)
    z = np.array([-2.3, -1.3, 0.0, 1.3, 2.3])  # quantile levels 0.01 .. 0.99
    assert np.abs(fp.ppf_z(fam, th, z) - fp.ppf_z(fam, TH[fam], z)).max() < 0.1
    assert ll >= -zf.nll(TH[fam], fam, x) * len(x) - 1e-6


def test_saved_fits_cover_both_cases():
    for case in ("ny", "texas2k"):
        c, _, zone_all = gc.load_network(case)
        zones = sorted(set(zone_all[c.pd > 0]))
        th = fp.load_fits(zones, gc.CASES[case]["dataset"])
        assert all(v.shape == (len(zones), 4) and np.isfinite(v).all() for v in th.values())


@pytest.mark.slow
def test_texas2k_arm_errors_smoke():
    """texas2k path of family_paired without solves: every arm has about mean b sd + sd mean_fit and sd sd sd_fit (the
    fit's own mean and sd, per zone)."""
    c, _, zone_all = gc.load_network("texas2k")
    m = gc.build_model("texas2k", "skewt", c, zone_all)
    fits = fp.load_fits(m["zones"], "ercot")
    spl = fp.zone_splines(fits)
    z = fp.batch_normals(1, 0, 4000, len(m["sd"])) @ np.linalg.cholesky(m["R"]).T
    for a in fp.ARMS:
        fm = np.array([fp.fam_moments(a, th) for th in fits[a]])[m["zone"]]  # (k, 2)
        x = fp.arm_errors(z, m, a, spl)
        assert x.shape == z.shape and np.isfinite(x).all()
        assert abs(np.median(x.std(0) / (m["sd"] * fm[:, 1])) - 1) < 0.1  # median: heavy-tailed sample sds are noisy
        assert np.abs(np.median((x.mean(0) - m["mu"] - m["sd"] * fm[:, 0]) / m["sd"])) < 0.05


@pytest.mark.parametrize("case", ["ny", "texas2k"])
def test_build_model_marginals_match_fits(case):
    """build_model (skewt) marginal of one bus per grid: (x - b sd) / sd at normal scores z equals the zone fit's
    quantile fp.ppf_z shifted by loc (bias_scale - 1) (quantiles), and seeded draws (seed 3, n = 200000) have the fit's mean and sd (within 4 se)."""
    from lmpsens import copula as cop

    c, _, zone_all = gc.load_network(case)
    m = gc.build_model(case, "skewt", c, zone_all)
    fit = gc.zone_fit_marginals(gc.CASES[case]["dataset"], m["zones"])
    th = fp.load_fits(m["zones"], gc.CASES[case]["dataset"])["skewt"]
    unclipped = np.isclose(m["nu"], fit.nu.to_numpy()[m["zone"]]) & np.isclose(m["g"], fit.g.to_numpy()[m["zone"]])
    i = int(np.flatnonzero(unclipped)[0])  # a bus whose zone shapes clip_shape leaves unchanged
    j = m["zone"][i]
    loc = th[j, 0] * m["bias_scale"][j]  # zone loc in bus sd units (zone-total mean shift loc zone sd)
    assert m["fit_mean"][i] == pytest.approx(loc) and m["fit_sd"][i] == pytest.approx(np.exp(th[j, 1]))
    tab = cop.shape_table(m["nu"][[i]], m["g"][[i]])
    one = np.ones((1, 1))
    z = np.linspace(-3, 3, 13)[:, None]
    x = cop.copula_sample(z, m["b"][[i]], 1.0, m["sd"][[i]], one, tab, *cop.marg(m, [i]))[0]
    np.testing.assert_allclose((x[:, 0] - m["b"][i] * m["sd"][i]) / m["sd"][i] - loc + th[j, 0], fp.ppf_z("skewt", th[j], z[:, 0]),
                               atol=1e-4)
    n = 200000
    x = cop.copula_sample(np.random.default_rng(3).standard_normal((n, 1)), m["b"][[i]], 1.0, m["sd"][[i]], one, tab,
                          *cop.marg(m, [i]))[0][:, 0]
    e = (x - m["b"][i] * m["sd"][i]) / m["sd"][i]
    sdf = np.exp(th[j, 1])
    assert abs(e.mean() - loc) < 4 * sdf / np.sqrt(n)
    kurt = (((e - e.mean()) / e.std()) ** 4).mean()
    assert abs(e.std() / sdf - 1) < 4 * np.sqrt((kurt - 1) / (4 * n))  # se of a sample sd ratio: sqrt((kurt - 1) / 4n)


@pytest.mark.parametrize("case", ["ny", "texas2k"])
@pytest.mark.parametrize("family", ["skewt", "t"])
def test_zone_total_mean_shift(case, family):
    """Zone-total mean of build_model, sum_{i in z} sd_i (b_i + fit_mean_i), equals (b_z + loc_z) zone sd = (b_z + loc_z)
    sd_frac_z L_z, at nonzero b_zone, and again after zone_theta.theta_corr changes the bus correlation (so the bus sds and
    bias_scale move and fit_mean must follow)."""
    from lmpsens import zone_theta as zth

    c, _, zone_all = gc.load_network(case)
    m = gc.build_model(case, family, c, zone_all)
    Z = m["Z"]
    m["b_zone"] = np.linspace(-0.3, 0.4, Z)
    m.update({k: v for k, v in zth.bus_params(m["km"], m["load"], m["zone"], Z, m["cp"], m["sd_frac"], m["b_zone"],
                                               m["fit_mean_zone"]).items() if k in ("b", "mu", "fit_mean", "bias_scale")})

    def check(m):
        tot = np.bincount(m["zone"], m["sd"] * (m["b"] + m["fit_mean"]), minlength=Z)
        want = (m["b_zone"] + m["fit_mean_zone"]) * m["sd_frac"] * np.bincount(m["zone"], m["load"], minlength=Z)
        np.testing.assert_allclose(tot, want, rtol=1e-10)

    check(m)
    sh = np.clip(np.asarray(m["cp"]["share"], float) * 0.8, 0.01, 0.99)
    th = dict(ell=[m["cp"]["ell"] * 1.3], share=[np.broadcast_to(sh, (Z,))], nug=[min(m["cp"]["nug"] + 0.1, 0.9)])
    mi = zth.theta_corr(m, th, 0)
    assert not np.allclose(mi["bias_scale"], m["bias_scale"])  # the bus sds, and so bias_scale, moved
    check(mi)


def test_loc_scale_scores_match_finite_differences():
    """copula_score_parts with a fitted marginal (loc, scale) against central differences of li.copula_logdens in b_i,
    log s_i, 1/nu_i and g_i (seed 11; x = b sd + sd (loc + s scale e))."""
    from lmpsens import copula as cop
    from lmpsens import importance as li
    from lmpsens.copula import _jf_ab, jf_moments

    rng = np.random.default_rng(11)
    K = 3
    R = np.array([[1, 0.5, 0.2], [0.5, 1, -0.3], [0.2, -0.3, 1]])
    Rinv = np.linalg.inv(R)
    sd, b = np.array([3.0, 1.5, 8.0]), np.array([0.2, -0.1, 0.0])
    nu, g = np.array([5.0, 8.0, 12.0]), np.array([0.05, -0.1, 0.0])
    loc, scale = np.array([0.02, -0.015, 0.01]), np.array([0.97, 1.04, 1.01])
    x = cop.copula_sample(rng.standard_normal((6, K)), b, 1.0, sd, R, cop.shape_table(nu, g), loc, scale)[0]
    e = cop.std_err(x, b, 1.0, sd, loc, scale)
    _, z, _ = li.jf_parts(e, nu, g)
    m_, st, _, _ = jf_moments(*_jf_ab(nu, g)[:2])
    P_ = cop.copula_score_parts(z, m_ + st * e, R, nu, g, scale=scale)
    lp = lambda b_=b, s_=1.0, nu_=nu, g_=g: li.copula_logdens(x, b_, s_, sd, nu_, g_, Rinv, loc, scale)[0]
    h, E = 1e-5, np.eye(K)
    for i in range(K):
        d = h * E[i]
        np.testing.assert_allclose(P_["bias"][:, i], (lp(b_=b + d) - lp(b_=b - d)) / (2 * h), rtol=1e-5, atol=1e-6)
        np.testing.assert_allclose(P_["spread"][:, i], (lp(s_=np.exp(d)) - lp(s_=np.exp(-d))) / (2 * h), rtol=1e-5, atol=1e-6)
        np.testing.assert_allclose(P_["tail"][:, i], (lp(nu_=1 / (1 / nu + d)) - lp(nu_=1 / (1 / nu - d))) / (2 * h),
                                   rtol=1e-4, atol=1e-5)
        np.testing.assert_allclose(P_["skew"][:, i], (lp(g_=g + d) - lp(g_=g - d)) / (2 * h), rtol=1e-4, atol=1e-5)
