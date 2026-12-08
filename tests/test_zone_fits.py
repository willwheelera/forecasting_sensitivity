"""experiments.zone_fits: maximum-likelihood recovery of known parameters; saved fits cover the zones of both cases."""
import numpy as np
import pytest

from experiments import family_paired as fp
from experiments import grid_cases as gc
from experiments import zone_fits as zf

TH = dict(skewt=np.array([0.1, 0.1, 1.5, -0.1]), jsu=np.array([0.3, 0.2, 0.2, 0.1]), nig=np.array([0.7, 0.2, 0.1, 0.3]))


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


def test_texas2k_arm_errors_smoke():
    """texas2k path of family_paired without solves: every arm has about the production mean b sd and sd."""
    c, _, zone_all = gc.load_network("texas2k")
    m = gc.build_model("texas2k", "skewt", c, zone_all)
    spl = fp.zone_splines(fp.load_fits(m["zones"], "ercot"))
    tab = fp.cn.shape_table(m["nu"], m["g"])
    z = fp.batch_normals(1, 0, 4000, len(m["sd"])) @ np.linalg.cholesky(m["R"]).T
    for a in fp.ARMS:
        x = fp.arm_errors(z, m, a, spl, tab)
        assert x.shape == z.shape and np.isfinite(x).all()
        assert abs(np.median(x.std(0) / m["sd"]) - 1) < 0.1  # median: heavy-tailed sample sds are noisy
        assert np.abs(np.median((x.mean(0) - m["mu"]) / m["sd"])) < 0.05
