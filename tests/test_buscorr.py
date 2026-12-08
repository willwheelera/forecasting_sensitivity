"""lmpsens.buscorr: zone aggregation against simulation, and recovery of known parameters."""

import numpy as np

from lmpsens import buscorr as bc


def layout(seed, k, n_zones):
    """Synthetic layout: zone centres along a 400 km line, buses scattered +-40 km, loads lognormal (MW)."""
    rng = np.random.default_rng(seed)
    zone = np.sort(rng.integers(0, n_zones, k))
    zone[:n_zones] = np.arange(n_zones)
    zone = np.sort(zone)
    xy = np.stack([zone * 400.0 / n_zones, np.zeros(k)], 1) + rng.uniform(-40, 40, (k, 2))
    km = np.sqrt(((xy[:, None] - xy[None]) ** 2).sum(-1))
    load = rng.lognormal(3.0, 1.0, k)
    return km, load, zone


def test_zone_aggregation_matches_simulation():
    km, load, zone = layout(1, 12, 3)
    frac = np.array([0.05, 0.03, 0.08])
    m = bc.bus_model(km, load, zone, 3, ell=150.0, kappa=20.0, w=0.1, sd_frac=frac)
    S = m["sd"][:, None] * m["R"] * m["sd"][None]
    rng = np.random.default_rng(2)
    n = 400_000
    e = rng.multivariate_normal(np.zeros(len(load)), S, n)
    Z = e @ bc.zone_matrix(zone, np.ones_like(load), 3)
    emp = np.corrcoef(Z.T)
    imp = bc.zone_corr(bc.zone_cov(km, load, zone, 3, 150.0, 20.0, 0.1))
    se = (1 - imp**2) / np.sqrt(n)
    assert np.all(np.abs(emp - imp) < 5 * se + 1e-12)
    LA = np.bincount(zone, load)
    sd_emp = Z.std(0) / LA
    assert np.allclose(sd_emp, frac, rtol=4 / np.sqrt(2 * n))  # rel. se of a sample sd is 1/sqrt(2n)
    assert np.linalg.eigvalsh(m["R"]).min() > 0


def test_fit_recovers_parameters():
    km, load, zone = layout(3, 150, 6)
    true = dict(ell=180.0, kappa=40.0, w=0.15)
    G = bc.zone_cov(km, load, zone, 6, **true)
    i, j = np.triu_indices(6, 1)
    y = bc.zone_corr(G)[i, j]
    se = np.full(len(y), 0.02)
    f = bc.fit_bus_corr(km, load, zone, 6, np.stack([i, j], 1), y, se, free=("ell", "kappa", "w"))
    for n, v in true.items():
        assert abs(f["params"][n] / v - 1) < 1e-3, (n, f["params"][n])
    assert f["chi2"] < 1e-8


def test_chord_km():
    km = bc.chord_km(np.array([40.0, 41.0]), np.array([-75.0, -75.0]))
    assert abs(km[0, 1] - 2 * bc.EARTH_KM * np.sin(np.radians(0.5))) < 1e-6 and km[0, 0] < 1e-3


def test_se_matches_replicate_spread():
    """Gauss-Newton se (log scale, then delta method to ell, kappa) against the spread of fits over seeded noisy
    replicates y + se N(0, 1); 300 replicates give the spread to about 4%, so a 20% tolerance."""
    km, load, zone = layout(4, 120, 6)
    true = dict(ell=180.0, kappa=40.0)
    i, j = np.triu_indices(6, 1)
    pairs = np.stack([i, j], 1)
    y = bc.zone_corr(bc.zone_cov(km, load, zone, 6, **true))[i, j]
    se = np.full(len(y), 0.005)
    ref = bc.fit_bus_corr(km, load, zone, 6, pairs, y, se, x0=true)
    rng = np.random.default_rng(5)
    fits = [bc.fit_bus_corr(km, load, zone, 6, pairs, y + se * rng.standard_normal(len(y)), se, x0=true)["params"]
            for _ in range(300)]
    for n in true:
        spread = np.std([f[n] for f in fits], ddof=1)
        assert abs(ref["se"][n] / spread - 1) < 0.2, (n, ref["se"][n], spread)


def test_at_bound_flagged():
    """Data from kappa = 0 drive the fitted kappa to its lower bound: flagged, se nan, ell se finite."""
    km, load, zone = layout(3, 150, 6)
    i, j = np.triu_indices(6, 1)
    y = bc.zone_corr(bc.zone_cov(km, load, zone, 6, 180.0, 0.0))[i, j]
    f = bc.fit_bus_corr(km, load, zone, 6, np.stack([i, j], 1), y, np.full(len(y), 0.02))
    assert f["at_bound"]["kappa"] and np.isnan(f["se"]["kappa"])
    assert not f["at_bound"]["ell"] and np.isfinite(f["se"]["ell"])


def test_colocated_buses_need_kappa():
    """Two buses at one point: kappa = 0 gives a singular R and is refused; kappa > 0 gives a PD R."""
    km, load, zone = layout(1, 12, 3)
    km[0, 1] = km[1, 0] = 0.0
    m = bc.bus_model(km, load, zone, 3, ell=150.0, kappa=20.0, s0=0.05)
    np.linalg.cholesky(m["R"])
    try:
        bc.bus_model(km, load, zone, 3, ell=150.0, kappa=0.0, s0=0.05)
    except ValueError:
        pass
    else:
        raise AssertionError("kappa = 0 with co-located buses was accepted")


KERNELS = [("exponential", {}), ("gaussian", {}), ("matern32", {}), ("matern52", {}), ("cauchy", dict(beta=0.4)),
           ("exp2", dict(ell2=900.0, p=0.3)), ("exp_gauss", dict(ell2=60.0, p=0.6))]


def points3d(seed, k):
    """(k, k) Euclidean distances, km, of k seeded random points in a 500 km cube in R^3, two of them co-located."""
    x = np.random.default_rng(seed).uniform(0, 500, (k, 3))
    x[1] = x[0]
    return np.sqrt(((x[:, None] - x[None]) ** 2).sum(-1))


def test_kernels_unit_diagonal_and_psd():
    """Every shape: r(0) = 1 and a PSD matrix on random points in R^3 (min eigenvalue >= -1e-10)."""
    km = points3d(7, 200)
    for shape, kw in KERNELS:
        r = bc.kernel(km, shape, 150.0, **kw)
        assert np.allclose(np.diag(r), 1.0) and abs(r[0, 1] - 1) < 1e-12, shape
        assert np.linalg.eigvalsh(r).min() > -1e-10, shape
    ell = np.random.default_rng(8).lognormal(np.log(150.0), 0.8, len(km))
    r = bc.kernel(km, "ns_exp", ell)
    assert np.allclose(np.diag(r), 1.0) and np.linalg.eigvalsh(r).min() > -1e-10


def test_ns_exp_matches_paciorek_schervish():
    """Unequal ell: ns_exp against the direct formula |S_i|^(1/4) |S_j|^(1/4) |(S_i+S_j)/2|^(-1/2) exp(-sqrt(Q_ij)),
    S_i = ell_i^2 I_3, Q_ij = x^T ((S_i + S_j)/2)^-1 x."""
    rng = np.random.default_rng(3)
    x = rng.normal(scale=100.0, size=(6, 3))
    ell = rng.uniform(20.0, 400.0, 6)
    km = np.linalg.norm(x[:, None] - x[None], axis=2)
    C = np.empty((6, 6))
    for a in range(6):
        for b in range(6):
            Si, Sj = ell[a] ** 2 * np.eye(3), ell[b] ** 2 * np.eye(3)
            S = (Si + Sj) / 2
            d = x[a] - x[b]
            C[a, b] = (np.linalg.det(Si) * np.linalg.det(Sj)) ** 0.25 / np.sqrt(np.linalg.det(S)) * np.exp(
                -np.sqrt(d @ np.linalg.solve(S, d)))
    assert np.allclose(bc.ns_exp(km, ell), C, rtol=1e-12, atol=1e-15)


def test_ns_exp_reduces_to_exponential():
    """Equal zone length scales: IDW interpolation gives ell_i = ell exactly and the Paciorek-Schervish kernel equals
    exp(-d / ell) (prefactor 1, sqrt(2) d / sqrt(2 ell^2) = d / ell)."""
    km = points3d(9, 60)
    M = bc.idw_weights(np.random.default_rng(10).uniform(0, 300, (60, 5)))
    assert np.allclose(M.sum(1), 1.0)
    e = bc.bus_ell(M, np.full(5, 170.0))
    assert np.allclose(e, 170.0)
    assert np.allclose(bc.kernel(km, "ns_exp", e), np.exp(-km / 170.0), atol=1e-14)


def test_per_zone_kappa_zone_cov_matches_bus_sum():
    """Per-zone kappa: summing the bus covariance diag(sd) R diag(sd) over zones gives s_A s_B G_AB with
    G = W^T C W + diag(kappa_A L_A)."""
    km, load, zone = layout(2, 40, 4)
    kap = np.array([5.0, 50.0, 200.0, 20.0])
    m = bc.bus_model(km, load, zone, 4, ell=120.0, kappa=kap, shape="exp2", s0=0.05, ell2=500.0, p=0.4)
    S = m["sd"][:, None] * m["R"] * m["sd"][None]
    E = bc.zone_matrix(zone, np.ones_like(load), 4)
    assert np.allclose(E.T @ S @ E, 0.05**2 * m["G"])
    assert np.allclose(m["G"], bc.zone_cov(km, load, zone, 4, 120.0, kap, shape="exp2", ell2=500.0, p=0.4))


def test_fit_recovers_mixture_and_ns():
    """Noise-free recovery: exp2 (ell, ell2, p, kappa) from the grid starts; ns_exp per-zone ell with common kappa
    from a start at equal zone ell."""
    km, load, zone = layout(3, 150, 6)
    i, j = np.triu_indices(6, 1)
    pairs = np.stack([i, j], 1)
    se = np.full(len(i), 0.02)
    true = dict(ell=60.0, ell2=600.0, p=0.5, kappa=40.0)
    y = bc.zone_corr(bc.zone_cov(km, load, zone, 6, 60.0, 40.0, shape="exp2", ell2=600.0, p=0.5))[i, j]
    f = bc.fit_bus_corr(km, load, zone, 6, pairs, y, se, free=("ell", "ell2", "p", "kappa"), shape="exp2")
    assert f["chi2"] < 1e-8, f["named"]
    for n, v in true.items():
        assert abs(f["named"][n] / v - 1) < 1e-2, (n, f["named"][n])
    cen = np.array([np.mean(np.where(zone == z)[0]) for z in range(6)])  # zone centroid proxy by index distance
    M = bc.idw_weights(np.abs(np.arange(150)[:, None] - cen[None]) * 3.0)
    ellz = np.array([100.0, 150.0, 220.0, 300.0, 200.0, 120.0])
    y = bc.zone_corr(bc.zone_cov(km, load, zone, 6, bc.bus_ell(M, ellz), 40.0, shape="ns_exp"))[i, j]
    f = bc.fit_bus_corr(km, load, zone, 6, pairs, y, se, free=("ellz", "kappa"), shape="ns_exp", M=M,
                        x0=dict(ellz=np.full(6, 180.0), kappa=40.0))
    assert f["chi2"] < 1e-6 and np.allclose(f["named"]["ellz"], ellz, rtol=1e-2), f["named"]


def test_grouped_ns_exp_piecewise_constant():
    """Two zone groups with one-hot M: ell is piecewise constant per group, kappa per group; noise-free recovery."""
    km, load, zone = layout(3, 150, 6)
    i, j = np.triu_indices(6, 1)
    groups = np.array([0, 1, 1, 1, 1, 1])
    M = bc.zone_matrix(zone, np.ones(len(load)), 6)
    q, named = bc.unpack(np.log([90.0, 250.0, 10.0, 60.0]), ("ellz", "kappaz"), 6, groups=groups)
    assert np.allclose(bc.bus_ell(M, q["ell"]), np.where(zone == 0, 90.0, 250.0))
    assert np.allclose(q["kappa"], [10.0] + [60.0] * 5) and named["kappaz"].shape == (2,)
    y = bc.zone_corr(bc.zone_cov(km, load, zone, 6, bc.bus_ell(M, q["ell"]), q["kappa"], shape="ns_exp"))[i, j]
    f = bc.fit_bus_corr(km, load, zone, 6, np.stack([i, j], 1), y, np.full(len(i), 0.02), ("ellz", "kappaz"),
                        "ns_exp", x0=dict(ellz=np.full(2, 150.0), kappaz=np.full(2, 30.0)), M=M, groups=groups)
    assert f["chi2"] < 1e-8 and np.allclose(f["named"]["ellz"], [90.0, 250.0], rtol=1e-3), f["named"]


def test_unpack_pack_tie():
    """With tie, the tied zone gets the geometric mean of the others, and pack drops it again (round trip)."""
    theta = np.log([10.0, 40.0, 160.0, 5.0])  # ellz for zones 0, 2, 3 (zone 1 tied), then kappa
    q, named = bc.unpack(theta, ("ellz", "kappa"), 4, tie=1)
    assert np.allclose(named["ellz"], [10.0, 40.0, 40.0, 160.0]) and np.isclose(named["kappa"], 5.0)
    assert np.allclose(q["ell"], named["ellz"]) and np.allclose(bc.pack(named, ("ellz", "kappa"), tie=1), theta)


def test_vector_parameter_at_bound():
    """A group whose true kappa is 0 (below the 1e-3 MW lower bound) is fitted at the bound: flagged, no se, and
    left out of dof; the other group's kappa and the ell values are interior with finite se."""
    km, load, zone = layout(3, 150, 6)
    i, j = np.triu_indices(6, 1)
    groups = np.array([0, 1, 1, 1, 1, 1])
    M = bc.zone_matrix(zone, np.ones(len(load)), 6)
    kap = np.where(groups == 0, 0.0, 60.0)
    ell = np.where(zone == 0, 90.0, 250.0)
    y = bc.zone_corr(bc.zone_cov(km, load, zone, 6, ell, kap, shape="ns_exp"))[i, j]
    se = np.full(len(i), 0.02)
    f = bc.fit_bus_corr(km, load, zone, 6, np.stack([i, j], 1), y, se, ("ellz", "kappaz"), "ns_exp",
                        x0=dict(ellz=np.full(2, 150.0), kappaz=np.full(2, 30.0)), M=M, groups=groups)
    assert list(f["at_bound"]["kappaz"]) == [True, False] and not f["at_bound"]["ellz"].any()
    assert np.isnan(f["se"]["kappaz"][0]) and np.isfinite(f["se"]["kappaz"][1]) and np.isfinite(f["se"]["ellz"]).all()
    assert f["dof"] == len(y) - 3


def test_zone_share_zone_cov_matches_bus_sum_and_psd():
    """Zone shared fraction: bus C_ij = r_ij within a zone, sqrt(beta_A beta_B) r_ij across. The bus-level sum
    W^T C W + diag(kappa L) equals zone_cov (Q rescaled), R is PSD, and beta = 1 gives the exp_size model."""
    km, load, zone = layout(4, 60, 4)
    beta = np.array([0.0, 0.3, 0.8, 1.0])
    for shape in ("exponential", "matern52"):
        m = bc.bus_model(km, load, zone, 4, ell=150.0, kappa=40.0, shape=shape, s0=0.05, share=beta)
        r = bc.field_corr(km, 150.0, 0.0, shape)
        same = zone[:, None] == zone[None]
        C = np.where(same, r, np.sqrt(np.outer(beta[zone], beta[zone])) * r)
        W = bc.zone_matrix(zone, load, 4)
        assert np.allclose(m["G"], W.T @ C @ W + np.diag(40.0 * W.sum(0)))
        assert np.allclose(m["G"], bc.zone_cov(km, load, zone, 4, 150.0, 40.0, shape=shape, share=beta))
        assert np.linalg.eigvalsh(m["R"])[0] > 0 and np.linalg.eigvalsh(C)[0] > -1e-10
        assert np.allclose(bc.zone_corr(m["G"])[0, 1:], 0.0)  # beta_A = 0: zone A uncorrelated with the rest
    assert np.allclose(bc.zone_cov(km, load, zone, 4, 150.0, 40.0, share=np.ones(4)),
                       bc.zone_cov(km, load, zone, 4, 150.0, 40.0))


def test_zone_share_psd_random_points():
    """C = (s s^T) o r + D o r with D block-diagonal (1 - beta_z) 1 1^T: PSD on random 3-D points, any beta."""
    rng = np.random.default_rng(7)
    x = rng.normal(0, 200.0, (80, 3))
    km = np.sqrt(((x[:, None] - x[None]) ** 2).sum(-1))
    zone = rng.integers(0, 5, 80)
    for _ in range(5):
        F = bc.share_factor(rng.uniform(0, 1, 5), zone, 5)
        assert np.linalg.eigvalsh(F * bc.field_corr(km, 120.0, 0.0, "exponential"))[0] > -1e-10


def test_fit_recovers_zone_share():
    """Noise-free recovery of ell, kappa and per-zone beta (one zone at beta = 0 is flagged at its bound). beta is
    weakly determined for zones whose cross-zone r is small, hence atol 5e-3."""
    km, load, zone = layout(5, 200, 6)
    i, j = np.triu_indices(6, 1)
    beta = np.array([0.9, 0.5, 0.0, 0.7, 1.0, 0.6])
    y = bc.zone_corr(bc.zone_cov(km, load, zone, 6, 150.0, 30.0, share=beta))[i, j]
    f = bc.fit_bus_corr(km, load, zone, 6, np.stack([i, j], 1), y, np.full(len(i), 0.02), ("ell", "kappa", "sharez"),
                        x0=dict(ell=100.0, kappa=10.0, sharez=np.full(6, 0.7)))
    assert f["chi2"] < 1e-8 and np.isclose(f["named"]["ell"], 150.0, rtol=1e-3), f["named"]
    assert np.allclose(f["named"]["sharez"], beta, atol=5e-3) and f["at_bound"]["sharez"][2]


def test_kappa_beta_ridge_leaves_zone_corr_invariant():
    """Documents the confounding: with beta_A -> beta_A (1 + k2 L_A / Q_AA) / (1 + k1 L_A / Q_AA) the zone correlation
    is unchanged when kappa moves from k1 to k2 (it depends only on sqrt(beta_A) (1 + kappa L_A / Q_AA)^(-1/2))."""
    km, load, zone = layout(5, 200, 6)
    W = bc.zone_matrix(zone, load, 6)
    LA, Q = W.sum(0), bc.shape_sum(km, W, 150.0)
    k1, k2 = 30.0, 90.0
    b1 = np.array([0.3, 0.2, 0.25, 0.1, 0.3, 0.2])
    b2 = b1 * (1 + k2 * LA / np.diag(Q)) / (1 + k1 * LA / np.diag(Q))
    assert np.all(b2 <= 1) and not np.allclose(b1, b2)
    c1 = bc.zone_corr(bc.zone_cov_q(Q, LA, k1, share=b1))
    c2 = bc.zone_corr(bc.zone_cov_q(Q, LA, k2, share=b2))
    assert np.allclose(c1, c2, atol=1e-12)


def test_fit_recovers_zone_share_kappa_fixed():
    """With kappa fixed at its true value, ell and per-zone beta are recovered tightly; a beta = 1 zone is flagged at
    its bound with se nan, and kappa is not a fitted name."""
    km, load, zone = layout(5, 200, 6)
    i, j = np.triu_indices(6, 1)
    beta = np.array([0.9, 0.5, 0.2, 0.7, 1.0, 0.6])
    y = bc.zone_corr(bc.zone_cov(km, load, zone, 6, 150.0, 30.0, share=beta))[i, j]
    f = bc.fit_bus_corr(km, load, zone, 6, np.stack([i, j], 1), y, np.full(len(i), 0.02), ("ell", "sharez"),
                        x0=dict(ell=100.0, sharez=np.full(6, 0.7)), fixed={"kappa": 30.0})
    assert "kappa" not in f["named"] and f["params"]["kappa"] == 30.0
    assert f["chi2"] < 1e-8 and np.isclose(f["named"]["ell"], 150.0, rtol=1e-4)
    assert np.allclose(f["named"]["sharez"], beta, atol=1e-4)
    assert f["at_bound"]["sharez"][4] and np.isnan(f["se"]["sharez"][4])


def test_unpack_pack_tie_share_arithmetic():
    """A tied sharez entry is the arithmetic mean of the others (ellz: geometric); pack drops it (round trip)."""
    theta = np.array([0.2, 0.4, 0.9])  # zones 0, 2, 3; zone 1 tied
    q, named = bc.unpack(theta, ("sharez",), 4, tie=1)
    assert np.allclose(named["sharez"], [0.2, 0.5, 0.4, 0.9]) and np.allclose(q["share"], named["sharez"])
    assert np.allclose(bc.pack(named, ("sharez",), tie=1), theta)


def test_share_with_floor_raises():
    import pytest
    km, load, zone = layout(5, 50, 3)
    with pytest.raises(ValueError):
        bc.zone_cov(km, load, zone, 3, 150.0, 30.0, w=0.1, share=0.5)
    with pytest.raises(ValueError):
        bc.bus_model(km, load, zone, 3, 150.0, 30.0, w=0.1, share=0.5, s0=0.05)


def synthetic_params(seed):
    """Params frame as in results/<dataset>_params: 3 years, zones A, B, C (log_s) and pairs A|B, A|C (rho) in the
    4 seasons x 6 blocks plus block 'all' (value 99, must be excluded); year 2003 lacks one A|C cell."""
    import pandas as pd

    from experiments import buscorr as e
    rng = np.random.default_rng(seed)
    rows = [dict(grouping="season", period=s, year=yr, block=b, zone=z, parameter=par, value=rng.normal(),
                 se=0.1 + rng.uniform())
            for yr in (2001, 2002, 2003) for s in e.SEASONS for b in (*e.BLOCKS, "all")
            for z, par in (("A|B", "rho"), ("A|C", "rho"), ("A", "log_s"), ("B", "log_s"), ("C", "log_s"))]
    p = pd.DataFrame(rows)
    p.loc[p.block == "all", "value"] = 99.0
    return p[~((p.year == 2003) & (p.zone == "A|C") & (p.period == "winter") & (p.block == "0-3"))]


def test_pooled_targets_equal_weight_mean():
    from experiments import buscorr as e
    p = synthetic_params(5)
    pairs, frac, tx = e.build_targets(p, "pooled")
    assert tx["dropped"] == 1
    r = pairs.set_index("pair")
    q = p[(p.block != "all") & (p.parameter == "rho")]
    for z, years in (("A|B", (2001, 2002, 2003)), ("A|C", (2001, 2002))):
        m = np.array([q[(q.zone == z) & (q.year == yr)].value.mean() for yr in years])
        assert np.isclose(r.observed[z], m.mean()) and r.n_years[z] == len(years)
        assert np.isclose(r.se_year[z], m.std(ddof=1) / np.sqrt(len(years)))
        assert np.allclose(tx["Y"][z].dropna().to_numpy(), m)
    ls = p[(p.block != "all") & (p.zone == "B")].groupby("year").value.mean()
    assert np.isclose(frac["B"], np.exp(ls.mean()))
    c = tx["cells"]
    assert c.shape == (24, 3, 2) and np.isnan(c[:, 2, 1]).all() and not np.isnan(np.delete(c, 2, 1)).any()
    assert np.allclose(c.mean(0)[:, 0], tx["Y"]["A|B"].to_numpy())
    f = e.loco_folds(c)  # held-out cell 0 of pair A|C: year mean over the 2 complete years
    assert np.isclose(f["y_true"][0, 1], c[0, :2, 1].mean())
    assert np.isclose(f["y_fit"][0, 1], c[1:, :2, 1].mean())


def test_loyo_folds_and_exact_refit():
    from experiments import buscorr as e
    rng = np.random.default_rng(6)
    Y = rng.normal(size=(5, 3))
    Y[2, 1] = np.nan
    f = e.loyo_folds(Y)
    O = np.delete(Y, 0, 0)
    assert np.allclose(f["y_fit"][0], np.nanmean(O, 0)) and np.allclose(f["scale"][0], np.nanstd(O, 0, ddof=1))
    assert not f["test"][2, 1] and f["test"][0].all()
    # exact model, identical years: every refit (started away from the truth) predicts the held-out year exactly
    km, load, zone = layout(7, 60, 4)
    i, j = np.triu_indices(4, 1)
    pairs = np.stack([i, j], 1)
    y = bc.zone_corr(bc.zone_cov(km, load, zone, 4, 150.0, 20.0))[i, j]
    f = e.loyo_folds(np.tile(y, (4, 1)))
    f["se_fit"] = f["scale"] = np.full((4, len(y)), 0.01)  # identical years have sd 0
    loss, named = e.refit_folds(km, load, zone, 4, pairs, f, ("ell", "kappa"), "exponential",
                                dict(named=dict(ell=300.0, kappa=60.0)))
    assert loss.max() < 1e-6 and len(named) == 4
    assert np.allclose([nm["ell"] for nm in named], 150.0, rtol=1e-3)
    assert np.allclose([nm["kappa"] for nm in named], 20.0, rtol=1e-3)


def test_loyo_loss_true_mean_and_saturated():
    """Normal years, no year effect: LOYO loss of the true mean is (n-2)/(n-4); of the others' mean, times 1+1/(n-1)."""
    from experiments import buscorr as e
    n, P = 9, 40000
    Y = 0.3 + 0.1 * np.random.default_rng(11).normal(size=(n, P))
    f = e.loyo_folds(Y)
    lo, hi = e.loyo_expected(n)
    for pred, ref in ((0.3, lo), (f["y_fit"], hi)):
        l = (((pred - f["y_true"]) / f["scale"]) ** 2).mean(0)  # (P,) independent columns
        assert abs(l.mean() - ref) < 4 * l.std(ddof=1) / np.sqrt(P)
    assert np.isclose(lo, 7 / 5) and np.isclose(hi, 9 / 8 * 7 / 5)


def test_lopo_and_lozo_folds():
    from experiments import buscorr as e
    y, se = np.array([0.1, 0.2, 0.3]), np.array([1.0, 2.0, 3.0])
    f = e.lopo_folds(y, se)
    assert (f["test"] == np.eye(3, dtype=bool)).all() and (f["keep"] == ~np.eye(3, dtype=bool)).all()
    assert np.allclose(f["y_fit"], y) and np.allclose(f["y_true"], y) and np.allclose(f["scale"], se)
    pairs = np.array([[0, 1], [0, 2], [1, 2]])
    g = e.lozo_folds(y, se, pairs, 3)
    assert (g["test"] == np.array([[1, 1, 0], [1, 0, 1], [0, 1, 1]], bool)).all() and (g["keep"] == ~g["test"]).all()
    assert e.lozo_ties(("ell", "kappa"), None, 3) == [None] * 3
    assert e.lozo_ties(("ell", "sharez"), None, 3) == [0, 1, 2]
    assert e.lozo_ties(("ell", "sharez"), np.array([0, 1, 1]), 3) == [0, None, None]


def test_paired_se():
    from experiments import buscorr as e
    # hand case: d = c - r = [1, -1, 1, -1] has mean 0, sample variance 4/3, so se = sqrt(4/3)/2 = 1/sqrt(3)
    assert np.isclose(e.paired_se([2.0, 1.0, 3.0, 1.0], [1.0, 2.0, 2.0, 2.0]), 1 / np.sqrt(3))
    c = np.array([1.0, 2.0, 4.0, 3.0])
    assert e.paired_se(c, c) == 0.0 and e.paired_se(c + 1, c) == 0.0


def test_loyo_expected_small_n_nan():
    from experiments import buscorr as e
    lo, hi = e.loyo_expected([3, 4, 5])
    assert np.isnan(lo[:2]).all() and np.isnan(hi[:2]).all() and np.isclose(lo[2], 3.0)


def test_refit_folds_per_fold_fixed_kappa():
    from experiments import buscorr as e
    km, load, zone = layout(7, 60, 4)
    i, j = np.triu_indices(4, 1)
    pairs = np.stack([i, j], 1)
    y = bc.zone_corr(bc.zone_cov(km, load, zone, 4, 150.0, 20.0))[i, j]
    f = e.loyo_folds(np.tile(y, (4, 1)))
    f["se_fit"] = f["scale"] = np.full((4, len(y)), 0.01)
    kap = [20.0, 25.0, 30.0, 35.0]
    _, named = e.refit_folds(km, load, zone, 4, pairs, f, ("ell",), "exponential",
                             dict(named=dict(ell=300.0, kappa=20.0)), fixed=[dict(kappa=k) for k in kap])
    assert np.allclose([nm["kappa"] for nm in named], kap)


def test_choose_loyo_rule():
    from experiments import buscorr as e
    rng = np.random.default_rng(0)
    base = 1.0 + rng.normal(size=21) * 0.1
    cvx = {"small": (base + 0.5, 2), "big_a": (base, 12), "big_b": (base + 0.01 * rng.normal(size=21) + 0.001, 12),
           "mid": (base + 0.05 * (-1.0) ** np.arange(21), 3)}
    assert e.choose({k: v for k, v in cvx.items() if k != "mid"}) == "big_a"  # ties in n params: lower loss
    assert e.choose(cvx) == "mid"  # fewer parameters within one paired se of the best
    # paired, not unpaired, se: a constant offset 0.05 on folds with sd ~1 is far inside the unpaired se (~0.2) but
    # many paired se (tiny), so the cheaper variant is rejected
    wide = 1.0 + rng.normal(size=21)
    c2 = {"cheap": (wide + 0.05 + 0.001 * rng.normal(size=21), 2), "best": (wide, 12)}
    assert e.choose(c2) == "best"
    assert c2["cheap"][0].mean() - wide.mean() < c2["best"][0].std(ddof=1) / np.sqrt(21)


def test_fractional_nug_bus_corr_and_zone_cov_identity():
    """Fractional noise nug (scalar, per zone, with share): bus R equals the direct formula
    rho_ij = sqrt((1 - nug_A)(1 - nug_B)) r(d_ij / ell) (sqrt(beta_A beta_B) across zones); summing the bus
    covariance over zones gives exactly W^T Sigma W = diag(s) G diag(s) with G = zone_cov; R is PD with co-located
    buses."""
    km, load, zone = layout(4, 40, 4)
    km[0, 1] = km[1, 0] = 0.0
    frac = np.array([0.05, 0.03, 0.08, 0.04])
    E = bc.zone_matrix(zone, np.ones_like(load), 4)
    for nug, share in ((0.3, 1.0), (np.array([0.1, 0.5, 0.9, 0.01]), np.array([0.2, 0.9, 1.0, 0.6]))):
        m = bc.bus_model(km, load, zone, 4, ell=150.0, nug=nug, shape="matern52", sd_frac=frac, share=share)
        a = np.sqrt(1 - np.broadcast_to(nug, (4,)))[zone]
        b = np.sqrt(np.broadcast_to(share, (4,)))[zone]
        C = bc.kernel(km, "matern52", 150.0) * np.where(zone[:, None] == zone[None], 1.0, np.outer(b, b))
        R = np.outer(a, a) * C
        np.fill_diagonal(R, 1.0)
        assert np.allclose(m["R"], R)
        S = m["sd"][:, None] * m["R"] * m["sd"][None]
        G = bc.zone_cov(km, load, zone, 4, 150.0, 0.0, shape="matern52", share=share, nug=nug)
        assert np.allclose(E.T @ S @ E, np.outer(m["s_zone"], m["s_zone"]) * G)
        LA = np.bincount(zone, load)
        assert np.allclose(np.sqrt(np.diag(E.T @ S @ E)) / LA, frac)
        np.linalg.cholesky(m["R"])
    try:
        bc.bus_model(km, load, zone, 4, ell=150.0, kappa=10.0, nug=0.3, s0=0.05)
    except ValueError:
        pass
    else:
        raise AssertionError("kappa and nug together must raise")


def test_fit_recovers_nug():
    """Synthetic recovery of (ell, nug) from exact zone correlations (Herfindahl-weighted local term)."""
    km, load, zone = layout(5, 60, 6)
    true = dict(ell=120.0, nug=0.6)
    G = bc.zone_cov(km, load, zone, 6, true["ell"], 0.0, nug=true["nug"])
    i, j = np.triu_indices(6, 1)
    y = bc.zone_corr(G)[i, j]
    f = bc.fit_bus_corr(km, load, zone, 6, np.stack([i, j], 1), y, np.full(len(y), 0.02), free=("ell", "nug"))
    assert f["chi2"] < 1e-8
    for n, v in true.items():
        assert abs(f["params"][n] / v - 1) < 1e-2, (n, f["params"][n])


def test_local_kernel_sd_constant_and_zone_cov_identity():
    """Local + long-range kernel p e^(-d/ell_s) + (1 - p) r_long(d/ell) with nug and per-zone share: sd_i / L_i = s_z,
    W^T Sigma W = diag(s) zone_cov diag(s) exactly, the fit's smooth_q path equals zone_cov, p = 0 reduces to the plain
    long-range shape."""
    km, load, zone = layout(6, 40, 4)
    frac = np.array([0.05, 0.03, 0.08, 0.04])
    E = bc.zone_matrix(zone, np.ones_like(load), 4)
    W = bc.zone_matrix(zone, load, 4)
    share = np.array([0.2, 0.9, 1.0, 0.6])
    for shape, long in bc.LOCAL.items():
        kw = dict(ell2=10.0, p=0.4)
        m = bc.bus_model(km, load, zone, 4, ell=300.0, nug=0.2, shape=shape, sd_frac=frac, share=share, **kw)
        assert np.allclose(m["sd"] / load, m["s_zone"][zone])
        S = m["sd"][:, None] * m["R"] * m["sd"][None]
        G = bc.zone_cov(km, load, zone, 4, 300.0, 0.0, shape=shape, share=share, nug=0.2, **kw)
        assert np.allclose(E.T @ S @ E, np.outer(m["s_zone"], m["s_zone"]) * G)
        q = dict(ell=300.0, ell2=10.0, p=0.4, beta=1.0)
        Gq = bc.zone_cov_q(bc.smooth_q(km, W, q, shape), W.sum(0), 0.0, 0.0, share, 0.2, (W**2).sum(0))
        assert np.allclose(Gq, G)
        d = np.array([0.0, 5.0, 50.0])
        assert np.allclose(bc.kernel(d, shape, 300.0, 10.0, 0.4),
                           0.4 * np.exp(-d / 10.0) + 0.6 * bc.SHAPES[long](d / 300.0))
        assert np.allclose(bc.kernel(km, shape, 300.0, 10.0, 0.0), bc.kernel(km, long, 300.0))


def test_nug_exclusive_with_kappa_and_colocated_check():
    """zone_cov_q raises with kappa and nug both set; bus_model accepts co-located buses when their zone has nug > 0
    and raises when it is 0 (R would have two equal rows)."""
    km, load, zone = layout(4, 40, 4)
    W = bc.zone_matrix(zone, load, 4)
    Q = bc.smooth_q(km, W, dict(ell=150.0, beta=1.0), "exponential")
    try:
        bc.zone_cov_q(Q, W.sum(0), 10.0, 0.0, 1.0, 0.3, (W**2).sum(0))
    except ValueError:
        pass
    else:
        raise AssertionError("zone_cov_q with kappa and nug together must raise")
    i, j = np.flatnonzero(zone == zone[0])[:2]
    km[i, j] = km[j, i] = 0.0
    nug = np.zeros(4)
    nug[zone[0]] = 0.2
    nug[(zone[0] + 1) % 4] = 0.5  # nug > 0 elsewhere does not rescue the zone with the co-located pair
    np.linalg.cholesky(bc.bus_model(km, load, zone, 4, ell=150.0, nug=nug, s0=0.05)["R"])
    nug[zone[0]] = 0.0
    try:
        bc.bus_model(km, load, zone, 4, ell=150.0, nug=nug, s0=0.05)
    except ValueError:
        pass
    else:
        raise AssertionError("co-located buses in a zone with nug = 0 must raise")


def test_fit_recovers_per_zone_nug():
    """Synthetic recovery of (ell, nug_z) from exact zone correlations with a per-zone nugget share."""
    km, load, zone = layout(5, 60, 6)
    nug = np.array([0.2, 0.7, 0.5, 0.9, 0.35, 0.6])
    G = bc.zone_cov(km, load, zone, 6, 120.0, 0.0, nug=nug)
    i, j = np.triu_indices(6, 1)
    y = bc.zone_corr(G)[i, j]
    f = bc.fit_bus_corr(km, load, zone, 6, np.stack([i, j], 1), y, np.full(len(y), 0.02), free=("ell", "nugz"),
                        starts=[{"ell": 200.0, "nugz": np.full(6, 0.5)}])
    assert f["chi2"] < 1e-8
    assert abs(f["params"]["ell"] / 120.0 - 1) < 1e-2
    assert np.allclose(f["params"]["nug"], nug, atol=1e-2)


def test_flat_profile_rule():
    """flat_profile on synthetic chi2 profiles: a sharp quadratic minimum is identified, a plateau running to the lower
    bound is flat, a plateau two grid steps wide on both sides is flat; dchi2 is scaled by max(1, chi2/dof) and measured
    from min(free-fit chi2, grid min)."""
    from experiments import buscorr as e
    g = np.array(e.NUG_PROFILE)
    sharp = 100.0 + 400.0 * (g - 0.5) ** 2  # free min 100 at 0.5; 0.3 and 0.7 lie 16 above
    flat, d, lo, hi = e.flat_profile(g, sharp, 100.0, 50, 0.5, (0.0, 0.999))
    assert not flat and lo == hi == 0.5
    assert np.allclose(d, (sharp - 100.0) / 2.0)  # chi2/dof = 2
    plateau = np.where(g <= 0.7, 100.0 + 0.1 * g, 100.0 + 400.0 * (g - 0.7) ** 2 + 0.07)
    flat, d, lo, hi = e.flat_profile(g, plateau, 99.9, 200, 0.68, (0.0, 0.999))
    assert flat and (lo, hi) == (0.0, 0.7)  # left side open to the bound
    assert np.isclose(d.min(), (plateau.min() - 99.9))  # chi2/dof < 1: no scaling
    mid = 100.0 + np.where(np.abs(g - 0.5) <= 0.45, 0.0, 50.0)  # 0.1 to 0.9: two grid steps each side
    flat, _, lo, hi = e.flat_profile(g, mid, 100.0, 200, 0.5, (0.0, 0.999))
    assert flat and (lo, hi) == (0.1, 0.9)
    narrow = 100.0 + np.where(np.abs(g - 0.5) <= 0.3, 0.0, 50.0)  # 0.3 to 0.8: one step left, not open
    assert not e.flat_profile(g, narrow, 100.0, 200, 0.5, (0.0, 0.999))[0]
    # plateau whose grid min is slightly below the free fit: centre stays at nug_hat, not the plateau's first point
    flat, _, lo, hi = e.flat_profile(g, 100.0 + np.where(g <= 0.9, 0.0, 50.0), 100.01, 200, 0.87, (0.0, 0.999))
    assert flat and (lo, hi) == (0.0, 0.9)
    # a minimum near the upper edge with the last grid point close is not flat (one point, not two)
    edge = 100.0 + 400.0 * (g - 0.985) ** 2
    assert not e.flat_profile(g, edge, 100.0, 200, 0.985, (0.0, 0.999))[0]
