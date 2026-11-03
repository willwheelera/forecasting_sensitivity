import numpy as np
from scipy import stats
from scipy.spatial import ConvexHull

from lmpsens.dcopf import pjm5bus
from lmpsens.distributions import GaussianCopulaT, MvGaussian, StudentT, numerical_score
from lmpsens.regions import RegionMap, _polytope, explore, facet_fluxes, facet_mass, overlaps, region_mass

F = np.array([0.0, 360.0, 220.0, 220.0, 0.0])
SD = np.array([36.0, 22.0])


def test_region_from_basis_matches_solves():
    net = pjm5bus()
    reg = net.region(F)
    rng = np.random.default_rng(0)
    for _ in range(300):
        load = F.copy()
        load[1:4] += rng.normal(0, 30, 3)
        inside = (reg.G @ load <= reg.h + 1e-9).all()
        assert inside == np.allclose(net.solve(load).lmp, reg.lmp, atol=1e-6)


def test_regions_hold_their_lmps_where_loads_are_negative():
    """Far from the forecast, where bus loads change sign (shedding is bounded by max(load, 0)),
    every point inside a basis region still has the region's LMPs."""
    net = pjm5bus()
    rng = np.random.default_rng(1)
    checked = 0
    for _ in range(40):
        base = F.copy()
        base[1:4] += rng.normal(0, 1000, 3)
        try:
            reg = net.region(base)
        except RuntimeError:  # degenerate basis at this point
            continue
        pts = base + np.column_stack([np.zeros(100), rng.normal(0, 1000, (100, 3)), np.zeros(100)])
        for load in pts[(pts @ reg.G.T <= reg.h + 1e-9).all(1)]:
            assert np.allclose(net.solve(load).lmp, reg.lmp, atol=1e-6)
            checked += 1
    assert checked > 400  # the region logic before load-sign facets got 14 of these wrong


def test_overlaps_give_the_union_by_inclusion_exclusion():
    box = np.array([[-10.0, -10.0], [10.0, 10.0]])
    A = np.array([[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]])

    def square(x0, x1, y0, y1, lmp):
        return _polytope(A, np.array([x1, -x0, y1, -y0]), box, np.array([lmp]), [("t", i, "") for i in range(4)], 0)

    # three overlapping squares at one price (union [0, 3] x [0, 2]), one disjoint at the same price,
    # one at another price
    regs = [square(0, 2, 0, 2, 5.0), square(1, 3, 0, 2, 5.0), square(0.5, 2.5, 0.5, 1.5, 5.0),
            square(-3, -1, 0, 1, 5.0), square(4, 6, 0, 1, 7.0)]
    ov = overlaps(RegionMap(regs, box, 0))
    assert sorted(idx for _, idx, _ in ov) == [(0, 1), (0, 1, 2), (0, 2), (1, 2)]
    area = lambda r: ConvexHull(r.vertices).volume  # noqa: E731
    assert abs(sum(map(area, regs)) + sum(s * area(q) for s, _, q in ov) - 10.0) < 1e-9


def test_region_mass_gaussian_rectangle_and_triangle():
    cov = np.array([[4.0, 1.5], [1.5, 2.0]])
    d = MvGaussian(np.array([0.3, -0.2]), cov)
    rect = np.array([[-1.0, -2.0], [2.0, -2.0], [2.0, 1.0], [-1.0, 1.0]])
    mvn = stats.multivariate_normal(d.mu, cov)
    exact = mvn.cdf([2.0, 1.0]) - mvn.cdf([-1.0, 1.0]) - mvn.cdf([2.0, -2.0]) + mvn.cdf([-1.0, -2.0])
    assert abs(region_mass(d.logpdf, rect, d.mu, cov) - exact) < 1e-7
    # a half-plane far from the mean, clipped to a large box: P(x1 > 3)
    half = np.array([[3.0, -200.0], [200.0, -200.0], [200.0, 200.0], [3.0, 200.0]])
    assert abs(region_mass(d.logpdf, half, d.mu, cov) - stats.norm.sf(3.0, 0.3, 2.0)) < 1e-10


def test_region_moments_match_differences_of_region_masses():
    """int p [1, score] over a polygon = (mass, d mass / dtheta), copula t with bias, scale, rho, nu."""
    from lmpsens.regions import region_moments

    tri = np.array([[-1.0, -0.5], [2.5, -1.0], [0.5, 2.0]])
    cov0 = np.diag([1.5, 0.8])

    def build(th):  # theta = (bias_1, log s, rho, nu)
        c = np.exp(2 * th[1]) * np.sqrt(np.outer(np.diag(cov0), np.diag(cov0))) * np.array([[1, th[2]], [th[2], 1]])
        return GaussianCopulaT(np.array([th[0], 0.0]), np.where(np.eye(2) > 0, np.exp(2 * th[1]) * cov0, c), th[3])

    th0 = np.array([0.0, 0.0, 0.3, 4.0])
    d0 = build(th0)
    sd = np.sqrt(np.diag(cov0))
    tangents = [(np.array([1.0, 0.0]), np.zeros((2, 2)), 0.0), (np.zeros(2), 2 * d0.cov, 0.0),
                (np.zeros(2), np.outer(sd, sd) * (1 - np.eye(2)), 0.0), (np.zeros(2), np.zeros((2, 2)), 1.0)]
    mom = region_moments(d0, tangents, tri, np.zeros(2), d0.cov)
    mass = lambda th: region_mass(build(th).logpdf, tri, np.zeros(2), d0.cov)  # noqa: E731
    assert abs(mom[0] - mass(th0)) < 1e-10
    for j, h in enumerate([1e-4, 1e-4, 1e-4, 1e-3]):
        e = np.eye(4)[j] * h
        assert abs(mom[1 + j] - (mass(th0 + e) - mass(th0 - e)) / (2 * h)) < 1e-7, j


def test_facet_mass_is_projected_density_for_a_full_line():
    """Integrated over a whole hyperplane n.x = c, the density gives the density of n.x at c."""
    cov = np.array([[4.0, 1.5], [1.5, 2.0]])
    d = MvGaussian(np.zeros(2), cov)
    n = np.array([0.6, 0.8])
    c = 2.5
    t = np.array([-n[1], n[0]])
    seg = np.array([n * c - 300 * t, n * c + 300 * t])
    assert abs(facet_mass(d.logpdf, seg, n, c, d.mu, cov) - stats.norm.pdf(c, 0, np.sqrt(n @ cov @ n))) < 1e-10


def test_numerical_score_matches_closed_forms():
    rng = np.random.default_rng(1)
    cov = np.array([[4.0, 1.5], [1.5, 2.0]])
    mu = np.array([0.3, -0.2])
    build = lambda th: MvGaussian(th[:2], np.exp(2 * th[2]) * cov)  # noqa: E731
    x = MvGaussian(mu, cov).sample(50, rng)
    s = numerical_score(build, np.r_[mu, 0.0], x, [1e-4, 1e-4, 1e-5])
    z = np.linalg.solve(cov, (x - mu).T).T
    assert np.allclose(s[:, :2], z, atol=1e-6)
    assert np.allclose(s[:, 2], ((x - mu) * z).sum(1) - 2, atol=1e-5)
    # 1-D copula t is the location-scale t: score in (mu, nu at fixed scale)
    nu, scale = 5.0, 2.0
    build_t = lambda th: GaussianCopulaT(np.array([th[0]]), np.array([[scale**2 * th[1] / (th[1] - 2)]]), th[1])  # noqa: E731
    xt = rng.standard_t(nu, (50, 1)) * scale
    st = numerical_score(build_t, np.array([0.0, nu]), xt, [1e-4, 1e-4])
    ref = StudentT(0.0, scale, nu).score(xt[:, 0])
    assert np.allclose(st[:, 0], ref[:, 0], atol=1e-6)
    assert np.allclose(st[:, 1], ref[:, 2], atol=1e-6)


def test_flux_gradient_matches_exact_in_2d():
    """Mean-shift and scale gradients of E[LMP_B] from facet fluxes equal central differences
    of the exact region integrals (2-D Gaussian, loads B and D)."""
    net = pjm5bus()
    P = np.zeros((5, 2))
    P[1, 0] = P[3, 1] = 1.0
    box = np.array([-30 * SD, 30 * SD])
    rm = explore(net, F, P, box, lambda n, off: abs(off) / np.sqrt((n * SD) ** 2 @ np.ones(2)) < 12)
    lam = np.array([r.lmp[1] for r in rm.regions])
    cov = np.diag(SD**2)

    def E(mu, s):
        d = MvGaussian(mu, s**2 * cov)
        return sum(l_ * region_mass(d.logpdf, r.vertices, np.zeros(2), cov) for l_, r in zip(lam, rm.regions))

    assert abs(E(np.zeros(2), 1.0) - 22.6237) < 1e-3  # QMC in results/pjm5_models: 22.623 +- 0.001
    h = 1e-3
    exact = [(E(np.array([h, 0]), 1) - E(np.array([-h, 0]), 1)) / (2 * h),
             (E(np.array([0, h]), 1) - E(np.array([0, -h]), 1)) / (2 * h),
             (E(np.zeros(2), 1 + h) - E(np.zeros(2), 1 - h)) / (2 * h)]
    fl = facet_fluxes(rm, MvGaussian(np.zeros(2), cov).logpdf, np.zeros(2), cov)
    flux = np.r_[-sum(lam[t["region"]] * t["mu"] for t in fl), -sum(lam[t["region"]] * t["log_scale"] for t in fl)]
    assert np.allclose(flux, exact, atol=1e-6)


def test_ray_integrals_match_exact_region_integrals_in_2d():
    """Spherical-radial E[LMP_B] and its gradient agree with the exact polygon integrals."""
    from scipy.stats import qmc

    from lmpsens.regions import ray_integrals, ray_stop

    net = pjm5bus()
    P = np.zeros((5, 2))
    P[1, 0] = P[3, 1] = 1.0
    rm = explore(net, F, P, np.array([-30 * SD, 30 * SD]),
                 lambda n, off: abs(off) / np.sqrt((n * SD) ** 2 @ np.ones(2)) < 12)
    lam = np.array([r.lmp[1] for r in rm.regions])
    build = lambda th: MvGaussian(th[:2], np.exp(2 * th[2]) * np.diag(SD**2))  # noqa: E731
    th0 = np.zeros(3)
    # an equispaced circle of directions is exact up to quadrature for this smooth angular integrand
    a = (np.arange(4096) + 0.5) * 2 * np.pi / 4096
    cov = np.diag(SD**2)
    tangents = [(np.eye(2)[0], np.zeros((2, 2)), 0.0), (np.eye(2)[1], np.zeros((2, 2)), 0.0), (np.zeros(2), 2 * cov, 0.0)]
    u = np.column_stack([np.cos(a), np.sin(a)])
    # as in experiments/pjm5_flux: rays truncated where at most 1e-9 is left out, 16 nodes per stretch
    r_stop = ray_stop(build(th0), tangents, u, 1e-9, np.abs(lam).max(), np.r_[SD, 1.0])
    out = ray_integrals(rm, lam, build(th0), tangents, u, n_rad=16, r_stop=r_stop).mean(0)
    E = lambda th: sum(l_ * region_mass(build(th).logpdf, r.vertices, np.zeros(2), cov)  # noqa: E731
                       for l_, r in zip(lam, rm.regions))
    assert abs(out[0] - E(th0)) < 1e-6
    h = 1e-4
    assert abs(out[3] - (E(np.array([0, 0, h])) - E(np.array([0, 0, -h]))) / (2 * h)) < 1e-4


def _families(k):
    """{name: (build, theta0, steps)}, theta = (mu (k,), log s, rho[, nu]) with sds 36, 22, 22 MW."""
    from lmpsens.distributions import MvStudentT

    std = np.array([36.0, 22.0, 22.0])[:k]

    def cov(th):
        return np.exp(2 * th[k]) * np.outer(std, std) * ((1 - th[k + 1]) * np.eye(k) + th[k + 1])

    st = np.r_[1e-3 * std, 1e-4, 1e-4, 1e-3]
    return {"gauss": (lambda th: MvGaussian(th[:k], cov(th)), np.r_[np.zeros(k), 0.0, 0.5], st[:-1]),
            "copula": (lambda th: GaussianCopulaT(th[:k], cov(th), th[k + 2]), np.r_[np.zeros(k), 0.0, 0.5, 4.0], st),
            "elliptical": (lambda th: MvStudentT(th[:k], cov(th), th[k + 2]), np.r_[np.zeros(k), 0.0, 0.0, 4.0], st)}


def test_latent_maps_invert_and_velocities_satisfy_continuity():
    """from_latent o to_latent = id; closed-form scores and velocities equal their finite-difference
    versions; and d_theta p + div(p v) = 0 for every parameter."""
    from experiments.pjm5_flux import tangents
    from lmpsens.distributions import numerical_velocity

    rng = np.random.default_rng(2)
    for k in (2, 3):
        for name, (build, th, steps) in _families(k).items():
            d, tan = build(th), tangents(k, np.array([36.0, 22.0, 22.0])[:k], th)
            x = np.r_[rng.normal(0, 50, (6, k)), rng.standard_t(2, (3, k)) * 500]
            assert np.allclose(d.from_latent(d.to_latent(x)), x, atol=1e-8), name
            logp, sc = d.scores(x, tan)
            sn = numerical_score(build, th, x, steps)
            assert np.allclose(logp, d.logpdf(x)) and (np.abs(sc - sn).max(0) < 1e-6 * np.abs(sn).max(0)).all(), name
            vn = numerical_velocity(build, th, x, steps)
            assert (np.abs(d.velocities(x, tan) - vn).max((0, 2)) < 1e-6 * np.abs(vn).max((0, 2))).all(), name
            x = x[:6]
            dp = np.stack([(np.exp(build(th + e).logpdf(x)) - np.exp(build(th - e).logpdf(x))) / (2 * h)
                           for e, h in zip(np.diag(steps), steps)], 1)
            div = np.zeros_like(dp)
            for i, e in enumerate(1e-3 * np.eye(k)):
                div += (np.exp(d.logpdf(x + e))[:, None] * d.velocities(x + e, tan)[:, :, i]
                        - np.exp(d.logpdf(x - e))[:, None] * d.velocities(x - e, tan)[:, :, i]) / 2e-3
            assert (np.abs(dp + div).max(0) < 1e-4 * np.abs(dp).max(0)).all(), (k, name)
    # mean shift and common scale give the closed-form velocities e_j and x - mu
    build, th, steps = _families(2)["copula"]
    v = build(th).velocities(x[:, :2], tangents(2, np.array([36.0, 22.0]), th))
    assert np.allclose(v[:, 0], [1, 0], atol=1e-8) and np.allclose(v[:, 2], x[:, :2], atol=1e-6)


def test_ray_walk_volume_and_flux_match_exact_in_2d():
    """Both ray forms of E[LMP_B] and its gradient, on a map built by walking the rays, equal the
    exact region integrals (2-D Gaussian, loads B and D)."""
    from lmpsens.regions import RayMap, ray_stop, ray_terms

    net = pjm5bus()
    P = np.zeros((5, 2))
    P[1, 0] = P[3, 1] = 1.0
    cov = np.diag(SD**2)
    build = lambda th: MvGaussian(th[:2], np.exp(2 * th[2]) * cov)  # noqa: E731
    th0, steps = np.zeros(3), np.array([1e-2, 1e-2, 1e-4])
    tan = [(np.array([1.0, 0.0]), np.zeros((2, 2)), 0.0), (np.array([0.0, 1.0]), np.zeros((2, 2)), 0.0),
           (np.zeros(2), 2 * cov, 0.0)]  # bias at B, bias at D, log s
    a = (np.arange(4096) + 0.5) * 2 * np.pi / 4096
    u = np.column_stack([np.cos(a), np.sin(a)])
    rmap = RayMap(net, F, P)
    rs = ray_stop(build(th0), tan, u, 1e-7, 1000.0, np.r_[SD, 1.0])
    vol, flux, _ = ray_terms(rmap, 1, build(th0), tan, u, rs)
    assert rmap.solves < 20
    # exact: region integrals over the explored map
    rm = explore(net, F, P, np.array([-30 * SD, 30 * SD]),
                 lambda n, off: abs(off) / np.sqrt((n * SD) ** 2 @ np.ones(2)) < 12)
    lam = np.array([r.lmp[1] for r in rm.regions])
    E = lambda th: sum(l_ * region_mass(build(th).logpdf, r.vertices, np.zeros(2), cov)  # noqa: E731
                       for l_, r in zip(lam, rm.regions))
    exact = np.array([(E(th0 + e) - E(th0 - e)) / (2 * h) for e, h in zip(np.diag(steps), steps)])
    assert abs(vol[:, 0].mean() - E(th0)) < 2e-5
    assert np.allclose(vol[:, 1:].mean(0), exact, rtol=1e-4)
    # the bias flux weights each crossing by 1 / (n . L u), large for rays nearly tangent to a facet,
    # so over directions it converges more slowly than the volume form (3e-5 off at 4096 directions)
    assert np.allclose(flux.mean(0), exact, rtol=5e-4)
    assert abs(flux[:, 2].mean() - exact[2]) < 1e-4 * abs(exact[2])


def test_direction_grids_integrate_low_degrees_exactly():
    """Rotated octahedron / icosahedron / dodecahedron and offset equispaced circles average
    low-degree polynomials exactly; sphere averages: <x^2> = 1/3, <x^4> = 1/5, <x^2 y^2> = 1/15,
    <x^6> = 1/7."""
    from lmpsens.regions import direction_grids

    rng = np.random.default_rng(3)
    ico = direction_grids(3, 12, 50, rng)
    octa = direction_grids(3, 6, 50, rng)
    dod = direction_grids(3, 20, 50, rng)
    assert len(np.unique(dod[0].round(9), axis=0)) == 20
    for g in (ico, octa, dod):
        assert np.allclose(np.linalg.norm(g, axis=-1), 1)
    for g, deg in ((octa, 3), (ico, 5), (dod, 5)):
        x, y, z = g[..., 0], g[..., 1], g[..., 2]
        assert np.allclose((x**2).mean(1), 1 / 3) and np.allclose((x * y * z).mean(1), 0)
        assert np.allclose((x**3 * y**2).mean(1), 0)  # odd: cancelled by the antipodal pairs
        if deg >= 5:
            assert np.allclose((x**4).mean(1), 1 / 5) and np.allclose((x**2 * y**2).mean(1), 1 / 15)
    assert not np.allclose((octa[..., 0] ** 4).mean(1), 1 / 5)  # degree 4 is beyond the octahedron
    assert not np.allclose((dod[..., 0] ** 6).mean(1), 1 / 7)  # degree 6 is beyond the dodecahedron
    # 32 points, weighted: exact to degree 9 (sphere moments (a-1)!! (b-1)!! (c-1)!! / (a+b+c+1)!!)
    from lmpsens.regions import direction_weights

    g, w = direction_grids(3, 32, 50, rng), direction_weights(3, 32)
    x, y, z = g[..., 0], g[..., 1], g[..., 2]
    assert np.isclose(w.sum(), 1)
    for f, exact in ((x**6, 1 / 7), (x**8, 1 / 9), (x**4 * y**4, 9 / 945), (x**2 * y**2 * z**4, 3 / 945),
                     (x**4 * y**2, 3 / 105), (x**5 * y**3, 0.0)):
        assert np.allclose(f @ w, exact)
    assert not np.allclose(x**10 @ w, 1 / 11)  # degree 10 is beyond it
    c = direction_grids(2, 8, 20, rng)
    assert np.allclose((c[..., 0] ** 6).mean(1), 5 / 16)  # <cos^6> on the circle


def test_burr_and_chi_radius_laws():
    """Burr XII: ppf inverts cdf and logpdf is the derivative of cdf; the chi_k table matches scipy."""
    from lmpsens.regions import _chi_logpdf, _chi_ppf, burr_radius

    U = np.random.default_rng(3).uniform(size=2000)
    for k in (2, 3, 10):
        cdf, ppf, logpdf = burr_radius(k, 1.7, 2.5)
        r = ppf(U)
        assert np.allclose(cdf(r), U, atol=1e-12)
        assert np.allclose((cdf(r * (1 + 1e-6)) - cdf(r * (1 - 1e-6))) / (2e-6 * r), np.exp(logpdf(r)), rtol=1e-6)
        assert np.abs(_chi_ppf(k, U) - stats.chi.ppf(U, k)).max() < 1e-5
        assert np.allclose(_chi_logpdf(k, r), stats.chi.logpdf(r, k))


def test_sampled_radii_match_exact_in_2d():
    """Sampled radii along rotated grids ('latent' and 'rays', Burr and chi_k radii) give E[LMP_B]
    and its gradient within 4 standard errors of the exact region integrals (2-D Gaussian)."""
    from lmpsens.regions import RayMap, direction_grids, ray_samples

    net = pjm5bus()
    P = np.zeros((5, 2))
    P[1, 0] = P[3, 1] = 1.0
    cov = np.diag(SD**2)
    build = lambda th: MvGaussian(th[:2], np.exp(2 * th[2]) * cov)  # noqa: E731
    th0, steps = np.zeros(3), np.array([1e-2, 1e-2, 1e-4])
    tan = [(np.array([1.0, 0.0]), np.zeros((2, 2)), 0.0), (np.array([0.0, 1.0]), np.zeros((2, 2)), 0.0),
           (np.zeros(2), 2 * cov, 0.0)]  # bias at B, bias at D, log s
    rm = explore(net, F, P, np.array([-30 * SD, 30 * SD]),
                 lambda n, off: abs(off) / np.sqrt((n * SD) ** 2 @ np.ones(2)) < 12)
    lam = np.array([r.lmp[1] for r in rm.regions])
    E = lambda th: sum(l_ * region_mass(build(th).logpdf, r.vertices, np.zeros(2), cov)  # noqa: E731
                       for l_, r in zip(lam, rm.regions))
    exact = np.r_[E(th0), [(E(th0 + e) - E(th0 - e)) / (2 * h) for e, h in zip(np.diag(steps), steps)]]
    rmap, rng = RayMap(net, F, P), np.random.default_rng(4)
    for space, tail in (("latent", 3.0), ("latent", None), ("rays", 1.5)):
        u = direction_grids(2, 8, 4096, rng)
        g = ray_samples(rmap, 1, build(th0), tan, u.reshape(-1, 2), 4, rng, space, tail).reshape(4096, 8, -1).mean(1)
        se = g.std(0, ddof=1) / np.sqrt(len(g))
        assert (np.abs(g.mean(0) - exact) < 4 * se).all(), (space, tail, (g.mean(0) - exact) / se)


def test_stratified_directions_are_uniform_with_one_point_per_stratum():
    from lmpsens.regions import stratified_directions

    rng = np.random.default_rng(4)
    for k, n in ((2, 8), (3, 12), (3, 20), (3, 32)):
        u = stratified_directions(k, n, 20000, rng)
        assert np.allclose(np.linalg.norm(u, axis=-1), 1)
        x = u[..., 0].ravel()
        m2, m4 = (1 / 2, 3 / 8) if k == 2 else (1 / 3, 1 / 5)
        se = lambda f: f.reshape(20000, n).mean(1).std() / np.sqrt(20000)  # noqa: E731
        assert abs((x**2).mean() - m2) < 4 * se(x**2) and abs((x**4).mean() - m4) < 4 * se(x**4)
        if k == 3:  # point j lies in band j // n_a of z
            n_z = {12: 3, 20: 4, 32: 4}[n]
            band = np.floor((u[..., 2] + 1) / 2 * n_z)
            assert (band == np.arange(n) // (n // n_z)).all()


def test_level_split_matches_exact_in_1d():
    """ray_samples(by_level=True) gives P(LMP_B = v) and its gradient for every level v within 4
    standard errors of the exact interval integrals (1-D Gaussian and t4, error at bus B), and its
    level-weighted sum is the by_level=False result on the same draws."""
    from lmpsens.exact1d import find_breakpoints
    from lmpsens.regions import RayMap, direction_grids, interval_integral, ray_samples

    net, sd = pjm5bus(), SD[0]
    P = np.zeros((5, 1))
    P[1, 0] = 1.0
    pc = find_breakpoints(lambda x: net.solve(F + P[:, 0] * x).lmp[1], -200 * sd, 200 * sd, n_grid=4000)
    edges = np.r_[-200.0, pc.breakpoints / sd, 200.0]
    cov, one, zero = np.eye(1) * sd**2, np.ones(1), np.zeros((1, 1))
    for d, tan in ((MvGaussian(np.zeros(1), cov), [(one, zero, 0.0), (0 * one, 2 * cov, 0.0)]),
                   (GaussianCopulaT(np.zeros(1), cov, 4.0), [(one, zero, 0.0), (0 * one, 2 * cov, 0.0), (0 * one, zero, 1.0)])):
        def f(w):
            logp, sc = d.scores(sd * w[:, None], tan)
            return np.exp(logp)[:, None] * np.column_stack([np.ones(len(w)), sc]) * sd
        exact = np.array([interval_integral(f, lo, hi, n=128) for lo, hi in zip(edges[:-1], edges[1:])])
        u = direction_grids(1, 2, 4096, np.random.default_rng(1)).reshape(-1, 1)
        rmap = RayMap(net, F, P)
        lv, out = ray_samples(rmap, 1, d, tan, u, 64, np.random.default_rng(2), by_level=True)
        plain = ray_samples(rmap, 1, d, tan, u, 64, np.random.default_rng(2))
        assert np.allclose(np.einsum("v,nvq->nq", lv, out), plain, atol=1e-9)
        rep = out.reshape(4096, 2, len(lv), -1).mean(1)
        m, se = rep.mean(0), rep.std(0, ddof=1) / np.sqrt(len(rep))
        for j, v in enumerate(lv):
            e = exact[np.isclose(pc.levels.ravel(), v, atol=1e-6)].sum(0)
            assert (np.abs(m[j] - e) <= 4 * se[j] + 1e-12).all(), (v, (m[j] - e) / se[j])
