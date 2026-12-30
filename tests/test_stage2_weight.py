"""Two-stage mixture IS: stage 2 alone needs the stage 2 weight p / q(omega2), not the combined p / q(omega_bar)."""
import numpy as np

from lmpsens import inner_is as iis


def test_stage2_weight_unbiased_combined_biased():
    # p = N(0, 1); components q_0 = N(-2, 1), q_1 = N(2, 1); f = 1{x > 1}: P = 1 - Phi(1) = 0.158655
    from scipy import stats
    rng = np.random.default_rng(0)
    n1, n2, om1, om2, mu = 100_000, 400_000, np.array([.5, .5]), np.array([.1, .9]), np.array([-2., 2.])

    def draw(n, om):
        d = iis.DELTA_D  # q = delta p + (1 - delta) sum omega_j q_j
        c = rng.choice(3, n, p=np.r_[(1 - d) * om, d])
        return rng.normal(np.r_[mu, 0.0][c], 1.0)

    x = np.r_[draw(n1, om1), draw(n2, om2)]
    L = stats.norm.logpdf(x[:, None], mu) - stats.norm.logpdf(x[:, None])
    c = iis.combine_stages(L, n1, om1, om2)
    f = (x > 1)[n1:]
    exact = stats.norm.sf(1)
    z2 = np.exp(c["lw2"]) * f
    zb = np.exp(c["lw"][n1:]) * f
    assert abs(np.exp(iis.mix_log_w(L[n1:], om2)).dot(f) / n2 - z2.mean()) < 1e-12
    assert abs(z2.mean() - exact) < 4 * z2.std() / np.sqrt(n2)
    assert abs(np.exp(c["lw"]).dot(x > 1) / len(x) - exact) < 4e-3
    assert abs(zb.mean() - exact) > 10 * zb.std() / np.sqrt(n2)
