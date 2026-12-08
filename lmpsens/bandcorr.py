"""Cross-group term of the delta-method band when two parameter groups (bias b, log-spread s) have correlated errors.

B^2 = g^T Sigma g with Sigma = [[Sbb, Sbs], [Sbs^T, Sss]] splits as g_b^T Sbb g_b + g_s^T Sss g_s + T, with
T = 2 g_b^T Sbs g_s. Only the cross term T is here; the within-group parts are the usual noise-corrected
delta-method bands of each group on its own."""
import numpy as np
import scipy.linalg


def cross_covariance(C, E, delta_b, delta_s, r):
    """Sbs (k, k) = Cov(delta_b, delta_logs) = r delta_b delta_s C^{1/2} E^{1/2} (symmetric square roots).
    C, E (k, k) are the correlation matrices of the bias and spread errors (Sbb = delta_b^2 C, Sss = delta_s^2 E)."""
    return r * delta_b * delta_s * scipy.linalg.sqrtm(C).real @ scipy.linalg.sqrtm(E).real


def joint_covariance(C, E, delta_b, delta_s, r):
    """Sigma (2k, 2k) over (b, log s); positive definite for |r| < 1 since the Schur complement is (1 - r^2) delta_s^2 E."""
    S = cross_covariance(C, E, delta_b, delta_s, r)
    return np.block([[delta_b**2 * C, S], [S.T, delta_s**2 * E]])


def cross_term_exact(g_b, g_s, M):
    """T = 2 g_b^T M g_s for g_b, g_s (P, Q) and M (P, P): returns (Q,)."""
    return 2 * np.einsum("pq,pr,rq->q", g_b, M, g_s)


def cross_terms(score_b, score_s, n, fc, Ms, batch=4000, return_infl=False):
    """Noise-corrected T = 2 g_b^T M g_s from n samples, for each cross covariance M (P, P) in Ms (one pass over the
    scores). score_x(lo, hi) -> (hi - lo, P) scores; fc (n, Q) centred statistics (times n / (n - 1)).
    g_hat = mean_n S_n fc_n, and E[g_b^T M g_s_hat] = g_b^T M g_s + tr(M V_sb), V_sb = Cov(g_s_hat, g_b_hat) (P, P), with
    tr(M V_sb) = (mean_n w_n fc_nq^2 - g_b^T M g_s) / n, w_n = S_b,n^T M S_s,n.
    se(T)^2 = var_n(infl) / n + 4 [tr(M V_ss M^T V_bb) + tr(M V_sb M V_sb)], infl_n = 2 fc_n [S_b,n . M g_s +
    S_s,n . M^T g_b]; the second part is the O(1/n^2) noise-squared term (Gaussian g_hat; V_bb = Cov(g_b_hat), V_ss likewise),
    as `band_cov` adds 2 tr((MV)^2). Returns a list of dicts, one per M: T, T_naive, noise, se_T (Q,), g_b, g_s (P, Q),
    second (Q,) the O(1/n^2) variance of T, and infl (n, Q) when return_infl."""
    Q = fc.shape[1]
    sb = ss = 0.0
    W = [np.zeros(Q) for _ in Ms]
    Ubb = Uss = Usb = None
    for lo in range(0, n, batch):
        hi = min(lo + batch, n)
        Sb, Ss, f_ = score_b(lo, hi), score_s(lo, hi), fc[lo:hi]
        sb, ss = sb + Sb.T @ f_, ss + Ss.T @ f_
        for w, M in zip(W, Ms):
            w += (((Sb @ M) * Ss).sum(1)) @ f_**2
        u = [np.stack([(A * f_[:, q:q + 1] ** 2).T @ B for q in range(Q)]) for A, B in ((Sb, Sb), (Ss, Ss), (Ss, Sb))]
        Ubb, Uss, Usb = u if Ubb is None else (Ubb + u[0], Uss + u[1], Usb + u[2])
    gb, gs = sb / n, ss / n
    Vbb, Vss, Vsb = [(U / n - np.einsum("pq,rq->qpr", a, b)) / n
                     for U, a, b in ((Ubb, gb, gb), (Uss, gs, gs), (Usb, gs, gb))]
    outs = []
    for w, M in zip(W, Ms):
        naive = cross_term_exact(gb, gs, M) / 2
        noise = (w / n - naive) / n
        Mgs, Mtgb = M @ gs, M.T @ gb
        sec = 4 * (np.einsum("qik,ij,qjl,kl->q", Vbb, M, Vss, M, optimize=True) + np.einsum("ij,qjk,kl,qli->q", M, Vsb, M, Vsb, optimize=True))
        infl = np.empty((n, Q))
        for lo in range(0, n, batch):
            hi = min(lo + batch, n)
            infl[lo:hi] = 2 * fc[lo:hi] * (score_b(lo, hi) @ Mgs + score_s(lo, hi) @ Mtgb)
        out = dict(T=2 * (naive - noise), T_naive=2 * naive, noise=2 * noise, g_b=gb, g_s=gs, second=sec,
                   se_T=np.sqrt(infl.var(0, ddof=1) / n + np.maximum(sec, 0.0)))
        if return_infl:
            out["infl"] = infl
        outs.append(out)
    return outs


def cross_term(score_b, score_s, n, fc, M, batch=4000, return_infl=False):
    """`cross_terms` for a single M (P, P): returns its dict."""
    return cross_terms(score_b, score_s, n, fc, [M], batch, return_infl)[0]
