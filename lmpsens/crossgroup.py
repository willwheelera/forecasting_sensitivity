"""Delta-method variance when the per-zone parameter groups (bias, log s, 1/nu, g) have correlated errors.

Parameter vector theta = (group 1 zones, group 2 zones, ...), K groups with Z zones each. Within a group the change
covariance is Sigma_k (Z, Z). Across groups only the same zone is correlated: Cov(a_z, b_z') = R_ab sd_a,z sd_b,z
delta_zz', R the (K, K) correlation matrix of the groups (R = I: independent groups, block diagonal Sigma)."""
import numpy as np


def sd_scaled_corr(sigmas, R):
    """Full covariance (K Z, K Z) = D (R kron I_Z) D with D = diag(sd of every parameter), D from the diagonals of
    the within-group covariances `sigmas` (list of K arrays (Z, Z)) and the same-zone group correlation R (K, K).
    Off-diagonal blocks R_ab diag(sd_a sd_b); diagonal blocks are the sigmas themselves (R_kk is ignored)."""
    K, Z = len(sigmas), len(sigmas[0])
    sd = np.sqrt(np.stack([np.diag(s) for s in sigmas]))  # (K, Z)
    full = np.kron(R, np.eye(Z)) * np.outer(sd.ravel(), sd.ravel())
    for k, s in enumerate(sigmas):
        full[k * Z:(k + 1) * Z, k * Z:(k + 1) * Z] = s
    return full


def quad(grad, Sigma):
    """g^T Sigma g per column of grad (P, Q) -> (Q,), Sigma (P, P)."""
    return np.einsum("pq,pq->q", grad, Sigma @ grad)


def debiased(grad, Sigma, V):
    """g^T Sigma g - tr(Sigma V_q) per statistic: grad (P, Q), V (Q, P, P) the covariance of the gradient estimate
    (E[g_hat^T Sigma g_hat] = g^T Sigma g + tr(Sigma V))."""
    return quad(grad, Sigma) - np.einsum("pr,qrp->q", Sigma, V)


def pair_terms(grad, sigmas, R):
    """Cross term 2 R_ab sum_z sd_a,z sd_b,z g_a,z g_b,z of every group pair a < b: (K, K, Q), only a < b filled."""
    K, Z = len(sigmas), len(sigmas[0])
    sd = np.sqrt(np.stack([np.diag(s) for s in sigmas]))  # (K, Z)
    gz = grad.reshape(K, Z, -1) * sd[:, :, None]  # (K, Z, Q) scaled by sd
    out = np.zeros((K, K, grad.shape[1]))
    for a in range(K):
        for b in range(a + 1, K):
            out[a, b] = 2 * R[a, b] * (gz[a] * gz[b]).sum(0)
    return out


def corr_matrix(pairs, K):
    """(K, K) symmetric correlation matrix with unit diagonal from {(a, b): r}."""
    R = np.eye(K)
    for (a, b), r in pairs.items():
        R[a, b] = R[b, a] = r
    return R


def is_psd(M, tol=1e-10):
    return bool(np.linalg.eigvalsh(M).min() >= -tol)


def corr_b2(grad, sigmas, R, V=None):
    """Correlated linear variance B^2 = g^T D (R kron I_Z) D g per column of grad (P, Q) -> (Q,); minus tr(Sigma V_q) if V
    (Q, P, P) is given. R = I gives the independent sum_k g_k^T Sigma_k g_k."""
    S = sd_scaled_corr(sigmas, R)
    return quad(grad, S) if V is None else debiased(grad, S, V)
