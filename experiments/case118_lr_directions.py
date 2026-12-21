"""Additive (one-direction-at-a-time) parameter interval by likelihood-ratio reweighting, 118-bus Gaussian model.

Reweighting one base sample to a full joint theta draw fails (case118_lr_reweight: ESS 8-35 of 10000) because log E[w^2]
adds over ~5000 independent parameter directions. Along one eigen-direction of the parameter-error covariance the weights
are fine. With independent (diagonalised) directions z_k ~ N(0, 1), theta = theta0 + sum_k z_k sqrt(lam_k) v_k,
Var f = sum_k V_k + interactions (Sobol / ANOVA), V_k = Var_{z_k} f(theta0 + z_k sqrt(lam_k) v_k), so the additive interval is
sqrt(sum_k V_k). It keeps curvature along each direction and drops interactions; linear response keeps neither.

Model, error model, Delta values and seeds as case118_lr_reweight / case118_nested: Gaussian errors at theta0, bias
Cov = Delta_b^2 C, log s Cov = Delta_s^2 ((1 - r) I + r 11^T), Fisher z_ij Cov = D ((1 - c) I + c 11^T) D,
D = diag(Delta_z a_i a_j), rho = tanh(z); Delta, r, c from cn.grid_reference_changes() (values in summary.md).
Statistics: E[lambda_49] ($/MWh) and P(lambda_49 > 35).

1. Base sample N errors at theta0 (seed 20272000), prices by the region walk (OPF solves counted).
2. Per group, eigen-directions of the parameter covariance. Bias and spread: all 99 directions. Correlation: top-K by
   noise-corrected linear contribution c_k = g_k^2 lam_k - se_k^2 until they cover 99% of the group's linear B^2; the rest
   enters linearly (sum of the remaining c_k).
3. Along direction k, f at the 5 probabilists' Gauss-Hermite nodes by self-normalised reweighting of the base sample;
   V_k = F^T A F, A = diag(p) - p p^T on the differences F_j - F_0 (same samples).
4. MC-noise bias of V_k: tr(A Cov(F)), Cov from the delta-method influence of the self-normalised means (`node_variance`);
   subtracted. se of the summed interval by bootstrap over the N samples (seeded; the correction is recomputed in each replicate).
5. The common spread mode (weights heavy, log E[w^2] ~ 1.2 z^2) is evaluated by direct sampling instead: fresh N samples at
   each node (seeds 20273000 + i). Same for the bias direction with the largest linear contribution, as a check on reweighting.
6. Linear interval from the same base sample (case118_nested.group_band, noise corrected) and nested sigma_I / delta B references.

Run:  uv run python experiments/case118_lr_directions.py [--n 10000] [--boot 100] [--out results/case118_lr_directions]
"""
import argparse
import pathlib
import time

import numpy as np
import pandas as pd
import scipy.linalg

from experiments import case118_nested as cn
from experiments.case118_lr_reweight import logpdf_rows
from lmpsens import estimators as lest

ROOT = cn.ROOT
X_SEED = 20272000  # base sample (the s = 1.0 proposal of case118_lr_reweight)
DIRECT_SEED = 20273000  # + node index: common spread mode
BIAS_SEED = 20274000  # + node index: top bias direction
BOOT_SEED = 20275000
THRESH = 35.0  # $/MWh
COVER = 0.99
QS = ("E[lambda_49] ($/MWh)", "P(lambda_49 > 35)")
NODES, WTS = np.polynomial.hermite_e.hermegauss(5)  # probabilists' Gauss-Hermite, ascending; centre node index 2
P5 = WTS / WTS.sum()
A5 = np.diag(P5) - np.outer(P5, P5)  # V = F^T A F
CEN = 2
REF = dict(
    src_nested=("results/case118_nested/allbus_gauss_B1000/compare.parquet (variant 'all', sigI; also quoted in "
                "results/case118_lr_reweight/summary.md)"),
    src_delta="results/case118_nested/allbus_gauss_B1000/delta.parquet (group 'all', B)",
    nested=(0.691446, 0.015816, 0.027158, 0.000837), delta=(0.679987, 0.002599, 0.024796, 0.000434),
)


# ---- reusable pieces -----------------------------------------------------------------------------------------------

def node_variance(W, f, counts=None):
    """Noise-corrected variance along directions from node weights.
    W (d, 5, N) non-negative weights (unnormalised) of N samples at the 5 Gauss-Hermite nodes of each of d directions,
    node CEN is the base; f (N,) statistic; counts (N,) optional integer multiplicities (bootstrap), equivalent to
    repeating sample i counts_i times. With per-copy weights wn_ji = w_ji / sum_i c_i w_ji:
    F = sum_i c_i wn_i f_i, Fd = F - F_CEN, V = Fd^T A Fd, noise bias tr(A Cov(Fd)), Cov = sum_i c_i infl_i infl_i^T with
    infl_ji = wn_ji (f_i - F_j) - wn_CEN,i (f_i - F_CEN). Returns V_raw (d,), bias (d,), Fd (d, 5), ess (d, 5)."""
    c = np.ones(W.shape[-1]) if counts is None else counts
    wn = W / (W * c).sum(-1, keepdims=True)
    F = (wn * c) @ f
    infl = wn * (f - F[..., None])
    infl = infl - infl[:, CEN:CEN + 1]
    cov = (infl * c) @ infl.transpose(0, 2, 1)
    Fd = F - F[:, CEN:CEN + 1]
    return np.einsum("dj,jl,dl->d", Fd, A5, Fd), np.einsum("jl,djl->d", A5, cov), Fd, 1 / ((wn**2) @ c)


def node_means(fs, counts=None):
    """Mean (5, Q) and variance of the mean (5, Q) at each node from per-sample values fs (5, Q, n); counts (5, n) optional
    multiplicities (bootstrap, each node resampled independently)."""
    c = np.ones(fs.shape[-1]) if counts is None else counts[:, None, :]
    n = c.sum(-1)
    F = (c * fs).sum(-1) / n
    return F, (c * (fs - F[..., None]) ** 2).sum(-1) / (n - 1) / n


def direct_variance(F, se2):
    """(V_raw, bias) from node means F (5,) of independent samples with variances se2 (5,): V = F^T A F, bias sum A_jj se2_j."""
    return F @ A5 @ F, np.diag(A5) @ se2


def eig_group(M):
    """Eigenvalues (P,) descending and eigenvectors (P, P) of covariance M (P, P)."""
    lam, V = np.linalg.eigh(M)
    o = np.argsort(lam)[::-1]
    return lam[o], V[:, o]


def linear_directions(Sfun, n, fc, V, lam, batch=2000):
    """Linear response along eigen-directions. Sfun(lo, hi) -> (hi - lo, P) scores in the parameter units of V.
    u_nk = sqrt(lam_k) (S_n . v_k) fc_n; g_k = mean u, se_k^2 = var(u)/n, c_k = g_k^2 - se_k^2 (noise corrected
    contribution to B^2; sum_k c_k = g^T M g - tr(M Var g)). fc (n, Q). Returns g, se2, c, each (P, Q)."""
    sf = s2f2 = 0.0
    for lo in range(0, n, batch):
        hi = min(lo + batch, n)
        U = Sfun(lo, hi) @ (V * np.sqrt(np.maximum(lam, 0.0)))
        sf = sf + U.T @ fc[lo:hi]
        s2f2 = s2f2 + (U**2).T @ fc[lo:hi] ** 2
    g = sf / n
    se2 = np.maximum(s2f2 / n - g**2, 0.0) / n
    return g, se2, g**2 - se2


# ---- parameter directions -> (mean, Cholesky factor) ------------------------------------------------------------------

class Groups:
    """Maps a step in one group's parameter (bias b in sd units, log s, Fisher z of rho_ij i<j) to the error law N(mu, L L^T)."""

    def __init__(self, m):
        self.sd, self.R0 = m["sd"], m["R"]
        self.k = len(self.sd)
        self.iu = np.triu_indices(self.k, 1)
        self.z0 = np.arctanh(self.R0[self.iu])
        self.L0 = np.linalg.cholesky(np.outer(self.sd, self.sd) * self.R0)

    def law(self, group, delta):
        """(mu (k,), L (k, k) or None if the correlation matrix is not positive definite) for parameter step delta (P,)."""
        if group == "bias":
            return delta * self.sd, self.L0
        if group == "spread":
            ss = np.exp(delta) * self.sd
            return np.zeros(self.k), np.linalg.cholesky(np.outer(ss, ss) * self.R0)
        R = np.eye(self.k)
        R[self.iu] = np.tanh(self.z0 + delta)
        R = R + R.T - np.eye(self.k)
        try:
            return np.zeros(self.k), np.linalg.cholesky(np.outer(self.sd, self.sd) * R)
        except np.linalg.LinAlgError:
            return np.zeros(self.k), None

    def logw(self, x, group, delta, lq):
        """(n,) log p_theta(x) - log p_theta0(x) (lq = log p_theta0(x)); NaN rows if not positive definite."""
        mu, L = self.law(group, delta)
        if L is None:
            return np.full(len(x), np.nan)
        return logpdf_rows(x, mu, L) - lq

    def sample(self, group, delta, rng, n):
        """(n, k) errors from the law at step delta."""
        mu, L = self.law(group, delta)
        return mu + rng.standard_normal((n, self.k)) @ L.T


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=10_000)
    ap.add_argument("--boot", type=int, default=100)
    ap.add_argument("--out", default=str(ROOT / "results" / "case118_lr_directions"))
    args = ap.parse_args()
    n = args.n
    OUT = ROOT / args.out if not args.out.startswith("/") else pathlib.Path(args.out)
    OUT.mkdir(parents=True, exist_ok=True)
    T0 = time.perf_counter()

    inp = cn.nyiso_inputs()
    m = cn.base_model(inp)
    rc = cn.grid_reference_changes()
    sd, R0, a = m["sd"], m["R"], m["a"]
    k = len(sd)
    C0 = np.outer(sd, sd) * R0
    Sinv = np.linalg.inv(C0)
    dvecs = cn.delta_vectors(m, rc)
    G = Groups(m)
    case, table, bidx, loaded = cn.setup()
    solves = {}

    def prices(x, tag):
        cache = cn.make_cache(table, "walk")
        _, lmp = cn.lookup(cache, table, x, bidx, 0)
        solves[tag] = len(cache.t_solve)
        lam = lmp[:, 0]
        return np.stack([lam, (lam > THRESH).astype(float)])  # (2, n)

    # ---- 1. base sample
    x = np.random.default_rng(X_SEED).standard_normal((n, k)) @ G.L0.T
    f = prices(x, "base")
    fc = ((f - f.mean(1, keepdims=True)) * n / (n - 1)).T  # (n, 2)
    lq = logpdf_rows(x, np.zeros(k), G.L0)
    print(f"base: {solves['base']} solves, mean E {f[0].mean():.3f}, P {f[1].mean():.4f}", flush=True)

    # ---- 2. directions and linear response
    iu = G.iu
    jac = 1 - R0[iu] ** 2
    r_s, c_z = rc["r"]["spread"], rc["r"]["rho"]
    dz = rc["delta"]["rho"] * a[iu[0]] * a[iu[1]]
    M = dict(bias=rc["delta"]["bias"] ** 2 * R0,
             spread=rc["delta"]["spread"] ** 2 * ((1 - r_s) * np.eye(k) + r_s),
             rho=np.outer(dz, dz) * ((1 - c_z) * np.eye(len(dz)) + c_z))
    Sfun = dict(bias=lambda lo, hi: lest.scores("bias", x[lo:hi], 0.0, sd, Sinv),
                spread=lambda lo, hi: lest.scores("spread", x[lo:hi], 0.0, sd, Sinv),
                rho=lambda lo, hi: lest.scores("rho", x[lo:hi], 0.0, sd, Sinv) * jac)
    eig, lin = {}, {}
    for g in ("bias", "spread", "rho"):
        t0 = time.perf_counter()
        eig[g] = eig_group(M[g])
        lin[g] = linear_directions(Sfun[g], n, fc, eig[g][1], eig[g][0])
        print(f"{g}: P = {len(eig[g][0])}, linear sum c_k {lin[g][2].sum(0)}, {time.perf_counter() - t0:.0f} s", flush=True)
    # reference linear band from the same sample
    ref_lin = {g: cn.group_band(g, x, n, fc, m, rc, Sinv, dvecs) for g in ("bias", "spread", "rho")}
    for g in ref_lin:
        print(f"  check {g}: B^2 group_band {ref_lin[g]['B2']} vs sum c_k {lin[g][2].sum(0)}", flush=True)

    # ---- direction sets
    sets = {}  # group -> indices of directions evaluated by reweighting/direct
    sets["bias"] = np.arange(k)
    sets["spread"] = np.arange(k)
    c_rho = lin["rho"][2]  # (P, 2)
    K = {}
    for qi in range(2):
        order = np.argsort(c_rho[:, qi])[::-1]
        cum = np.cumsum(c_rho[order, qi]) / c_rho[:, qi].sum()
        K[qi] = int(np.searchsorted(cum, COVER) + 1)
    Kuse = max(K.values())
    # rank by the sum over both statistics of normalised c_k so one direction set serves both
    score_rho = (c_rho / c_rho.sum(0)).sum(1)
    sets["rho"] = np.sort(np.argsort(score_rho)[::-1][:Kuse])
    print(f"rho: K = {K[0]} (E), {K[1]} (P), using {Kuse}", flush=True)

    # ---- 3. reweighting along directions
    common = int(np.argmax(eig["spread"][0]))  # common spread mode (eigenvalue Delta_s^2 (1 - r + k r))
    rows, Wl, lab = [], [], []
    ess_log = []
    nan_dirs = []
    t0 = time.perf_counter()
    for g in ("bias", "spread", "rho"):
        lam, V = eig[g]
        for kk in sets[g]:
            v = V[:, kk]
            if g == "spread" and kk == common and v.sum() < 0:
                v = -v
            lw = np.stack([G.logw(x, g, z * np.sqrt(lam[kk]) * v, lq) for z in NODES])  # (5, n)
            if np.isnan(lw).any():
                nan_dirs.append((g, kk))
                lw = np.nan_to_num(lw, nan=-np.inf)
            w = np.exp(lw - lw.max(1, keepdims=True))
            w[CEN] = 1.0
            Wl.append(w.astype(np.float32))
            lab.append((g, int(kk)))
    W = np.stack(Wl)  # (D, 5, n)
    print(f"weights: {len(lab)} directions, {time.perf_counter() - t0:.0f} s", flush=True)
    labs = pd.DataFrame(lab, columns=["group", "k"])
    labs["lam"] = [eig[g][0][kk] for g, kk in lab]
    labs["is_common"] = [(g == "spread" and kk == common) for g, kk in lab]

    def all_variances(counts=None, chunk=40):
        """V_raw, bias, Fd, ess per direction and statistic: arrays (D, 2), (D, 2), (D, 5, 2), (D, 5)."""
        Vr, bi, Fd, ess = [], [], [], []
        for lo in range(0, len(W), chunk):
            Wc = W[lo:lo + chunk].astype(np.float64)
            out = [node_variance(Wc, f[q], counts) for q in range(2)]
            Vr.append(np.stack([o[0] for o in out], -1))
            bi.append(np.stack([o[1] for o in out], -1))
            Fd.append(np.stack([o[2] for o in out], -1))
            ess.append(out[0][3])
        return np.concatenate(Vr), np.concatenate(bi), np.concatenate(Fd), np.concatenate(ess)

    Vr, bi, Fd, ess = all_variances()
    labs["ess_min"] = ess.min(1)
    labs["ess_argmin_node"] = ess.argmin(1)

    # ---- 5. direct sampling: common spread mode and top bias direction
    lam_s, Vs = eig["spread"]
    vs = Vs[:, common] * np.sign(Vs[:, common].sum())
    kb = int(np.argmax((lin["bias"][2] / lin["bias"][2].sum(0)).sum(1)))
    lam_b, Vb = eig["bias"]
    direct, fdirect = {}, {}
    for tag, g, v, lam_k, seed in (("spread_common", "spread", vs, lam_s[common], DIRECT_SEED),
                                   ("bias_top", "bias", Vb[:, kb], lam_b[kb], BIAS_SEED)):
        fs_all = []
        for i, z in enumerate(NODES):
            xs = G.sample(g, z * np.sqrt(lam_k) * v, np.random.default_rng(seed + i), n)
            fs_all.append(prices(xs, f"{tag}_{i}"))
        fdirect[tag] = np.stack(fs_all)  # (5, 2, n) per-sample prices, kept for the bootstrap and saved
        direct[tag] = node_means(fdirect[tag])  # (5, 2) means, variances of the means
        print(f"direct {tag}: {sum(solves[f'{tag}_{i}'] for i in range(5))} solves", flush=True)
    # reweighted node estimates and se for the comparison table (raw f, not differences)
    cmp_rows = []
    for tag, g, kk in (("spread_common", "spread", common), ("bias_top", "bias", kb)):
        d = lab.index((g, kk))
        wn = W[d].astype(np.float64)
        wn = wn / wn.sum(1, keepdims=True)
        for q in range(2):
            Fq = wn @ f[q]
            se = np.sqrt((wn**2 * (f[q] - Fq[:, None]) ** 2).sum(1))
            for i, z in enumerate(NODES):
                cmp_rows.append(dict(check=tag, q=QS[q], node=i, z=z, F_reweight=Fq[i], se_reweight=se[i],
                                     F_direct=direct[tag][0][i, q], se_direct=np.sqrt(direct[tag][1][i, q]),
                                     ess=1 / (wn[i] ** 2).sum()))
    CMP = pd.DataFrame(cmp_rows)

    # ---- 4. combine: V_corr per direction; common mode replaced by direct
    def combine(Vr_, bi_, dirF, dirS2, rest_c):
        """Group sums (3 groups, 2 stats) of corrected V, with common mode direct. Vr_, bi_ (D, 2); dirF, dirS2 (5, 2)."""
        Vc = Vr_ - bi_
        out = np.zeros((3, 2))
        for gi, g in enumerate(("bias", "spread", "rho")):
            msk = (labs.group == g).to_numpy() & ~labs.is_common.to_numpy()
            out[gi] = Vc[msk].sum(0)
        for q in range(2):
            v_, b_ = direct_variance(dirF[:, q], dirS2[:, q])
            out[1, q] += v_ - b_
        out[2] += rest_c
        return out

    rest = np.zeros(2)
    chosen = np.zeros(len(eig["rho"][0]), bool)
    chosen[sets["rho"]] = True
    rest = lin["rho"][2][~chosen].sum(0)
    comb = combine(Vr, bi, *direct["spread_common"], rest)
    lin2 = np.array([[ref_lin[g]["B2"][q] for q in range(2)] for g in ("bias", "spread", "rho")])
    lin_se2 = np.array([[ref_lin[g]["se_B2"][q] for q in range(2)] for g in ("bias", "spread", "rho")])

    # ---- bootstrap: the N base samples and each of the 5 direct sets are resampled independently (multinomial counts)
    brng = np.random.default_rng(BOOT_SEED)
    nb = args.boot
    boot = np.zeros((nb, 3, 2))
    t0 = time.perf_counter()
    for b in range(nb):
        counts = brng.multinomial(n, np.full(n, 1 / n)).astype(np.float64)
        Vr_b, bi_b, _, _ = all_variances(counts)
        cd = np.stack([brng.multinomial(n, np.full(n, 1 / n)) for _ in range(5)]).astype(np.float64)
        boot[b] = combine(Vr_b, bi_b, *node_means(fdirect["spread_common"], cd), rest)
        if (b + 1) % 10 == 0:
            print(f"boot {b + 1}/{nb} {time.perf_counter() - t0:.0f} s", flush=True)
    t_boot = time.perf_counter() - t0
    wall = time.perf_counter() - T0
    total_solves = sum(solves.values())

    # tidy outputs
    drows = []
    for d, (g, kk) in enumerate(lab):
        for q in range(2):
            drows.append(dict(group=g, k=kk, q=QS[q], lam=labs.lam[d], is_common=bool(labs.is_common[d]),
                              lin_g=lin[g][0][kk, q], lin_c=lin[g][2][kk, q], V_raw=Vr[d, q], V_noise=bi[d, q],
                              V_corr=Vr[d, q] - bi[d, q], ess_min=labs.ess_min[d], **{f"Fd_{j}": Fd[d, j, q] for j in range(5)}))
    DR = pd.DataFrame(drows)
    DR.to_parquet(OUT / "directions.parquet", index=False)
    CMP.to_parquet(OUT / "direct_check.parquet", index=False)
    fr = [pd.DataFrame(dict(set="base", node=CEN, i=np.arange(n), E=f[0], P=f[1]))]
    for tag, fa in fdirect.items():
        fr += [pd.DataFrame(dict(set=tag, node=j, i=np.arange(n), E=fa[j, 0], P=fa[j, 1])) for j in range(5)]
    pd.concat(fr).to_parquet(OUT / "samples_f.parquet", index=False)
    brows = [dict(boot=b, group=g, q=QS[q], V=boot[b, gi, q]) for b in range(nb) for gi, g in enumerate(("bias", "spread", "rho"))
             for q in range(2)]
    pd.DataFrame(brows).to_parquet(OUT / "bootstrap.parquet", index=False)

    # ---- summary
    gnames = ("bias", "spread", "rho")
    L = ["# Additive parameter interval by one-direction likelihood-ratio reweighting, 118-bus Gaussian model\n",
         f"N = {n} load-error samples at theta0 (seed {X_SEED}); errors in MW, prices $/MWh. Quantities: E[lambda_49] ($/MWh), "
         f"P(lambda_49 > 35). Parameter covariances: bias Delta_b^2 C (Delta_b {rc['delta']['bias']:.4f}); log s Delta_s^2 ((1 - r) I + r 11^T) "
         f"({rc['delta']['spread']:.4f}, r {rc['r']['spread']:.4f}); Fisher z_ij D ((1 - c) I + c 11^T) D, D = diag(Delta_z a_i a_j) "
         f"({rc['delta']['rho']:.4f}, c {rc['r']['rho']:.4f}, rho = tanh z; cn.grid_reference_changes()). "
         "Groups independent. Eigen-directions of each covariance (the 98 non-common spread directions are degenerate, so "
         "their basis is arbitrary; the additive interval depends on it through the interactions it leaves out).\n",
         f"Seeds: base sample {X_SEED}; common spread mode direct sets {DIRECT_SEED} + node index (0..4); top bias direction "
         f"direct sets {BIAS_SEED} + node index; bootstrap {BOOT_SEED} ({nb} replicates over the base samples). "
         f"Nodes z = {', '.join(f'{z:.4f}' for z in NODES)} (probabilists' Gauss-Hermite, weights "
         f"{', '.join(f'{p:.4f}' for p in P5)}).\n",
         "Additive interval = sqrt(sum_k V_k corrected), V_k = Var over z_k of f along direction k, minus tr(A Cov) of the node "
         "estimates (delta-method influence of the self-normalised means). Groups added in variance. The common spread mode "
         "uses the direct values; correlation directions beyond the top K enter linearly (sum of noise-corrected linear "
         f"contributions of the rest; E: {rest[0]:.3g}, P: {rest[1]:.3g}). Correlation K (99% of linear B^2): "
         f"{K[0]} for E, {K[1]} for P; {Kuse} directions used for both. Interaction terms are not in the additive interval. "
         "se of the additive interval: bootstrap over the base samples with the correction recomputed in each replicate "
         "(each direct set resampled independently; the linear remainder held fixed).\n"]
    tot = boot.sum(1)
    for qi, qn in enumerate(QS):
        L += [f"## {qn}\n", "| group | additive interval | se | linear interval (B) | additive^2 - linear^2 | min ESS (direction, node z) |",
              "|---|---|---|---|---|---|"]
        for gi, g in enumerate(gnames):
            sub = labs[(labs.group == g) & ~labs.is_common]
            j = sub.ess_min.idxmin()
            v = comb[gi, qi]
            bs = np.sqrt(np.maximum(boot[:, gi, qi], 0))
            L.append(f"| {g} | {np.sqrt(max(v, 0)):.4g} | {bs.std(ddof=1):.2g} | {np.sqrt(max(lin2[gi, qi], 0)):.4g} "
                     f"| {v - lin2[gi, qi]:+.3g} | {labs.ess_min[j]:.0f} ({labs.group[j]} {labs.k[j]}, z {NODES[labs.ess_argmin_node[j]]:.2f}) |")
        bt = np.sqrt(np.maximum(tot[:, qi], 0))
        nes, dl = REF["nested"], REF["delta"]
        ioff = 0 if qi == 0 else 2
        L.append(f"| **total** | {np.sqrt(comb[:, qi].sum()):.4g} | {bt.std(ddof=1):.2g} | {np.sqrt(lin2[:, qi].sum()):.4g} | "
                 f"{comb[:, qi].sum() - lin2[:, qi].sum():+.3g} | |")
        L.append(f"| nested sigma_I | {nes[ioff]:.4g} | {nes[ioff + 1]:.2g} | | | |")
        L.append(f"| delta B (case118_nested) | {dl[ioff]:.4g} | {dl[ioff + 1]:.2g} | | | |")
        L.append("")
    L += ["The spread gap between the additive and linear intervals is within noise: the linear slope along the common spread mode "
          "is estimated with large relative se (about 0.047 +- 0.037 for E on the reference run), so additive^2 - linear^2 "
          "is not evidence of curvature.\n"]
    L += [f"Nested sigma_I: {REF['src_nested']}. Delta B: {REF['src_delta']}. The linear interval column here is recomputed on this run's "
          "base sample (`case118_nested.group_band`, noise corrected; total = sqrt of the sum of group B^2).\n",
          "Raw (uncorrected) additive interval, E / P: "
          f"{np.sqrt(max((Vr[~labs.is_common.to_numpy()]).sum(0)[0], 0)):.4g} / {np.sqrt(max((Vr[~labs.is_common.to_numpy()]).sum(0)[1], 0)):.4g} "
          "(reweighted directions only, no direct mode, no remainder); subtracted noise "
          f"{bi[~labs.is_common.to_numpy()].sum(0)[0]:.3g} / {bi[~labs.is_common.to_numpy()].sum(0)[1]:.3g} (variance units).\n",
          "## Direct sampling against reweighting\n",
          "F = mean of f at node z (raw, not differences). se_rw: delta-method se of the self-normalised mean; se_dir: sample se "
          f"of N = {n} fresh samples. Bias direction k = {kb}; common spread mode lam = {lam_s[common]:.4g}.\n",
          "| check | q | z | F reweight | se_rw | F direct | se_dir | ESS |", "|---|---|---|---|---|---|---|---|"]
    for r in CMP.itertuples():
        L.append(f"| {r.check} | {r.q} | {r.z:+.3f} | {r.F_reweight:.5g} | {r.se_reweight:.2g} | {r.F_direct:.5g} | {r.se_direct:.2g} | {r.ess:.0f} |")
    pr = DR[DR.q == QS[0]].drop_duplicates(["group", "k"])
    L += ["", "## ESS by group (min over the 5 nodes of each direction)\n", "| group | directions | min | median | direction at min |", "|---|---|---|---|---|"]
    for g in gnames:
        sub = labs[labs.group == g]
        j = sub.ess_min.idxmin()
        L.append(f"| {g} | {len(sub)} | {sub.ess_min.min():.0f} | {sub.ess_min.median():.0f} | {labs.k[j]} (lam {labs.lam[j]:.3g}) |")
    L += ["", f"Directions whose correlation matrix at a node was not positive definite: {len(nan_dirs)}.\n",
          "## Run\n",
          f"OPF solves: base {solves['base']}; direct sets {sum(v for kk_, v in solves.items() if kk_ != 'base')} "
          f"(spread common {sum(solves[f'spread_common_{i}'] for i in range(5))}, bias top {sum(solves[f'bias_top_{i}'] for i in range(5))}); "
          f"total {total_solves}. The reweighting and bootstrap need no further solves. Wall time {wall:.0f} s "
          f"(bootstrap {t_boot:.0f} s). The linear algebra (eigh, matrix products) ran multi-threaded.\n",
          "Files: directions.parquet (per direction and statistic: lam, linear g and c, V_raw, V_noise, V_corr, ESS, node differences), "
          "direct_check.parquet, bootstrap.parquet, samples_f.parquet (per-sample prices of the base and direct sets)."]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
