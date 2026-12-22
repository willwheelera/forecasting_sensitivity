"""Nested Monte Carlo statistics: per-draw statistic matrices, tail means, stratified moments and nested variance."""
from lmpsens.dcopf import capped_lmp
import numpy as np
import pandas as pd
from lmpsens import opfpool as opool


def nested_variance(Qbar, s2, R):
    """sigma_I^2 = Var_b(Qbar_b) - mean_b(s2_b) / R from Qbar, s2 (B, Q); se from the per-draw terms
    psi_b = (Qbar_b - mean)^2 B / (B - 1) - s2_b / R (sd / sqrt(B)). Returns sigma_I^2, se, sigma_I, se(sigma_I)."""
    Bn = len(Qbar)
    psi = (Qbar - Qbar.mean(0)) ** 2 * Bn / (Bn - 1) - s2 / R
    v, se = psi.mean(0), psi.std(0, ddof=1) / np.sqrt(Bn)
    sig = np.sqrt(np.maximum(v, 0.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        se_sig = np.where(sig > 0, se / (2 * sig), np.nan)
    return v, se, sig, se_sig


def nested_cv(Qbar, s2, R, t, Vt, rng, n_boot=2000):
    """sigma_I^2 with the total bias t (B,) MW as control variate, Var(t) = Vt known exactly:
    Qbar_b = alpha + beta t_b + e_b (OLS), sigma_I^2 = s_e^2 + (beta^2 - se_beta^2) Vt - mean(s2) / R, s_e^2 with
    B - 2 degrees of freedom, se_beta^2 = s_e^2 / sum (t - tbar)^2 (removes the bias of beta_hat^2).
    se by bootstrap over draws (n_boot, rng). Returns sigma_I^2, se, sigma_I, se(sigma_I), beta (Q,), corr(Qbar, t)."""
    def est(Qb, s2b, tb):
        tc = tb - tb.mean()
        Qc = Qb - Qb.mean(0)
        stt = tc @ tc
        beta = tc @ Qc / stt
        res = Qc - np.outer(tc, beta)
        se2 = (res**2).sum(0) / (len(tb) - 2)
        return se2 + (beta**2 - se2 / stt) * Vt - s2b.mean(0) / R, beta
    v, beta = est(Qbar, s2, t)
    Bn = len(t)
    boot = np.array([est(Qbar[i], s2[i], t[i])[0] for i in (rng.integers(0, Bn, Bn) for _ in range(n_boot))])
    se = boot.std(0, ddof=1)
    sig = np.sqrt(np.maximum(v, 0.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        se_sig = np.where(sig > 0, se / (2 * sig), np.nan)
        corr = np.array([np.corrcoef(Qbar[:, q], t)[0, 1] for q in range(Qbar.shape[1])])
    return v, se, sig, se_sig, beta, corr


def strat_mean_var(F, strat):
    """Variance (..., Q) of the mean over axis -2 of F (..., N, Q) under fixed per-stratum counts, strat (N,) labels (each stratum >= 2 rows):
    sum_s (n_s / N)^2 s_s^2 / n_s, s_s^2 the within-stratum sample variance (ddof 1). (The iid formula var(F) / N adds the spread of the
    stratum means and is biased high.)"""
    N = F.shape[-2]
    v = 0.0
    for s_ in np.unique(strat):  # strata (1 + price buses), not samples
        Fs = F[..., strat == s_, :]
        v = v + (Fs.shape[-2] / N) ** 2 * Fs.var(-2, ddof=1) / Fs.shape[-2]
    return v


def strat_tail_mean(W, lam, c, strat):
    """Ratio estimate T = c + sum w (lam - c)+ / sum w 1{lam > c} per draw and bus from W (g, N) weights, lam (g, N, L) $/MWh, c (L,), and
    its delta-method variance under the stratified design: strat_mean_var of u = w ((lam - c)+ - (T - c) 1{lam > c}) / Pbar, Pbar = mean(w 1).
    Returns T, var(T) (g, L) (NaN without an exceeder), k (g, L) raw exceeder count."""
    ex = lam > c
    E, P = W[..., None] * np.maximum(lam - c, 0.0), W[..., None] * ex
    with np.errstate(divide="ignore", invalid="ignore"):
        d = E.sum(1) / P.sum(1)
        v = strat_mean_var((E - d[:, None] * P) / P.mean(1)[:, None], strat)
    k = ex.sum(1)
    return np.where(k > 0, c + d, np.nan), np.where(k > 0, v, np.nan), k


def group_ids(strat, k):
    """(N,) int group of each inner sample: its rank within its stratum label of strat (N,) mod k, so every group keeps the
    fixed-count design (k = 2 gives the alternating halves of the former half-sample correction)."""
    rank = np.zeros(len(strat), int)
    for s_ in np.unique(strat):  # strata, not samples
        rank[strat == s_] = np.arange((strat == s_).sum())
    return rank % k


def group_tail_sums(W, lam, c, strat, k):
    """Per-group sums for T = c + sum w (lam - c)+ / sum w 1{lam > c} = sum w lam 1 / sum w 1 on any subset of groups: W (g, N) weights,
    lam (g, N, L) capped prices $/MWh, c (L,), groups of group_ids(strat, k). Returns SP, SL, NX (g, k, L): sum w 1{lam > c},
    sum w lam 1{lam > c}, raw exceeder count of each group."""
    gid = group_ids(strat, k)
    ex = lam > c
    P, Lm = W[..., None] * ex, W[..., None] * lam * ex
    oh = (gid[:, None] == np.arange(k)[None]).astype(float)  # (N, k)
    return (np.einsum("gnl,nk->gkl", P, oh), np.einsum("gnl,nk->gkl", Lm, oh), np.einsum("gnl,nk->gkl", ex.astype(float), oh))


def jackknife_tail(SP, SL, NX):
    """k-group jackknife of the ratio T = sum SL / sum SP from group sums (..., k, L): T_(-i) leaves group i out; T_jk = k T - (k - 1) mean_i T_(-i)
    (removes the O(1/R) ratio bias), v_jk = (k - 1) / k sum_i (T_(-i) - mean T_(-))^2 the variance of T_jk. A draw with no exceeder
    in the whole sample, or in some leave-one-out subset (NX summed over the other groups = 0), gets NaN, as the half-sample correction
    did for a half without exceeder. Returns T, T_jk, v_jk (..., L)."""
    k = SP.shape[-2]
    nx = NX.sum(-2, keepdims=True) - NX
    with np.errstate(divide="ignore", invalid="ignore"):
        T = SL.sum(-2) / SP.sum(-2)
        Tl = (SL.sum(-2, keepdims=True) - SL) / (SP.sum(-2, keepdims=True) - SP)
    Tl = np.where(nx > 0, Tl, np.nan)
    Tjk = k * T - (k - 1) * Tl.mean(-2)
    vjk = (k - 1) / k * ((Tl - Tl.mean(-2, keepdims=True)) ** 2).sum(-2)
    return T, Tjk, vjk


def tail_corrected(d, jk=True):
    """(Tc, v) numpy per-draw corrected tail mean and its inner-noise variance from the T rows d of one statistic of nested.parquet:
    with group-sum columns gP0.., gL0.., gN0.. the jackknife T_jk and v_jk, else (old files) 2 T - (T_h1 + T_h2) / 2 with s2 / R; None
    if neither is present."""
    if "gP0" in d:
        k = len([c_ for c_ in d.columns if c_.startswith("gP")])
        g = lambda p: d[[f"{p}{i}" for i in range(k)]].to_numpy(float)[:, :, None]
        _, Tjk, vjk = jackknife_tail(g("gP"), g("gL"), g("gN"))
        return Tjk[:, 0], vjk[:, 0]
    if "T_h1" in d and d.T_h1.notna().any():
        return (2 * d.Qbar - (d.T_h1 + d.T_h2) / 2).to_numpy(), (d.s2 / d.R).to_numpy()
    return None


def statistic_matrix(lmp, shed, up, dn, thr, excess=False):
    """(n, 2 L + 4) per-sample statistics: lmp (n, L) $/MWh, 1{lmp > thr} (thr (L,)), 1{shed > SHED_TOL}, lmp_up, lmp_dn,
    up - dn ($/MWh, (n,) at the first bus). excess=True appends (lmp - thr)^+ (n, L) $/MWh as the last L columns, so the
    tail mean is E[lmp | lmp > thr] = thr + E[(lmp - thr)^+] / P(lmp > thr)."""
    F = np.column_stack([lmp, lmp > thr, shed > opool.SHED_TOL, up, dn, up - dn]).astype(float)
    return np.column_stack([F, np.maximum(lmp - thr, 0.0)]) if excess else F


def capped_statistics(lmp, shed, up, dn, thr, voll, excess=False):
    """statistic_matrix of the capped prices min(lmp, voll), min(up, voll), min(dn, voll) $/MWh (lmpsens.dcopf.capped_lmp:
    unique wherever the bus sheds, so no face LPs are needed); voll = inf gives statistic_matrix of the raw prices."""
    return statistic_matrix(capped_lmp(lmp, voll), shed, capped_lmp(up, voll), capped_lmp(dn, voll), thr, excess)


def exceeder_variance(F, L):
    """(g, L) sample variance (ddof 1) of lambda among the k exceeders of each draw, from F (g, R, Q) whose columns L:2L are
    1{lambda > c} and last L are (lambda - c)+: (sum e^2 - (sum e)^2 / k) / (k - 1), e = (lambda - c) of the exceeders;
    NaN where k < 2."""
    P, E = F[..., L:2 * L], F[..., -L:]
    k, e1, e2 = P.sum(1), E.sum(1), (E**2).sum(1)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(k >= 2, (e2 - e1**2 / k) / (k - 1), np.nan)


def tail_mean_draws(Ebar, Pbar, sk2, R, c):
    """Per draw tail mean T = c + Ebar / Pbar of lambda given lambda > c ($/MWh); Ebar, Pbar (B, L) the inner means of
    (lambda - c)+ and 1{lambda > c}, sk2 (B, L) the exceeders' sample variance (exceeder_variance), c (L,). With k = R Pbar
    exceeders, T_b - c is the mean of their k excesses: exactly unbiased given k > 0, variance sk2 / k. Returns s2T = R sk2 / k
    (per sample: s2T / R is the variance of T_b). Draws with k = 1 have no sk2: they get the pooled within-draw exceeder
    variance of the draws with k >= 2 (weights k - 1) over 1. Draws with k = 0 give NaN (dropping them conditions on k > 0).
    Returns T, s2T (B, L)."""
    k = np.rint(R * Pbar)
    ok2 = k >= 2
    pooled = np.nansum(np.where(ok2, (k - 1) * sk2, 0.0), 0) / np.maximum(np.where(ok2, k - 1, 0.0).sum(0), 1e-300)
    sk = np.where(ok2, sk2, pooled)
    with np.errstate(divide="ignore", invalid="ignore"):
        T = c + Ebar / Pbar
        s2T = R * sk / k
    return np.where(k >= 1, T, np.nan), np.where(k >= 1, s2T, np.nan)


def nested_stats(Qbar, s2, R, delta, names, groups, cross=None, w=None):
    """Per statistic: between-draw sd net of inner noise (nested_variance: sigma_I, se), the delta-method B of the same
    groups (quadrature sum of the group B2, from the delta table; nan if the sum is not positive), 5 / 95% quantiles and
    mean of the per-draw statistic. cross (len(names),) = B2_corr - B2_ind of the correlated pairs drawn jointly
    (cross_group_effect.cross_b2; nan where unavailable): adds delta_B_corr = sqrt(B2_ind + cross). Returns a DataFrame, one row
    per statistic. R: int or per-draw (B,). w (B,): normalized weights of stratified draws (W_h / n_h): weighted mean, quantiles and
    nested sd (outer_is.sigma_dist2), se NaN (the stratified table of the summary gives bootstrap se)."""
    Rc = np.broadcast_to(np.asarray(R, float), (len(Qbar),))[:, None]
    if w is None:
        v, se, sig, se_sig = nested_variance(Qbar, s2, R if np.ndim(R) == 0 else Rc)
    else:
        from lmpsens import outer_is as oi
        v = np.array([oi.sigma_dist2(Qbar[:, j], np.sqrt(s2[:, j] / Rc[:, 0]), w) for j in range(Qbar.shape[1])])
        sig, se, se_sig = np.sqrt(np.maximum(v, 0)), np.full(len(v), np.nan), np.full(len(v), np.nan)
    dg = delta[delta.group.isin(groups)].assign(v2=lambda x: x.se_B2**2)
    d = dg.groupby("q", sort=False)[["B2", "v2"]].sum().reindex(names)
    B = np.sqrt(d.B2.where(d.B2 > 0)).to_numpy()
    se_B = np.sqrt(d.v2.to_numpy()) / (2 * B)  # se of sum B2 (groups' se_B2 in quadrature) over 2 B
    if w is None:
        q05, q95 = np.quantile(Qbar, [0.05, 0.95], axis=0)
        mean, inner_sd = Qbar.mean(0), np.sqrt((s2 / Rc).mean(0))
    else:
        from lmpsens import outer_is as oi
        q05, q95 = (np.array([oi.wquantile(Qbar[:, j], w, a) for j in range(Qbar.shape[1])]) for a in (0.05, 0.95))
        mean, inner_sd = w @ Qbar, np.sqrt(w @ (s2 / Rc))
    from lmpsens import outer_is as oi
    ww = np.full(len(Qbar), 1.0 / len(Qbar)) if w is None else w
    qs = np.array([oi.shrunk_quantiles(Qbar[:, j], np.sqrt(s2[:, j] / Rc[:, 0]), ww, [0.05, 0.95]) for j in range(Qbar.shape[1])])  # shrunk to the nested sd
    out = pd.DataFrame(dict(q=names, nested_sd=sig, nested_se=se_sig, nested_v=v, nested_v_se=se, delta_B=B, delta_B_se=se_B,
                            q05=q05, q95=q95, q05_shrunk=qs[:, 0], q95_shrunk=qs[:, 1], mean=mean, inner_sd=inner_sd))
    if cross is not None:
        b2c = d.B2.to_numpy() + cross
        out["delta_B_corr"] = np.sqrt(np.where(b2c > 0, b2c, np.nan))
        out["delta_B_corr_se"] = np.sqrt(d.v2.to_numpy()) / (2 * out["delta_B_corr"].to_numpy())  # cross term's se not included
    return out
