"""Report and number-format helpers shared by the tracking scripts (bias, spread, shape, correlation)."""


def make_report(lines, flush=False):
    """report(s) that prints s and appends it to the list `lines` (the script's summary.md)."""
    def report(s=""):
        print(s, flush=flush)
        lines.append(s)
    return report


def fmt(v, se, d=3):
    """'v ± se' to d decimals."""
    return f"{v:.{d}f} ± {se:.{d}f}"


def year_gamma(G):
    """Per-year noise autocovariances gamma (Yn, S, S, K + 1) from summed lag products G = (Gs, Cs), each (Yn, S, S, K + 1),
    the same noise_acov as the pooled fit but with each test year's days alone (identity year multiplicities)."""
    import numpy as np
    from experiments import bias_tracking as nbt
    return nbt.noise_acov(*G)[2]


def year_delta2(gam, off, CP, NP, W):
    """Per-year Delta^2_zz (Yn, S) = mse - noise + 2 sum_k w(k) gamma(k), each from that year's days only (signed, not
    clipped). gam (Yn, S + off, S, K + 1) from year_gamma (off = S for sources that stack target and source series),
    CP, NP (Yn, S, S) error_sums, W (Yn, S, KW + 1) tracker weights."""
    import numpy as np
    from experiments import bias_tracking as nbt
    S = CP.shape[1]
    eye = np.eye(CP.shape[0])
    d2 = nbt.delta2(eye, CP, NP, W, (gam[:, :S, :S, 0], gam[:, off:off + S, :S, :nbt.KW + 1]))[0]
    return np.diagonal(d2, axis1=1, axis2=2)


def year_rows(CP, NP, noise, names, test_years, d2=None, **keys):
    """Per-test-year mean squared tracking error of each series as a tidy frame (series, year, mse, n, noise).
    CP, NP (Yn, S, S): per-year sums of tracking-error products and counts (nbt.error_sums); noise (S,) the
    whole-period noise variance of the target; d2 (Yn, S) optional: the per-year Delta^2 (mse - noise + covariance term,
    all from that year's days, signed), stored as column delta2_year; keys are added as constant columns. mse = CP_zz / NP_zz."""
    import numpy as np
    import pandas as pd
    mse = np.diagonal(CP, axis1=1, axis2=2) / np.diagonal(NP, axis1=1, axis2=2)       # (Yn, S)
    n = np.diagonal(NP, axis1=1, axis2=2)
    Yn, S = mse.shape
    cols = dict(keys, series=np.tile(np.asarray(names), Yn), year=np.repeat(np.asarray(test_years), S),
                mse=mse.ravel(), n=n.ravel(), noise=np.tile(np.asarray(noise), Yn))
    if d2 is not None:
        cols["delta2_year"] = np.asarray(d2).ravel()
    return pd.DataFrame(cols)
