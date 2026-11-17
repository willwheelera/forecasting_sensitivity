"""Jones-Faddy skew-t score-to-value map T(z; nu, g) = F^-1(Phi(z)) (raw, not standardised) and its dependence on the
tail parameters. Writes results/jf_shape/{curves,tails}.parquet and summary.md. Deterministic (no randomness).

Run:  uv run python experiments/jf_shape.py
"""

from pathlib import Path

import numpy as np
import pandas as pd

from lmpsens.distributions import _jf_ab, _jf_from_score, jf_moments

OUT = Path(__file__).resolve().parents[1] / "results" / "jf_shape"
ROOT = OUT.parents[1]
LO, HI = 0.002, 0.45  # clip limits on 1/nu_L and 1/nu_R
Z = np.linspace(-8, 8, 321)
INV_NU = (0.02, 0.05, 0.13, 0.17, 0.25, 0.45)  # sweep 1: 1/nu at the base g
G = (-0.2, -0.1, -0.05, 0.0, 0.05, 0.1, 0.2)  # sweep 2: g at the base nu
ZS = (2, 4, 6, 7.5)  # sweep 3
TAILS = np.linspace(LO, HI, 91)


def base_shape():
    d = pd.read_parquet(ROOT / "results" / "nyiso_params" / "fits_families.parquet")
    d = d[d.family == "skewt"]
    return float(d.nu.median()), float(d.g.median())


def T(z, inv_nu, g):
    """(len(z),) raw T at scores z for shape (1/nu, g), clipped so 1/nu_L, 1/nu_R lie in [LO, HI]."""
    uL, uR = np.clip(inv_nu - g / 2, LO, HI), np.clip(inv_nu + g / 2, LO, HI)
    a, b, _, _ = _jf_ab(2 / (uL + uR), uR - uL)
    return _jf_from_score(z, a, b), jf_moments(a, b)


def main():
    nu0, g0 = base_shape()
    u0 = 1 / nu0
    rows = []
    for sweep, vals in (("inv_nu", INV_NU), ("g", G)):
        for v in vals:
            inv_nu, g = (v, g0) if sweep == "inv_nu" else (u0, v)
            t, (m, s, _, _) = T(Z, inv_nu, g)
            rows.append(pd.DataFrame(dict(sweep=sweep, value=v, z=Z, T=t, T_std=(t - m) / s, mean=m, sd=s)))
    pd.concat(rows).to_parquet(OUT / "curves.parquet")

    uL0, uR0 = u0 - g0 / 2, u0 + g0 / 2
    rows = []
    for z in ZS:
        for side, zz in (("R", z), ("L", -z)):
            for x in TAILS:
                uL, uR = (uL0, x) if side == "R" else (x, uR0)
                t, _ = T(np.array([zz]), (uL + uR) / 2, uR - uL)
                rows.append(dict(side=side, z=zz, tail=x, T=t[0]))
    tails = pd.DataFrame(rows)
    tails["asinh_T"] = np.arcsinh(tails["T"])
    tails["log_absT"] = np.log(np.abs(tails["T"]))
    tails.to_parquet(OUT / "tails.parquet")

    def dev(col, a, b):
        """max |value - chord| / range of col over tail in [a, b], chord through the endpoints."""
        out = {}
        for (side, z), d in tails.groupby(["side", "z"]):
            d = d[(d["tail"] >= a - 1e-9) & (d["tail"] <= b + 1e-9)]
            y = d[col].to_numpy()
            chord = np.interp(d["tail"], [d["tail"].iloc[0], d["tail"].iloc[-1]], [y[0], y[-1]])
            out[(side, z)] = np.abs(y - chord).max() / (y.max() - y.min())
        return out

    L = ["# Jones-Faddy T(z; nu, g) = F^-1(Phi(z)), raw (not standardised)", "",
         f"Base shape: nu = {nu0:.3f} (1/nu = {u0:.4f}), g = {g0:.4f} (medians over 11 NYISO zones); "
         f"1/nu_L = {uL0:.4f}, 1/nu_R = {uR0:.4f}.", f"Clip: 1/nu_L, 1/nu_R in [{LO}, {HI}].", "",
         "## T at z = 5 versus 1/nu at the base g", "", "| 1/nu | T(5) | T(-5) | mean | sd |", "|---|---|---|---|---|"]
    for v in INV_NU:
        t, (m, s, _, _) = T(np.array([5.0, -5.0]), v, g0)
        L.append(f"| {v} | {t[0]:.2f} | {t[1]:.2f} | {float(m):.3f} | {float(s):.3f} |")
    L += ["", "## T at z = 5 versus g at the base 1/nu", "", "| g | T(5) | T(-5) |", "|---|---|---|"]
    for v in G:
        t, _ = T(np.array([5.0, -5.0]), u0, v)
        L.append(f"| {v} | {t[0]:.2f} | {t[1]:.2f} |")
    L += ["", "## Departure from a straight line in the side's tail parameter",
          "Max distance of the curve from the chord through its endpoints, as a fraction of the curve's range, over "
          "the full clip range and over [0.05, 0.25]. Other side fixed at its base value.", "",
          "| side | z | asinh T full | asinh T [0.05, 0.25] | log abs T full | log abs T [0.05, 0.25] | T full |",
          "|---|---|---|---|---|---|---|"]
    da, db, dc = dev("asinh_T", LO, HI), dev("asinh_T", 0.05, 0.25), dev("log_absT", LO, HI)
    dd, de = dev("log_absT", 0.05, 0.25), dev("T", LO, HI)
    for k in da:
        L.append(f"| {k[0]} | {k[1]:g} | {da[k]:.3f} | {db[k]:.3f} | {dc[k]:.3f} | {dd[k]:.3f} | {de[k]:.3f} |")
    (OUT / "summary.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
