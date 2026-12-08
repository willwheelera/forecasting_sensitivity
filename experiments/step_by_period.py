"""One-year parameter steps resolved by calendar month (12) and season (4), and a homogeneity check.

Reads <dataset>_params/params.parquet (no refit). For each parameter (b, log_s, rho, inv_nu_k), grouping (month or
season), block "all": sigma_D^2 of period m = mean over year pairs and units (zones; zone pairs for rho) of
(v_y - v_(y-1))^2 - se_y^2 - se_(y-1)^2, the same noise correction as the pooled step in departures.py, but
without pooling over periods. se: bootstrap over year pairs (the same pairs for every unit and period) and units,
resampled together as in step_sizes. Homogeneity: chi2 = sum_m (s2_m - s2_pooled)^2 / se_m^2 against chi-square with
M - 1 df, s2_pooled the all-period pooled s2. Treats the s2_m as independent normal, which is rough for s2 near 0.
Writes <dataset>_params/step_by_period.parquet and a section of summary.md.
Run: uv run python experiments/step_by_period.py [--boot 1000]
"""
import argparse

import numpy as np
import pandas as pd
import scipy.stats

from experiments.departures import OUT, PERIODS, SEED, ZONES, PAIRS, period_arrays, replace_section

HEADING = "## One-year step by calendar month and season (experiments/step_by_period.py)"
PARS = ["b", "log_s", "rho", "inv_nu_k"]


def period_terms(v, se):
    """Per unit, year pair and period: (v_y - v_(y-1))^2 - se_y^2 - se_(y-1)^2 and finiteness. (U, Y, M) -> t, ok (U, Y-1, M)."""
    t = np.diff(v, axis=1) ** 2 - se[:, 1:] ** 2 - se[:, :-1] ** 2
    ok = np.isfinite(t)
    return np.where(ok, t, 0), ok


def _boot(t, ok, pairs):
    """pairs (B, K): replicates of per-unit s2 (B, U, M), averaged over a unit resample -> (B, M)."""
    num = t[:, pairs].sum(2)      # (U, B, M)
    cnt = ok[:, pairs].sum(2)
    return np.moveaxis(num / cnt, 0, 1)    # (B, U, M)


def run(n_boot):
    par = pd.read_parquet(OUT / "params.parquet")
    years = np.sort(par.year.unique())
    rng = np.random.default_rng(SEED + 5)
    pair_names = [f"{ZONES[i]}|{ZONES[j]}" for i, j in PAIRS]
    rows, hom = [], []
    for grouping in ("month", "season"):
        for p in PARS:
            units = pair_names if p == "rho" else ZONES
            v, se = period_arrays(par, grouping, "all", p, units, years)
            t, ok = period_terms(v, se)
            M = t.shape[2]
            s2 = (t.sum(1) / ok.sum(1)).mean(0)                           # (M,)
            pi = rng.integers(0, t.shape[1], size=(n_boot, t.shape[1]))
            ui = rng.integers(0, len(units), size=(n_boot, len(units)))
            rb = np.take_along_axis(_boot(t, ok, pi), ui[:, :, None], 1).mean(1)   # (B, M)
            s2_se = rb.std(0, ddof=1)
            sig_se = np.sqrt(np.maximum(rb, 0)).std(0, ddof=1)
            # pooled over periods: sum of t over all (pair, period) / count, as in step_sizes
            pooled = ((t.sum((1, 2)) / ok.sum((1, 2))).mean())
            for m, per in enumerate(PERIODS[grouping]):
                rows.append(dict(grouping=grouping, parameter=p, period=per, s2=s2[m], s2_se=s2_se[m],
                                 sigma=np.sqrt(max(s2[m], 0)), se=sig_se[m], n_pairs=len(years) - 1, seed=SEED + 5,
                                 n_boot=n_boot))
            chi = np.sum(((s2 - pooled) / s2_se) ** 2)
            hom.append(dict(grouping=grouping, parameter=p, s2_pooled=pooled, sigma_pooled=np.sqrt(max(pooled, 0)),
                            chi2=chi, df=M - 1, p=scipy.stats.chi2.sf(chi, M - 1)))
    return pd.DataFrame(rows), pd.DataFrame(hom)


HEADING_Z = "## One-year step by zone (experiments/step_by_period.py)"


def run_zone(n_boot):
    """Per-unit step (zones; zone pairs for rho), season grouping, block all, pooled over the 4 seasons. Bootstrap over
    year pairs (shared by all units) gives se of s2_u. Homogeneity chi2 = sum_u (s2_u - s2_pooled)^2 / se_u^2, U - 1 df."""
    par = pd.read_parquet(OUT / "params.parquet")
    years = np.sort(par.year.unique())
    rng = np.random.default_rng(SEED + 6)
    pair_names = [f"{ZONES[i]}|{ZONES[j]}" for i, j in PAIRS]
    rows, hom = [], []
    for p in PARS:
        units = pair_names if p == "rho" else ZONES
        v, se = period_arrays(par, "season", "all", p, units, years)
        t, ok = period_terms(v, se)                                        # (U, Y-1, 4)
        t, ok = t.sum(2), ok.sum(2)                                        # (U, Y-1)
        s2 = t.sum(1) / ok.sum(1)
        pi = rng.integers(0, t.shape[1], size=(n_boot, t.shape[1]))
        rb = t[:, pi].sum(2) / ok[:, pi].sum(2)                            # (U, B)
        s2_se = rb.std(1, ddof=1)
        sig_se = np.sqrt(np.maximum(rb, 0)).std(1, ddof=1)
        pooled = s2.mean()
        for u, name in enumerate(units):
            rows.append(dict(parameter=p, unit=name, s2=s2[u], s2_se=s2_se[u], sigma=np.sqrt(max(s2[u], 0)),
                             se=sig_se[u], seed=SEED + 6, n_boot=n_boot))
        chi = np.sum(((s2 - pooled) / s2_se) ** 2)
        hom.append(dict(parameter=p, s2_pooled=pooled, sigma_pooled=np.sqrt(max(pooled, 0)), chi2=chi,
                        df=len(units) - 1, p=scipy.stats.chi2.sf(chi, len(units) - 1)))
    return pd.DataFrame(rows), pd.DataFrame(hom)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--boot", type=int, default=1000)
    a = ap.parse_args()
    st, hom = run(a.boot)
    pd.concat([st.assign(kind="step"), hom.assign(kind="homogeneity")]).to_parquet(OUT / "step_by_period.parquet")
    L = [HEADING, "",
         "sigma_D per calendar month (12) and season (4), block all, pooled over zones (zone pairs for rho) with equal "
         "weight, same noise correction as the pooled step above, not pooled over periods. Units: b in error-sd units, "
         "log_s dimensionless, rho dimensionless, 1/nu dimensionless. se: bootstrap over year pairs and units "
         f"({a.boot} resamples, seed {SEED + 5}). From params.parquet, no refit.", ""]
    for g in ("month", "season"):
        per = PERIODS[g]
        L += [f"By {g}: sigma_D (se)", "", "| parameter | " + " | ".join(per) + " |", "|---|" + "---|" * len(per)]
        for p in PARS:
            q = st[(st.grouping == g) & (st.parameter == p)].set_index("period").loc[per]
            L.append(f"| {p} | " + " | ".join(f"{r.sigma:.3f} ({r.se:.3f})" for r in q.itertuples()) + " |")
        L.append("")
    L += ["Homogeneity: chi2 = sum_m (s2_m - s2_pooled)^2 / se(s2_m)^2 against chi-square with M - 1 df "
          "(M = 12 months or 4 seasons). Rough: s2_m treated as independent normal with bootstrap se.", "",
          "| grouping | parameter | sigma pooled | chi2 | df | p |", "|---|---|---|---|---|---|"]
    L += [f"| {r.grouping} | {r.parameter} | {r.sigma_pooled:.3f} | {r.chi2:.1f} | {r.df} | {r.p:.3f} |" for r in hom.itertuples()]
    replace_section(HEADING, L)
    sz, hz = run_zone(a.boot)
    pd.concat([st.assign(kind="step"), hom.assign(kind="homogeneity"), sz.assign(kind="step_zone"),
               hz.assign(kind="homogeneity_zone")]).to_parquet(OUT / "step_by_period.parquet")
    L = [HEADING_Z, "",
         "sigma_D per zone (zone pair for rho), pooled over the 4 seasons (season grouping, block all), same noise "
         f"correction. se: bootstrap over year pairs ({a.boot} resamples, seed {SEED + 6}). Homogeneity: chi2 = sum_u "
         "(s2_u - s2_pooled)^2 / se(s2_u)^2 against chi-square with U - 1 df. Rough: treats each unit's s2 as "
         "independent and normal, though zones share year pairs and rho pairs share zones.", "",
         "| parameter | units | sigma min | sigma max | sigma pooled | chi2 | df | p |", "|---|---|---|---|---|---|---|---|"]
    for r in hz.itertuples():
        q = sz[sz.parameter == r.parameter]
        L.append(f"| {r.parameter} | {len(q)} | {q.sigma.min():.3f} | {q.sigma.max():.3f} | {r.sigma_pooled:.3f} | "
                 f"{r.chi2:.1f} | {r.df} | {r.p:.3g} |")
    L += ["", "Zones (b, log_s, 1/nu): sigma_D (se), and (s2_u - s2_pooled)/se.", "",
          "| zone | " + " | ".join(PARS[:2] + PARS[3:]) + " |", "|---|---|---|---|"]
    for z in ZONES:
        cells = []
        for p in ("b", "log_s", "inv_nu_k"):
            r = sz[(sz.parameter == p) & (sz.unit == z)].iloc[0]
            pool = hz[hz.parameter == p].s2_pooled.iloc[0]
            cells.append(f"{r.sigma:.3f} ({r.se:.3f}), {(r.s2 - pool) / r.s2_se:+.1f}")
        L.append(f"| {z} | " + " | ".join(cells) + " |")
    q = sz[sz.parameter == "rho"].assign(z=lambda d: (d.s2 - hz[hz.parameter == "rho"].s2_pooled.iloc[0]) / d.s2_se)
    L += ["", "Zone pairs (rho): ten largest |z| ", "", "| pair | sigma (se) | z |", "|---|---|---|"]
    L += [f"| {r.unit} | {r.sigma:.3f} ({r.se:.3f}) | {r.z:+.1f} |" for r in q.reindex(q.z.abs().sort_values(ascending=False).index).head(10).itertuples()]
    replace_section(HEADING_Z, L)


if __name__ == "__main__":
    main()
