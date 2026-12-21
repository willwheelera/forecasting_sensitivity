"""Plain sampling under the raw pooled per-zone skew-t fit (experiments/zone_fits.py --raw; grid_cases.build_model raw_pool=True)
compared with Q0 (plain theta0 run, same seed and normals: common random numbers) and the nested mean of a stratified run.
Errors are raw ISO forecast errors (actual - ISO forecast, MW). Statistics: capped prices min(LMP, VOLL) $/MWh at the case's
price buses, thresholds c = the theta0 run's 0.9 quantiles. Writes results/<case>_rawpool/{summary.md, samples.parquet}.
Seeds: the case seed (np.random.default_rng(seed), blocks of opfpool.BLOCK as nested_main, so the normals equal the theta0 run's).
Usage: uv run python -m experiments.plain_raw_pool --case texas2k --n 100000 --workers 4 [--run strata_A_ml] [--tag rawpool]"""
import argparse
import time

import numpy as np
import pandas as pd

from experiments import grid_cases as gc
from lmpsens import nested as lnest
from lmpsens import opfpool as opool
from lmpsens import zone_theta as zth


def stats(lmp, shed, thr, voll):
    """(n, 2L + 1) per-sample statistics [lambda_b (L), 1{lambda_b > c_b} (L), 1{shed}], capped price (faces off: up = dn = lmp)."""
    return lnest.capped_statistics(lmp, shed, lmp, lmp, thr, voll)[:, :2 * lmp.shape[1] + 1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="texas2k")
    ap.add_argument("--n", type=int, default=100000)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--run", default="strata_A_ml", help="results/<case>_nested/<run>: theta0 samples.parquet and error_table.parquet")
    ap.add_argument("--tag", default="rawpool")
    a = ap.parse_args()
    spec = gc.CASES[a.case]
    seed = spec["seed"]
    ref = gc.ROOT / "results" / f"{a.case}_nested" / a.run
    out = gc.ROOT / "results" / f"{a.case}_{a.tag}"
    out.mkdir(parents=True, exist_ok=True)
    c, net, zone_all = gc.load_network(a.case)
    m0 = gc.build_model(a.case, "skewt", c, zone_all)
    m = gc.build_model(a.case, "skewt", c, zone_all, raw_pool=True)
    s0 = pd.read_parquet(ref / "samples.parquet")
    buses = [int(k[4:]) for k in s0.columns if k.startswith("lmp_") and k[4:].isdigit()]
    cols = np.array([int(np.flatnonzero(c.bus_ids == b)[0]) for b in buses])
    n = a.n
    lam0 = np.minimum(s0[[f"lmp_{b}" for b in buses]].to_numpy(), net.voll)
    thr = np.quantile(lam0, 0.9, axis=0)  # the theta0 run's thresholds (all 100000 samples)
    F0 = stats(s0[[f"lmp_{b}" for b in buses]].to_numpy(), s0.shed_mw.to_numpy(), thr, net.voll)
    t0 = time.perf_counter()
    mon, pilot = opool.start_solver(net, c.pd, m, "monitored", seed)
    pool = opool.make_pool(gc.pool_source(a.case), a.workers, pilot["lines"], False)
    rng = np.random.default_rng(seed)

    def blocks():
        for lo in range(0, n, opool.BLOCK):
            yield zth.sample(rng, m, min(opool.BLOCK, n - lo))[0]
    lmp, shed, st, lb = opool.solve_blocks(pool, blocks(), m["loaded"], cols, cols[0], opool.PLAIN_CHUNK)
    pool.terminate()
    sts = opool.solve_times(st, n)
    wall = time.perf_counter() - t0
    F = stats(lmp, shed, thr, net.voll)
    pd.DataFrame(lmp, columns=[f"lmp_{b}" for b in buses]).assign(shed_mw=shed).to_parquet(out / "samples.parquet")
    L = len(buses)
    et = pd.read_parquet(ref / "error_table.parquet").set_index("q")
    names = [f"E[λ{b}]" for b in buses] + [f"P(λ{b}>{t:.2f})" for b, t in zip(buses, thr)] + ["P(shed)"]
    rows = []
    for j, q in enumerate(names):
        e = et.loc[q]
        x1, x0 = F[:, j], F0[:n, j]
        se = lambda v: v.std(ddof=1) / np.sqrt(len(v))
        rows.append(dict(q=q, raw=x1.mean(), raw_se=se(x1), Q0_n=x0.mean(), Q0_n_se=se(x0), diff=(x1 - x0).mean(),
                         diff_se=se(x1 - x0), Q0=e.Q0, Q0_se=e.Q0_se, nested=e.nested_mean, nested_se=e.nested_mean_se,
                         nested_solves=e.solves, Q0_solves=e.n0))
    tab = pd.DataFrame(rows)
    tab.to_parquet(out / "table.parquet", index=False)
    # parameter table
    rp = gc.raw_pool_fit(spec["dataset"], m["zones"])
    cell = gc.zone_cell(spec["dataset"]).reindex(m["zones"])
    L_z = np.bincount(m["zone"], m["load"], minlength=m["Z"])
    fit0 = gc.zone_fit_marginals(spec["dataset"], m["zones"])
    abar = rp.mean_actual.to_numpy()
    mw0 = np.exp(cell.log_s.to_numpy()) * abar  # theta0 cell sd in ERCOT MW (sd fraction x mean actual load)
    par = pd.DataFrame({"raw mean MW": rp["mean"], "raw sd MW": rp.sd, "raw nu": rp.nu, "raw g": rp.g,
                        "θ0 mean MW": (cell.b.to_numpy() + fit0["mean"].to_numpy()) * mw0,
                        "θ0 sd MW": mw0 * fit0.sd.to_numpy(), "θ0 nu": fit0.nu, "θ0 g": fit0.g})
    lines = [f"# Raw pooled skew-t per zone vs θ0, {a.case}, plain sampling", "",
             "Errors: raw ISO forecast error (actual - ISO forecast, MW), summer (Jun-Aug) hours 16-19, all season-years pooled; "
             "raw fit = joint ML skew-t per zone to the unstandardised errors (experiments.zone_fits --raw, "
             "results/tailfront_fits/zone_fits_raw.parquet). θ0 = the standardised per-cell fit (zone_fits.parquet) with the "
             "summer 16-19 cell bias b and sd fraction: mean = (b + fit mean) × sd, sd = fit sd × sd, sd = exp(log_s) × mean actual load (ERCOT MW).", "",
             "Mapping (grid_cases.build_model raw_pool=True): b_zone = 0; sd_frac_z = raw sd / mean actual load of the zone (log_s convention), "
             "fit mean = raw mean / raw sd and fit sd = 1 (in zone sd units); nu, g from the raw fit; bus correlation structure "
             "(ell, beta, nug 0.5), loads and bus sd shares as θ0. The zone-total mean and sd on the grid are then the raw MW values "
             "times (grid zone load / ERCOT mean actual load).", "",
             par.round(3).to_markdown(), "",
             f"Plain sampling, n = {n} samples, seed {seed} (np.random.default_rng, same normals as the θ0 run: common random numbers), "
             f"{sts['lp']} LP solves (MonitoredOPF), wall {wall:.0f} s with {a.workers} workers. Thresholds c = θ0 0.9 quantiles of the capped price. "
             "Prices min(LMP, VOLL), $/MWh; P unitless.", "",
             "| statistic | raw pooled ± se | raw - Q0 (paired, same n) ± se | Q0 (n) ± se | Q0 (100000) ± se | nested mean ± se |",
             "|---|---|---|---|---|---|"]
    for r in tab.itertuples():
        lines.append(f"| {r.q} | {r.raw:.4g} ± {r.raw_se:.2g} | {r.diff:.3g} ± {r.diff_se:.2g} | {r.Q0_n:.4g} ± {r.Q0_n_se:.2g} | "
                     f"{r.Q0:.4g} ± {r.Q0_se:.2g} | {r.nested:.4g} ± {r.nested_se:.2g} |")
    lines += ["", f"OPF solves: raw pooled {sts['lp']} (LP, {n} samples); Q0 {int(tab.Q0_solves[0])} samples (100562 LP solves); "
              f"nested {int(tab.nested_solves[0])} solves (stratified, 2000 theta draws + the θ0 run)."]
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[-14:]))


if __name__ == "__main__":
    main()
