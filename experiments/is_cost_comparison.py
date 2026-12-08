"""Importance sampling against plain MC at equal error: time to reach the IS run's standard error for P(any shedding).

Both methods use the same code: grid quantiles (lmpsens.quantile.JFGrid), the region walk (case118_sampling.Walk),
and for IS the grid weights. Inputs (no new samples or OPF solves):
  IS:    results/case118_is (samples.parquet, solve_log.parquet, summary.md timing table, scan cost).
  plain: results/case118_nested/allbus_{t,skewt}_B1000 (θ0 = the delta run, n = 100k; nested = variant
         'all', B = 1000 θ draws x R = 1000, the same θ draws as the IS nested runs), and
         results/is_weight_timing (plain θ0 draw cost: the delta run's own 'sampling' time also holds the score terms).

Gain G = plain variance per sample / IS variance per sample, so plain needs G n_IS samples for the IS run's error.
  θ0:     G = p(1 - p) / Var(w f), p = the IS estimate; se by a Poisson bootstrap of the IS samples in the event.
  nested: same R per draw, more draws; per-draw estimates are paired (same θ draws). Two versions:
          observed  = Var(plain per-draw fractions) / Var(IS per-draw estimates);
          modelled  = [(p - E p_θ^2) / R + Var(p_θ)] / Var(IS per-draw estimates), Var(p_θ) = Var(IS per-draw)
                      - mean within-draw IS variance / R (method of moments, floored at 0): the plain variance
                      implied by the IS run, free of the plain run's few hits. Bootstrap over draws.
Plain time at n samples: n (draw + look-up per sample) + mean solve time x S(n), S(n) = OPF solves by sample n from
the solve log, extrapolated past the run as S(n_run) (n / n_run)^β, β fitted on the last decade of the solve curve.
IS time: the run's sampling + weights, look-up and solves, plus the scan (318 OPF solves and the QPs), counted in full
for each run though one scan serves them all.

Run:  uv run python experiments/is_cost_comparison.py
Writes results/is_cost_comparison/: summary.md, comparison.parquet, solve_curves.parquet.
"""
import re
from pathlib import Path

import numpy as np
import pandas as pd

from experiments.case118_is_prod import plain_nested

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "is_cost_comparison"
IS_DIR = ROOT / "results" / "case118_is"
PLAIN = {"t": "allbus_t_B1000", "skewt": "allbus_skewt_B1000"}
VOLL = 1000.0
SEED = 20261800  # bootstrap: θ0 t / skew-t SEED + 1 / 2, nested SEED + 11 / 12
BOOT = 4000


def md_row(text, first, after=""):
    """Cells (strings) of the first markdown table row whose first cell is `first`, after the line starting `after`."""
    lines = text.splitlines()
    start = next(i for i, l_ in enumerate(lines) if l_.startswith(after))
    for line in lines[start:]:
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if cells and cells[0] == first:
            return cells
    raise KeyError(first)


def secs(cell):
    return float(re.match(r"([\d.]+) s", cell).group(1))


def solve_curve(log, run, n):
    """(grid, S): cumulative OPF solves S at sample counts `grid` (log-spaced up to n) from a solve log; a solve with
    sample index i counts once sample i is reached (the walk's forecast solve, -1, from the start)."""
    s = np.sort(log.loc[log.run == run, "sample"].to_numpy())
    grid = np.unique(np.logspace(2, np.log10(n), 60).astype(int))
    return grid, np.searchsorted(s, grid - 1, side="right")


def fit_beta(grid, S):
    """Slope of log S on log n over the last decade of the curve."""
    m = grid >= grid[-1] / 10
    return np.polyfit(np.log(grid[m]), np.log(S[m]), 1)[0]


def solves_at(n, grid, S, beta):
    """S(n): the logged curve inside the run, power-law extrapolation past it."""
    return np.where(n <= grid[-1], np.interp(n, grid, S), S[-1] * (n / grid[-1]) ** beta)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    is_sum = (IS_DIR / "summary.md").read_text()
    m = re.search(r"\*\*(\d+) OPF solves\*\*.*?regions, ([\d.]+) s; plus \d+ QPs \(.*?, ([\d.]+) s", is_sum)
    scan_solves, t_scan = int(m.group(1)), float(m.group(2)) + float(m.group(3))
    S_is = pd.read_parquet(IS_DIR / "samples.parquet", columns=["run", "draw", "log_w", "shed"])
    log_is = pd.read_parquet(IS_DIR / "solve_log.parquet")
    timing = pd.read_parquet(ROOT / "results" / "is_weight_timing" / "timing.parquet")
    draw_cost = (timing[timing.stage == "draws + weights"].groupby(["case", "family", "path"]).seconds.median()
                 / timing.groupby(["case", "family"]).samples.first())

    rows, curves = [], []
    for fi, fam in enumerate(("t", "skewt")):
        d = ROOT / "results" / "case118_nested" / PLAIN[fam]
        p_sum = (d / "summary.md").read_text()
        log_p = pd.read_parquet(d / "solve_log.parquet")
        t_solve_p = log_p.t_solve.mean()
        regions = pd.read_parquet(d / "regions.parquet").set_index("region").sort_index()
        shed_reg = (regions.filter(like="lmp_").to_numpy() >= VOLL - 1).any(1)

        for case in ("theta0", "nested"):
            run = f"{case} {fam}"
            c = md_row(is_sum, run, "| run | sampling + weights")
            t_is = dict(sample=secs(c[1]), lookup=secs(c[2]), solve=secs(c[3]), total=secs(c[4]))
            s = S_is[S_is.run == run]
            n_is = len(s)
            wf = np.exp(s.log_w.to_numpy()) * s.shed.to_numpy()
            rng = np.random.default_rng(SEED + (1 if case == "theta0" else 11) + fi)
            if case == "theta0":
                p = wf.mean()
                v_is = wf.var(ddof=1)
                G = {"exact binomial": p * (1 - p) / v_is}
                h = wf[wf > 0]
                cnt = rng.poisson(1.0, (BOOT, len(h)))
                size = rng.poisson(n_is, BOOT).astype(float)
                pb = cnt @ h / size
                vb = cnt @ h**2 / size - pb**2
                Gb = {"exact binomial": pb * (1 - pb) / vb}
                ds = pd.read_parquet(d / "delta_samples.parquet", columns=["region"])
                hits_p, n_p = int(shed_reg[ds.region.to_numpy()].sum()), len(ds)
                lk = re.search(r"Delta run: (\d+) OPF solves \(([\d.]+) s\), region look-up ([\d.]+) s", p_sum)
                c_p = draw_cost["theta0", fam, "plain"] + float(lk.group(3)) / n_p
                c_note = "draw: is_weight_timing plain θ0; look-up: delta run"
                plain_run, R = "delta", None
            else:
                B = s.draw.max() + 1
                R = n_is // B
                dr = s.draw.to_numpy()
                is_d = np.bincount(dr, weights=wf, minlength=B) / R
                s2 = (np.bincount(dr, weights=wf**2, minlength=B) / R - is_d**2) * R / (R - 1)
                anyc, _, Rp, _ = plain_nested(PLAIN[fam], B, fam)
                assert Rp == R
                pl_d = anyc[:B] / R
                hits_p, n_p = int(anyc[:B].sum()), B * R
                p = is_d.mean()

                def gains(i_d, s2_, pl_):
                    v = i_d.var(-1, ddof=1)
                    var_th = np.maximum(v - s2_.mean(-1) / R, 0)
                    pm = i_d.mean(-1)
                    return {"observed": pl_.var(-1, ddof=1) / v,
                            "modelled": ((pm - var_th - pm**2) / R + var_th) / v}

                G = gains(is_d, s2, pl_d)
                idx = rng.integers(0, B, (BOOT, B))
                Gb = gains(is_d[idx], s2[idx], pl_d[idx])
                cn_ = md_row(p_sum, "all", "| nested variant")
                c_p = (secs(cn_[8]) - secs(cn_[5])) / n_p  # total minus solve time (sampling, look-up, θ draws), per sample
                c_note = "plain nested run total minus its solve time (draws, look-up, θ draws; IS total holds the same parts)"
                plain_run = "nested all"
            grid, Sc = solve_curve(log_p, plain_run, n_p)
            beta = fit_beta(grid, Sc)
            gi, Si = solve_curve(log_is, run, n_is)
            curves += [pd.DataFrame({"method": "plain", "run": run, "n": grid, "solves": Sc}),
                       pd.DataFrame({"method": "IS", "run": run, "n": gi, "solves": Si})]
            T_is = t_is["total"] + t_scan
            for gname, g in G.items():
                gb = Gb[gname]
                n_eq = g * n_is
                S_eq = solves_at(n_eq, grid, Sc, beta)
                T_p = c_p * n_eq + t_solve_p * S_eq
                Tb = c_p * gb * n_is + t_solve_p * solves_at(gb * n_is, grid, Sc, beta)
                rows.append(dict(
                    run=run, family=fam, case=case, gain_def=gname, n_is=n_is, p_is=p,
                    se_is=np.sqrt(wf.var(ddof=1) / n_is) if case == "theta0" else is_d.std(ddof=1) / np.sqrt(len(is_d)),
                    hits_is=int((wf > 0).sum()), hits_plain=hits_p, n_plain_run=n_p,
                    G=g, G_lo=np.quantile(gb, 0.025), G_hi=np.quantile(gb, 0.975),
                    is_sample=t_is["sample"], is_lookup=t_is["lookup"], is_solve=t_is["solve"], is_total=t_is["total"],
                    is_solves=int((log_is.run == run).sum()), scan=t_scan, scan_solves=scan_solves, T_is=T_is,
                    plain_c_us=c_p * 1e6, plain_t_solve_ms=t_solve_p * 1e3, beta=beta, n_plain_eq=n_eq,
                    solves_plain_eq=float(S_eq), extrapolated=bool(n_eq > grid[-1]),
                    plain_nonsolve=c_p * n_eq, plain_solve=t_solve_p * S_eq, T_plain=T_p, ratio=T_p / T_is,
                    ratio_lo=np.quantile(Tb / T_is, 0.025), ratio_hi=np.quantile(Tb / T_is, 0.975), c_note=c_note))
    res = pd.DataFrame(rows)
    res.to_parquet(OUT / "comparison.parquet", index=False)
    pd.concat(curves, ignore_index=True).to_parquet(OUT / "solve_curves.parquet", index=False)
    write_summary(res)


def write_summary(res):
    r0 = res.iloc[0]
    L = ["# Importance sampling against plain MC at equal error (118-bus, P(any shedding))\n",
         "Same code for both: grid quantiles (JFGrid, 1/ν in [0.002, 0.45]), region walk (case118_sampling.Walk), IS "
         "with grid weights. IS: results/case118_is; plain: results/case118_nested/allbus_*_B1000 (θ0 = the "
         "delta run, 100k samples; nested = variant 'all', 1000 θ draws × 1000, the same θ draws as IS). All times "
         "serial, one process. No new samples: everything is computed from the saved runs.\n",
         "**Method.** G = plain variance per sample / IS variance per sample, so plain needs G × n_IS samples to reach "
         "the IS run's standard error. Plain time at n samples = n × (draw + look-up per sample) + mean solve time × "
         "S(n), with S(n) the plain run's OPF solves by sample n (solve_log.parquet), extrapolated past the run as "
         "S ∝ n^β (β fitted on the last decade). IS time = the run's sampling + weights, look-up and solves, plus the "
         f"scan ({r0.scan_solves} OPF solves and the QPs, {r0.scan:.1f} s), counted in full for each run. θ0 gain: "
         "exact binomial plain variance p(1 − p) at the IS estimate p, Poisson-bootstrap 95% interval (4000 resamples). "
         "Nested gain (same R, more draws): observed = ratio of the paired per-draw variances; modelled = plain "
         "per-draw variance implied by the IS run [(p − E p_θ²)/R + Var p_θ] over the IS per-draw variance (does not "
         f"rest on the plain run's few hits). Nested intervals: bootstrap over draws (4000). Seeds: {SEED} + 1/2 (θ0 "
         f"t / skew-t), + 11/12 (nested).\n",
         "## Equal-error time\n",
         "| run | gain definition | P (IS) ± se | IS hits / plain hits | G (95%) | plain samples needed | plain OPF solves "
         "needed (β) | plain time | IS time | plain / IS time (95%) |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for r in res.itertuples():
        L.append(f"| {r.run} | {r.gain_def} | {r.p_is:.3g} ± {r.se_is:.2g} | {r.hits_is} / {r.hits_plain} | "
                 f"{r.G:.2f} ({r.G_lo:.2f}–{r.G_hi:.2f}) | {r.n_plain_eq:,.0f} | {r.solves_plain_eq:,.0f}"
                 f"{' (extrap.)' if r.extrapolated else ''} ({r.beta:.2f}) | {r.T_plain:.1f} s | {r.T_is:.1f} s | "
                 f"**{r.ratio:.2f}** ({r.ratio_lo:.2f}–{r.ratio_hi:.2f}) |")
    L += ["", "## Cost parts\n",
          "| run | IS: sampling + weights | IS: look-up | IS: solves (count) | scan | plain: per sample (draw + look-up) | "
          "plain: time per solve | plain at equal error: draws + look-ups | plain at equal error: solves |",
          "|---|---|---|---|---|---|---|---|---|"]
    for r in res.drop_duplicates("run").itertuples():
        L.append(f"| {r.run} | {r.is_sample:.1f} s | {r.is_lookup:.1f} s | {r.is_solve:.1f} s ({r.is_solves:,}) | "
                 f"{r.scan:.1f} s | {r.plain_c_us:.1f} µs | {r.plain_t_solve_ms:.2f} ms | {r.plain_nonsolve:.1f} s | "
                 f"{r.plain_solve:.1f} s |")
    L += ["", "Plain per-sample cost sources: " + "; ".join(
        f"{r.case} — {r.c_note}" for r in res.drop_duplicates("case").itertuples()) + ". Last two columns at the first "
          "gain definition of each run.\n",
          "`comparison.parquet`: one row per run and gain definition (all the numbers above). `solve_curves.parquet`: "
          "method, run, n, solves (cumulative OPF solves by sample n, from the solve logs)."]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
