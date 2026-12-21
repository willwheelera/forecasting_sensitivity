"""Which 118-bus prices to study, and the three error models compared across them.

select: draws n errors at theta0 from the Gaussian base model of experiments/case118_nested (seed SEED), assigns
price regions (LP bases; one OPF solve per cache miss), and per bus computes from the regions' full LMP vectors
($/MWh): price sd, number of distinct price levels, R^2 of lambda_i on total load (MW), R^2 on the single best bus
load and on the best 3 (forward selection), R^2 on all 99 loads (linear ceiling), and the threshold c_i with
P(lambda_i > c_i) closest to 4% (midpoint between two price levels). Writes results/case118_buses/selection.parquet.

allbus: reads the all-bus 1000-draw runs (ALLBUS tags), writes results/case118_allbus/allbus.parquet (tidy: model,
kind E/P, q, buses, group, B, se_B; for group all also Q0, sigma_Q, sigma_I (CV) and ratio sigma_I / B with se, n*)
and summary.md (distributions over buses, model differences).

compare: reads the case118_nested runs named in RUNS (tags under results/case118_nested/), writes the tidy per-bus
table results/case118_buses/compare.parquet (bus, model, q, group, B, se_B, sigma_I, se_sigma_I, n_star, ...) and
summary.md.

Run:  uv run python experiments/case118_buses.py select [--n 100000]
      uv run python experiments/case118_buses.py compare
"""

import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

import argparse
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd

from experiments import case118_nested as cn
from experiments.case118_sampling import Cache
from lmpsens import nested as lnest

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "case118_buses"
SEED = 20263500
RUNS = {"gauss": "buses_gauss", "t": "buses_t", "skewt": "buses_skewt"}
ALLBUS = {"gauss": "allbus_gauss_B1000", "t": "allbus_t_B1000", "skewt": "allbus_skewt_B1000"}
OUT_ALL = ROOT / "results" / "case118_allbus"
CONGESTION = {83, 84, 85, 86, 87, 88, 89, 90, 91, 92, 93, 101, 102, 103, 104, 105, 106, 107, 108, 109, 110, 111, 112}


def r2(y, X):
    """R^2 of the OLS fit of y (n,) on X (n, p) with intercept."""
    X1 = np.column_stack([np.ones(len(y)), X])
    coef, *_ = np.linalg.lstsq(X1, y, rcond=None)
    res = y - X1 @ coef
    return 1 - res @ res / ((y - y.mean()) @ (y - y.mean()))


def forward_r2(y, X, steps=3):
    """R^2 after 1..steps forward-selected columns of X (greedy on R^2); returns list of (R^2, column)."""
    chosen, out = [], []
    for _ in range(steps):
        best = max((r2(y, X[:, chosen + [j]]), j) for j in range(X.shape[1]) if j not in chosen)
        chosen.append(best[1])
        out.append(best)
    return out


def threshold(lam, target=0.04):
    """Midpoint between two consecutive price levels with P(lambda > c) closest to target; (c, P)."""
    lv = np.unique(np.round(lam, 6))
    if len(lv) < 2:
        return np.nan, 0.0
    mids = (lv[1:] + lv[:-1]) / 2
    P = np.array([(lam > c).mean() for c in mids])
    i = np.argmin(np.abs(P - target))
    return float(mids[i]), float(P[i])


def select(n):
    t0 = time.perf_counter()
    inp = cn.nyiso_inputs()
    m = cn.base_model(inp)
    case, table, _, loaded = cn.setup()
    sd, R0 = m["sd"], m["R"]
    k = len(sd)
    x = np.random.default_rng(SEED).standard_normal((n, k)) @ np.linalg.cholesky(np.outer(sd, sd) * R0).T
    cache = Cache(table)
    reg = np.concatenate([cache.assign(x[lo:lo + 20000], lo, {}) for lo in range(0, n, 20000)])
    L = np.array(table.lmp)[reg]  # (n, buses) $/MWh
    tot = x.sum(1)
    sub = np.arange(min(n, 20000))  # forward selection on a subsample (99 x 3 fits per bus)
    rows = []
    for bi, bus in enumerate(case.bus_ids):
        lam = L[:, bi]
        sdl = lam.std()
        row = dict(bus=int(bus), mean=lam.mean(), sd=sdl, levels=len(np.unique(np.round(lam, 6))),
                   p_mode=pd.Series(np.round(lam, 6)).value_counts(normalize=True).iloc[0])
        if sdl > 1e-6:
            fr = forward_r2(lam[sub], x[sub], 3)
            row.update(r2_total=r2(lam, tot[:, None]), r2_best1=fr[0][0], best1=int(inp["bus_ids"][fr[0][1]]),
                       r2_best3=fr[2][0], best3=",".join(str(int(inp["bus_ids"][j])) for _, j in fr),
                       r2_all=r2(lam[sub], x[sub]))
            row["c"], row["p_c"] = threshold(lam)
        rows.append(row)
    d = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    d.to_parquet(OUT / "selection.parquet", index=False)
    print(f"{n} samples, {len(cache.t_solve)} OPF solves, {time.perf_counter() - t0:.1f} s")
    return d


def compare():
    rows = []
    for model, tag in RUNS.items():
        d = OUT.parent / "case118_nested" / tag
        run_rc(RUNS, model)
        de, cm = pd.read_parquet(d / "delta.parquet"), pd.read_parquet(d / "compare.parquet")
        al = cm[cm.variant == "all"].set_index("q")
        for _, r_ in de.iterrows():
            bus = int(re.search(r"λ(\d+)", r_.q).group(1))
            a = al.loc[r_.q]
            row = dict(bus=bus, model=model, q=r_.q, stat="E" if r_.q.startswith("E") else "P", group=r_.group,
                       B=r_.B, se_B=r_.se_B, Q0=r_.Q0, se_Q0=a.se_Q0, sigma_Q=r_.sigma_Q)
            if r_.group == "all":
                row.update(sigma_I=a.sigI, se_sigma_I=a.se_sigI, sigma_I_cv=a.sigI_cv, se_sigma_I_cv=a.se_sigI_cv,
                           n_star=a.nstar, n_star_cv=a.nstar_cv, shift=a.EQ - a.Q0,
                           se_shift=np.hypot(a.se_EQ, a.se_Q0))
            rows.append(row)
    t = pd.DataFrame(rows)
    t.to_parquet(OUT / "compare.parquet", index=False)
    write_summary(t)
    return t


CHOSEN = {49: "system (reference)", 10: "system", 75: "system, low variability", 106: "mixed: total load and bus-59 load",
          112: "congestion, nonlinear in loads 112 / 110 / 59", 89: "congestion: load pocket at bus 90",
          103: "congestion: price drops in 3.5% of samples"}


def fmt(v, s=None):
    if not np.isfinite(v):
        return "-"
    a = f"{v:.3g}" if abs(v) < 100 else f"{v:.2f}"
    return a if s is None or not np.isfinite(s) else f"{a} ± {s:.2g}"


def write_summary(t):
    sel = pd.read_parquet(OUT / "selection.parquet").set_index("bus")
    moving = sel[sel.sd > 1e-6]
    L = ["# Three error models across 118-bus prices\n",
         "## 1. Bus selection\n",
         f"θ0 samples of the Gaussian base model (experiments/case118_buses.py select, n = 100,000, seed {SEED}); "
         "each cached price region (LP basis) gives the LMP at every bus. Per bus: price sd ($/MWh), price levels, "
         "R² of λ_i on total load (linear), on the best single bus load and the best 3 (forward selection, first "
         "20,000 samples), and on all 99 loads. "
         f"{len(sel) - len(moving)} of {len(sel)} buses never move. Most moving buses are system-driven: R² on total "
         f"load {moving.r2_total.median():.2f} (median; prices are steps in total load, so a linear R² tops out near "
         "0.7–0.8). Chosen: bus 49 (system reference), two more system buses spanning price sd, and buses whose "
         "price depends on few loads or nonlinearly on them (low R² on total load).\n",
         "| bus | role | price sd | levels | R² total load | R² best load (bus) | R² best 3 (buses) | R² all loads | "
         "c ($/MWh) | P(λ > c) |", "|---|---|---|---|---|---|---|---|---|---|"]
    thr = {int(re.search(r"λ(\d+)>([\d.]+)", q).group(1)): q for q in t.q.unique() if q.startswith("P")}
    for b, role in CHOSEN.items():
        r_ = sel.loc[b]
        q = thr[b]
        P0 = t[(t.q == q) & (t.model == "gauss") & (t.group == "all")].Q0.iloc[0]
        L.append(f"| {b} | {role} | {r_.sd:.2f} | {r_.levels} | {r_.r2_total:.2f} | {r_.r2_best1:.2f} ({int(r_.best1)}) | "
                 f"{r_.r2_best3:.2f} ({r_.best3}) | {r_.r2_all:.2f} | {q.split('>')[1].rstrip(')')} | {P0:.4f} |")
    L += ["\nThresholds sit between two price levels with P(λ > c) near 4% at θ0. Bus 103 has no upper tail (its price "
          "is at the top level 96.5% of the time and drops otherwise), so its event is P(λ103 > 28) ≈ 0.965; its interval "
          "equals that of the 3.5% drop event. At buses 49, 10, 75, 106 and 112 the 4% event is the same set of price "
          "regions (the two highest-load regions), so those P rows share one interval; bus 89's event (3.0%) is one of the "
          "two.\n",
          "## 2. Runs\n",
          "experiments/case118_nested.py, tags " + ", ".join(f"{m} = results/case118_nested/{g}/" for m, g in RUNS.items())
          + "; B = 100 θ draws × R = 1,000, delta run n = 100,000, variants all and bias; seeds in each summary.md "
          "(base 20264000 / 20265000 / 20266000). Parameter-uncertainty sizes, identical for every model: bias Δ_b from nyiso_param_table 'b, zones pooled', "
          "Cov(b) = Δ_b² C; " + delta_text(run_rc(RUNS, "gauss")) + " (run record rc.parquet = cn.grid_reference_changes(): "
          "nyiso_param_table/tracking.parquet, nyiso_spread_tracking hour_pooled, rho_delta); "
          + shape_text(run_rc(RUNS, "skewt")) + ". Base shapes: ν 7.708 (t, skew-t), g 0.0095 "
          "(skew-t).\n",
          "## 3. Per bus\n",
          "Q(θ0) ± se; B corrected (delta method) in total and by group; σ_I nested with the total-bias control "
          "variate; n* = (σ_Q / B)². Flag: t or skew-t differs from Gaussian by more than 2 combined se in Q(θ0) (Q) or "
          "in total B (B).\n",
          "| Q | model | Q(θ0) | B total | bias | spread | ρ | tail | skew | σ_I CV | n* | flag |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for b in CHOSEN:
        for q in [f"E[λ{b}]", thr[b]]:
            g0 = t[(t.q == q) & (t.model == "gauss")].set_index("group")
            for model in RUNS:
                d = t[(t.q == q) & (t.model == model)].set_index("group")
                a = d.loc["all"]
                flag = []
                if model != "gauss":
                    ga = g0.loc["all"]
                    if abs(a.Q0 - ga.Q0) > 2 * np.hypot(a.se_Q0, ga.se_Q0):
                        flag.append("Q")
                    if abs(a.B - ga.B) > 2 * np.hypot(a.se_B, ga.se_B):
                        flag.append("B")
                grp = [fmt(d.B[g]) if g in d.index else "-" for g in ("bias", "spread", "rho", "tail", "skew")]
                L.append(f"| {q} | {model} | {fmt(a.Q0, a.se_Q0)} | {fmt(a.B, a.se_B)} | " + " | ".join(grp)
                         + f" | {fmt(a.sigma_I_cv, a.se_sigma_I_cv)} | {a.n_star:.0f} | {' '.join(flag)} |")
    L += ["\n## Files\n", "`selection.parquet`: every bus's diagnostics. `compare.parquet`: tidy per bus, model, q and "
          "group: B, se_B, Q0, se_Q0, sigma_Q; for group all also sigma_I (plain and CV) ± se, n_star, n_star_cv, mean "
          "shift ± se.\n"]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


def allbus():
    """Tidy all-bus table over the three models and a short summary of distributions and model differences."""
    rows = []
    for model, tag in ALLBUS.items():
        d = OUT.parent / "case118_nested" / tag
        run_rc(ALLBUS, model)
        de, cm = pd.read_parquet(d / "delta.parquet"), pd.read_parquet(d / "compare.parquet")
        ev = pd.read_parquet(d / "events.parquet").set_index("q")
        al = cm[cm.variant == "all"].set_index("q")
        for _, r_ in de[de.group.isin(["bias", "spread", "rho", "tail", "skew", "all"])].iterrows():
            kind = "E" if r_.q.startswith("E") else "P"
            buses = re.search(r"λ(\d+)", r_.q).group(1) if kind == "E" else ev.buses[r_.q]
            row = dict(model=model, kind=kind, q=r_.q, buses=buses, group=r_.group, B=r_.B, se_B=r_.se_B)
            if r_.group == "all":
                a = al.loc[r_.q]
                ratio = a.sigI_cv / a.B
                row.update(Q0=a.Q0, se_Q0=a.se_Q0, sigma_Q=a.sigma_Q, sigma_I=a.sigI, se_sigma_I=a.se_sigI,
                           sigma_I_cv=a.sigI_cv, se_sigma_I_cv=a.se_sigI_cv, ratio=ratio,
                           se_ratio=ratio * np.hypot(a.se_sigI_cv / a.sigI_cv, a.se_B / a.B),
                           n_star=a.nstar, n_star_cv=a.nstar_cv, shift=a.EQ - a.Q0,
                           se_shift=np.hypot(a.se_EQ, a.se_Q0))
            rows.append(row)
    t = pd.DataFrame(rows)
    OUT_ALL.mkdir(parents=True, exist_ok=True)
    t.to_parquet(OUT_ALL / "allbus.parquet", index=False)
    a = t[t.group == "all"].copy()
    a["z_ratio"] = (a.ratio - 1) / a.se_ratio
    L = ["# Delta-method interval against nested sampling at every 118-bus price, three error models\n",
         "Runs (experiments/case118_nested.py --buses all, B = 1000 θ draws × R = 1,000, delta run n = 100,000, variants "
         "all and bias): " + ", ".join(f"{m} results/case118_nested/{g}/" for m, g in ALLBUS.items()) + "; base seeds "
         "20268000 / 20269000 / 20270000 (all seeds in each summary.md). Δ: " + delta_text(run_rc(ALLBUS, "gauss")) + "; t / skew-t also " + shape_text(run_rc(ALLBUS, "skewt")) + " "
         "(sources in each run's summary). Statistics: E[λ_i] at every bus whose price moves at θ0 and P(λ_i > c_i), c_i "
         "between price levels with the rarer side near 4% (the seven earlier thresholds fixed, the rest chosen in the "
         "Gaussian run and reused for t and skew-t); P rows kept once per distinct event (set of price regions, up to "
         "complement), buses sharing it in events.parquet. σ_I with the total-bias control variate; ratio = σ_I / B "
         "(B corrected); n* = (σ_Q / B)². Prices in $/MWh.\n"]
    g = a[a.model == "gauss"]
    L.append(f"Moving buses: {int((g.kind == 'E').sum())} of 118; distinct P events (Gaussian): {int((g.kind == 'P').sum())}.\n")
    L += ["## Distribution over statistics\n",
          "| model | kind | count | σ_I/B 5% / 25% / 50% / 75% / 95% | median se | |z| > 2 / > 3 | n* 5% / 50% / 95% | "
          "max n* |", "|---|---|---|---|---|---|---|---|"]
    for (model, kind), d in a.groupby(["model", "kind"], sort=False):
        qr = np.nanpercentile(d.ratio, [5, 25, 50, 75, 95])
        qn = np.nanpercentile(d.n_star, [5, 50, 95])
        L.append(f"| {model} | {kind} | {len(d)} | " + " / ".join(f"{v:.3f}" for v in qr) + f" | {np.nanmedian(d.se_ratio):.3f} | "
                 f"{int((d.z_ratio.abs() > 2).sum())} / {int((d.z_ratio.abs() > 3).sum())} | "
                 + " / ".join(f"{v:.0f}" for v in qn) + f" | {d.n_star.max():.0f} ({d.loc[d.n_star.idxmax(), 'q']}) |")
    L += ["\n## Extremes (Gaussian): largest and smallest σ_I/B by z\n", "| Q | buses | Q(θ0) | B | σ_I CV | σ_I/B | z | n* |",
          "|---|---|---|---|---|---|---|---|"]
    for _, r_ in pd.concat([g.assign(z=(g.ratio - 1) / g.se_ratio).nlargest(6, "z"),
                            g.assign(z=(g.ratio - 1) / g.se_ratio).nsmallest(3, "z")]).iterrows():
        bl = r_.buses if len(r_.buses) < 30 else f"{len(r_.buses.split(','))} buses"
        L.append(f"| {r_.q} | {bl} | {fmt(r_.Q0)} | {fmt(r_.B, r_.se_B)} | {fmt(r_.sigma_I_cv, r_.se_sigma_I_cv)} | "
                 f"{r_.ratio:.3f} ± {r_.se_ratio:.3f} | {r_.z:+.1f} | {r_.n_star:.0f} |")
    # model differences, statistic by statistic (P rows matched by name; unmatched rows dropped)
    L += ["\n## t and skew-t against Gaussian\n",
          "z = difference / combined se (independent seeds). Counts of |z| > 2 and > 3; statistics are strongly correlated "
          "across buses (most share one price structure), so the counts are not independent tests. Congestion buses: "
          + ", ".join(str(b) for b in sorted(CONGESTION)) + ".\n",
          "| model | quantity | kind | matched | median difference | |z| > 2 / > 3 | congestion buses |z| > 2 | largest |z| |",
          "|---|---|---|---|---|---|---|---|"]
    gi = g.set_index("q")
    for model in ("t", "skewt"):
        m_ = a[a.model == model].set_index("q")
        common = m_.index.intersection(gi.index)
        for qty, se_col, rel in (("Q0", "se_Q0", False), ("ratio", "se_ratio", False), ("B", "se_B", True)):
            for kind in ("E", "P"):
                idx = [q for q in common if gi.kind[q] == kind]
                if not idx:
                    continue
                diff = m_.loc[idx, qty] - gi.loc[idx, qty]
                z = diff / np.hypot(m_.loc[idx, se_col], gi.loc[idx, se_col])
                med = np.median(diff / gi.loc[idx, qty]) if rel else np.median(diff)
                cong = [q for q in idx if any(int(b) in CONGESTION for b in gi.buses[q].split(","))]
                zi = z.abs().idxmax()
                L.append(f"| {model} | {qty}{' (relative)' if rel else ''} | {kind} | {len(idx)} | {med:+.4g} | "
                         f"{int((z.abs() > 2).sum())} / {int((z.abs() > 3).sum())} | {int((z[cong].abs() > 2).sum())} of {len(cong)} | "
                         f"{zi} {z[zi]:+.1f} |")
    tg = t[(t.group.isin(["tail", "skew"]))]
    if len(tg):
        tot = t[t.group == "all"].set_index(["model", "q"]).B
        share = tg.assign(share=[(r_.B / tot[(r_.model, r_.q)]) ** 2 for _, r_ in tg.iterrows()])
        L += ["\n## Tail and skew intervals\n", "| model | group | median B² share | max B² share (statistic) |", "|---|---|---|---|"]
        for (model, grp), d in share.groupby(["model", "group"], sort=False):
            L.append(f"| {model} | {grp} | {d.share.median():.4f} | {d.share.max():.4f} ({d.loc[d.share.idxmax(), 'q']}) |")
    L += shedding_lines(*shedding())
    L += ["\n## Files\n", "`allbus.parquet`: model, kind (E / P), q, buses (the bus, or the buses sharing a P event), "
          "group (bias, spread, rho, tail, skew, all), B, se_B; for group all also Q0, se_Q0, sigma_Q, sigma_I (plain and "
          "CV) ± se, ratio = sigma_I_cv / B ± se, n_star, n_star_cv, mean shift ± se. Every bus's price in every sample: "
          "each run's regions.parquet (region → LMP at all 118 buses) with delta_samples.parquet and "
          "nested_samples.parquet (region ids). `shedding_summary.parquet`, `shedding_buses.parquet`, "
          "`shedding_effect.parquet`: the load-shedding counts and effects above.\n"]
    (OUT_ALL / "summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


VOLL = 1000.0  # $/MWh, load-shedding price (lmpsens.matpower.from_matpower)


def run_rc(runs, model):
    """Parameter model recorded in the run folder of `model` (cn.load_run_rc: raises if missing or not the current model)."""
    return cn.load_run_rc(OUT.parent / "case118_nested" / runs[model], model)


def shape_text(rc):
    """Tail and skew Delta and r of a t / skew-t record, as prose."""
    return (f"tail Δ(1/ν) {rc['delta']['tail']:.4f}, r {rc['r']['tail']:.2f}, skew Δg {rc['delta']['skew']:.4f}, "
            f"r {rc['r']['skew']:.2f} (nyiso_shape_tracking; t and skew-t only)")


def delta_text(rc):
    """Delta sizes of a run's recorded parameter model rc (case118_nested rc.parquet), as prose."""
    return (f"bias Δ_b {rc['delta']['bias']:.3f} (Cov ∝ C), spread Δ_s {rc['delta']['spread']:.3f} on log s, r {rc['r']['spread']:.3f}, "
            f"ρ Fisher z Δ_z {rc['delta']['rho']:.3f} scaled by a_i a_j, between-pair {rc['r']['rho']:.2f}")


def shedding():
    """Samples at the load-shedding price in the all-bus runs, from each run's regions.parquet (region -> LMP at every
    bus) and the saved region ids (delta_samples, nested_samples); no OPF solves. A sample counts at bus i if
    lambda_i >= VOLL - 1. Per model: samples and draws affected (delta run; nested variants), samples per bus, the
    per-sample rate (Poisson se, and a draw-cluster se for nested), the highest non-VOLL prices, and for E[lambda_i] at
    affected buses the nested sigma_I (plain and with the total-bias control variate) with and without those samples.
    Returns (summary rows, per-bus rows, effect rows) as DataFrames; writes shedding_*.parquet."""
    inp = cn.nyiso_inputs()
    m = cn.base_model(inp)
    srows, brows, erows = [], [], []
    for model, tag in ALLBUS.items():
        d = OUT.parent / "case118_nested" / tag
        Vt = cn.total_bias_var(m, run_rc(ALLBUS, model))
        rg = pd.read_parquet(d / "regions.parquet").set_index("region")
        L = rg.filter(like="lmp_")
        buses = np.array([int(c[4:]) for c in L.columns])
        voll_reg = L.to_numpy() >= VOLL - 1  # (regions, buses)
        ds, ns = pd.read_parquet(d / "delta_samples.parquet"), pd.read_parquet(d / "nested_samples.parquet")
        draws = pd.read_parquet(d / "draws.parquet")
        cm = pd.read_parquet(d / "compare.parquet")
        sets = [("delta", ds, None)] + [(f"nested {v}", ns[ns.variant == v], v) for v in ns.variant.unique()]
        for name, s, var in sets:
            hit = voll_reg[s.region.to_numpy()]  # (samples, buses)
            anyhit = hit.any(1)
            N, k_ = len(s), int(anyhit.sum())
            row = dict(model=model, set=name, samples=N, voll_samples=k_, rate=k_ / N, se_poisson=np.sqrt(k_) / N)
            if var is not None:
                per_draw = pd.Series(anyhit).groupby(s.draw.to_numpy()).sum()
                Bn = per_draw.size
                row.update(draws=Bn, voll_draws=int((per_draw > 0).sum()),
                           se_cluster=per_draw.std(ddof=1) * np.sqrt(Bn) / N)
            lam = L.to_numpy()[s.region.to_numpy()]
            nonv = np.where(lam >= VOLL - 1, -np.inf, lam)
            j = np.unravel_index(np.argmax(nonv), nonv.shape)
            row.update(max_non_voll=float(nonv[j]), max_non_voll_bus=int(buses[j[1]]),
                       buses=",".join(str(b) for b in buses[hit.any(0)]))
            srows.append(row)
            for bi in np.flatnonzero(hit.any(0)):
                brows.append(dict(model=model, set=name, bus=int(buses[bi]), voll_samples=int(hit[:, bi].sum()),
                                  voll_draws=int(s.draw[hit[:, bi]].nunique()) if var is not None else np.nan))
            if var is None:
                continue
            # effect on E[lambda_i] at the affected buses: nested sigma_I with and without the VOLL samples at bus i
            dr = draws[draws.variant == var].sort_values("draw")
            tb = dr.total_bias.to_numpy()
            R_ = s.groupby("draw").size().iloc[0]
            for bi in np.flatnonzero(hit.any(0)):
                b = int(buses[bi])
                q = f"E[λ{b}]"
                c_ = cm[(cm.variant == var) & (cm.q == q)]
                if not len(c_):
                    continue
                x = lam[:, bi]
                keep = ~hit[:, bi]
                g = pd.DataFrame({"draw": s.draw.to_numpy(), "x": x, "keep": keep})
                full = g.groupby("draw").x.agg(["mean", "var"])
                kept = g[g.keep].groupby("draw").x.agg(["mean", "var"]).reindex(full.index)
                out = {}
                for lab, st in (("with", full), ("without", kept)):
                    Qb, s2 = st["mean"].to_numpy()[:, None], st["var"].to_numpy()[:, None]
                    v, se, sig, se_sig = lnest.nested_variance(Qb, s2, R_)
                    cv = lnest.nested_cv(Qb, s2, R_, tb, Vt, np.random.default_rng(SEED + 7))
                    out[lab] = (sig[0], se_sig[0], cv[2][0], cv[3][0], float(Qb.mean()))
                B = float(c_.B.iloc[0])
                erows.append(dict(model=model, variant=var, q=q, B=B, voll_samples=int(hit[:, bi].sum()),
                                  EQ_with=out["with"][4], EQ_without=out["without"][4],
                                  sigI_with=out["with"][0], se_with=out["with"][1], sigI_cv_with=out["with"][2],
                                  se_cv_with=out["with"][3], sigI_without=out["without"][0], se_without=out["without"][1],
                                  sigI_cv_without=out["without"][2], se_cv_without=out["without"][3]))
    S, Bt, E = pd.DataFrame(srows), pd.DataFrame(brows), pd.DataFrame(erows)
    for nm, df in (("summary", S), ("buses", Bt), ("effect", E)):
        df.to_parquet(OUT_ALL / f"shedding_{nm}.parquet", index=False)
    return S, Bt, E


def shedding_lines(S, Bt, E):
    """The 'Load shedding' section of results/case118_allbus/summary.md."""
    L = ["\n## Load shedding\n",
         f"Samples whose price reaches the load-shedding value (VOLL {VOLL:.0f} $/MWh) at some bus, counted from each run's "
         "regions.parquet and the saved region ids (experiments/case118_buses.py `shedding`; no OPF solves). Rate per "
         "sample with a Poisson se and, for nested runs, a se from the spread of per-draw counts (draws as clusters). "
         "Highest price below VOLL in the same samples for context.\n",
         "| model | set | samples | at VOLL | draws with any (of) | rate ± se (Poisson / draw clusters) | buses at VOLL | "
         "highest other price (bus) |", "|---|---|---|---|---|---|---|---|"]
    for _, r_ in S.iterrows():
        dr = f"{int(r_.voll_draws)} ({int(r_.draws)})" if np.isfinite(r_.get("draws", np.nan)) else "-"
        rate = (f"{r_.rate:.2g} ± {r_.se_poisson:.1g}" + (f" / {r_.se_cluster:.1g}" if np.isfinite(r_.get("se_cluster", np.nan))
                                                         else "")) if r_.voll_samples else "0"
        L.append(f"| {r_.model} | {r_.set} | {int(r_.samples):,} | {int(r_.voll_samples)} | {dr} | {rate} | "
                 f"{r_.buses or '-'} | {r_.max_non_voll:.1f} ({int(r_.max_non_voll_bus)}) |")
    if len(Bt):
        L += ["\nSamples (draws) at VOLL per bus:\n", "| model | set | " + " | ".join(["bus: samples (draws)"]) + " |", "|---|---|---|"]
        for (model, st), d in Bt.groupby(["model", "set"], sort=False):
            L.append(f"| {model} | {st} | " + ", ".join(
                f"{int(r_.bus)}: {int(r_.voll_samples)}" + (f" ({int(r_.voll_draws)})" if np.isfinite(r_.voll_draws) else "")
                for _, r_ in d.sort_values("voll_samples", ascending=False).iterrows()) + " |")
    if len(E):
        L += ["\nEffect on E[λ_i] at the affected buses (nested runs): mean over draws of Q̄_b with and without the VOLL "
              "samples at that bus, and σ_I (plain / with the total-bias control variate) with and without them, against "
              "the delta-method B (whose θ0 samples rarely or never contain VOLL).\n",
              "| model | variant | Q | VOLL samples | E_θ[Q] with / without | B | σ_I with | σ_I without | σ_I CV with | "
              "σ_I CV without |", "|---|---|---|---|---|---|---|---|---|---|"]
        for _, r_ in E.iterrows():
            L.append(f"| {r_.model} | {r_.variant} | {r_.q} | {r_.voll_samples} | {r_.EQ_with:.3f} / {r_.EQ_without:.3f} | "
                     f"{r_.B:.4g} | {r_.sigI_with:.4g} ± {r_.se_with:.2g} | {r_.sigI_without:.4g} ± {r_.se_without:.2g} | "
                     f"{r_.sigI_cv_with:.4g} ± {r_.se_cv_with:.2g} | {r_.sigI_cv_without:.4g} ± {r_.se_cv_without:.2g} |")
    tot = S[S.set != "delta"].groupby("model")[["voll_samples", "samples"]].sum()
    L.append("\nThese are a few dozen events in 2 million nested samples per heavy-tailed model (none under the Gaussian): "
             "the rate, about " + ", ".join(f"{m_} {r_.voll_samples / r_.samples:.1g}" for m_, r_ in tot.iterrows())
             + " per sample, is too rare to estimate well from these samples, and which buses shed depends on a handful "
             "of draws. A shedding probability or its sensitivity would need targeted sampling (e.g. importance sampling "
             "toward the shedding regions), not more plain draws.")
    return L


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("mode", choices=("select", "compare", "allbus"))
    ap.add_argument("--n", type=int, default=100_000)
    args = ap.parse_args()
    if args.mode == "select":
        d = select(args.n)
        pd.set_option("display.width", 250)
        print(d[d.sd > 1e-6].sort_values("r2_total").to_string(float_format=lambda v: f"{v:.3g}"))
    elif args.mode == "compare":
        print(compare().head())
    else:
        allbus()


if __name__ == "__main__":
    main()
