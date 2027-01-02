"""Generated source for paper numbers that no other summary holds (no OPF solves). Writes results/paper_numbers/summary.md."""
import numpy as np, pandas as pd, pathlib
from experiments import grid_cases

OUT = pathlib.Path("results/paper_numbers"); OUT.mkdir(parents=True, exist_ok=True)
L = ["# Paper numbers with no other generated source", ""]

L += ["## Grid generation capacity and load (MW)", ""]
for nm, case, fs in [("NY", "ny", 0), ("TX", "texas2k", 6000)]:
    try:
        c, net, _ = grid_cases.load_network(case, "iso", fs)
        load = float(np.sum(c.pd))
        L.append(f"- {nm}: capacity {net.gen_pmax.sum():.1f} MW (fast_start_mw={fs}), case load {load:.1f} MW")
    except Exception as e:
        L.append(f"- {nm}: failed ({e!r})")

L += ["", "## Share of theta0 inner samples with positive reserve price (stepped reserve runs)", ""]
for nm, p in [("NY", "results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso/inner.parquet"),
              ("TX", "results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000/inner.parquet")]:
    d = pd.read_parquet(p); d = d[d.variant == "theta0"]
    L.append(f"- {nm}: {np.mean(d.reserve_price > 1e-9):.4f} ({int((d.reserve_price > 1e-9).sum())} of {len(d)}); raw max LMP {d.lmp.max():.1f} $/MWh")

L += ["", "## Mean reserve price over theta0 inner samples, per grid ($/MWh, model; se from per-sample sd / sqrt(n))", ""]
for nm, p in [("NY", "results/ny_nested/strata_A_ml_inner_tracker_scarcity_iso/inner.parquet"),
              ("TX", "results/texas2k_nested/strata_A_ml_inner_tracker_scarcity_iso_fs6000/inner.parquet")]:
    r = pd.read_parquet(p).query("variant == 'theta0'").reserve_price.to_numpy()
    L.append(f"- {nm}: mean reserve price {r.mean():.2f} +- {r.std(ddof=1) / np.sqrt(len(r)):.2f} $/MWh over {len(r)} samples (model hours 16-19, 0-indexed)")

L += ["", "## NYISO real-time statewide 30-min reserve price (min over zones), Jun-Sep, hours ending 17-20 (data/nyiso_rtasp_30min.parquet)", ""]
_n = pd.read_parquet("data/nyiso_rtasp_30min.parquet")
for lab, sh in [("interval-end stamps (hour ending; 17:00 belongs to HE17)", -5), ("interval-start stamps", 0)]:
    t = _n.time + pd.Timedelta(minutes=sh); k = t.dt.hour.between(16, 19)
    s5 = _n[k].assign(y=t[k].dt.year)
    hm = s5.groupby(t[k].dt.floor("h")).price_nyca.mean().to_frame(); hm["y"] = hm.index.year
    L.append(f"- Convention: {lab}")
    for y, g in [("2024", hm[hm.y == 2024]), ("2025", hm[hm.y == 2025]), ("pooled", hm)]:
        L.append(f"  - hourly mean price, {y}: share of hours >= 40 $/MWh {np.mean(g.price_nyca >= 40):.4f} ({int((g.price_nyca >= 40).sum())} of {len(g)}); mean {g.price_nyca.mean():.2f} $/MWh")
    for y, g in [("2024", s5[s5.y == 2024]), ("2025", s5[s5.y == 2025]), ("pooled", s5)]:
        L.append(f"  - 5-min intervals, {y}: share >= 40 $/MWh {np.mean(g.price_nyca >= 40):.4f}; mean {g.price_nyca.mean():.2f} $/MWh ({len(g)} intervals)")

L += ["", "## Median 1/nu over zones (skew-t ML fit, results/tailfront_fits/zone_fits.parquet)", ""]
z = pd.read_parquet("results/tailfront_fits/zone_fits.parquet")
z = z[z.fam == "skewt"]
for iso, g in z.groupby("dataset"):
    L.append(f"- {iso}: median 1/nu {np.median(1 / (np.exp(g.th2) + 2)):.4f} over {len(g)} zones")

L += ["", "## tab:longrecord: harm_ewma tracker minus static, logscore per hour, paired by test year", ""]
for nm, iso in [("NY", "nyiso"), ("TX", "ercot")]:
    g = pd.read_parquet(f"results/{iso}_forecast_gas/scores.parquet"); g = g[g.variant == "harm_ewma"].set_index("year").logscore
    m = pd.read_parquet(f"results/{iso}_forecast_skill/metrics.parquet"); m = m[m.model == "static"].set_index("year").logscore
    d = (g - m.reindex(g.index)).dropna()
    L.append(f"- {nm}: {d.mean():+.4f} +- {d.std(ddof=1) / np.sqrt(len(d)):.4f} (se of mean over years), better in {(d > 0).sum()} of {len(d)} test years {d.index.min()}-{d.index.max()}")

L += ["", "## Scan solves behind the importance sampling proposal (copied from the is_zone summaries)", "",
      "- NY: 2035 production scan + 5500 zone scan = 7535 (results/ny_is_zone/ml_scarcity_iso/summary.md:34)",
      "- TX: 1838 production scan + 4000 zone scan = 5838 (results/texas2k_is_zone/ml_scarcity_iso_fs6000/summary.md:31)"]

L += ["", "## Tracker mean offset (copied from results/tracker_range/{ny,tx}/summary.md line 7)", "",
      "- max over zones of |mean causal tracker prediction - mean cell bias|, zone sd units: NY 0.13 (MHKVL), TX 0.09 (WEST). A mean offset, not Delta'."]

def _interval_E(path):
    """(Q0, nested mean, nested sd) of the E row of a cap_sweep interval_cap<c>.md table (written by moderate_cap_stats.interval_md)."""
    for ln in pathlib.Path(path).read_text().splitlines():
        if ln.startswith("| E |"):
            c = [x.split("±")[0].strip() for x in ln.strip("|").split("|")]
            return float(c[1]), float(c[2]), float(c[5])
    raise ValueError(path)


def _shift(d, cap):
    """'mean - Q0 ± se' string of the cap row of d/summary.md (cap_sweep table, full precision)."""
    for ln in (pathlib.Path(d) / "summary.md").read_text().splitlines():
        c = [x.strip() for x in ln.strip("|").split("|")]
        if ln.startswith("|") and c[0] == str(cap):
            return c[4]
    raise ValueError(d)


CAPS = {"NY": ("results/cap_sweep/ny_strata_A_ml_inner_tracker_scarcity_iso", "interval_cap{}.md", (1000, 2000)),
        "TX 7293": ("results/cap_sweep/texas2k_strata_A_ml_inner_tracker_scarcity_iso_fs6000", "interval_cap{}.md", (1000, 5000)),
        "TX 7049": ("results/cap_sweep/texas2k_strata_A_ml_inner_tracker_scarcity_iso_fs6000_bus7049", "interval_cap{}.md", (1000, 5000))}
L += ["", "## Price cap comparison, E[min(lambda, cap)] (sec:robust, Price Cap): cap 1000 vs VOLL (NY 2000, TX 5000)", "",
      "Q0, nested mean and nested sd (deconvolved) from results/cap_sweep/*/interval_cap<c>.md (no solves); relative sd = nested sd / Q0; shift = nested mean - Q0 "
      "(taken from the cap_sweep summary.md at full precision).", "",
      "| bus | cap | Q0 | nested mean | nested sd | relative sd (%) | nested mean - Q0 ± se (cap_sweep summary.md) |", "|---|---|---|---|---|---|---|"]
for nm, (d, f, caps) in CAPS.items():
    for cap in caps:
        q0, mu, sd = _interval_E(f"{d}/{f.format(cap)}")
        L.append(f"| {nm} | {cap} | {q0:.2f} | {mu:.2f} | {sd:.3f} | {100 * sd / q0:.1f} | {_shift(d, cap)} |")

L += ["", "## Spread of E[min(lambda, 1000)] over the three error families vs the nested sd (sec:family)", "",
      "Per bus: the family estimates at theta0 are the arm means of E[min(lmp, 1000)] over the 100000 paired samples of each arm (skewt, jsu, nig; "
      "family_paired.aggregate with voll = 1000, saved samples.parquet, no solves). Spread columns: sd over the 3 arm means (ddof = 1 and ddof = 0) and max - min. "
      "Ratio = spread / nested sd (deconvolved sd of E over parameter draws, results/nstar_*/nstar_<case>_cap1000.parquet). $/MWh.", "",
      "| bus | arm means (skewt, jsu, nig) | nested sd | sd ddof1 / nested | sd ddof0 / nested | (max-min) / nested |", "|---|---|---|---|---|---|"]
from experiments import family_paired as fp
FAM = {"NY": ("ny", "results/ny_family_paired_scarcity_iso", "results/nstar_ny_strata_A_ml_inner_tracker_scarcity_iso/nstar_ny_cap1000.parquet"),
       "TX": ("texas2k", "results/texas2k_family_paired_scarcity_iso_fs6000", "results/nstar_texas2k_strata_A_ml_inner_tracker_scarcity_iso_fs6000/nstar_texas2k_cap1000.parquet")}
rng_ = {}
for nm, (case, d, ns) in FAM.items():
    df = pd.read_parquet(f"{d}/samples.parquet")
    buses = list(fp.BUSES[case])
    thr = fp.read_thresholds(pd.read_parquet(f"{d}/thresholds.parquet"))
    names, means, se, _ = fp.aggregate(df, buses, thr, voll=1000.0)
    nes = pd.read_parquet(ns)
    r = []
    for b in buses:
        a = means[:, names.index(f"E[λ{b}]")]
        sdn = float(nes[(nes.bus == b) & (nes.quantity == f"E[λ{b}]")].sd_nested.iloc[0])
        r.append((np.std(a, ddof=1) / sdn, np.std(a) / sdn, np.ptp(a) / sdn))
        L.append(f"| {nm} {b} | {', '.join(f'{x:.2f}' for x in a)} | {sdn:.2f} | {r[-1][0]:.4f} | {r[-1][1]:.4f} | {r[-1][2]:.4f} |")
    r = np.array(r)
    L.append(f"| {nm} range over buses | | | {r[:, 0].min():.4f} to {r[:, 0].max():.4f} | {r[:, 1].min():.4f} to {r[:, 1].max():.4f} | {r[:, 2].min():.4f} to {r[:, 2].max():.4f} |")
(OUT / "summary.md").write_text("\n".join(L) + "\n")
print("\n".join(L))
