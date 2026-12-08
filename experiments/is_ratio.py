"""Variance ratio of skew-t importance sampling (IS) to plain Monte Carlo for P(shed), from saved samples.

No OPF solves: reads results/<case>_is_prod/samples.parquet (runs 'plain skewt', 'IS skewt'; columns log_w, shed_mw).
The ratio is var(plain mean) / var(IS mean) at equal sample (= OPF solve) counts N: first N samples of each run.
Plain variance p(1-p) uses all plain samples; se by delta method (plain) and bootstrap (IS), seed 20262201.
The IS budget also counts the forecast-scan solves.

Rerun this after every regeneration of the is_prod summary.md (grid_cases.is_main overwrites it).
Run:  uv run python experiments/is_ratio.py --case ny texas2k   (appends/replaces the section in summary.md)
"""
import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SECTION = "## Variance ratio, IS vs plain (equal solves)"
SEED = 20262201


def shed_indicator(s, run, n=None):
    """(n,) z = w 1{shed > 1e-6 MW} for IS (w = exp(log_w)), 1{shed} for plain, from the first n samples of `run`."""
    x = s[s.run == run]
    x = x.iloc[:n] if n else x
    return (np.exp(x.log_w.to_numpy()) if run.startswith("IS") else 1.0) * (x.shed_mw.to_numpy() > 1e-6)


def variance_ratio(zp_all, zi, B=1000, seed=SEED, chunk=50):
    """Per-sample variance ratio v_plain / v_IS and its se.
    v_plain = p (1 - p) with p = mean of the (M,) plain indicators zp_all (all plain samples; more precise than a prefix);
    v_IS = sample variance of the (N,) iid IS values zi. se = ratio sqrt(rel_var(v_plain) + rel_var(v_IS)):
    delta method for v_plain (p_hat has var p (1 - p) / M), bootstrap (B resamples of zi, in chunks) for v_IS.
    Returns (ratio, se)."""
    p, M = zp_all.mean(), len(zp_all)
    rel_p = (1 - 2 * p) ** 2 / (1 - p) / (p * M)
    rng = np.random.default_rng(seed)
    vb = np.concatenate([zi[rng.integers(0, len(zi), (min(chunk, B - k), len(zi)))].var(axis=1, ddof=1)
                         for k in range(0, B, chunk)])
    vi = zi.var(ddof=1)
    ratio = p * (1 - p) / vi
    return ratio, ratio * np.sqrt(rel_p + vb.var(ddof=1) / vi**2)


def scan_solves(path):
    """Total forecast-scan solves (single-bus, common shift, conditional scan) printed in summary.md."""
    return int(re.search(r"Scan solves total (\d+)", Path(path).read_text()).group(1))


def ratio_section(d, n=100_000):
    """Markdown section for results dir d: P(shed) of plain (all M) and IS (first n), variance ratios per sampling solve
    and per total solve (IS budget n + scan solves; plain n solves)."""
    s = pd.read_parquet(d / "samples.parquet", columns=["run", "log_w", "shed_mw"])
    zp, zi = shed_indicator(s, "plain skewt"), shed_indicator(s, "IS skewt", n)
    r, se = variance_ratio(zp, zi)
    sc = scan_solves(d / "summary.md")
    f = n / (n + sc)
    return (f"{SECTION}\n\nPlain skewt: P(shed) = {zp.mean():.3g} ± {zp.std(ddof=1) / np.sqrt(len(zp)):.2g} from all M = {len(zp)} plain "
            f"samples ({int(zp.sum())} hits). IS skewt: P(shed) = {zi.mean():.3g} ± {zi.std(ddof=1) / np.sqrt(n):.2g} from the first "
            f"N = {n} IS samples (one OPF solve each). Per-sample variances: plain p(1 - p) with p from the M samples, IS the sample "
            f"variance of w 1(shed).\n\n"
            f"- Sampling-only ratio var(plain mean) / var(IS mean) at equal samples = solves: {r:.1f} ± {se:.1f}.\n"
            f"- Scan included: the IS budget is N + {sc} forecast-scan solves = {n + sc}; at equal total solves the ratio is "
            f"{r * f:.1f} ± {se * f:.1f}, so IS needs about 1/{r * f:.0f} of the plain solves for the same se.\n"
            f"- se: delta method for the plain variance (p from M samples) plus bootstrap of the IS variance "
            f"(B = 1000, seed {SEED}), added in relative variance.\n")


def write_ratio(case, n=100_000):
    """Replace (or append) the ratio section of results/<case>_is_prod/summary.md; later '## ' sections are kept."""
    d = ROOT / "results" / f"{case}_is_prod"
    text = (d / "summary.md").read_text()
    head, _, rest = text.partition(SECTION)
    tail = "\n## " + rest.split("\n## ", 1)[1] if "\n## " in rest else ""
    sec = ratio_section(d, n)
    (d / "summary.md").write_text(head.rstrip("\n") + "\n\n" + sec + tail)
    return sec


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", nargs="+", default=["ny", "texas2k"])
    ap.add_argument("--n", type=int, default=100_000)
    a = ap.parse_args()
    for c in a.case:
        print(c, write_ratio(c, a.n))
