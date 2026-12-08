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
