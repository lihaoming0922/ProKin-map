"""Median thresholds across D0 targets."""
from Figure_4.Fig4b.analysis import baseline
from shared.common import require


def analyze(args):
    a = baseline(args.data).dropna(subset=["relative", "MRF"])
    require(len(a) == 10, "Missing target estimates")
    medians = a[["relative", "MRF"]].median()
    a["high_abundance"] = a.relative >= medians.relative
    a["high_MRF"] = a.MRF >= medians.MRF
    return {"baseline": a, "thresholds": medians.to_frame().T}
