"""Unscaled regional MRF across D0 cells."""
from shared.cells import regional
from shared.common import REGIONS


def analyze(args):
    x = regional(args.data)
    d = x[x.day_short == "D0"].groupby("protein")[[r + "_MRF" for r in REGIONS]]
    out = {}
    for name in ("mean", "std", "count"):
        tab = d.agg(name)
        tab.columns = REGIONS
        out[name] = tab.reset_index()
    return out
