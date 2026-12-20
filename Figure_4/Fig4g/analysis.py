"""D0 regional abundance and MRF, normalized separately by target."""
from shared.cells import regional
from shared.common import REGIONS


def analyze(args):
    x = regional(args.data)
    d = x[x.day_short == "D0"].groupby("protein")
    out = {}
    for metric in ["fraction", "MRF"]:
        means = d[[r + "_" + metric for r in REGIONS]].mean()
        means.columns = REGIONS
        denom = means.sum(axis=1, min_count=3)
        out[metric] = means.div(denom.where(denom > 0), axis=0).reset_index()
    return out
