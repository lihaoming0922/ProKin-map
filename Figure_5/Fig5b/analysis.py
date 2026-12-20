"""Stage comparisons of β-actin-normalized abundance and MRF."""
from shared.cells import distribution, normalized, whole


def analyze(args):
    x = whole(args.data / "differentiation_4h.csv")
    return distribution(normalized(x), ["log2_relative", "MRF"])
