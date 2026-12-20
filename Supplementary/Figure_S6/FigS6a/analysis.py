"""Single-cell MRF across three stages."""
from shared.cells import distribution, whole


def analyze(args):
    x = whole(args.data / "single_cell_actin_norm_abundance_MRF_long.csv")
    return distribution(x, ["MRF"])
