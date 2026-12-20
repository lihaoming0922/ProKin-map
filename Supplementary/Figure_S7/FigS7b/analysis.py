"""TOTAL regional allocation by stage."""
from shared.allocation import FRACTIONS, compare_regions
from shared.common import ID, read


def analyze(args):
    path = args.data / "region3_total_protein.csv.gz"
    total = read(path, ["total_reads", *FRACTIONS], ID + ["protein"])
    return compare_regions(total, "total_reads")
