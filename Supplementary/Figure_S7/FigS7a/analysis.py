"""NEW regional allocation by stage."""
from shared.allocation import FRACTIONS, compare_regions
from shared.common import ID, read


def analyze(args):
    path = args.data / "region3_NEW_OLD_protein.csv.gz"
    age = read(path, ["age_total_reads", *FRACTIONS], ID + ["protein", "age"])
    return compare_regions(age[age.age == "NEW"], "age_total_reads")
