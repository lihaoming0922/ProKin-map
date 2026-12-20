"""D0 abundance and metabolic replacement fraction."""
from shared.cells import normalized, whole


def baseline(directory):
    cells = whole(directory / "baseline_4h.csv", baseline_only=True)
    d0 = normalized(cells)
    return (d0.groupby("protein", as_index=False)
            .agg(relative=("relative", "median"), MRF=("MRF", "mean"),
                 n_abundance=("relative", "count"), n_MRF=("MRF", "count"))
            .sort_values("relative", ascending=False))


def analyze(args):
    return {"baseline": baseline(args.data)}
