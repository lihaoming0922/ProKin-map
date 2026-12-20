"""Mean within-cell MRF for each compartment and stage."""
import pandas as pd

from shared.cells import regional
from shared.common import DAYS, REGIONS


def analyze(args):
    x = regional(args.data)
    grouped = x.groupby(["day_short", "protein"])[[r + "_MRF" for r in REGIONS]]
    rows = [(day, r) for day in DAYS for r in reversed(REGIONS)]
    tables = {}
    for name in ("mean", "count"):
        summary = grouped.agg(name)
        matrix = pd.DataFrame([summary.loc[day, r + "_MRF"] for day, r in rows],
                              index=[f"{day}  {r}" for day, r in rows])
        tables[name] = matrix.rename_axis("stage_region").reset_index()
    return tables
