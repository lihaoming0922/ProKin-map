"""Mean kinetic parameters per module with independent min–max scaling."""
import numpy as np

from shared.kinetics import MODULES, SYMBOL, estimates


def analyze(args):
    params, _, _ = estimates(args)
    tab = params.copy()
    keys = list(SYMBOL)
    mapping = {protein:g for g,members in MODULES.items() for protein in members}
    tab["module"] = tab.protein.map(mapping)
    groups = tab.groupby(["module","day"])[keys]
    means = groups.mean().where(groups.count().eq(groups.size(),axis=0))
    scaled = (means-means.min())/(means.max()-means.min()).replace(0,np.nan)
    return {"parameters": tab, "means": means.reset_index(), "scaled": scaled.reset_index()}
