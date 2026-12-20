"""D0 replacement half-lives and external comparison values."""
from shared.common import PROTEINS, read, require
from shared.kinetics import estimates


def analyze(args):
    reference = args.data / "half_life_reference.csv"
    ref = read(reference, ["reference_h"], ["protein"])
    require(set(ref.protein) <= set(PROTEINS) and (ref.reference_h.dropna() > 0).all(),
            "Check protein names and reference half-lives")
    params, _, _ = estimates(args)
    d = params[params.day == "D0"].sort_values("half_life_h")
    return {"half_lives": d.merge(ref[["protein", "reference_h"]], how="left",
                                    on="protein", validate="one_to_one")}
