"""Complete target-level profiles for the four-dimensional bubble chart."""
from shared.kinetics import MODULES, SYMBOL, estimates


def analyze(args):
    params, _, _ = estimates(args)
    mapping = {p: group for group, proteins in MODULES.items() for p in proteins}
    params = params.assign(module=params.protein.map(mapping))
    return {"parameters": params, "profiles": params.dropna(subset=list(SYMBOL))}
