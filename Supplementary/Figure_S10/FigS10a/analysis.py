"""D0: MRF — beta fit."""
from shared.timecourse import select_curves


def analyze(args):
    return select_curves(args, day="D0", param="beta", metric="MRF")
