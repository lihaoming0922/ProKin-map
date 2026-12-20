"""D14: MRF — beta fit."""
from shared.timecourse import select_curves


def analyze(args):
    return select_curves(args, day="D14", param="beta", metric="MRF")
