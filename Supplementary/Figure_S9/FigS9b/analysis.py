"""D7: NEW / 1,000 µm³ — alpha fit."""
from shared.timecourse import select_curves


def analyze(args):
    return select_curves(args, day="D7", param="alpha", metric="concentration")
