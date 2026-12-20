"""D14: NEW / 1,000 µm³ — alpha fit."""
from shared.timecourse import select_curves


def analyze(args):
    return select_curves(args, day="D14", param="alpha", metric="concentration")
