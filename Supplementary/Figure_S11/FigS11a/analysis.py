"""D0: Mean cytoplasmic DR — gamma fit."""
from shared.timecourse import select_curves


def analyze(args):
    return select_curves(args, day="D0", param="gamma", metric="cytoDR")
