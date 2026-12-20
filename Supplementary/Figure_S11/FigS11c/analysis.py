"""D14: Mean cytoplasmic DR — gamma fit."""
from shared.timecourse import select_curves


def analyze(args):
    return select_curves(args, day="D14", param="gamma", metric="cytoDR")
