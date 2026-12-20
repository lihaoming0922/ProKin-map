"""D14: NEW nuclear fraction — lambda fit."""
from shared.timecourse import select_curves


def analyze(args):
    return select_curves(args, day="D14", param="lambda", metric="nuclear")
