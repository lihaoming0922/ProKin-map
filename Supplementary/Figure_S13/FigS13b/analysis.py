"""Cytoplasmic DR (10) on the spatial embedding."""
from shared.embedding import extract


def analyze(args):
    return extract(args, kind="spatial", feature=None)
