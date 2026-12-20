"""Protein state (20) on the state embedding."""
from shared.embedding import extract


def analyze(args):
    return extract(args, kind="state", feature=None)
