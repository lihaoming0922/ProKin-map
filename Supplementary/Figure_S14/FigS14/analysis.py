"""Peripheral fraction on the joint embedding."""
from shared.embedding import extract


def analyze(args):
    return extract(args, kind="joint", feature='periphery_fraction')
