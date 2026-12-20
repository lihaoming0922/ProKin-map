from shared.common import KEY
from shared.violins import violins


def plot(tables):
    metrics = {"log2_relative": "log₂(protein / β-actin)", "MRF": "MRF"}
    return violins(tables, metrics, KEY[:6])
