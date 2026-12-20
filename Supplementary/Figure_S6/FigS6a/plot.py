from shared.common import KEY
from shared.violins import violins


def plot(tables):
    return violins(tables, {"MRF": "New-protein fraction"}, KEY)
