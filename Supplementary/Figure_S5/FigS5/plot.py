import matplotlib.pyplot as plt

from shared.stacked import stacked


def plot(tables):
    fig, ax = plt.subplots(figsize=(7, 4), layout="constrained")
    stacked(ax, tables["mean"], "Compartment MRF", tables["std"])
    ax.legend(frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(.5, 1))
    return fig
