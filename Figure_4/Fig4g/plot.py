import matplotlib.pyplot as plt

from shared.stacked import stacked


def plot(tables):
    fig, axes = plt.subplots(2, 1, figsize=(7, 6), sharex=True, layout="constrained")
    stacked(axes[0], tables["fraction"], "Total allocation")
    stacked(axes[1], tables["MRF"], "Normalized MRF")
    axes[0].legend(loc="lower center", bbox_to_anchor=(.5, 1), ncol=3, frameon=False)
    return fig
