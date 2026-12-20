import numpy as np

from .common import REGIONS, LABEL, FILL


def stacked(ax, table, title, errors=None):
    matrix = table.set_index("protein")
    base = np.zeros(len(matrix))
    for region, color in zip(REGIONS, FILL):
        sd = None if errors is None else errors.set_index("protein").loc[matrix.index, region]
        ax.bar(range(len(matrix)), matrix[region], bottom=base, label=region, color=color,
               yerr=sd, error_kw=dict(elinewidth=.7, capsize=2))
        base += matrix[region].to_numpy()
    ax.set(xticks=range(len(matrix)), xticklabels=[LABEL[p] for p in matrix.index], ylabel=title)
    ax.tick_params(axis="x", rotation=45)
