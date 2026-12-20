"""Single-cell violin plots with quartiles and stage means."""
import numpy as np
import matplotlib.pyplot as plt

from .common import DAYS, FILL, LABEL
from .statistics import brackets


def violins(tables, metrics, proteins):
    frame = tables["cells"]
    tests = {key: tables[key + "_MWU"] for key in metrics}
    columns = 4 if len(proteins) == 8 else len(proteins)
    rows = len(metrics)*len(proteins)//columns
    fig, axs = plt.subplots(rows, columns, figsize=(2.45*columns, 3.05*rows), layout="constrained", squeeze=False)
    for i, (key, title) in enumerate(metrics.items()):
        for j, protein in enumerate(proteins):
            ax = axs.flat[i*len(proteins)+j]
            sub = frame[frame.protein == protein]
            means = []
            for k, day in enumerate(DAYS):
                a = sub.loc[sub.day_short == day, key].dropna().to_numpy(float)
                means.append(a.mean() if len(a) else np.nan)
                if not len(a):
                    continue
                if np.ptp(a) > 0:
                    body = ax.violinplot(a, positions=[k], widths=.88, showextrema=False)["bodies"][0]
                    body.set(facecolor=FILL[[1,2,0][k]], edgecolor=".4", alpha=.85, linewidth=.6)
                ax.boxplot(a, positions=[k], widths=.19, showfliers=False, patch_artist=True,
                           boxprops={"facecolor":"white"}, medianprops={"color":"#162536","linewidth":1.45})
            ax.plot(range(3), means, "o-", color="#dc831d", lw=1.3, ms=3, zorder=4)
            ax.set(xticks=range(3), xticklabels=DAYS, title=LABEL[protein], xlim=(-.6,2.6))
            if j % columns == 0:
                ax.set_ylabel(title)
            brackets(ax, tests[key], protein)
    return fig
