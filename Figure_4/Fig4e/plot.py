import math

import matplotlib.pyplot as plt

from shared.common import FILL, LABEL


def plot(tables):
    tab = tables["half_lives"].sort_values("half_life_h")
    fig, ax = plt.subplots(figsize=(7, 4.8), layout="constrained")
    y = range(len(tab))
    observed = ax.barh(y, -tab.half_life_h, color=FILL[0], label="ProKin-map")
    reference = ax.barh(y, tab.reference_h, color=FILL[2], label="Published estimate")
    ax.bar_label(observed, labels=[f"{v:.2f}" for v in tab.half_life_h], padding=3)
    labels = [f"{v:g}" if math.isfinite(v) else "" for v in tab.reference_h]
    ax.bar_label(reference, labels=labels, padding=3)
    ax.axvline(0, color=".25", lw=.8)
    ax.set(yticks=y, yticklabels=[LABEL[p] for p in tab.protein], xlabel="Half-life (h)")
    ax.xaxis.set_major_formatter(lambda v, pos: f"{abs(v):g}")
    ax.margins(x=.15)
    ax.legend(loc="lower center", bbox_to_anchor=(.5, 1), ncol=2, frameon=False)
    return fig
