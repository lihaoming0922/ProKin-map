import matplotlib.pyplot as plt

from shared.common import FILL, LABEL


def plot(tables):
    tab = tables["baseline"].sort_values("relative")
    fig, ax = plt.subplots(figsize=(7, 4.8), layout="constrained")
    twin = ax.twiny()
    positions = range(len(tab))
    ax.set(yticks=positions, yticklabels=[LABEL[p] for p in tab.protein])
    for axis, values, sign, title, color in [
        (ax, tab.relative, -1, "Relative abundance", FILL[0]),
        (twin, tab.MRF, 1, "MRF", FILL[2]),
    ]:
        bars = axis.barh(positions, sign * values, color=color)
        axis.bar_label(bars, labels=[f"{v:.3f}" for v in values], padding=3, fontsize=8)
        limit = max(.01, values.max()) * 1.32
        axis.set_xlim(-limit, limit)
        axis.set_xlabel(title, x=.5 + .25 * sign)
        axis.xaxis.set_major_formatter(lambda val, pos, s=sign: f"{abs(val):g}" if val*s >= 0 else "")
    ax.axvline(0, color=".25", lw=.8)
    return fig
