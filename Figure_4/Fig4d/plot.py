from shared.common import LABEL
import matplotlib.pyplot as plt


def plot(tables):
    tab = tables["baseline"]
    fig, ax = plt.subplots(figsize=(5, 4.2), layout="constrained")
    ax.scatter(tab.relative, tab.MRF, s=38, color="#356987")
    ax.set(xlabel="Relative abundance", ylabel="MRF")
    ax.margins(.18)
    med = tables["thresholds"].iloc[0]
    ax.axvline(med.relative, ls="--", lw=1, color=".4")
    ax.axhline(med.MRF, ls="--", lw=1, color=".4")
    for row in tab.itertuples():
        ax.annotate(LABEL[row.protein], (row.relative, row.MRF), xytext=(3, 4),
                    textcoords="offset points", fontsize=8)
    return fig
