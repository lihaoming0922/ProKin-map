"""Cell-level compartment fractions and post hoc comparisons."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from .common import DAYS, FILL, LABEL, PROTEINS, REGIONS, nonnegative, panel, require
from .statistics import compare, brackets

FRACTIONS = [r + "_fraction" for r in REGIONS]


def compare_regions(x, depth):
    panel(x)
    nonnegative(x, [depth])
    frame = x.loc[x[depth] >= 3].copy()
    nonnegative(frame, FRACTIONS)
    require(np.allclose(frame[FRACTIONS].sum(axis=1), 1, rtol=0, atol=1e-5),
            "Regional allocation must sum to one")
    frame["cumulative_middle"] = frame.nucleus_fraction + frame.middle_fraction
    columns = FRACTIONS + ["cumulative_middle"]
    groups = frame.groupby(["protein", "day_short"])[columns]
    summary = groups.agg(["mean", "std", "count", "sem"])
    summary.columns = ["_".join(c) for c in summary.columns]
    gl, pw = [], []
    for reg in REGIONS:
        g, t = compare(frame, reg + "_fraction", region=reg)
        gl.append(g.assign(region=reg))
        pw.append(t.assign(region=reg))
    return {"allocation": summary.reset_index(), "KW": pd.concat(gl), "Tukey": pd.concat(pw)}


def plot_allocation(tables, state):
    summary = tables["allocation"]
    pairs = tables["Tukey"]
    fig, axes = plt.subplots(2, 5, figsize=(15, 7), layout="constrained")
    for ax, p in zip(axes.flat, PROTEINS):
        block = summary[summary.protein == p].set_index("day_short").reindex(DAYS)
        n = block.nucleus_fraction_count.fillna(0).astype(int)
        base = np.zeros(3)
        for reg, color in zip(REGIONS, FILL):
            y = block[reg + "_fraction_mean"].to_numpy()
            ax.bar(range(3), y, bottom=base, width=.7, color=color, edgecolor=".3", lw=.6, label=reg)
            base += y
        for boundary in ["nucleus_fraction", "cumulative_middle"]:
            mu = block[boundary + "_mean"].to_numpy()
            sd = block[boundary + "_std"].to_numpy()
            err = np.maximum(0, [np.minimum(sd, mu), np.minimum(sd, 1 - mu)])
            ax.errorbar(range(3), mu, yerr=err, fmt="none", ecolor=".3", capsize=2, lw=.75)
        ax.set(xticks=range(3), xticklabels=[f"{d}\nn={v:,}" for d, v in n.items()],
               yticks=np.arange(0, 1.1, .25), ylim=(0, 1.16), title=LABEL[p])
        brackets(ax, pairs[pairs.region == "nucleus"], p)
    fig.suptitle(f"{state}  |  Regional allocation per cell · nuclear comparisons")
    fig.legend(*axes.flat[0].get_legend_handles_labels(), loc="outside lower center", ncol=3)
    return fig
