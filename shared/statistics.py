"""按指标定义检验族；保留原始 P、校正值和效应量。"""
import numpy as np
import pandas as pd
from scipy import stats

from .common import DAYS, PROTEINS

PAIRS = [(0, 1), (1, 2), (0, 2)]
LIMIT = {"nucleus": .05, "middle": .04, "periphery": .05}


def bh(values):
    a = np.asarray(values, float)
    ok = np.isfinite(a)
    q = np.full_like(a, np.nan)
    if ok.any():
        q[ok] = stats.false_discovery_control(a[ok], method="bh")
    return q


def stars(p):
    if not np.isfinite(p):
        return "NA"
    return "***" if p < .001 else "**" if p < .01 else "*" if p < .05 else "ns"


def compare(frame, metric, region=None):
    """一次调用处理一个指标或一个状态的一个区域。"""
    omnibus, pairs = [], []
    for protein in PROTEINS:
        part = frame.loc[frame.protein == protein]
        groups = [part.loc[part.day_short == day, metric].dropna().to_numpy(float) for day in DAYS]
        enough = min(map(len, groups)) >= 2
        same = enough and np.ptp(np.concatenate(groups)) == 0
        h, p = (np.nan, np.nan)
        if enough:
            h, p = (0., 1.) if same else stats.kruskal(*groups)
        omnibus.append(dict(protein=protein, H=h, p=p, **{d: len(x) for d, x in zip(DAYS, groups)}))
        tukey = None
        if region and enough and not same and any(np.ptp(x) > 0 for x in groups):
            tukey = stats.tukey_hsd(*groups)
        for i, j in PAIRS:
            x, y = groups[i], groups[j]
            row = dict(protein=protein, a=DAYS[i], b=DAYS[j], n_a=len(x), n_b=len(y))
            delta = y.mean() - x.mean() if len(x) and len(y) else np.nan
            row["mean_b_minus_a"] = delta
            if region:
                row["tukey_p"] = tukey.pvalue[i, j] if tukey else (1. if same else np.nan)
            else:
                u, pval = (np.nan, np.nan)
                if min(len(x), len(y)) >= 2:
                    u, pval = stats.mannwhitneyu(x, y, alternative="two-sided")
                row.update(U=u, p=pval, cliffs_delta_a_vs_b=2*u/(len(x)*len(y))-1 if np.isfinite(u) else np.nan)
            pairs.append(row)
    g, t = pd.DataFrame(omnibus), pd.DataFrame(pairs)
    g["q"] = bh(g.p)
    t["global_q"] = t.protein.map(g.set_index("protein").q)
    if region:
        t["cutoff"] = LIMIT[region]
        t["pass"] = (t.global_q < .05) & (t.tukey_p < .05) & (t.mean_b_minus_a.abs() >= LIMIT[region])
        t["label"] = [stars(p) if ok or not np.isfinite(p) else "ns" for p, ok in zip(t.tukey_p, t["pass"])]
    else:
        t["q"] = bh(t.p)
        t["label"] = t.q.map(stars)
    return g, t


def brackets(ax, tests, protein):
    lo, hi = ax.get_ylim()
    step = (hi - lo) * .105
    for level, ((i, j), lab) in enumerate(zip(PAIRS, tests.loc[tests.protein == protein, "label"])):
        y = hi + step * level
        ax.plot([i,i,j,j], [y,y+.2*step,y+.2*step,y], lw=.65, color=".33")
        ax.text((i+j)/2, y+.21*step, lab, ha="center", va="bottom", fontsize=8)
    ax.set_ylim(lo, hi + 3.35*step)
