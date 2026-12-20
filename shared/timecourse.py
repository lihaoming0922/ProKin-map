"""One target per axis; observed and fitted intervals are kept separate."""
import matplotlib.pyplot as plt

from .common import DAYS, COLORS, LABEL, PROTEINS
from .kinetics import SYMBOL, estimates


def select_curves(args, day, param, metric):
    params, obs, curves = estimates(args)
    keep = ["protein", "day", param, param + "_R2", param + "_lo", param + "_hi", param + "_n_valid"]
    if param == "beta":
        keep.extend(["half_life_h", "half_life_h_lo", "half_life_h_hi"])
    start = 2 if param in ("gamma", "lambda") else 0
    cols = ["protein", "day", "pulse_h", metric, metric + "_lo", metric + "_hi"]
    return {
        "parameters": params.loc[params.day == day, keep],
        "observed": obs.loc[(obs.day == day) & (obs.pulse_h >= start), cols + ["sample_id", "n_cells"]],
        "curves": curves.loc[(curves.day == day) & (curves.pulse_h >= start), cols],
    }


def render(tables, param, key, title):
    tab = tables["parameters"].set_index("protein")
    points, curves = tables["observed"], tables["curves"]
    day = tab.day.iloc[0]
    color = COLORS[DAYS.index(day)]
    fig, axes = plt.subplots(2, 5, figsize=(15, 5.7), layout="constrained")
    for ax, prot in zip(axes.flat, PROTEINS):
        row = tab.loc[prot]
        s = points[points.protein == prot]
        c = curves[curves.protein == prot]
        ax.fill_between(c.pulse_h,c[key+"_lo"],c[key+"_hi"],color=color,alpha=.14)
        ax.plot(c.pulse_h,c[key],color=color,lw=1.6)
        ax.vlines(s.pulse_h,s[key+"_lo"],s[key+"_hi"],color=".28",lw=1.1)
        ax.scatter(s.pulse_h,s[key],s=19,c=color,edgecolors="white",lw=.6,zorder=4)
        label = f"{SYMBOL[param]}={row[param]:.3g}"
        if param=="beta":
            label = f"t½={row.half_life_h:.2f} h"
        ax.set_title(f"{LABEL[prot]}\n{label}    R²={row[param+'_R2']:.2f}",fontsize=10)
        ax.set_xticks(s.pulse_h)
        ax.margins(x=.1)
    fig.suptitle(f"{day}  ·  {title}  ({SYMBOL[param]})")
    fig.supxlabel("Pulse duration (h)",fontsize=10)
    return fig
