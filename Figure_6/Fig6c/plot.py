import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.text import Text
from matplotlib.patches import Ellipse

from shared.common import DAYS, LABEL, require
from shared.kinetics import MODULES


def plot(tables):
    tab = tables["profiles"]
    require(len(tab) > 0, "No complete parameter profiles")
    fig,axs = plt.subplots(1,3,figsize=(15,5.4),layout="constrained")
    amax = max(tab.alpha.max(),1e-12) if tab.alpha.notna().any() else 1.
    limit = max(1e-8,tab["lambda"].abs().max())
    norm = Normalize(-limit,limit)
    colors = ["#9e5f64","#65646a","#4281a5","#45948b"]
    labels = []
    for ax,day in zip(axs,DAYS):
        g = tab[tab.day==day]
        sc = ax.scatter(g.beta,g.gamma,s=460*g.alpha/amax,c=g["lambda"],cmap="RdBu_r",norm=norm,
                        edgecolors=".25",linewidth=.5,zorder=3)
        for i,(_,row) in enumerate(g.iterrows()):
            label = ax.annotate(LABEL[row.protein], (row.beta, row.gamma),
                                xytext=(4, 7), textcoords="offset points", fontsize=7,
                                arrowprops=dict(arrowstyle="-", color=".5", lw=.45))
            labels.append(label)
        for (module,members),color in zip(MODULES.items(),colors):
            q = g[g.protein.isin(members)]
            if q.empty:
                continue
            def span(v, all_values):
                return (v.max()+v.min())/2, (v.max()-v.min())*1.55 + max(np.ptp(all_values.to_numpy())*.085,1e-8)
            x,w = span(q.beta,g.beta)
            y,h = span(q.gamma,g.gamma)
            ax.add_patch(Ellipse((x,y),w,h,ec=color,fc="none",ls="--",lw=1))
        ax.set(title=day,xlabel="β (h⁻¹)",ylabel="γ (h⁻¹)")
        ax.margins(.17)
    fig.colorbar(sc,ax=axs,shrink=.74,label="λ (h⁻¹)")
    handles = [Line2D([],[],ls="--",color=c,label=m) for c,m in zip(colors,MODULES)]
    handles += [Line2D([],[],ls="",marker="o",color=".5",ms=np.sqrt(460*f),label=f"α = {f*amax:.2g}") for f in (.1,.5,1)]
    fig.legend(handles=handles,ncol=4,loc="outside lower center",labelspacing=1.4)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    occupied = []
    for label in labels:
        for shift in (7, -12, 19, -24, 31, -36, 43, -48):
            label.set_position((4, shift))
            label.update_positions(renderer)
            bounds = Text.get_window_extent(label, renderer).expanded(1.08, 1.15)
            if not any(bounds.overlaps(previous) for previous in occupied):
                break
        occupied.append(bounds)
    return fig
