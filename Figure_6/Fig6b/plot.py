import numpy as np
import matplotlib.pyplot as plt

from shared.common import DAYS
from shared.kinetics import MODULES, SYMBOL


def plot(tables):
    scaled = tables["scaled"].set_index(["module", "day"])
    keys = list(SYMBOL)
    fig, axs = plt.subplots(1,4,figsize=(11,3.5),layout="constrained")
    for i,(ax,key) in enumerate(zip(axs,keys)):
        mat = scaled[key].unstack().loc[list(MODULES),DAYS]
        img = ax.imshow(mat,cmap="RdBu_r",vmin=0,vmax=1,aspect="auto")
        ax.set(title=SYMBOL[key], xticks=range(3),xticklabels=DAYS,
               yticks=range(4),yticklabels=list(MODULES) if i==0 else [""]*4)
        for (j,k),v in np.ndenumerate(mat.to_numpy()):
            ax.text(k,j,f"{v:.2f}" if np.isfinite(v) else "NA",ha="center",va="center",
                    color="white" if abs(v-.5)>.28 else ".12")
    fig.colorbar(img,ax=axs,shrink=.8,label="Min–max")
    return fig
