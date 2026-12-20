import matplotlib.pyplot as plt
import numpy as np

from shared.common import LABEL


def plot(tables):
    mat = tables["mean"].set_index("stage_region")
    groups = [["Syn","Tau","m_TOR"],["BCL_2","PI3K","TrkB_1","caspase3_1"],["RARA","p53","p_AKT(Ser473)"]]
    fig, axs = plt.subplots(1,3,figsize=(11,5), width_ratios=[3,4,3],layout="constrained")
    for i, (ax, proteins) in enumerate(zip(axs,groups)):
        values = mat[proteins].to_numpy()
        img = ax.imshow(values,aspect="auto",cmap="RdBu_r",vmin=np.nanmin(values), vmax=np.nanmax(values))
        ax.set(xticks=range(len(proteins)),xticklabels=[LABEL[p] for p in proteins],
               yticks=range(9),yticklabels=mat.index if i==0 else [""]*9)
        for j in (2.5,5.5):
            ax.axhline(j,color="white",lw=2)
        fig.colorbar(img,ax=ax,orientation="horizontal",label="Mean cellular MRF",shrink=.85)
    return fig
