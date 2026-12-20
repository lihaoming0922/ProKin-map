"""UMAP coordinates and annotations on the input object's own cell index."""
from functools import lru_cache

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import sparse

from .common import DAYS, COLORS, KEY, LABEL, require

FILES = ["adata_state20_exact_umap_with_transition_obs.h5ad",
         "adata_spatial10_cytoDR_umap_leiden.h5ad",
         "adata_joint_state20_spatial10_cytoDR_umap_leiden.h5ad"]


@lru_cache(maxsize=3)
def load(directory, kind, recompute):
    import anndata as ad

    i = ["state", "spatial", "joint"].index(kind)
    obj = ad.read_h5ad(directory / FILES[i])
    require(obj.obs_names.is_unique, "Duplicate cell IDs")
    require(obj.n_vars == [20, 10, 30][i], "Unexpected number of input features")
    require(set(obj.obs.day_short.astype(str)) == set(DAYS), "Unexpected stage labels")
    if recompute and i:
        import scanpy as sc

        x = obj.X.toarray() if sparse.issparse(obj.X) else obj.X
        obj.X = np.asarray(x, dtype=np.float32)
        require(np.isfinite(obj.X).all(), "Non-finite feature matrix")
        sc.pp.neighbors(obj, n_neighbors=22 if i == 1 else 24, use_rep="X", random_state=7)
        sc.tl.umap(obj, min_dist=.30 if i == 1 else .25, spread=1., random_state=7)
    xy = np.asarray(obj.obsm["X_umap"])
    require(xy.shape == (obj.n_obs, 2) and np.isfinite(xy).all(), "Invalid UMAP coordinates")
    return obj


def extract(args, kind, feature=None):
    obj = load(args.data, kind, args.recompute_umap)
    frame = pd.DataFrame(obj.obsm["X_umap"], index=obj.obs_names, columns=["x", "y"])
    frame["day"] = obj.obs.day_short.astype(str)
    if feature is None:
        frame["transition_score"] = pd.to_numeric(obj.obs["transition_score"], errors="raise")
        require(np.isfinite(frame.transition_score).all(), "Missing transition score")
    else:
        for protein in KEY:
            if feature == "scaled":
                values = obj[:, [f"spatial__{protein}__cytoplasm_mean_dr"]].X
                values = values.toarray() if sparse.issparse(values) else values
                frame[protein] = np.asarray(values, float).ravel()
            else:
                frame[protein] = obj.obs[protein + "_" + feature].astype(float)
                require(frame[protein].between(0, 1).all(), "Invalid fraction for " + protein)
            require(np.isfinite(frame[protein]).all(), "Missing values for " + protein)
    return {"embedding": frame.rename_axis("cell_uid").reset_index()}


def by_stage(tables, title):
    d = tables["embedding"]
    fig, axes = plt.subplots(2, 1, figsize=(4.5, 7), layout="constrained")
    for day, color in zip(DAYS, COLORS):
        s = d[d.day == day]
        axes[0].scatter(s.x, s.y, s=3, color=color, label=day, rasterized=True)
    axes[0].legend(markerscale=3, frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(.5, 1))
    sc = axes[1].scatter(d.x, d.y, s=3, c=d.transition_score, cmap="viridis", rasterized=True)
    for ax in axes:
        ax.set_aspect("equal")
        ax.axis("off")
    fig.colorbar(sc, ax=axes[1], label="Transition score", shrink=.75)
    fig.suptitle(title)
    return fig


def by_feature(tables, title, cmap="viridis"):
    d = tables["embedding"]
    fig, axes = plt.subplots(2, 4, figsize=(13, 6), layout="constrained")
    for p, ax in zip(KEY, axes.flat):
        sc = ax.scatter(d.x, d.y, s=3, c=d[p], cmap=cmap, rasterized=True)
        ax.set_title(LABEL[p])
        ax.set_aspect("equal")
        ax.axis("off")
        fig.colorbar(sc, ax=ax, shrink=.72)
    fig.suptitle(title)
    return fig


def validate_matches(args, panels):
    """Verify cell IDs and day labels when comparing embeddings."""
    kinds = {"FigS13a": "state", "FigS13b": "spatial", "FigS13c": "joint",
             "FigS13d": "spatial", "FigS13e": "joint", "FigS14": "joint"}
    reference = None
    for kind in dict.fromkeys(kinds[p] for p in panels if p in kinds):
        obj = load(args.data, kind, args.recompute_umap)
        days = obj.obs.day_short.astype(str).sort_index()
        if reference is None:
            reference = days
        else:
            require(days.equals(reference), "Cell IDs or stage labels differ between embeddings")
