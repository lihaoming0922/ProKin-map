"""4 h whole-cell and compartment measurements."""
from functools import lru_cache

import numpy as np
import pandas as pd

from .common import ID, PROTEINS, REGIONS, nonnegative, panel, ratio, read, require
from .statistics import compare


@lru_cache(maxsize=3)
def whole(path, baseline_only=False):
    x = read(path, ["protein_total", "beta_actin_total", "MRF"], ID + ["protein"])
    if baseline_only:
        x = x.loc[x.day_short == "D0"].copy()
        require(set(x.protein) == set(PROTEINS) and x.groupby(ID).size().eq(len(PROTEINS)).all(),
                "Expected complete D0 cells")
    else:
        panel(x)
    nonnegative(x, ["protein_total", "beta_actin_total"])
    require(x.groupby(ID).beta_actin_total.nunique().eq(1).all(), "Inconsistent cell reference")
    require(x.MRF.dropna().between(0, 1).all(), "MRF outside [0, 1]")
    x["MRF"] = x.MRF.where(x.protein_total > 0)
    return x


def normalized(x):
    ref = x.beta_actin_total
    require(x.groupby("day_short").beta_actin_total.nunique().gt(1).all(),
            "No within-stage variation in the reference. Check cell-level β-actin.")
    return x.assign(relative=ratio(x.protein_total, ref),
                    log2_relative=np.log2((x.protein_total + 0.5) / (ref + 0.5)))


def distribution(x, metrics):
    summary = x.groupby(["protein", "day_short"])[metrics].agg(["count", "mean", "median", "std"])
    summary.columns = ["_".join(c) for c in summary.columns]
    out = {"summary": summary.reset_index(), "cells": x[ID + ["protein"] + metrics]}
    for metric in metrics:
        out[metric + "_KW"], out[metric + "_MWU"] = compare(x, metric)
    return out


@lru_cache(maxsize=1)
def regional(directory):
    path = directory / "regional_4h.csv.gz"
    cols = [s + "_" + r for s in ("NEW", "OLD") for r in REGIONS]
    x = read(path, cols + ["NEW_count", "OLD_count"], ID + ["protein"])
    x = x.loc[x.protein.isin(PROTEINS)].copy()
    panel(x)
    nonnegative(x, cols + ["NEW_count", "OLD_count"])
    for state in ("NEW", "OLD"):
        counts = x[[state + "_" + r for r in REGIONS]].sum(axis=1)
        require(np.allclose(counts, x[state + "_count"], rtol=0, atol=1e-6),
                state + " regional counts do not sum to whole-cell counts")
    for r in REGIONS:
        new = x["NEW_" + r]
        total = new + x["OLD_" + r]
        x[r + "_MRF"] = ratio(new, total)
        x[r + "_fraction"] = ratio(total, x.NEW_count + x.OLD_count)
    return x
