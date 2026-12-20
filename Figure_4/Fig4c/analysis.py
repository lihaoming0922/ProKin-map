"""Pearson correlation across targets at D0."""
import numpy as np
import pandas as pd
from scipy import stats

from Figure_4.Fig4b.analysis import baseline
from shared.common import require


def analyze(args):
    a = baseline(args.data).dropna(subset=["relative", "MRF"])
    u, v = a.relative.to_numpy(), a.MRF.to_numpy()
    require(len(a) == 10 and np.ptp(u) > 0 and np.ptp(v) > 0, "Need 10 valid, varying target estimates")
    r, pval = stats.pearsonr(u,v)
    slope, intercept = np.polyfit(u,v,1)
    grid = np.linspace(u.min(),u.max(),150)
    fit = intercept + slope*grid
    rms = np.sqrt(np.sum((v-intercept-slope*u)**2)/(len(a)-2))
    band = stats.t.ppf(.975,len(a)-2)*rms*np.sqrt(1/len(a)+(grid-u.mean())**2/np.sum((u-u.mean())**2))
    return {
        "baseline": a,
        "pearson": pd.DataFrame([dict(n=len(a), r=r, p=pval, slope=slope, intercept=intercept)]),
        "fit": pd.DataFrame(dict(x=grid, y=fit, lower=fit-band, upper=fit+band)),
    }
