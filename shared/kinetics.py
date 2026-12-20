"""先在条件内合并，再按天和蛋白拟合。每次重采样对所有指标使用同一批细胞。"""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd

from .common import DAYS, PROTEINS, nonnegative, panel, ratio, read, require
from .models import stable_seed, fit_beta_fixed_background, fit_alpha_given_beta, linear_fit
from functools import lru_cache

TIME = np.array([0.,2.,4.,8.])
FIELDS = ["NEW_whole_count","OLD_whole_count","cell_volume_um3","NEW_nucleus_count","DR_sum","DR_count"]
OBS = ["concentration","MRF","nuclear","cytoDR"]
PARAMS = ["alpha","beta","lambda","gamma"]
GRID = np.linspace(0,8,81)


def load(path):
    x = read(path, FIELDS+["sample_id"], ["day","pulse_h","cell_uid","protein"])
    require(x.sample_id.notna().all(), "sample_id 缺失")
    require(set(x.protein) in (set(PROTEINS),set(PROTEINS+["beta-actin"])), "脉冲面板与预期不符")
    panel(x, list(x.protein.unique()), "day", ["pulse_h"])
    nonnegative(x,FIELDS)
    require((x.cell_volume_um3>0).all(), "细胞体积必须为正")
    require((x.NEW_nucleus_count<=x.NEW_whole_count).all(), "核内 NEW 超过全细胞 NEW")
    require((x.DR_sum<=x.DR_count+1e-7).all(), "DR 超过有效范围")
    require((x.DR_count<=x.NEW_whole_count-x.NEW_nucleus_count).all(), "有效 DR 数超过胞质 NEW 数")
    require(x.groupby(["day","pulse_h","cell_uid"]).cell_volume_um3.nunique().eq(1).all(), "细胞体积不一致")
    groups = x.groupby(["day","pulse_h"]).sample_id.nunique()
    require(len(groups)==12 and set(x.pulse_h)==set(TIME) and groups.eq(1).all() and x.sample_id.nunique()==12,
            "需要 3 个阶段 × 4 种脉冲时长，每个条件一个样本")
    return x


def pool(values):
    new, old, volume, nuclear, dr_sum, dr_n = values.T
    return np.column_stack([1000*ratio(new,volume), ratio(new,new+old),
                            ratio(nuclear,new), ratio(dr_sum,dr_n)])


def sample(frame, n, seed):
    """按批次重采样；第 0 行始终是未抽样的点估计。"""
    a = frame[FIELDS].to_numpy(float)
    summed = np.empty((n+1,len(FIELDS)))
    summed[0] = a.sum(axis=0)
    rng = np.random.default_rng(stable_seed(seed,"point_bootstrap",frame.sample_id.iloc[0],frame.protein.iloc[0]))
    for start in range(1,n+1,64):
        size = min(64,n-start+1)
        idx = rng.integers(0,len(a),size=(size,len(a)))
        summed[start:start+size] = a[idx].sum(axis=1)
    return pool(summed)


def fit_one(y):
    concentration, mrf, nuclear, dr = y.T
    b = np.clip(mrf[0],0,.95)
    beta = fit_beta_fixed_background(TIME,mrf,b) if np.isfinite(b) else {}
    rate = beta.get("beta",np.nan)
    alpha = fit_alpha_given_beta(TIME,concentration,rate,concentration[0]) if np.isfinite(concentration[0]) else {}
    lam = linear_fit(TIME[1:],nuclear[1:],-1)
    gamma = linear_fit(TIME[1:],dr[1:],1)
    return dict(alpha=alpha.get("alpha",np.nan), beta=rate, half_life_h=beta.get("half_time",np.nan),
                gamma=gamma["parameter"], **{"lambda":lam["parameter"]},
                alpha_R2=alpha.get("r2_positive",np.nan), beta_R2=beta.get("r2_positive",np.nan),
                lambda_R2=lam["r2"], gamma_R2=gamma["r2"], b=b, B=concentration[0],
                intercept_nuclear=lam["intercept"], intercept_DR=gamma["intercept"])


def curves(fits):
    t = GRID[None,:]
    def col(key):
        return fits[key].to_numpy()[:,None]
    rise = -np.expm1(-col("beta")*t)
    return [col("B")+col("alpha")*rise/col("beta"), col("b")+(1-col("b"))*rise,
            col("intercept_nuclear")-col("lambda")*t, col("intercept_DR")+col("gamma")*t]


def bounds(a):
    """去除无效拟合，整列缺失不产生虚假区间。"""
    lo = np.full(a.shape[1],np.nan)
    hi = lo.copy()
    good = np.isfinite(a).any(axis=0)
    if good.any():
        lo[good],hi[good] = np.nanpercentile(a[:,good],[2.5,97.5],axis=0)
    return lo,hi


def fit_group(item):
    (day,protein), x, draws, seed = item
    samples = [x[x.pulse_h==h] for h in TIME]
    y = np.stack([sample(s,draws,seed) for s in samples],axis=1)
    fits = pd.DataFrame([fit_one(a) for a in y])
    point = fits.iloc[0].to_dict()
    for key in PARAMS+["half_life_h"]:
        valid = fits[key].iloc[1:].dropna()
        point[key+"_n_valid"] = len(valid)
        point[key+"_lo"],point[key+"_hi"] = valid.quantile([.025,.975]).to_numpy()
    point.update(day=day,protein=protein)
    obs = pd.DataFrame(dict(day=day,protein=protein,pulse_h=TIME,n_cells=[len(s) for s in samples],
                            sample_id=[s.sample_id.iloc[0] for s in samples]))
    curve = pd.DataFrame(dict(day=day,protein=protein,pulse_h=GRID))
    for i,(name,values) in enumerate(zip(OBS,curves(fits))):
        obs[name] = y[0,:,i]
        obs[name+"_lo"],obs[name+"_hi"] = bounds(y[1:,:,i])
        if i>=2:
            values[:,GRID<2] = np.nan
        curve[name] = values[0]
        curve[name+"_lo"],curve[name+"_hi"] = bounds(values[1:])
    return point, obs, curve


MODULES = {
    "Survival / apoptosis":["BCL_2","caspase3_1"],
    "Nuclear / stress":["p53","RARA"],
    "Signaling":["PI3K","m_TOR","p_AKT(Ser473)"],
    "Neurite / synapse":["Tau","Syn","TrkB_1"],
}
SYMBOL = {"alpha":"α","beta":"β","gamma":"γ","lambda":"λ"}


def estimates(args):
    path = args.data / "cell_integrated_kinetic_metrics.csv.gz"
    return fit_all(path, args.bootstrap, args.seed, args.workers)


@lru_cache(maxsize=1)
def fit_all(path, draws, seed, workers):
    """Reuse a single batch of fits for all panels in one run."""
    cells = load(path)
    x = cells.loc[cells.protein.isin(PROTEINS)]
    jobs = [(key,group,draws,seed) for key,group in x.groupby(["day","protein"],sort=False)]
    with ThreadPoolExecutor(max_workers=workers) as pool_executor:
        params, observed, curves_out = zip(*pool_executor.map(fit_group,jobs))
    tab = pd.DataFrame(params)
    points, fits = pd.concat(observed), pd.concat(curves_out)
    return tab, points, fits
