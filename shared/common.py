"""共用的面板、读表约束与图形导出。"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DAYS = ["D0", "D7", "D14"]
COLORS = ["#4784b5", "#e38b51", "#419879"]
REGIONS = ["nucleus", "middle", "periphery"]
FILL = ["#aed4e6", "#9dcabb", "#df94a1"]
LABEL = dict(zip(
    ["BCL_2", "caspase3_1", "p53", "Tau", "PI3K", "TrkB_1", "Syn", "RARA", "m_TOR", "p_AKT(Ser473)"],
    ["BCL-2", "Caspase-3", "p53", "Tau", "PI3K", "TrkB", "Syn", "RARα", "mTOR", "p-AKT (Ser473)"]
))
PROTEINS = list(LABEL)
KEY = ["Tau", "Syn", "TrkB_1", "PI3K", "m_TOR", "p_AKT(Ser473)", "p53", "caspase3_1"]
ID = ["day_short", "cell_uid"]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "pdf.fonttype": 42,
                     "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False})


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def read(path, columns, keys):
    frame = pd.read_csv(path, dtype={"cell_uid": str}, low_memory=False)
    missing = set(columns + keys) - set(frame)
    require(not missing, f"{path.name} 缺少列 {sorted(missing)}")
    require(len(frame) > 0 and not frame[keys].isna().any().any(), f"{path.name}: 空表或缺失主键")
    require(not frame.duplicated(keys).any(), f"{path.name}: 重复主键 {keys}")
    return frame


def panel(frame, proteins=PROTEINS, day="day_short", extra=()):
    require(set(frame[day]) == set(DAYS), f"{day} 需要 D0/D7/D14")
    require(set(frame.protein) == set(proteins), "请核对蛋白面板和拼写")
    by = [day, *extra, "cell_uid"]
    require(frame.groupby(by).protein.nunique().eq(len(proteins)).all(), "存在缺少蛋白行的细胞；不能自动补零")


def nonnegative(frame, cols):
    a = frame[cols].to_numpy(float)
    require(np.isfinite(a).all() and (a >= 0).all(), f"以下列有无效数值：{cols}")


def ratio(x, y):
    a, b = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
    return np.divide(a, b, out=np.full(a.shape, np.nan), where=b > 0)


def save(fig, directory: Path, name: str, formats):
    for ext in formats:
        fig.savefig(directory / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
