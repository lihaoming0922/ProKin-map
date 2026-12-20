"""原脉冲分析中的独立拟合函数；时间单位为小时。"""
import hashlib
import math

import numpy as np
from scipy import stats
from scipy.optimize import minimize_scalar

MRF_BETA_BOUNDS = (1e-6, 2.0)


def stable_seed(*parts: object) -> int:
    digest = hashlib.sha256(
        "|".join(map(str, parts)).encode("utf-8")
    ).digest()
    return int.from_bytes(digest[:8], byteorder="little", signed=False)


def safe_r2(observed, predicted) -> float:
    observed = np.asarray(observed, dtype=float)
    predicted = np.asarray(predicted, dtype=float)
    valid = np.isfinite(observed) & np.isfinite(predicted)
    observed = observed[valid]
    predicted = predicted[valid]
    if len(observed) < 2:
        return np.nan
    residual = np.sum((observed - predicted) ** 2)
    total = np.sum((observed - observed.mean()) ** 2)
    return float(1.0 - residual / total) if total > 1e-14 else np.nan


def rmse(observed, predicted) -> float:
    observed = np.asarray(observed, dtype=float)
    predicted = np.asarray(predicted, dtype=float)
    valid = np.isfinite(observed) & np.isfinite(predicted)
    if valid.sum() == 0:
        return np.nan
    return float(np.sqrt(np.mean((observed[valid] - predicted[valid]) ** 2)))


def mrf_model(time_h, background, beta_per_h):
    time_h = np.asarray(time_h, dtype=float)
    background = float(np.clip(background, 0.0, 0.95))
    beta_per_h = float(max(beta_per_h, 0.0))
    return background + (1.0 - background) * (
        1.0 - np.exp(-beta_per_h * time_h)
    )


def fit_beta_fixed_background(times, observed_mrf, background):
    times = np.asarray(times, dtype=float)
    observed_mrf = np.asarray(observed_mrf, dtype=float)
    valid = np.isfinite(times) & np.isfinite(observed_mrf)
    times = times[valid]
    observed_mrf = observed_mrf[valid]
    positive = times > 0
    if positive.sum() < 2:
        return {
            "beta": np.nan,
            "half_time": np.nan,
            "r2_all": np.nan,
            "r2_positive": np.nan,
            "rmse_positive": np.nan,
        }

    def objective(beta):
        residual = observed_mrf[positive] - mrf_model(
            times[positive], background, beta
        )
        return float(np.sum(residual**2))

    fit = minimize_scalar(
        objective,
        bounds=MRF_BETA_BOUNDS,
        method="bounded",
        options={"xatol": 1e-10, "maxiter": 500},
    )
    if not fit.success or not np.isfinite(fit.x):
        return {
            "beta": np.nan,
            "half_time": np.nan,
            "r2_all": np.nan,
            "r2_positive": np.nan,
            "rmse_positive": np.nan,
        }

    beta = float(fit.x)
    prediction = mrf_model(times, background, beta)
    return {
        "beta": beta,
        "half_time": float(math.log(2.0) / beta),
        "r2_all": safe_r2(observed_mrf, prediction),
        "r2_positive": safe_r2(observed_mrf[positive], prediction[positive]),
        "rmse_positive": rmse(observed_mrf[positive], prediction[positive]),
    }


def new_concentration_model(time_h, background_concentration, alpha, beta):
    """Continuous-pulse appearance with an additive 0 h technical background."""
    time_h = np.asarray(time_h, dtype=float)
    beta = float(max(beta, 0.0))
    alpha = float(max(alpha, 0.0))
    if beta <= 1e-10:
        appearance = alpha * time_h
    else:
        appearance = alpha / beta * (1.0 - np.exp(-beta * time_h))
    return float(max(background_concentration, 0.0)) + appearance


def fit_alpha_given_beta(times, new_concentration, beta, background_concentration):
    """Closed-form nonnegative least-squares estimate of alpha with beta fixed."""
    times = np.asarray(times, dtype=float)
    observed = np.asarray(new_concentration, dtype=float)
    valid = np.isfinite(times) & np.isfinite(observed)
    times = times[valid]
    observed = observed[valid]
    positive = times > 0
    if positive.sum() < 2 or not np.isfinite(beta) or beta < 0:
        return {
            "alpha": np.nan,
            "r2_all": np.nan,
            "r2_positive": np.nan,
            "rmse_positive": np.nan,
            "at_zero_bound": False,
        }

    t_positive = times[positive]
    y_positive = observed[positive] - float(max(background_concentration, 0.0))
    if beta <= 1e-10:
        design = t_positive
    else:
        design = (1.0 - np.exp(-beta * t_positive)) / beta

    denominator = float(np.dot(design, design))
    raw_alpha = (
        float(np.dot(design, y_positive) / denominator)
        if denominator > 1e-14
        else np.nan
    )
    alpha = float(max(raw_alpha, 0.0)) if np.isfinite(raw_alpha) else np.nan
    prediction = new_concentration_model(
        times,
        background_concentration,
        alpha,
        beta,
    )
    return {
        "alpha": alpha,
        "r2_all": safe_r2(observed, prediction),
        "r2_positive": safe_r2(observed[positive], prediction[positive]),
        "rmse_positive": rmse(observed[positive], prediction[positive]),
        "at_zero_bound": bool(np.isfinite(raw_alpha) and raw_alpha <= 0),
    }


def linear_fit(times, values, sign: float):
    times = np.asarray(times, dtype=float)
    values = np.asarray(values, dtype=float)
    valid = np.isfinite(times) & np.isfinite(values)
    times = times[valid]
    values = values[valid]
    if len(times) < 3 or len(np.unique(times)) < 3:
        return {
            "raw_slope": np.nan,
            "parameter": np.nan,
            "intercept": np.nan,
            "r2": np.nan,
            "rmse": np.nan,
            "pvalue": np.nan,
        }
    result = stats.linregress(times, values)
    prediction = result.intercept + result.slope * times
    return {
        "raw_slope": float(result.slope),
        "parameter": float(sign * result.slope),
        "intercept": float(result.intercept),
        "r2": float(result.rvalue**2),
        "rmse": rmse(values, prediction),
        "pvalue": float(result.pvalue),
    }
