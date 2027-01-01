"""Strength-maturity relationship: S = a + b * log10(M)."""
import numpy as np
from scipy import stats


def fit_log(maturity, strength_mpa):
    """Least-squares fit of S = a + b*log10(M). Returns the coefficients and fit quality."""
    m = np.asarray(maturity, dtype=float)
    s = np.asarray(strength_mpa, dtype=float)
    if m.size < 3:
        raise ValueError("at least 3 calibration points are needed to fit and judge the relationship")
    if (m <= 0).any():
        raise ValueError("every calibration point needs a maturity above zero (check the temperatures and the datum)")
    if np.ptp(m) == 0:
        raise ValueError("the calibration points all have the same maturity")
    fit = stats.linregress(np.log10(m), s)
    if fit.slope <= 0:
        raise ValueError("fitted strength does not increase with maturity; check the calibration data")
    residuals = s - (fit.intercept + fit.slope * np.log10(m))
    return {
        "a": float(fit.intercept),
        "b": float(fit.slope),
        "r2": float(fit.rvalue ** 2),
        "residual_std_error_mpa": float(np.sqrt(np.sum(residuals ** 2) / (m.size - 2))),
        "n_points": int(m.size),
        "maturity_min": float(m.min()),
        "maturity_max": float(m.max()),
    }


def estimate_strength(cal, maturity):
    """Estimated strength (MPa) and a range flag for each maturity value.

    The flag is "below" or "above" when the maturity is outside the range covered
    by the calibration tests, and "" inside it. Strength is not defined at zero
    maturity (returned as NaN) and is not allowed to go below zero.
    """
    m = np.asarray(maturity, dtype=float)
    s = np.full(m.shape, np.nan)
    pos = m > 0
    s[pos] = np.maximum(cal["a"] + cal["b"] * np.log10(m[pos]), 0.0)
    flag = np.where(m < cal["maturity_min"], "below", np.where(m > cal["maturity_max"], "above", ""))
    return s, flag


def time_to_strength(hours, maturity, cal, target_mpa):
    """Elapsed time at which the estimated strength first reaches target_mpa.

    The maturity needed for the target is found from the fitted relationship and
    located in the log by linear interpolation between readings.
    """
    t = np.asarray(hours, dtype=float)
    m = np.asarray(maturity, dtype=float)
    needed = float(10 ** ((target_mpa - cal["a"]) / cal["b"]))
    out = {
        "target_mpa": float(target_mpa),
        "maturity_needed": needed,
        "extrapolated": not (cal["maturity_min"] <= needed <= cal["maturity_max"]),
        "reached": bool(m[-1] >= needed),
        "hours": None,
    }
    if out["reached"]:
        i = int(np.argmax(m >= needed))
        if i == 0:
            out["hours"] = float(t[0])
        else:
            out["hours"] = float(t[i - 1] + (needed - m[i - 1]) / (m[i] - m[i - 1]) * (t[i] - t[i - 1]))
    return out
