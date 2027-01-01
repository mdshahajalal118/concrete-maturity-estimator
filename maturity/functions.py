"""Maturity functions: Nurse-Saul temperature-time factor and Arrhenius equivalent age."""
import numpy as np
from scipy.integrate import cumulative_trapezoid

R_GAS = 8.314462618  # universal gas constant, J/(mol K)
KELVIN = 273.15


def _history(hours, temps_c):
    """Return the temperature history as two float arrays after checking it."""
    t = np.asarray(hours, dtype=float)
    temp = np.asarray(temps_c, dtype=float)
    if t.ndim != 1 or t.shape != temp.shape or t.size == 0:
        raise ValueError("time and temperature must be one-dimensional, non-empty and the same length")
    if np.isnan(t).any() or np.isnan(temp).any():
        raise ValueError("the temperature history contains missing values")
    if (np.diff(t) <= 0).any():
        raise ValueError("time must increase from one reading to the next")
    if (temp <= -KELVIN).any():
        raise ValueError("temperature below absolute zero")
    return t, temp


def nurse_saul(hours, temps_c, datum_c):
    """Cumulative temperature-time factor in deg C-hours at each reading.

    M(t) = integral of max(T - T0, 0) dt. Temperature is taken as linear between
    readings (trapezoidal rule). Where a step crosses the datum only the part
    above the datum is counted, so a cold period never reduces the maturity.
    """
    t, temp = _history(hours, temps_c)
    d = temp - datum_c
    d0, d1, dt = d[:-1], d[1:], np.diff(t)
    hi, lo = np.maximum(d0, d1), np.minimum(d0, d1)
    area = np.where(lo >= 0, 0.5 * (d0 + d1) * dt, 0.0)           # whole step above the datum
    crossing = (hi > 0) & (lo < 0)
    span = np.where(crossing, hi - lo, 1.0)
    area = np.where(crossing, 0.5 * hi * hi / span * dt, area)      # triangle above the datum
    return np.concatenate([[0.0], np.cumsum(area)])


def age_factor(temp_c, activation_energy, reference_c):
    """Arrhenius age conversion factor: rate at temp_c divided by rate at reference_c."""
    temp_k = np.asarray(temp_c, dtype=float) + KELVIN
    return np.exp(-(activation_energy / R_GAS) * (1.0 / temp_k - 1.0 / (reference_c + KELVIN)))


def equivalent_age(hours, temps_c, activation_energy, reference_c):
    """Cumulative equivalent age in hours at the reference temperature at each reading.

    te(t) = integral of exp(-(E/R) (1/T - 1/Tr)) dt with T and Tr in kelvin,
    by the trapezoidal rule on the age conversion factor.
    """
    t, temp = _history(hours, temps_c)
    return cumulative_trapezoid(age_factor(temp, activation_energy, reference_c), t, initial=0.0)


def both_indices(hours, temps_c, params):
    """Return (temperature-time factor, equivalent age) for the parameters in the config."""
    ttf = nurse_saul(hours, temps_c, params["datum_temperature_c"])
    te = equivalent_age(hours, temps_c, params["activation_energy_j_per_mol"], params["reference_temperature_c"])
    return ttf, te
