"""Reading the parameter file and the CSV inputs."""
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parent.parent
PARAMETERS_PATH = ROOT / "config" / "parameters.yaml"
FUNCTIONS = ("nurse_saul", "arrhenius")
REQUIRED = ("maturity_function", "datum_temperature_c", "activation_energy_j_per_mol", "reference_temperature_c")


def load_parameters(path=PARAMETERS_PATH):
    params = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
    missing = [k for k in REQUIRED if k not in params]
    if missing:
        raise ValueError(f"{path}: missing parameter(s): {', '.join(missing)}")
    if params["maturity_function"] not in FUNCTIONS:
        raise ValueError(f"maturity_function must be one of {FUNCTIONS}")
    if params["activation_energy_j_per_mol"] <= 0:
        raise ValueError("activation_energy_j_per_mol must be positive")
    return params


def _read(path, columns):
    """Read a CSV, require the named numeric columns and refuse missing values."""
    df = pd.read_csv(path, comment="#", skipinitialspace=True)
    df.columns = [str(c).strip().lower() for c in df.columns]
    absent = [c for c in columns if c not in df.columns]
    if absent:
        raise ValueError(f"{path}: missing column(s): {', '.join(absent)}")
    if df.empty:
        raise ValueError(f"{path}: no data rows")
    for c in columns:
        df[c] = pd.to_numeric(df[c], errors="coerce")
        bad = df.index[df[c].isna()].tolist()
        if bad:
            rows = ", ".join(str(i + 1) for i in bad[:10])
            raise ValueError(f"{path}: missing or non-numeric value in column '{c}' at data row(s) {rows}. "
                             "Fill or remove these rows; the tool does not guess missing readings.")
    return df


def load_temperature_log(path):
    """Temperature log with columns temp_c and either elapsed_hours or timestamp.

    Returns a table with elapsed_hours (zero at the first reading) and temp_c.
    """
    head = pd.read_csv(path, comment="#", skipinitialspace=True, nrows=0)
    names = [str(c).strip().lower() for c in head.columns]
    if "elapsed_hours" in names:
        df = _read(path, ["elapsed_hours", "temp_c"])
        df["elapsed_hours"] = df["elapsed_hours"] - df["elapsed_hours"].iloc[0]
    elif "timestamp" in names:
        df = _read(path, ["temp_c"])
        stamps = pd.to_datetime(df["timestamp"], errors="coerce")
        bad = df.index[stamps.isna()].tolist()
        if bad:
            raise ValueError(f"{path}: missing or unreadable timestamp at data row(s) "
                             + ", ".join(str(i + 1) for i in bad[:10]))
        df["elapsed_hours"] = (stamps - stamps.iloc[0]).dt.total_seconds() / 3600.0
    else:
        raise ValueError(f"{path}: needs a column named elapsed_hours or timestamp")
    if len(df) < 2:
        raise ValueError(f"{path}: at least two readings are needed")
    if (df["elapsed_hours"].diff().iloc[1:] <= 0).any():
        raise ValueError(f"{path}: readings must be in time order with no repeated times")
    return df


def load_calibration_tests(path, need_temperature=True):
    """Calibration tests: age_hours, strength_mpa and (unless a log is supplied) temp_c."""
    df = _read(path, ["age_hours", "strength_mpa"] + (["temp_c"] if need_temperature else []))
    if (df["age_hours"] <= 0).any():
        raise ValueError(f"{path}: age_hours must be positive")
    return df
