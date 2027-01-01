"""Command-line interface.

    python -m maturity.cli calibrate examples/calibration.csv
    python -m maturity.cli estimate examples/field_log.csv --target 15 --out results/example_estimate.csv
"""
import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

from . import __version__
from .data import FUNCTIONS, PARAMETERS_PATH, ROOT, load_calibration_tests, load_parameters, load_temperature_log
from .functions import age_factor, both_indices
from .strength import estimate_strength, fit_log, time_to_strength

CALIBRATION_PATH = ROOT / "results" / "calibration.json"
UNITS = {"nurse_saul": "deg C-h", "arrhenius": "h equivalent age"}
PARAM_KEYS = ("datum_temperature_c", "activation_energy_j_per_mol", "reference_temperature_c")


def _shown(path):
    """Path relative to the working directory when that is possible (shorter to read)."""
    try:
        return Path(os.path.relpath(path)).as_posix()
    except ValueError:      # different drive on Windows
        return str(path)


def calibration_maturity(tests, params, log=None):
    """Temperature-time factor and equivalent age of each calibration test."""
    age = tests["age_hours"].to_numpy(float)
    if log is not None:
        hours = log["elapsed_hours"].to_numpy(float)
        if age.max() > hours[-1]:
            raise ValueError(f"a test age ({age.max():g} h) is later than the end of the temperature log ({hours[-1]:g} h)")
        ttf, te = both_indices(hours, log["temp_c"].to_numpy(float), params)
        return np.interp(age, hours, ttf), np.interp(age, hours, te)
    temp = tests["temp_c"].to_numpy(float)
    ttf = np.maximum(temp - params["datum_temperature_c"], 0.0) * age
    te = age_factor(temp, params["activation_energy_j_per_mol"], params["reference_temperature_c"]) * age
    return ttf, te


def cmd_calibrate(args):
    params = load_parameters(args.config)
    function = args.function or params["maturity_function"]
    log = load_temperature_log(args.log) if args.log else None
    tests = load_calibration_tests(args.tests, need_temperature=log is None)
    ttf, te = calibration_maturity(tests, params, log)
    cal = fit_log(ttf if function == "nurse_saul" else te, tests["strength_mpa"].to_numpy(float))
    cal = {"maturity_function": function, "maturity_units": UNITS[function], **cal,
           **{k: float(params[k]) for k in PARAM_KEYS}, "source": Path(args.tests).name}
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(cal, indent=2), encoding="utf-8")

    print(f"Calibration from {len(tests)} tests in {args.tests}")
    print(f"Datum {cal['datum_temperature_c']:g} deg C, activation energy {cal['activation_energy_j_per_mol']:g} J/mol, "
          f"reference {cal['reference_temperature_c']:g} deg C")
    print(f"{'age_h':>7} {'TTF_degC-h':>11} {'eq_age_h':>9} {'strength_MPa':>13}")
    for a, m, e, s in zip(tests["age_hours"], ttf, te, tests["strength_mpa"]):
        print(f"{a:7.1f} {m:11.0f} {e:9.1f} {s:13.1f}")
    print(f"Fitted to {function} maturity M ({cal['maturity_units']}):  S = {cal['a']:.2f} + {cal['b']:.2f} * log10(M)  MPa")
    print(f"R2 = {cal['r2']:.4f}, residual standard error = {cal['residual_std_error_mpa']:.2f} MPa, points = {cal['n_points']}")
    print(f"Calibrated maturity range: {cal['maturity_min']:.0f} to {cal['maturity_max']:.0f} {cal['maturity_units']}")
    if cal["n_points"] < 5:
        print("Note: fewer than 5 points; the fit is poorly constrained.")
    print(f"Saved to {_shown(out)}")


def cmd_estimate(args):
    cal = json.loads(Path(args.calibration).read_text(encoding="utf-8"))
    log = load_temperature_log(args.log)
    hours = log["elapsed_hours"].to_numpy(float)
    ttf, te = both_indices(hours, log["temp_c"].to_numpy(float), cal)
    index = ttf if cal["maturity_function"] == "nurse_saul" else te
    strength, flag = estimate_strength(cal, index)
    table = log[["elapsed_hours", "temp_c"]].copy()
    table["nurse_saul_degc_hours"] = np.round(ttf, 1)
    table["equivalent_age_hours"] = np.round(te, 2)
    table["est_strength_mpa"] = np.round(strength, 2)
    table["outside_calibration"] = flag
    table["elapsed_hours"] = table["elapsed_hours"].round(3)

    units = cal["maturity_units"]
    print(f"Log: {len(table)} readings over {hours[-1]:.1f} h, {table['temp_c'].min():g} to {table['temp_c'].max():g} deg C")
    print(f"Strength from {cal['maturity_function']} maturity: S = {cal['a']:.2f} + {cal['b']:.2f} * log10(M), "
          f"calibrated for M = {cal['maturity_min']:.0f} to {cal['maturity_max']:.0f} {units}")
    print(f"{'hours':>7} {'temp_C':>7} {'TTF_degC-h':>11} {'eq_age_h':>9} {'est_MPa':>8}  outside_calibration")
    step = max(1, int(np.ceil(len(table) / args.rows)))
    shown = sorted(set(range(0, len(table), step)) | {len(table) - 1})
    for i in shown:
        s = "-" if np.isnan(strength[i]) else f"{strength[i]:.1f}"
        print(f"{hours[i]:7.1f} {table['temp_c'].iloc[i]:7.1f} {ttf[i]:11.0f} {te[i]:9.1f} {s:>8}  {flag[i]}".rstrip())
    if len(shown) < len(table):
        print(f"({len(shown)} of {len(table)} rows shown; use --out for the full table)")
    n_out = int((flag != "").sum())
    if n_out:
        print(f"WARNING: {n_out} of {len(table)} rows are outside the calibrated maturity range; "
              "those strengths are extrapolated and should not be relied on.")

    if args.target is not None:
        r = time_to_strength(hours, index, cal, args.target)
        print(f"Target {args.target:g} MPa needs M = {r['maturity_needed']:.0f} {units}.")
        if r["reached"]:
            print(f"Estimated to be reached {r['hours']:.1f} h after the first reading.")
        else:
            print(f"NOT reached within the log (maturity at the last reading: {index[-1]:.0f} {units}).")
        if r["extrapolated"]:
            print("WARNING: the target lies outside the calibrated maturity range; this is an extrapolation.")
    if args.out:
        Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        table.to_csv(args.out, index=False)
        print(f"Saved to {args.out}")
    print("Research prototype. Do not use this output to decide when to strip forms, apply load or open a structure.")


def main(argv=None):
    p = argparse.ArgumentParser(prog="maturity", description="Estimate early-age concrete strength from its temperature history (maturity method).")
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="command", required=True)

    c = sub.add_parser("calibrate", help="fit the strength-maturity relationship from cylinder tests")
    c.add_argument("tests", help="CSV with columns age_hours, strength_mpa and temp_c (average curing temperature)")
    c.add_argument("--log", help="temperature log of the calibration cylinders; replaces the temp_c column")
    c.add_argument("--function", choices=FUNCTIONS, help="maturity index to fit (default: from the config file)")
    c.add_argument("--config", default=str(PARAMETERS_PATH))
    c.add_argument("--out", default=str(CALIBRATION_PATH), help="where to save the calibration (JSON)")
    c.set_defaults(func=cmd_calibrate)

    e = sub.add_parser("estimate", help="estimate strength over time from a field temperature log")
    e.add_argument("log", help="CSV with columns temp_c and either timestamp or elapsed_hours")
    e.add_argument("--target", type=float, help="target strength, MPa; reports when it is reached")
    e.add_argument("--calibration", default=str(CALIBRATION_PATH), help="calibration file written by 'calibrate'")
    e.add_argument("--rows", type=int, default=20, help="maximum number of rows to print")
    e.add_argument("--out", help="save the full table to this CSV file")
    e.set_defaults(func=cmd_estimate)

    args = p.parse_args(argv)
    try:
        args.func(args)
    except (ValueError, OSError) as err:
        print(f"Error: {err}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
