# Concrete Maturity Estimator

A free, open-source tool for estimating the in-place compressive strength of concrete at early age from its temperature history, using the maturity method described in ASTM C1074. It does two things:

1. **Calibrate** – takes cylinder strength tests at several ages, computes the maturity of each, and fits a strength-maturity relationship for the mixture.
2. **Estimate** – takes a temperature log from the concrete in the structure, computes its maturity over time, and reports the estimated strength and the time at which a target strength is reached.

> **Status: prototype, version 0.1.** This is research software. It does not replace the governing standard, the project specification or the engineer's judgment, and it must not be used to decide when to strip forms, apply load or open a structure. See [Limitations](#limitations).

It is a companion to the author's other tools: the [Sustainable Materials Selector](https://github.com/mdshahajalal118/sustainable-materials-selector), which ranks candidate mixes before they are used, and the [Concrete Acceptance Checker](https://github.com/mdshahajalal118/concrete-acceptance-checker), which checks strength test results after placement.

## Example

The example files are made up for demonstration. They are not measurements.

```
python -m maturity.cli calibrate examples/calibration.csv
python -m maturity.cli estimate examples/field_log.csv --target 15 --out results/example_estimate.csv
```

Output of `calibrate`:

```
Calibration from 5 tests in examples/calibration.csv
Datum 0 deg C, activation energy 40000 J/mol, reference 20 deg C
  age_h  TTF_degC-h  eq_age_h  strength_MPa
   24.0         540      27.6           8.9
   72.0        1584      80.5          18.7
  168.0        3612     182.6          26.4
  336.0        7224     365.3          31.2
  672.0       14112     710.6          36.8
Fitted to nurse_saul maturity M (deg C-h):  S = -44.32 + 19.64 * log10(M)  MPa
R2 = 0.9976, residual standard error = 0.62 MPa, points = 5
Calibrated maturity range: 540 to 14112 deg C-h
Saved to results/calibration.json
```

Output of `estimate`:

```
Log: 19 readings over 96.0 h, 10.5 to 42 deg C
Strength from nurse_saul maturity: S = -44.32 + 19.64 * log10(M), calibrated for M = 540 to 14112 deg C-h
  hours  temp_C  TTF_degC-h  eq_age_h  est_MPa  outside_calibration
    0.0    16.0           0       0.0        -  below
    1.0    16.5          16       0.8      0.0  below
    3.0    19.0          52       2.6      0.0  below
    6.0    25.5         118       6.0      0.0  below
    9.5    33.0         221      11.9      1.7  below
   12.0    38.5         310      17.7      4.6  below
   16.0    42.0         471      29.3      8.2  below
   20.0    40.5         636      41.4     10.7
   24.0    37.0         791      52.2     12.6
   28.0    33.5         932      61.2     14.0
   34.0    28.0        1117      72.1     15.5
   40.0    22.5        1268      80.1     16.6
   46.0    17.0        1387      86.1     17.4
   48.0    16.0        1420      87.8     17.6
   54.0    18.5        1523      92.9     18.2
   60.0    15.0        1624      97.9     18.7
   72.0    11.5        1783     106.1     19.5
   84.0    13.0        1930     113.8     20.2
   96.0    10.5        2071     121.3     20.8
WARNING: 7 of 19 rows are outside the calibrated maturity range; those strengths are extrapolated and should not be relied on.
Target 15 MPa needs M = 1049 deg C-h.
Estimated to be reached 31.8 h after the first reading.
Saved to results/example_estimate.csv
Research prototype. Do not use this output to decide when to strip forms, apply load or open a structure.
```

In this made-up example the first seven readings have less maturity than the youngest calibration test (24 hours), so their strengths are marked as extrapolated. `TTF` is the Nurse-Saul temperature-time factor and `eq_age_h` is the Arrhenius equivalent age. Both are always reported; the strength comes from the one the calibration was fitted to.

## Installation

Python 3.10 or later.

```
pip install -r requirements.txt
python -m pytest -q
```

The tests need `pytest`, which is not in `requirements.txt`.

## How it works

- **Nurse-Saul temperature-time factor.** `M = sum of (Ta − T0) × Δt`, in °C·hours, where `Ta` is the average concrete temperature during the time step `Δt` and `T0` is the datum temperature. Time steps may be unequal (trapezoidal rule). Temperature at or below the datum adds nothing; it never subtracts.
- **Arrhenius equivalent age.** `te = sum of exp(−(E/R) × (1/T − 1/Tr)) × Δt`, in hours at the reference temperature, with `T` and `Tr` in kelvin, `E` the activation energy in J/mol and `R = 8.314 J/(mol·K)`.
- **Strength-maturity relationship.** `S = a + b × log10(M)`, fitted by least squares to the calibration tests. `calibrate` reports R², the residual standard error in MPa and the number of points, and saves the fit to `results/calibration.json`.
- **Estimate.** `estimate` applies the saved fit to the field maturity. Readings outside the maturity range covered by the calibration tests are flagged, not silently extrapolated.
- **Target strength.** The maturity needed for the target is `10^((S − a) / b)`. The time it is reached is interpolated between readings. If the log ends first, the tool says so and does not project forward.

More detail is in [docs/METHOD.md](docs/METHOD.md).

## Inputs

Calibration tests: one row per test age. `strength_mpa` is the average of the companion cylinders and `temp_c` is their average curing temperature up to that age.

```
age_hours,temp_c,strength_mpa
```

If the cylinders' temperature was logged, pass the log with `--log` and the `temp_c` column is not needed.

Temperature log: one row per reading, in time order, starting when the concrete is placed. Use either a timestamp or elapsed hours.

```
timestamp,temp_c
elapsed_hours,temp_c
```

Lines starting with `#` are ignored. A missing or non-numeric value stops the program with a message naming the column and row; the tool does not fill gaps.

## Parameters

The datum temperature, activation energy, reference temperature and the choice of maturity function are in `config/parameters.yaml`. **The defaults (0 °C, 40,000 J/mol, 20 °C) are typical starting values, not values for your mixture.** ASTM C1074 has procedures for determining the datum temperature and activation energy for the actual mixture. `calibrate` stores the parameters it used in the calibration file and `estimate` reads them from there, so both steps always use the same values. Use `--function arrhenius` to fit strength against equivalent age.

## Limitations

- **Not validated.** The tool has not been compared with field or laboratory measurements. The example numbers are made up. The tests check the arithmetic only.
- **Default parameters are placeholders.** Results change with the datum temperature and activation energy, and the right values depend on the cement, supplementary materials and admixtures.
- **One functional form.** Only the logarithmic strength-maturity relationship is fitted. It gives no strength at zero maturity, negative values at very low maturity (reported as 0), and no upper limit at late ages.
- **No uncertainty on the estimate.** The residual standard error of the fit is reported, but no confidence or prediction band is put on the estimated strength or on the time to the target.
- **Same mixture assumed.** The estimate applies only to concrete with the same materials and proportions as the calibration cylinders. The tool cannot detect a change in the mix, poor consolidation or lack of curing moisture. ASTM C1074 calls for other checks before critical operations; the tool does not perform them.
- **One sensor at a time.** The result is for the location of the sensor. Choosing critical locations in the structure is up to the user.
- **High early temperatures.** The maturity method does not account for the lower long-term strength of concrete cured at high early temperature.
- **Temperature between readings is assumed linear.** Long gaps between readings reduce accuracy. Below the datum the Nurse-Saul function stops, while the Arrhenius function still adds a small amount.
- **SI units only** (°C, hours, MPa).

## References

- ASTM C1074, *Standard Practice for Estimating Concrete Strength by the Maturity Method*. ASTM International. Consult the current edition.
- ACI 228.1R, *Report on Methods for Estimating In-Place Concrete Strength*. American Concrete Institute.
- Saul, A. G. A. (1951). Principles underlying the steam curing of concrete at atmospheric pressure. *Magazine of Concrete Research*, 2(6), 127–140.
- Freiesleben Hansen, P., and Pedersen, E. J. (1977). Maturity computer for controlled curing and hardening of concrete. *Nordisk Betong*, 1, 19–34.
- Carino, N. J., and Lew, H. S. (2001). The maturity method: from theory to application. *Proceedings of the 2001 Structures Congress and Exposition*, ASCE.

## About

Written by Mohammad Shahjalal, Ph.D. student in Industrial Engineering, Lamar University. The first version was written with AI coding assistance.

## Licence

MIT Licence (see [LICENSE](LICENSE)).
