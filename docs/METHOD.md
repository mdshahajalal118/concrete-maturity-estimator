# Method

This note describes what the code does, in the author's own words. It is not a copy or a summary of ASTM C1074; read the standard itself before using the maturity method on a project.

## 1. Temperature history

The input is a list of readings `(t_i, T_i)`: elapsed time in hours and concrete temperature in °C. Time zero is the first reading, which should be taken when the concrete is placed. The readings may be unevenly spaced. Temperature is taken to vary linearly between readings.

## 2. Nurse-Saul temperature-time factor

```
M(t) = integral from 0 to t of max(T − T0, 0) dt        [°C·hours]
```

`T0` is the datum temperature. For a step from reading `i` to reading `i+1` of length `dt`:

```
both readings at or above T0:   dM = ((T_i − T0) + (T_i+1 − T0)) / 2 × dt      (trapezoidal rule)
both readings at or below T0:   dM = 0
one above and one below:        dM = 0.5 × h² / (h − l) × dt
```

where `h` is the higher and `l` the lower of the two values of `T − T0`. The last line is the area of the triangle above the datum, so a cold period adds nothing and never subtracts.

Hand check: a constant 20 °C for 24 h with `T0 = −10 °C` gives `(20 + 10) × 24 = 720 °C·hours`.

## 3. Arrhenius equivalent age

```
te(t) = integral from 0 to t of exp( −(E / R) × (1/T − 1/Tr) ) dt        [hours at Tr]
```

`E` is the apparent activation energy in J/mol, `R = 8.314 J/(mol·K)`, and `T` and `Tr` (the reference temperature) are in kelvin (°C + 273.15). The exponential is the age conversion factor: how fast the concrete gains strength at `T` compared with `Tr`. It is evaluated at each reading and integrated by the trapezoidal rule.

Hand checks: when `T = Tr` the factor is 1 and equivalent age equals elapsed time. With `E = 40,000 J/mol`, 30 °C against a reference of 20 °C gives a factor of about 1.72.

The factor is always positive, so the equivalent age keeps growing slowly at low temperatures. No datum cut-off is applied to it.

Standards usually write both functions as a sum over intervals using the average temperature of each interval. For the Nurse-Saul function that is the same as the trapezoidal rule above. For the Arrhenius function the two differ slightly when the temperature changes a lot within one step; the difference shrinks as the readings get closer together.

## 4. Calibration

Each row of the calibration file is a strength test at a known age. Its maturity is computed in one of two ways:

- from the `temp_c` column, treated as a constant curing temperature: `M = max(T − T0, 0) × age` and `te = factor(T) × age`;
- or, with `--log`, from a temperature log of the cylinders, integrating as in sections 2 and 3 and interpolating to each test age.

The strength-maturity relationship is then fitted by ordinary least squares:

```
S = a + b × log10(M)
```

where `M` is the temperature-time factor (default) or the equivalent age, whichever is chosen in `config/parameters.yaml` or with `--function`. The fit is refused if there are fewer than three points, if any maturity is zero, or if `b` is not positive.

Reported fit quality, with `n` points and residuals `e_i = S_i − (a + b log10 M_i)`:

```
R²  = 1 − sum(e_i²) / sum((S_i − mean S)²)
residual standard error = sqrt( sum(e_i²) / (n − 2) )        [MPa]
```

The coefficients, the fit quality, the smallest and largest calibration maturity, and the three parameters (`T0`, `E`, `Tr`) are saved to a JSON file.

## 5. Field estimate

`estimate` reads the calibration file and uses the parameters stored in it, so the field maturity is always computed the same way as the calibration maturity. It reports both indices at every reading and the strength from the fitted relationship.

- At zero maturity the logarithm is undefined and no strength is given.
- A negative fitted value is reported as 0.
- Any reading whose maturity is below the smallest or above the largest calibration maturity is marked `below` or `above`. The number is still shown, but it is an extrapolation of the fitted line and the program prints a warning.

## 6. Time to a target strength

The maturity needed for the target strength `S*` is `M* = 10^((S* − a) / b)`. The program finds the first step in the log where the maturity passes `M*` and interpolates linearly within that step. If the last reading is still below `M*` it says the target was not reached; it does not project beyond the log. If `M*` is outside the calibrated range a warning is printed.

## 7. What the method assumes

The maturity method assumes that two samples of the same mixture with the same maturity have the same strength, whatever their temperature histories. This holds only approximately. It also assumes that the field concrete is the same mixture as the calibration cylinders and has enough moisture to keep hydrating. The method says nothing about batching errors, consolidation or curing defects.
