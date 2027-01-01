"""Tests for the maturity functions and the strength relationship. Run with:  python -m pytest -q"""
import math

import numpy as np
import pytest

from maturity.functions import age_factor, equivalent_age, nurse_saul
from maturity.strength import estimate_strength, fit_log, time_to_strength


def test_constant_temperature_hand_value():
    # 20 deg C for 24 h with a datum of -10 deg C: (20 + 10) * 24 = 720 deg C-hours
    assert nurse_saul([0, 24], [20, 20], -10)[-1] == pytest.approx(720.0)


def test_irregular_steps_use_the_trapezoidal_rule():
    # steps of 1 h, 3 h and 0.5 h: 15*1 + 25*3 + 25*0.5 = 102.5 with datum 0
    m = nurse_saul([0, 1, 4, 4.5], [10, 20, 30, 20], 0)
    assert m == pytest.approx([0, 15, 90, 102.5])


def test_at_or_below_datum_adds_nothing():
    assert nurse_saul([0, 10, 20], [-5, 0, -20], 0)[-1] == 0.0
    m = nurse_saul([0, 10, 20, 30], [10, 10, -30, -30], 0)
    assert (np.diff(m) >= 0).all()          # never decreases
    assert m[-1] == pytest.approx(100 + 0.5 * 10 * 2.5)   # second step is above the datum for 2.5 h


def test_step_crossing_the_datum_counts_only_the_part_above():
    # -5 to +5 deg C over 1 h: above the datum for 0.5 h, mean 2.5 above -> 1.25
    assert nurse_saul([0, 1], [-5, 5], 0)[-1] == pytest.approx(1.25)


def test_equivalent_age_equals_elapsed_time_at_reference_temperature():
    te = equivalent_age([0, 5, 12, 48], [23, 23, 23, 23], 40000, 23)
    assert te == pytest.approx([0, 5, 12, 48])


def test_age_factor_hand_value():
    # E = 40000 J/mol, 30 deg C against 20 deg C: exp(4810.9 * (1/293.15 - 1/303.15)) = 1.718
    expected = math.exp(40000 / 8.314462618 * (1 / 293.15 - 1 / 303.15))
    assert float(age_factor(30, 40000, 20)) == pytest.approx(expected)
    assert expected == pytest.approx(1.718, abs=0.001)
    assert equivalent_age([0, 10], [30, 30], 40000, 20)[-1] == pytest.approx(10 * expected)
    assert float(age_factor(10, 40000, 20)) < 1 < float(age_factor(30, 40000, 20))


def test_bad_histories_are_rejected():
    with pytest.raises(ValueError, match="missing"):
        nurse_saul([0, 1, 2], [20, float("nan"), 20], 0)
    with pytest.raises(ValueError, match="increase"):
        equivalent_age([0, 2, 2], [20, 20, 20], 40000, 20)


def test_fit_recovers_an_exact_relationship():
    m = np.array([500.0, 1500, 4000, 9000, 15000])
    cal = fit_log(m, -20 + 12 * np.log10(m))
    assert cal["a"] == pytest.approx(-20)
    assert cal["b"] == pytest.approx(12)
    assert cal["r2"] == pytest.approx(1.0)
    assert cal["residual_std_error_mpa"] == pytest.approx(0, abs=1e-9)
    assert (cal["n_points"], cal["maturity_min"], cal["maturity_max"]) == (5, 500, 15000)


def test_fit_quality_hand_value():
    # log10(M) = 1, 2, 3 and S = 1, 2, 4: slope 1.5, intercept -2/3, SSE = 1/6, RSE = sqrt(1/6)
    cal = fit_log([10, 100, 1000], [1, 2, 4])
    assert cal["b"] == pytest.approx(1.5)
    assert cal["a"] == pytest.approx(-2 / 3)
    assert cal["residual_std_error_mpa"] == pytest.approx(math.sqrt(1 / 6))
    assert cal["r2"] == pytest.approx(1 - (1 / 6) / (14 / 3))


def test_fit_rejects_unusable_data():
    with pytest.raises(ValueError):
        fit_log([100, 200], [5, 10])                # too few points
    with pytest.raises(ValueError):
        fit_log([0, 200, 400], [5, 10, 12])         # zero maturity
    with pytest.raises(ValueError):
        fit_log([100, 200, 400], [12, 10, 5])       # strength falling with maturity


CAL = {"a": -20.0, "b": 12.0, "maturity_min": 500.0, "maturity_max": 15000.0}


def test_extrapolation_is_flagged():
    s, flag = estimate_strength(CAL, [0, 10, 100, 500, 1000, 15000, 20000])
    assert math.isnan(s[0]) and s[1] == 0.0          # undefined at zero, never negative
    assert s[4] == pytest.approx(16.0)
    assert list(flag) == ["below", "below", "below", "", "", "", "above"]


def test_time_to_target_is_interpolated():
    hours, m = [0, 10, 20, 30], [0, 500, 1500, 2500]
    r = time_to_strength(hours, m, CAL, 16.0)        # needs M = 1000, halfway through the second step
    assert r["reached"] and not r["extrapolated"]
    assert r["maturity_needed"] == pytest.approx(1000)
    assert r["hours"] == pytest.approx(15.0)


def test_target_not_reached_or_outside_calibration():
    r = time_to_strength([0, 10], [0, 800], CAL, 16.0)
    assert not r["reached"] and r["hours"] is None
    assert time_to_strength([0, 10], [0, 800], CAL, 5.0)["extrapolated"]   # needs M = 121, below 500
