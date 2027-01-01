"""End-to-end tests of the command line and the CSV readers."""
import json
from pathlib import Path

import pandas as pd
import pytest

from maturity.cli import main
from maturity.data import load_parameters, load_temperature_log

ROOT = Path(__file__).resolve().parent.parent
CAL_CSV = "age_hours,temp_c,strength_mpa\n24,20,10\n72,20,18\n168,20,24\n336,20,29\n672,20,34\n"


@pytest.fixture
def cal_file(tmp_path):
    (tmp_path / "cal.csv").write_text(CAL_CSV, encoding="utf-8")
    out = tmp_path / "calibration.json"
    assert main(["calibrate", str(tmp_path / "cal.csv"), "--out", str(out)]) == 0
    return out


def test_default_parameters_load():
    p = load_parameters()
    assert p["maturity_function"] == "nurse_saul"
    assert p["activation_energy_j_per_mol"] > 0


def test_calibrate_writes_the_fit(cal_file):
    cal = json.loads(cal_file.read_text(encoding="utf-8"))
    datum = load_parameters()["datum_temperature_c"]
    assert cal["n_points"] == 5
    assert cal["maturity_min"] == pytest.approx((20 - datum) * 24)
    assert cal["maturity_max"] == pytest.approx((20 - datum) * 672)
    assert 0.98 < cal["r2"] <= 1.0


def test_calibrate_with_arrhenius_and_a_temperature_log(tmp_path):
    (tmp_path / "cal.csv").write_text("age_hours,strength_mpa\n24,10\n72,18\n168,24\n", encoding="utf-8")
    (tmp_path / "log.csv").write_text("elapsed_hours,temp_c\n0,20\n100,20\n200,20\n", encoding="utf-8")
    out = tmp_path / "c.json"
    assert main(["calibrate", str(tmp_path / "cal.csv"), "--log", str(tmp_path / "log.csv"),
                 "--function", "arrhenius", "--out", str(out)]) == 0
    cal = json.loads(out.read_text(encoding="utf-8"))
    ref = cal["reference_temperature_c"]
    assert ref == 20.0                       # so equivalent age equals the test age here
    assert (cal["maturity_min"], cal["maturity_max"]) == pytest.approx((24, 168))


def test_estimate_end_to_end(cal_file, tmp_path, capsys):
    log = tmp_path / "log.csv"
    log.write_text("elapsed_hours,temp_c\n0,20\n12,20\n48,20\n96,20\n", encoding="utf-8")
    out = tmp_path / "est.csv"
    assert main(["estimate", str(log), "--calibration", str(cal_file), "--target", "15", "--out", str(out)]) == 0
    text = capsys.readouterr().out
    table = pd.read_csv(out, keep_default_na=False)
    cal = json.loads(cal_file.read_text(encoding="utf-8"))
    assert table["nurse_saul_degc_hours"].iloc[-1] == pytest.approx((20 - cal["datum_temperature_c"]) * 96)
    assert table["equivalent_age_hours"].iloc[-1] == pytest.approx(96)
    assert list(table["outside_calibration"]) == ["below", "below", "", ""]
    assert "WARNING: 2 of 4 rows are outside the calibrated maturity range" in text
    needed_hours = 10 ** ((15 - cal["a"]) / cal["b"]) / (20 - cal["datum_temperature_c"])
    assert f"reached {needed_hours:.1f} h" in text


def test_estimate_reports_target_not_reached(cal_file, tmp_path, capsys):
    log = tmp_path / "log.csv"
    log.write_text("timestamp,temp_c\n2026-01-05 08:00,5\n2026-01-05 20:00,4\n2026-01-06 08:00,3\n", encoding="utf-8")
    assert main(["estimate", str(log), "--calibration", str(cal_file), "--target", "30"]) == 0
    assert "NOT reached within the log" in capsys.readouterr().out


def test_missing_temperature_is_a_clear_error(cal_file, tmp_path, capsys):
    log = tmp_path / "log.csv"
    log.write_text("elapsed_hours,temp_c\n0,20\n12,\n24,20\n", encoding="utf-8")
    assert main(["estimate", str(log), "--calibration", str(cal_file)]) == 2
    err = capsys.readouterr().err
    assert "temp_c" in err and "row(s) 2" in err


def test_log_reader_checks_order_and_columns(tmp_path):
    f = tmp_path / "log.csv"
    f.write_text("elapsed_hours,temp_c\n0,20\n5,21\n5,22\n", encoding="utf-8")
    with pytest.raises(ValueError, match="time order"):
        load_temperature_log(f)
    f.write_text("time,temp_c\n0,20\n5,21\n", encoding="utf-8")
    with pytest.raises(ValueError, match="elapsed_hours or timestamp"):
        load_temperature_log(f)


def test_timestamps_become_elapsed_hours():
    log = load_temperature_log(ROOT / "examples" / "field_log.csv")
    assert log["elapsed_hours"].iloc[0] == 0
    assert log["elapsed_hours"].iloc[4] == pytest.approx(9.5)     # 08:00 to 17:30
    assert log["elapsed_hours"].iloc[-1] == pytest.approx(96.0)
