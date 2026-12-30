import json
import subprocess
import sys
from pathlib import Path

import pytest


CHECK = Path(__file__).resolve().parents[1] / "julia_runner/test/check_soot_regression.py"
HEADER = "boundary,ozone_ppb,rh,area_m_inv,half_s,theta_o3_60,theta_h2o_60,remaining_60,remaining_600"
REFERENCE = [
    "bath,100,0,0.001,168.097,0.27,0,0.79,0.076",
    "bath,100,0.25,0.001,191.020,0.24,0.12,0.82,0.105",
    "bath,30,0.25,0.001,518.89,0.09,0.15,0.93,0.45",
    "bath,1000,0,0.001,57.45,0.79,0,0.48,0.00055",
    "bath,10000,0,0.001,45.07,0.97,0,0.40,0.000093",
    "bath,100000,0,0.001,43.79,0.99,0,0.39,0.000075",
    "closed,100,0.25,0.1,200.41,0.23,0.13,0.83,0.12",
    "closed,100,0,0.001,168.18,0.27,0,0.80,0.076",
]
EQUILIBRIUM = "equilibrium,bath,100,0.0,0.001,158.67949,missing,missing,0.769439,0.072735,missing,missing"


def run_check(folder, rows, reference=REFERENCE):
    log, ref = folder / "julia.log", folder / "reference.csv"
    log.write_text(f"kinetics,{HEADER},gamma_net_60,gamma_net_600\n" + "\n".join(rows))
    ref.write_text(HEADER + "\n" + "\n".join(reference))
    return subprocess.run(
        [sys.executable, CHECK, log, ref], text=True, capture_output=True, cwd=folder,
    )


@pytest.fixture
def outputs():
    return [EQUILIBRIUM, *(f"explicit,{line},1.6e-5,1.5e-6" for line in REFERENCE)]


def test_matches_cases_by_conditions_and_reports_max_errors(tmp_path, outputs):
    outputs[1] = outputs[1].replace("168.097", "168.0971")
    outputs[2] = outputs[2].replace("0.105", "0.1050008")
    result = run_check(tmp_path, reversed(outputs))
    assert result.returncode == 0, result.stderr
    summary = json.loads(result.stdout)
    assert summary["cases"] == 8
    assert summary["max_half_relative_error"] == pytest.approx(0.0001 / 168.097)
    assert summary["max_fraction_error"] == pytest.approx(8e-7)
    assert summary["dry_half_s"] == 168.0971
    assert summary["equilibrium_half_s"] == 158.67949
    assert summary["closed_wet_half_s"] == 200.41


@pytest.mark.parametrize("index,old,new,message", [
    (1, "168.097", "168.098", "half_s"),
    (2, "0.105", "0.105002", "remaining_600"),
    (2, "0.24", "nan", "invalid"),
    (5, "1.6e-5", "Inf", "invalid"),
    (1, "1.5e-6", "1.7e-5", "aging"),
    (0, "158.67949", "159", "equilibrium"),
    (0, "missing", "0", "missing"),
    (2, "0.25", "0.35", "extra"),
])
def test_rejects_bad_measurements(tmp_path, outputs, index, old, new, message):
    outputs[index] = outputs[index].replace(old, new)
    result = run_check(tmp_path, outputs)
    assert result.returncode != 0 and not result.stdout
    assert message in result.stderr


def test_requires_one_row_per_case(tmp_path, outputs):
    for rows in (outputs[1:], outputs[:-1], outputs + [outputs[1]]):
        assert run_check(tmp_path, rows).returncode != 0
    assert run_check(tmp_path, outputs, REFERENCE + [REFERENCE[0]]).returncode != 0


def test_saturation_is_checked_even_when_both_inputs_agree(tmp_path, outputs):
    reference = [line.replace("43.79", "44.79") for line in REFERENCE]
    outputs[6] = outputs[6].replace("43.79", "44.79")
    result = run_check(tmp_path, outputs, reference)
    assert result.returncode != 0 and "saturation" in result.stderr
