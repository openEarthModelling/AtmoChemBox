import math

import pytest

from cantera_runner.examples.mcm_diurnal import scenario


def test_spring_equinox_geometry():
    assert math.isclose(scenario.zenith(12 * 3600), math.radians(35))
    assert all(scenario.zenith(hour * 3600) == math.pi / 2 for hour in (0, 5, 6, 18, 19, 24))
    assert math.isclose(scenario.zenith(9 * 3600), scenario.zenith(15 * 3600))


def test_trace_initial_state_and_wet_bath():
    assert math.isclose(scenario.AIR_CGS, 2.4614924955e19, rel_tol=1e-10)
    assert scenario.INITIAL == {"O3": 40, "NO": 0.2, "NO2": 1, "C5H8": 2, "CO": 100}
    assert scenario.WATER == 0.01
    assert math.isclose(scenario.OXYGEN, 0.2079)


def test_rate_diagnostic_has_radiochemically_active_species():
    assert all(scenario.DAYTIME[name] > 0 for name in ("O", "O1D", "OH", "HO2", "ISOPBO2"))


def test_final_only_input_keeps_solar_grid_and_adds_checkpoints(tmp_path):
    regular = tmp_path / "regular.in"
    final = tmp_path / "final.in"
    args = (scenario.INITIAL, 0, 120, 60, 1e-10, 1e-9)
    scenario.write_fortran_input(regular, *args)
    scenario.write_fortran_input(final, *args, checkpoints=(60, 120))
    original = regular.read_text().splitlines()
    continuous = final.read_text().splitlines()
    assert continuous[1].split() == ["0", "120", "60", "0"]
    assert continuous[2:-3] == original[2:]
    assert continuous[-3:] == [f"2 {scenario.CONTINUOUS_MAX_STEP}", "60", "120"]


@pytest.mark.parametrize("checkpoints", [(0, 120), (120, 60), (60, 60, 120), (60,)])
def test_final_only_input_rejects_invalid_checkpoints(tmp_path, checkpoints):
    with pytest.raises(ValueError, match="checkpoints"):
        scenario.write_fortran_input(tmp_path / "invalid.in", scenario.INITIAL, 0, 120, 60, 1e-10, 1e-9,
                                     checkpoints=checkpoints)
