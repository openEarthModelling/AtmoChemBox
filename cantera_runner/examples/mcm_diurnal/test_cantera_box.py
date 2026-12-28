import math
from pathlib import Path

import pytest

from cantera_runner.examples.mcm_diurnal import cantera_box, scenario


@pytest.fixture(scope="module")
def mechanism(tmp_path_factory):
    raw = tmp_path_factory.mktemp("mcm-diurnal") / "raw.yaml"
    frozen = cantera_box.ROOT / "mechanisms/mcm_v3.3.1/mcm_isoprene_converted_v2.yaml"
    raw.write_bytes(frozen.read_bytes())
    path = cantera_box.prepare_yaml(raw)
    assert Path(path) != raw
    assert raw.read_bytes() == frozen.read_bytes()
    return cantera_box.load(path)


def test_ozone_recombination_uses_only_explicit_colliders(mechanism):
    gas, tags = mechanism
    reaction = gas.reaction(0)
    assert reaction.third_body.default_efficiency == 0
    assert set(reaction.third_body.efficiencies) == {"N2", "O2"}
    generic = gas.reaction(list(tags).index(30))
    assert generic.third_body.default_efficiency == 1


def test_n2o5_formation_preserves_mcm_falloff_at_fixed_box_conditions(mechanism):
    gas, tags = mechanism
    cantera_box.ConcentrationBox(gas, scenario.INITIAL)
    scaled_t = scenario.TEMPERATURE / 300
    low = 3.6e-30 * scenario.AIR_CGS * scaled_t**-4.1
    high = 1.9e-12 * scaled_t**0.2
    log_center = math.log10(0.35)
    width = 0.75 - 1.27 * log_center
    broadening = 10 ** (log_center / (1 + (math.log10(low / high) / width) ** 2))
    expected_cgs = low * high / (low + high) * broadening
    got = gas.forward_rate_constants[list(tags).index(12)] / (cantera_box.ct.avogadro * 1e-6)
    assert math.isclose(got, expected_cgs, rel_tol=1e-12)


def test_solver_trial_concentrations_preserve_sign_and_total_density(mechanism):
    gas, _ = mechanism
    box = cantera_box.ConcentrationBox(gas, scenario.INITIAL)
    trial = box.initial.copy()
    trial[box.names.index("NO")] = -1e-6
    box.set_state(trial)
    assert math.isclose(gas["NO"].X[0], -1e-15)
    assert math.isclose(gas.P, scenario.PRESSURE, rel_tol=1e-12)
