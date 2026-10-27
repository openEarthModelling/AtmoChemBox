"""Tests for the emit_species_thermo writer option (--no-species-thermo).

Batch8 decision: the writer defaults to emitting per-species constant-cp
thermo blocks; `--no-species-thermo` strips them. Loader constraints
(ChemMechSim cantera_yaml.jl): `composition` is required per species and the
phase-level `thermo: ideal-gas` line is the phase-selection condition — both
must survive the strip in either mode.
"""

import pytest
from kpp_cantera_converter.writer import CanteraYamlWriter


@pytest.fixture
def mech_dict():
    """Minimal gas mechanism: two species, one Arrhenius reaction."""
    return {
        "species": [
            {"name": "A", "composition": {}},
            {"name": "B", "composition": {}},
        ],
        "reactions": [
            {
                "equation": "A => B",
                "rate-constant": {"type": "arrhenius", "A": 1.0e-12, "b": 0.0, "Ea": 0.0},
                "label": "R1",
                "kpp_equation": "A = B",
            }
        ],
    }


def test_default_emits_species_thermo(mech_dict):
    out = CanteraYamlWriter().to_yaml(mech_dict)
    assert "model: constant-cp" in out
    assert "thermo: ideal-gas" in out
    assert "composition: {}" in out


def test_no_species_thermo_strips_blocks(mech_dict):
    writer = CanteraYamlWriter(emit_species_thermo=False)
    out = writer.to_yaml(mech_dict)
    assert "constant-cp" not in out
    # Per-species `thermo:` keys gone, but composition and the phase line stay
    # (ChemMechSim requires both).
    assert "composition: {}" in out
    assert "thermo: ideal-gas" in out


def test_option_preserves_reactions(mech_dict):
    writer = CanteraYamlWriter(emit_species_thermo=False)
    out = writer.to_yaml(mech_dict)
    assert "A => B" in out
    assert "1.0000e-12" in out


def test_option_is_not_sticky_across_calls(mech_dict):
    """A writer built with the default must keep emitting after one that doesn't."""
    stripped = CanteraYamlWriter(emit_species_thermo=False).to_yaml(mech_dict)
    emitted = CanteraYamlWriter().to_yaml(mech_dict)
    assert "constant-cp" not in stripped
    assert "constant-cp" in emitted


def test_config_default_and_flag():
    """DEFAULT_CONFIG carries emit_species_thermo=True; the CLI --no-species-thermo
    flag flips it via get_final_config."""
    from kpp_cantera_converter.config import DEFAULT_CONFIG, get_final_config

    assert DEFAULT_CONFIG["emit_species_thermo"] is True

    class Args:
        config = None

        def __init__(self):
            self.emit_species_thermo = False

    assert get_final_config(Args())["emit_species_thermo"] is False

    class DefaultArgs:
        config = None

        def __init__(self):
            self.emit_species_thermo = None

    assert get_final_config(DefaultArgs())["emit_species_thermo"] is True
