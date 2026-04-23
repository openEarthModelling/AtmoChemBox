import pytest
from kpp_cantera_converter.custom_rates.geoschem_heterogeneous.het_state import HetState, set_het_state


def test_het_state_default_values():
    het = HetState()
    assert het.NUMDEN == 2.5e19
    assert het.SUNCOS == 1.0
    assert het.Area_SSA == 0.0


def test_het_state_custom_values():
    het = HetState(NUMDEN=1.0e18, SUNCOS=0.5)
    assert het.NUMDEN == 1.0e18
    assert het.SUNCOS == 0.5


def test_het_state_bool_defaults():
    het = HetState()
    assert het.SSA_is_Nitrate is False
    assert het.SSA_is_Chloride is False


def test_set_het_state_none_gas():
    het = HetState()
    set_het_state(het, gas=None)
    # Should not raise


def test_set_het_state_no_raise():
    """set_het_state with a mock gas doesn't raise (placeholder)."""
    het = HetState()
    mock_gas = type("MockGas", (), {"T": 300.0})()
    set_het_state(het, mock_gas)
    # Should not raise; derived fields remain at defaults
