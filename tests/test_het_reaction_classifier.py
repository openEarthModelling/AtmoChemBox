"""Tests for heterogeneous reaction classifier."""

import pytest

from kpp_cantera_converter.parsers.het_reaction_classifier import classify_rate


class TestGasPhaseClassification:
    """Reactions that should be classified as 'gas'."""

    def test_gas_phase_arrhenius(self):
        assert classify_rate("1.8e-12 * exp(-180/T)") == "gas"

    def test_gas_phase_function_call(self):
        assert classify_rate("GCARR_ac(3.00e-12, -1500.0)") == "gas"

    def test_gas_phase_photolysis(self):
        assert classify_rate("PHOTOL(2)") == "gas"


class TestHeterogeneousFunctionClassification:
    """Reactions that should be classified as 'het_function'."""

    def test_het_state_function(self):
        assert classify_rate("HO2uptk1stOrd( State_Het )") == "het_function"

    def test_het_state_function_with_args(self):
        assert classify_rate("IuptkBySulf1stOrd( SR_MW(ind_HI), 0.10, State_Het )") == "het_function"

    def test_het_state_function_multichannel(self):
        rate = "HOClUptkByHSO3m( State_Het ) + HOClUptkBySO3mm( State_Het ) + SRHOCl"
        assert classify_rate(rate) == "het_function"


class TestArrayPatternClassification:
    """K_MT and K_CLD array patterns."""

    def test_k_mt_pattern(self):
        assert classify_rate("K_MT(1)") == "k_mt"

    def test_k_cld_pattern(self):
        assert classify_rate("K_CLD(3)") == "k_cld"


class TestEdgeCases:
    """Edge cases and error handling."""

    def test_edge_case_empty(self):
        with pytest.raises(ValueError):
            classify_rate("")

    def test_edge_case_whitespace(self):
        assert classify_rate("  GCARR_ac(1.0, 2.0)  ") == "gas"
