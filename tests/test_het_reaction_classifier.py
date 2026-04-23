"""Tests for heterogeneous reaction pre-check in rate_solver."""

import pytest

from kpp_cantera_converter.parsers.rate_solver import _is_heterogeneous


class TestGasPhaseClassification:
    """Reactions that should NOT be classified as heterogeneous."""

    def test_gas_phase_arrhenius(self):
        assert not _is_heterogeneous("1.8e-12 * exp(-180/T)")

    def test_gas_phase_function_call(self):
        assert not _is_heterogeneous("GCARR_ac(3.00e-12, -1500.0)")

    def test_gas_phase_photolysis(self):
        assert not _is_heterogeneous("PHOTOL(2)")


class TestHeterogeneousFunctionClassification:
    """Reactions that SHOULD be classified as heterogeneous."""

    def test_het_state_function(self):
        assert _is_heterogeneous("HO2uptk1stOrd( State_Het )")

    def test_het_state_function_with_args(self):
        assert _is_heterogeneous("IuptkBySulf1stOrd( SR_MW(ind_HI), 0.10, State_Het )")

    def test_het_state_function_multichannel(self):
        rate = "HOClUptkByHSO3m( State_Het ) + HOClUptkBySO3mm( State_Het ) + SRHOCl"
        assert _is_heterogeneous(rate)


class TestArrayPatternClassification:
    """K_MT and K_CLD array patterns."""

    def test_k_mt_pattern(self):
        assert _is_heterogeneous("K_MT(1)")

    def test_k_cld_pattern(self):
        assert _is_heterogeneous("K_CLD(3)")
