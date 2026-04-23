"""Tests for the GEOS-Chem rate function registry.

The registry maps 32 GEOS-Chem Fortran rate functions to their mathematical
formulas and/or direct Cantera rate parameters.
"""

import math

import pytest

from kpp_cantera_converter.parsers.rate_registry import (
    GCRateFunction,
    REGISTRY,
    lookup_function,
)


# ── Complete registry ─────────────────────────────────────────────────

EXPECTED_FUNCTIONS = [
    # Arrhenius family (3)
    "GCARR_ac",
    "GCARR_ab",
    "GCARR_abc",
    # JPL pressure-dependent family (4)
    "GCJPLPR_aa",
    "GCJPLPR_aba",
    "GCJPLPR_abab",
    "GCJPLPR_abcabc",
    # PAN formation (2)
    "GC_PAN_abab",
    "GC_PAN_acac",
    # HO2+HO2 (1)
    "GC_HO2HO2_acac",
    # Temperature branching (1)
    "GC_TBRANCH_1_acac",
    # RO2+HO2 (1)
    "GC_RO2HO2_aca",
    # RO2+NO (4)
    "GC_RO2NO_A1_ac",
    "GC_RO2NO_B1_ac",
    "GC_RO2NO_A2_aca",
    "GC_RO2NO_B2_aca",
    # Isoprene (2)
    "GC_ISO1",
    "GC_ISO2",
    # EPOXI (1)
    "GC_EPO_a",
    # Extra Arrhenius forms (3)
    "ARRPLUS_ade",
    "ARRPLUS_abde",
    "TUNPLUS_abcde",
    # JPL activation competing (1)
    "GCJPLAC_ababac",
    # JPL equilibrium (1)
    "GCJPLEQ_acabab",
    # DMS / GLYX / GLYC / HAC custom (6)
    "GC_DMSOH_acac",
    "GC_GLYXNO3_ac",
    "GC_GLYCOH_A_a",
    "GC_GLYCOH_B_a",
    "GC_HACOH_A_ac",
    "GC_HACOH_B_ac",
    # NIT/ALK (2) -- too complex for template
    "GC_NIT",
    "GC_ALK",
]


class TestRegistryCompleteness:
    """All registered functions must be present (26 per task spec)."""

    def test_registry_has_all_22_functions(self):
        for name in EXPECTED_FUNCTIONS:
            assert name in REGISTRY, f"{name} missing from REGISTRY"

    def test_registry_count(self):
        # Registry now includes both gas-phase and heterogeneous functions.
        # Ensure at least all EXPECTED gas-phase functions are present.
        assert len(REGISTRY) >= len(EXPECTED_FUNCTIONS)

    def test_all_entries_are_gcratefunction(self):
        for name, entry in REGISTRY.items():
            assert isinstance(entry, GCRateFunction), (
                f"{name} is not a GCRateFunction"
            )


# ── GCRateFunction dataclass ─────────────────────────────────────────

class TestGCRateFunction:
    def test_fields(self):
        func = GCRateFunction(
            name="TEST",
            arg_names=["a", "b"],
            cantera_type="arrhenius",
            extract_params=lambda args: {},
        )
        assert func.name == "TEST"
        assert func.arg_names == ["a", "b"]
        assert func.cantera_type == "arrhenius"

    def test_arrhenius_functions_have_extract_params(self):
        for name in ["GCARR_ac", "GCARR_ab", "GCARR_abc"]:
            assert REGISTRY[name].extract_params is not None, (
                f"{name} missing extract_params"
            )

    def test_falloff_functions_have_extract_params(self):
        for name in [
            "GCJPLPR_aa", "GCJPLPR_aba", "GCJPLPR_abab",
            "GCJPLPR_abcabc", "GC_PAN_abab", "GC_PAN_acac",
        ]:
            assert REGISTRY[name].extract_params is not None, (
                f"{name} missing extract_params"
            )


# ── Arrhenius: GCARR_ac ──────────────────────────────────────────────

class TestGCARR_ac:
    """k = a * exp(c/TEMP) => Cantera: A=a, b=0, Ea=-c."""

    def test_direct_extraction(self):
        result = lookup_function("GCARR_ac", [3.00e-12, -1500.0])
        assert result["cantera_type"] == "arrhenius"
        assert result["A"] == 3.00e-12
        assert result["b"] == 0.0
        # Ea = -c = -(-1500) = 1500
        assert result["Ea"] == 1500.0

    def test_positive_c(self):
        """When c > 0, Ea should be negative."""
        result = lookup_function("GCARR_ac", [1.2e-11, 500.0])
        assert result["A"] == 1.2e-11
        assert result["b"] == 0.0
        assert result["Ea"] == -500.0

    def test_arg_count(self):
        entry = REGISTRY["GCARR_ac"]
        assert len(entry.arg_names) == 2
        assert entry.arg_names == ["a", "c"]


# ── Arrhenius: GCARR_ab ──────────────────────────────────────────────

class TestGCARR_ab:
    """k = a * (300/T)^b => Cantera: A=a, b=-b, Ea=0."""

    def test_direct_extraction(self):
        result = lookup_function("GCARR_ab", [2.5e-12, 1.5])
        assert result["cantera_type"] == "arrhenius"
        assert result["A"] == 2.5e-12 * (300.0 ** 1.5)
        # Cantera b = -GC_b
        assert result["b"] == -1.5
        assert result["Ea"] == 0.0

    def test_negative_b(self):
        result = lookup_function("GCARR_ab", [1.0e-10, -2.0])
        assert result["A"] == 1.0e-10 * (300.0 ** (-2.0))
        assert result["b"] == 2.0  # -(-2)


# ── Arrhenius: GCARR_abc ─────────────────────────────────────────────

class TestGCARR_abc:
    """k = a * (300/T)^b * exp(c/T) => Cantera: A=a, b=-b, Ea=-c."""

    def test_direct_extraction(self):
        result = lookup_function("GCARR_abc", [1.2e-11, -1.5, -300.0])
        assert result["cantera_type"] == "arrhenius"
        assert result["A"] == 1.2e-11 * (300.0 ** (-1.5))
        assert result["b"] == 1.5  # -(-1.5)
        assert result["Ea"] == 300.0  # -(-300)


# ── Falloff: GCJPLPR_aa ──────────────────────────────────────────────

class TestGCJPLPR_aa:
    """k0 = a1*M, k_inf = a2, Fc = fv."""

    def test_direct_extraction(self):
        result = lookup_function("GCJPLPR_aa", [5.0e-30, 1.2e-11, 0.6])
        assert result["cantera_type"] == "falloff"
        assert result["low"]["A"] == 5.0e-30
        assert result["low"]["b"] == 0.0  # default
        assert result["low"]["Ea"] == 0.0  # default
        assert result["high"]["A"] == 1.2e-11
        assert result["high"]["b"] == 0.0  # default
        assert result["high"]["Ea"] == 0.0  # default
        assert result["Troe"]["A"] == 0.6


# ── Falloff: GCJPLPR_aba ─────────────────────────────────────────────

class TestGCJPLPR_aba:
    """k0 = a1*(300/T)^b1*M, k_inf = a2, Fc = fv."""

    def test_direct_extraction(self):
        result = lookup_function(
            "GCJPLPR_aba", [6.0e-34, 3.0, 2.0e-11, 0.6]
        )
        assert result["cantera_type"] == "falloff"
        assert result["low"]["A"] == 6.0e-34 * (300.0 ** 3.0)
        assert result["low"]["b"] == -3.0  # negated
        assert result["low"]["Ea"] == 0.0  # no c
        assert result["high"]["A"] == 2.0e-11
        assert result["high"]["b"] == 0.0
        assert result["high"]["Ea"] == 0.0


# ── Falloff: GCJPLPR_abab ────────────────────────────────────────────

class TestGCJPLPR_abab:
    """k0 = a1*(300/T)^b1*M, k_inf = a2*(300/T)^b2, Fc = fv."""

    def test_direct_extraction(self):
        result = lookup_function(
            "GCJPLPR_abab", [1.90e-31, 3.4, 4.0e-12, 0.3, 0.6]
        )
        assert result["cantera_type"] == "falloff"
        assert result["low"]["A"] == 1.90e-31 * (300.0 ** 3.4)
        assert result["low"]["b"] == -3.4  # negated for Cantera
        assert result["low"]["Ea"] == 0.0
        assert result["high"]["A"] == 4.0e-12 * (300.0 ** 0.3)
        assert result["high"]["b"] == -0.3  # negated for Cantera
        assert result["high"]["Ea"] == 0.0
        assert result["Troe"]["A"] == 0.6


# ── Falloff: GCJPLPR_abcabc ──────────────────────────────────────────

class TestGCJPLPR_abcabc:
    """k0 = a1*(300/T)^b1*exp(c1/T)*M, k_inf = a2*(300/T)^b2*exp(c2/T)."""

    def test_direct_extraction(self):
        result = lookup_function(
            "GCJPLPR_abcabc",
            [9.05e-05, 3.4, -10900.0, 1.90e15, 0.3, -10900.0, 0.6],
        )
        assert result["cantera_type"] == "falloff"
        assert result["low"]["A"] == 9.05e-05 * (300.0 ** 3.4)
        assert result["low"]["b"] == -3.4
        assert result["low"]["Ea"] == 10900.0  # -(-10900)
        assert result["high"]["A"] == 1.90e15 * (300.0 ** 0.3)
        assert result["high"]["b"] == -0.3
        assert result["high"]["Ea"] == 10900.0
        assert result["Troe"]["A"] == 0.6


# ── Falloff: GC_PAN_abab ─────────────────────────────────────────────

class TestGC_PAN_abab:
    """PAN thermal decomposition: k0=a0*exp(b0/T)*M, k_inf=a1*exp(b1/T)."""

    def test_direct_extraction(self):
        result = lookup_function(
            "GC_PAN_abab", [3.0e-28, 5.0, 1.5e-12, 1.0, 0.5]
        )
        assert result["cantera_type"] == "falloff"
        assert result["low"]["A"] == 3.0e-28
        assert result["low"]["b"] == 0.0
        assert result["low"]["Ea"] == -5.0
        assert result["high"]["A"] == 1.5e-12
        assert result["high"]["b"] == 0.0
        assert result["high"]["Ea"] == -1.0
        assert result["Troe"]["A"] == 0.5


# ── Falloff: GC_PAN_acac ─────────────────────────────────────────────

class TestGC_PAN_acac:
    """PAN formation: k0=a0*(T/300)^c0*M, k_inf=a1*(T/300)^c1."""

    def test_direct_extraction(self):
        result = lookup_function(
            "GC_PAN_acac", [3.0e-28, -2.5, 1.5e-12, 1.8, 0.5]
        )
        assert result["cantera_type"] == "falloff"
        expected_A_low = 3.0e-28 * (300.0 ** 2.5)
        expected_A_high = 1.5e-12 * (300.0 ** (-1.8))
        assert result["low"]["A"] == expected_A_low
        assert result["low"]["b"] == -2.5
        assert result["low"]["Ea"] == 0.0
        assert result["high"]["A"] == expected_A_high
        assert result["high"]["b"] == 1.8
        assert result["high"]["Ea"] == 0.0


# ── Custom: GC_HO2HO2_acac ───────────────────────────────────────────

class TestCustomFunctions:
    def test_ho2ho2_is_custom_rate(self):
        result = lookup_function(
            "GC_HO2HO2_acac", [3.00e-13, 460.0, 2.1e-33, 920.0]
        )
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-ho2ho2"
        assert result["a0"] == 3.00e-13
        assert result["c0"] == 460.0
        assert result["a1"] == 2.1e-33
        assert result["c1"] == 920.0

    def test_tbranch_is_custom_rate(self):
        result = lookup_function(
            "GC_TBRANCH_1_acac", [1.2e-11, -500.0, 3.0e-12, -1000.0]
        )
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-temperature-branch"

    def test_ro2ho2_is_custom_rate(self):
        result = lookup_function(
            "GC_RO2HO2_aca", [1.0e-12, -300.0, 0.45]
        )
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-ro2ho2"

    def test_ro2no_simple_ac(self):
        """GC_RO2NO_A1_ac and B1_ac are now promoted to arrhenius."""
        result = lookup_function("GC_RO2NO_A1_ac", [2.5e-12, -400.0])
        assert result["cantera_type"] == "arrhenius"
        assert result["A"] == pytest.approx(2.5e-12 * 3.0e-4)
        result = lookup_function("GC_RO2NO_B1_ac", [2.5e-12, -400.0])
        assert result["cantera_type"] == "arrhenius"
        assert result["A"] == pytest.approx(2.5e-12 * (1.0 - 3.0e-4))

    def test_ro2no_aca(self):
        result = lookup_function("GC_RO2NO_A2_aca", [2.5e-12, -400.0, 0.5])
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-ro2-no-additional-carbon"
        assert result["branch"] == "A"

    def test_iso1_is_custom_rate(self):
        args = [1.0e-16, -500.0, 0.4, 1.4e-3, 4900.0, 0.35, 5300.0]
        result = lookup_function("GC_ISO1", args)
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-iso"
        assert result["branch"] == "1"

    def test_iso2_is_custom_rate(self):
        args = [1.0e-16, -500.0, 0.4, 1.4e-3, 4900.0, 0.35, 5300.0]
        result = lookup_function("GC_ISO2", args)
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-iso"
        assert result["branch"] == "2"

    def test_epo_is_custom_rate(self):
        result = lookup_function("GC_EPO_a", [1.0e-14, -3000.0, 2.0e-27])
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-epo"

    def test_arrplus_ade(self):
        result = lookup_function("ARRPLUS_ade", [1.2e-34, 1.8, 0.003])
        assert isinstance(result, list)
        assert len(result) == 2
        assert result[0]["cantera_type"] == "arrhenius"
        assert result[0]["A"] == pytest.approx(1.2e-34 * 1.8)
        assert result[0]["b"] == 0.0
        assert result[1]["A"] == pytest.approx(1.2e-34 * 0.003)
        assert result[1]["b"] == 1.0

    def test_arrplus_abde(self):
        result = lookup_function(
            "ARRPLUS_abde", [1.2e-34, 2.0, 1.8, 0.003]
        )
        assert isinstance(result, list)
        assert len(result) == 2
        assert result[0]["cantera_type"] == "arrhenius"
        assert result[0]["Ea"] == 2.0
        assert result[1]["Ea"] == 2.0

    def test_tunplus_abcde(self):
        result = lookup_function(
            "TUNPLUS_abcde", [1.2e-34, -2.0, -100.0, 1.8, 0.003]
        )
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-tunneling-plus"

    def test_gcjplac_ababac_is_custom_rate(self):
        result = lookup_function(
            "GCJPLAC_ababac",
            [6.0e-34, 2.0, 1.0e-12, 0.5, 1.5e-13, -600.0, 0.6],
        )
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-jplac"

    def test_gcjpleq_acabab_is_custom_rate(self):
        result = lookup_function(
            "GCJPLEQ_acabab",
            [5.0e-16, 1000.0, 6.0e-34, 2.0, 1.0e-12, 0.5, 0.6],
        )
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-jpleq"


# ── Too-complex functions ────────────────────────────────────────────

class TestTooComplexFunctions:
    """GC_NIT and GC_ALK are now custom-rate with class gc-nit-alk."""

    def test_gc_nit_returns_custom_rate(self):
        args = [4.0e-16, -1400.0, 1.0e-12, 1.8, 0.5, 0.3]
        result = lookup_function("GC_NIT", args)
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-nit-alk"
        assert result["branch"] == "nit"
        assert result["a0"] == 4.0e-16
        assert result["b0"] == -1400.0

    def test_gc_alk_returns_custom_rate(self):
        args = [4.0e-16, -1400.0, 1.0e-12, 1.8, 0.5, 0.3]
        result = lookup_function("GC_ALK", args)
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-nit-alk"
        assert result["branch"] == "alk"
        assert result["a0"] == 4.0e-16
        assert result["b0"] == -1400.0


# ── Error handling ───────────────────────────────────────────────────

class TestErrors:
    def test_unknown_function_raises(self):
        with pytest.raises(ValueError, match="UNKNOWN_FUNC"):
            lookup_function("UNKNOWN_FUNC", [1.0, 2.0])

    def test_wrong_arg_count_raises(self):
        """Passing wrong number of args should raise."""
        with pytest.raises(ValueError, match="GCARR_ac"):
            lookup_function("GCARR_ac", [1.0])  # needs 2 args


# ── Structural validation ────────────────────────────────────────────

class TestStructuralValidation:
    """Verify the internal structure of registry entries."""

    def test_arrhenius_types(self):
        for name in ["GCARR_ac", "GCARR_ab", "GCARR_abc",
                      "GC_RO2NO_A1_ac", "GC_RO2NO_B1_ac"]:
            assert REGISTRY[name].cantera_type == "arrhenius"

    def test_falloff_types(self):
        for name in [
            "GCJPLPR_aa", "GCJPLPR_aba", "GCJPLPR_abab",
            "GCJPLPR_abcabc", "GC_PAN_abab", "GC_PAN_acac",
        ]:
            assert REGISTRY[name].cantera_type == "falloff"

    def test_custom_rate_types(self):
        custom_rate_names = [
            "GC_HO2HO2_acac", "GC_TBRANCH_1_acac",
            "GC_RO2HO2_aca",
            "GC_RO2NO_A2_aca", "GC_RO2NO_B2_aca",
            "GC_ISO1", "GC_ISO2", "GC_EPO_a",
            "TUNPLUS_abcde",
            "GCJPLAC_ababac", "GCJPLEQ_acabab",
            "GC_DMSOH_acac", "GC_GLYXNO3_ac",
            "GC_GLYCOH_A_a", "GC_GLYCOH_B_a",
            "GC_HACOH_A_ac", "GC_HACOH_B_ac",
            "GC_NIT", "GC_ALK",
        ]
        for name in custom_rate_names:
            assert REGISTRY[name].cantera_type == "custom-rate", (
                f"{name} should be custom-rate type"
            )

    def test_arrplus_types(self):
        """ARRPLUS entries are now arrhenius (multi-channel)."""
        for name in ["ARRPLUS_ade", "ARRPLUS_abde"]:
            assert REGISTRY[name].cantera_type == "arrhenius", (
                f"{name} should be arrhenius type"
            )

    def test_falloff_troe_default_values(self):
        """All falloff entries should have simplified Troe with T3=T1=T2=inf."""
        for name in [
            "GCJPLPR_aa", "GCJPLPR_aba", "GCJPLPR_abab",
            "GCJPLPR_abcabc", "GC_PAN_abab", "GC_PAN_acac",
        ]:
            func = REGISTRY[name]
            assert func.extract_params is not None
            # Use a sample call to verify Troe structure
            n = len(func.arg_names)
            dummy_args = [1.0] * n
            result = func.extract_params(dummy_args)
            assert "Troe" in result
            assert "A" in result["Troe"]
            assert "T3" in result["Troe"]
            assert "T1" in result["Troe"]
            assert "T2" in result["Troe"]


# ── New custom functions (DMS / GLYX / GLYC / HAC) ──────────────────

NEW_CUSTOM_FUNCTIONS = [
    "GC_DMSOH_acac", "GC_GLYXNO3_ac", "GC_GLYCOH_A_a",
    "GC_GLYCOH_B_a", "GC_HACOH_A_ac", "GC_HACOH_B_ac",
]


class TestNewCustomFunctions:
    """Tests for the 6 newly added GEOS-Chem custom rate functions."""

    def test_registry_has_all_new_functions(self):
        for name in NEW_CUSTOM_FUNCTIONS:
            assert name in REGISTRY, f"Missing {name}"

    def test_all_new_are_custom_rate_type(self):
        for name in NEW_CUSTOM_FUNCTIONS:
            assert REGISTRY[name].cantera_type == "custom-rate", (
                f"{name} should be custom-rate type"
            )

    def test_gc_dmsoh_acac_is_custom_rate(self):
        result = lookup_function("GC_DMSOH_acac", [1.0e-11, 250.0, 1.0e-11, 250.0])
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-dmsoh"

    def test_gc_glyxno3_ac_is_custom_rate(self):
        result = lookup_function("GC_GLYXNO3_ac", [1.5e-12, -500.0])
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-glyxno3"

    def test_gc_glycoh_a_a_is_custom_rate(self):
        result = lookup_function("GC_GLYCOH_A_a", [8.0e-12])
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-glycoh"
        assert result["branch"] == "A"

    def test_gc_glycoh_b_a_is_custom_rate(self):
        result = lookup_function("GC_GLYCOH_B_a", [8.0e-12])
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-glycoh"
        assert result["branch"] == "B"

    def test_gc_hacoh_a_ac_is_custom_rate(self):
        result = lookup_function("GC_HACOH_A_ac", [5.0e-12, -400.0])
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-hacoh"
        assert result["branch"] == "A"

    def test_gc_hacoh_b_ac_is_custom_rate(self):
        result = lookup_function("GC_HACOH_B_ac", [5.0e-12, -400.0])
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-hacoh"
        assert result["branch"] == "B"


# ── RO2+NO A1/B1 promoted to Arrhenius ──────────────────────────────


class TestRO2NOA1B1Promoted:
    """GC_RO2NO_A1_ac and GC_RO2NO_B1_ac are simple Arrhenius with
    constant yield factors (FYRNO3_C1 = 3e-4)."""

    def test_gc_ro2no_a1_ac_promoted_to_arrhenius(self):
        result = lookup_function("GC_RO2NO_A1_ac", [3.00e-12, -1500.0])
        assert result["cantera_type"] == "arrhenius"
        assert result["A"] == pytest.approx(3.00e-12 * 3.0e-4)
        assert result["b"] == 0.0
        assert result["Ea"] == 1500.0

    def test_gc_ro2no_b1_ac_promoted_to_arrhenius(self):
        result = lookup_function("GC_RO2NO_B1_ac", [3.00e-12, -1500.0])
        assert result["cantera_type"] == "arrhenius"
        assert result["A"] == pytest.approx(3.00e-12 * (1.0 - 3.0e-4))
        assert result["b"] == 0.0
        assert result["Ea"] == 1500.0
