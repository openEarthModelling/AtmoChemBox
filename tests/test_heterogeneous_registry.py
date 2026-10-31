"""Tests for heterogeneous rate function registry entries.

The registry maps ~60 heterogeneous/aqueous GEOS-Chem Fortran rate
functions to their Cantera custom-rate class families.
"""

import pytest

from kpp_cantera_converter.parsers.rate_registry import (
    REGISTRY,
    lookup_function,
)


# ── Function name sets ─────────────────────────────────────────────

HET_UPTAKE_FUNCTIONS = [
    "HO2uptk1stOrd",
    "NO2uptk1stOrdAndCloud",
    "NO3uptk1stOrdAndCloud",
    "NO3hypsisClonSALA",
    "NO3hypsisClonSALC",
    "N2O5uptkByH2O",
    "N2O5uptkByStratHCl",
    "N2O5uptkByCloud",
    "N2O5uptkBySALACl",
    "N2O5uptkBySALCCl",
    "OHuptkBySALACl",
    "OHuptkBySALCCl",
    "O3uptkByHBr",
    "O3uptkByBrSALA",
    "O3uptkByBrSALC",
    "HBrUptkBySALA",
    "HBrUptkBySALC",
    "IuptkBySulf1stOrd",
    "IuptkBySALA1stOrd",
    "IuptkBySALC1stOrd",
    "IuptkByAlkSALA1stOrd",
    "IuptkByAlkSALC1stOrd",
    "IONO2uptkByH2O",
    "GLYXuptk1stOrd",
    "MGLYuptk1stOrd",
    "IEPOXuptk1stOrd",
    "VOCuptk1stOrd",
]

HET_HALIDE_FUNCTIONS = [
    "BrNO3uptkByH2O",
    "BrNO3uptkByHCl",
    "ClNO3uptkByH2O",
    "ClNO3uptkByHBr",
    "ClNO3uptkByHCl",
    "ClNO3uptkByBrSALA",
    "ClNO3uptkByBrSALC",
    "ClNO3uptkBySALACL",
    "ClNO3uptkBySALCCL",
    "ClNO2uptkByBrSALA",
    "ClNO2uptkByBrSALC",
    "ClNO2uptkByHBr",
    "ClNO2uptkByHCl",
    "ClNO2uptkBySALACL",
    "ClNO2uptkBySALCCL",
    "HOClUptkByHBr",
    "HOClUptkByHCl",
    "HOClUptkBySALACL",
    "HOClUptkBySALCCL",
    "HOClUptkByHSO3m",
    "HOClUptkBySO3mm",
    "HOBrUptkByHBr",
    "HOBrUptkByHCl",
    "HOBrUptkByBrSALA",
    "HOBrUptkByBrSALC",
    "HOBrUptkBySALACL",
    "HOBrUptkBySALCCL",
    "HOBrUptkByHSO3m",
    "HOBrUptkBySO3mm",
    "IbrkdnByAcidBrSALA",
    "IbrkdnByAcidBrSALC",
    "IbrkdnByAcidSALACl",
    "IbrkdnByAcidSALCCl",
]

ALL_HETEROGENEOUS_FUNCTIONS = (
    HET_UPTAKE_FUNCTIONS
    + HET_HALIDE_FUNCTIONS
    + ["N2O5_InorgOrg", "EpoxUptkGamma", "K_MT", "K_CLD"]
)


# ── Registry completeness ──────────────────────────────────────────

class TestHetRegistryCompleteness:
    """All heterogeneous functions must be registered."""

    def test_all_uptake_functions_registered(self):
        for name in HET_UPTAKE_FUNCTIONS:
            assert name in REGISTRY, f"{name} missing from REGISTRY"

    def test_all_halide_functions_registered(self):
        for name in HET_HALIDE_FUNCTIONS:
            assert name in REGISTRY, f"{name} missing from REGISTRY"

    def test_special_functions_registered(self):
        for name in ["N2O5_InorgOrg", "EpoxUptkGamma", "K_MT", "K_CLD"]:
            assert name in REGISTRY, f"{name} missing from REGISTRY"

    def test_all_heterogeneous_are_custom_rate_type(self):
        for name in ALL_HETEROGENEOUS_FUNCTIONS:
            assert REGISTRY[name].cantera_type == "custom-rate", (
                f"{name} should be custom-rate type"
            )

    def test_uptake_functions_have_empty_arg_names(self):
        """Heterogeneous uptake functions have no tunable parameters."""
        for name in HET_UPTAKE_FUNCTIONS:
            assert REGISTRY[name].arg_names == [], (
                f"{name} should have empty arg_names"
            )

    def test_halide_functions_have_empty_arg_names(self):
        """Heterogeneous halide functions have no tunable parameters."""
        for name in HET_HALIDE_FUNCTIONS:
            assert REGISTRY[name].arg_names == [], (
                f"{name} should have empty arg_names"
            )


# ── Uptake family (gc-het-uptake) ──────────────────────────────────

class TestHetUptakeFamily:
    """Uptake functions map to gc-het-uptake class."""

    def test_ho2uptk1st_ord_returns_custom_rate(self):
        result = lookup_function("HO2uptk1stOrd", [])
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-het-uptake"
        assert result["function_name"] == "HO2uptk1stOrd"

    def test_n2o5uptk_by_h2o_returns_custom_rate(self):
        result = lookup_function("N2O5uptkByH2O", [])
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-het-uptake"
        assert result["function_name"] == "N2O5uptkByH2O"

    def test_glyxuptk1st_ord_returns_custom_rate(self):
        result = lookup_function(
            "GLYXuptk1stOrd", [],
            raw_args=("SR_MW(ind_GLYX)", "State_Het"))
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-het-uptake"
        assert result["function_name"] == "GLYXuptk1stOrd"

    def test_iepoxuptk1st_ord_returns_custom_rate(self):
        result = lookup_function(
            "IEPOXuptk1stOrd", [],
            raw_args=("SR_MW(ind_IEPOXA)", ".FALSE.", "State_Het"))
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-het-uptake"
        assert result["function_name"] == "IEPOXuptk1stOrd"

    def test_uptake_accepts_extra_args(self):
        """Uptake functions accept any args (e.g. State_Het, .TRUE., SR_MW)."""
        result = lookup_function("HO2uptk1stOrd", [1.0, 2.0, 3.0])
        assert result["class"] == "gc-het-uptake"
        assert result["function_name"] == "HO2uptk1stOrd"


# ── Halide family (gc-het-halide-uptake) ───────────────────────────

class TestHetHalideFamily:
    """Halide uptake functions map to gc-het-halide-uptake class."""

    def test_brno3uptk_by_h2o_returns_custom_rate(self):
        result = lookup_function("BrNO3uptkByH2O", [])
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-het-halide-uptake"
        assert result["function_name"] == "BrNO3uptkByH2O"

    def test_clno3uptk_by_brsala_returns_custom_rate(self):
        result = lookup_function("ClNO3uptkByBrSALA", [])
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-het-halide-uptake"
        assert result["function_name"] == "ClNO3uptkByBrSALA"

    def test_hobr_uptk_by_hso3m_returns_custom_rate(self):
        result = lookup_function("HOBrUptkByHSO3m", [])
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-het-halide-uptake"
        assert result["function_name"] == "HOBrUptkByHSO3m"

    def test_halide_accepts_extra_args(self):
        """Halide functions accept any args."""
        result = lookup_function("BrNO3uptkByHCl", [1.0])
        assert result["class"] == "gc-het-halide-uptake"


# ── N2O5 family (gc-het-n2o5) ──────────────────────────────────────

class TestHetN2O5Family:
    """N2O5_InorgOrg maps to gc-het-n2o5 class."""

    def test_n2o5_inorgorg_returns_custom_rate(self):
        result = lookup_function("N2O5_InorgOrg", [])
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-het-n2o5"
        assert result["function_name"] == "N2O5_InorgOrg"


# ── IEPOX family (gc-het-iepox) ────────────────────────────────────

class TestHetIEPOXFamily:
    """EpoxUptkGamma maps to gc-het-iepox class."""

    def test_epox_uptk_gamma_returns_custom_rate(self):
        result = lookup_function("EpoxUptkGamma", [])
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-het-iepox"
        assert result["function_name"] == "EpoxUptkGamma"


# ── K_MT (gc-het-sulfate-seasalt) ─────────────────────────────────

class TestKMT:
    """K_MT(index) — table-driven (het_k_mt.py, the UPTAKE_TABLE pattern):
    physics constants from fullchem_SulfurAqChem; recompute-vs-Fortran
    tests live in test_het_k_mt_params.py."""

    def test_k_mt_schema(self):
        result = lookup_function("K_MT", [1.0])
        assert isinstance(result, dict)   # narrow the dict | list[dict] union
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-het-sulfate-seasalt"
        assert result["function_name"] == "K_MT"   # writer routes via het-params
        assert result["index"] == 1
        assert result["mw"] == pytest.approx(64.04)
        assert result["mw-species"] == "SO2"
        assert result["surface"] == "SSA"
        assert result["gamma"] == pytest.approx(0.11)
        assert result["second-order"] == "SALAAL"
        assert result["div-o3"] is True

    def test_k_mt_varargs(self):
        """K_MT(1) through K_MT(6) all resolve with their educt/bin pairing."""
        for i, (gas, surf, educt) in enumerate(
            [("SO2", "SSA", "SALAAL"), ("HCl", "SSA", "SALAAL"),
             ("HNO3", "SSA", "SALAAL"), ("SO2", "SSC", "SALCAL"),
             ("HCl", "SSC", "SALCAL"), ("HNO3", "SSC", "SALCAL")], start=1):
            result = lookup_function("K_MT", [float(i)])
            assert isinstance(result, dict)
            assert result["class"] == "gc-het-sulfate-seasalt"
            assert result["mw-species"] == gas
            assert result["surface"] == surf
            assert result["second-order"] == educt
            # only the SO2+O3 rows carry the div-o3 fold
            assert result.get("div-o3", False) is (i in (1, 4))

    def test_k_mt_bad_index_raises(self):
        with pytest.raises(ValueError, match="1..6"):
            lookup_function("K_MT", [7.0])

    def test_k_mt_wrong_arg_count_raises(self):
        """K_MT requires exactly 1 arg (index)."""
        with pytest.raises(ValueError, match="K_MT"):
            lookup_function("K_MT", [])


# ── K_CLD (gc-het-aqueous) ────────────────────────────────────────

class TestKCLD:
    """K_CLD(index) maps to gc-het-aqueous class."""

    def test_k_cld(self):
        result = lookup_function("K_CLD", [3.0])
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-het-aqueous"
        assert result["index"] == 3.0

    def test_k_cld_varargs(self):
        """K_CLD(1) through K_CLD(6) all resolve."""
        for i in range(1, 7):
            result = lookup_function("K_CLD", [float(i)])
            assert result["class"] == "gc-het-aqueous"
            assert result["index"] == float(i)

    def test_k_cld_wrong_arg_count_raises(self):
        """K_CLD requires exactly 1 arg (index)."""
        with pytest.raises(ValueError, match="K_CLD"):
            lookup_function("K_CLD", [])


# ── Regression: gas-phase functions still work ─────────────────────

class TestGasPhaseRegression:
    """Gas-phase functions must still resolve correctly after heterogeneous
    entries are added."""

    def test_existing_gas_registry_still_works(self):
        result = lookup_function("GCARR_ac", [3.0e-12, -1500.0])
        assert result["cantera_type"] == "arrhenius"

    def test_gc_ho2ho2_still_works(self):
        result = lookup_function(
            "GC_HO2HO2_acac", [3.00e-13, 460.0, 2.1e-33, 920.0]
        )
        assert result["cantera_type"] == "custom-rate"
        assert result["class"] == "gc-ho2ho2"

    def test_gc_nit_still_works(self):
        args = [4.0e-16, -1400.0, 1.0e-12, 1.8, 0.5, 0.3]
        result = lookup_function("GC_NIT", args)
        assert result["cantera_type"] == "custom-rate"
        # Re-typed into the consolidated gc-troe-branch class (branch mode).
        assert result["class"] == "gc-troe-branch"


# ── Writer: het-params output and HetState schema ────────────────────

class TestWriterHetParams:
    """Writer outputs het-params section for heterogeneous reactions."""

    def test_writer_outputs_het_params_for_heterogeneous_reaction(self):
        from kpp_cantera_converter.writer import CanteraYamlWriter
        writer = CanteraYamlWriter()
        cantera_dict = {
            'species': [{'name': 'HO2', 'composition': {'H': 2, 'O': 2}}],
            'reactions': [{
                'equation': 'HO2 => H2O',
                'rate-constant': {
                    'type': 'custom-rate',
                    'rate_class': 'gc-het-uptake',
                    'function_name': 'HO2uptk1stOrd',
                    'order': 1,
                },
            }],
        }
        yaml_str = writer.to_yaml(cantera_dict)
        assert 'het-params' in yaml_str
        assert 'HO2uptk1stOrd' in yaml_str
        assert 'gc-het-uptake' in yaml_str

    def test_writer_outputs_hetstate_schema_comment(self):
        from kpp_cantera_converter.writer import CanteraYamlWriter
        writer = CanteraYamlWriter()
        cantera_dict = {
            'species': [{'name': 'HO2', 'composition': {'H': 2, 'O': 2}}],
            'reactions': [{
                'equation': 'HO2 => H2O',
                'rate-constant': {
                    'type': 'custom-rate',
                    'rate_class': 'gc-het-uptake',
                    'function_name': 'HO2uptk1stOrd',
                    'order': 1,
                },
            }],
        }
        yaml_str = writer.to_yaml(cantera_dict)
        assert 'HetState' in yaml_str
        assert 'NUMDEN' in yaml_str

    def test_writer_no_hetstate_for_gas_only(self):
        from kpp_cantera_converter.writer import CanteraYamlWriter
        writer = CanteraYamlWriter()
        cantera_dict = {
            'species': [{'name': 'HO2', 'composition': {'H': 2, 'O': 2}}],
            'reactions': [{
                'equation': 'HO2 => H2O',
                'rate-constant': {'type': 'arrhenius', 'A': 1e-12, 'b': 0, 'Ea': 0},
                'orders': {'HO2': 1.0},
            }],
        }
        yaml_str = writer.to_yaml(cantera_dict)
        # Should NOT have het-params or HetState schema for gas-only
        assert 'het-params' not in yaml_str
