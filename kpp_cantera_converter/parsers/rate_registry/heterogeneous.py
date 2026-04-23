"""Heterogeneous / aqueous rate function entries for the rate registry.

Registers ~60 GEOS-Chem heterogeneous and aqueous rate functions into
the shared REGISTRY.  These functions take ``State_Het`` or other
non-numeric Fortran arguments whose real physics parameters (uptake
coefficients, molecular weights, aerosol type identifiers) are
hardcoded inside the GEOS-Chem Fortran implementation.

Consequently, the registry entries have ``arg_names=[]`` (no tunable
numeric parameters).  The ``lookup_function`` API in ``base.py`` skips
argument-count validation when ``arg_names`` is empty, so the converter
pipeline can pass any arguments through without error.

Families
--------
1. **gc-het-uptake** -- general heterogeneous uptake (27 functions)
2. **gc-het-halide-uptake** -- halide-specific heterogeneous uptake (32 functions)
3. **gc-het-n2o5** -- N2O5 inorganic/organic aerosol uptake (1 function)
4. **gc-het-iepox** -- IEPOX/glyoxal uptake on acidified aerosol (1 function)
5. **gc-het-sulfate-seasalt** -- sulfate & sea-salt heterogeneous (K_MT, index param)
6. **gc-het-aqueous** -- aqueous-phase cloud chemistry (K_CLD, index param)
"""

from __future__ import annotations

from .base import GCRateFunction, REGISTRY


# ---------------------------------------------------------------------------
# Function-name sets (used to register all members of a family at once)
# ---------------------------------------------------------------------------

_HET_UPTAKE_FUNCTIONS: frozenset[str] = frozenset({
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
})

_HET_HALIDE_FUNCTIONS: frozenset[str] = frozenset({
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
})


# ---------------------------------------------------------------------------
# Extractors
# ---------------------------------------------------------------------------

def _extract_het_uptake(args: list[float]) -> dict:
    """Return a gc-het-uptake custom-rate dict.

    The ``function_name`` field preserves the original Fortran function
    name so that the custom-rate class can dispatch to the correct
    physics implementation at simulation time.
    """
    # The caller is ``lookup_function`` which wraps us.  We receive the
    # function name via the outer scope, but we do not have it here.
    # Instead, we return a dict that the caller will augment with
    # ``function_name`` through a post-processing step in
    # ``lookup_function`` -- but that is not how the API works.
    #
    # To keep the extractor self-contained, we accept that each
    # function gets its *own* ``extract_params`` closure (see the
    # registration loop below) which captures ``name``.
    raise AssertionError("should not be called directly; use per-name closures")


def _extract_het_halide(args: list[float]) -> dict:
    """Return a gc-het-halide-uptake custom-rate dict."""
    raise AssertionError("should not be called directly; use per-name closures")


def _extract_het_n2o5(args: list[float]) -> dict:
    """Return a gc-het-n2o5 custom-rate dict."""
    raise AssertionError("should not be called directly; use per-name closures")


def _extract_het_iepox(args: list[float]) -> dict:
    """Return a gc-het-iepox custom-rate dict."""
    raise AssertionError("should not be called directly; use per-name closures")


def _extract_k_mt(args: list[float]) -> dict:
    """K_MT(index): sulfate & sea-salt heterogeneous rate."""
    index = args[0]
    return {"cantera_type": "custom-rate", "class": "gc-het-sulfate-seasalt", "index": index}


def _extract_k_cld(args: list[float]) -> dict:
    """K_CLD(index): aqueous-phase cloud chemistry rate."""
    index = args[0]
    return {"cantera_type": "custom-rate", "class": "gc-het-aqueous", "index": index}


def _make_vararg_extractor(class_name: str, function_name: str) -> GCRateFunction:
    """Create a GCRateFunction for a heterogeneous function with no tunable params.

    Returns a ``custom-rate`` dict with ``function_name`` set so the
    custom-rate class knows which Fortran function to invoke at runtime.
    """
    def _extract(args: list[float]) -> dict:
        return {
            "cantera_type": "custom-rate",
            "class": class_name,
            "function_name": function_name,
        }

    return GCRateFunction(
        name=function_name,
        arg_names=[],  # no tunable numeric parameters
        cantera_type="custom-rate",
        extract_params=_extract,
    )


# ---------------------------------------------------------------------------
# Registration
# ---------------------------------------------------------------------------

# Family 1: general heterogeneous uptake -> gc-het-uptake
for _name in _HET_UPTAKE_FUNCTIONS:
    REGISTRY[_name] = _make_vararg_extractor("gc-het-uptake", _name)

# Family 2: halide heterogeneous uptake -> gc-het-halide-uptake
for _name in _HET_HALIDE_FUNCTIONS:
    REGISTRY[_name] = _make_vararg_extractor("gc-het-halide-uptake", _name)

# Family 3: N2O5 inorganic/organic aerosol -> gc-het-n2o5
REGISTRY["N2O5_InorgOrg"] = _make_vararg_extractor("gc-het-n2o5", "N2O5_InorgOrg")

# Family 4: IEPOX/glyoxal uptake -> gc-het-iepox
REGISTRY["EpoxUptkGamma"] = _make_vararg_extractor("gc-het-iepox", "EpoxUptkGamma")

# Family 5: sulfate & sea-salt -> gc-het-sulfate-seasalt (takes index arg)
REGISTRY["K_MT"] = GCRateFunction(
    name="K_MT",
    arg_names=["index"],
    cantera_type="custom-rate",
    extract_params=_extract_k_mt,
)

# Family 6: aqueous-phase cloud chemistry -> gc-het-aqueous (takes index arg)
REGISTRY["K_CLD"] = GCRateFunction(
    name="K_CLD",
    arg_names=["index"],
    cantera_type="custom-rate",
    extract_params=_extract_k_cld,
)
