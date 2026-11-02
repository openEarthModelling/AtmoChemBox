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
1. **gc-het-uptake** -- general heterogeneous uptake (27 + 5 functions;
   the 5 ``SO2uptkby*`` additions are 14.8.0/Travis2025)
2. **gc-het-halide-uptake** -- halide-specific heterogeneous uptake (33 functions)
3. **gc-het-n2o5** -- N2O5 inorganic/organic aerosol uptake (1 function)
4. **gc-het-iepox** -- IEPOX/glyoxal uptake on acidified aerosol (1 function)
5. **gc-het-sulfate-seasalt** -- sulfate & sea-salt heterogeneous (K_MT, index param)
6. **gc-het-aqueous** -- aqueous-phase cloud chemistry (K_CLD, index param)
7. **gc-het-so2-mp** -- aerosol multiphase SO2/HMS, kparam passthrough
   (14.8.0/Travis2025: HMSDecomp, HMSOxidation)
8. **gc-het-cloud-mdl** -- cloud methanediol CH2O->MDL (14.8.0/Yang2025:
   K_MDL, bare rate name, closed form in the Julia kernel)
"""

from __future__ import annotations

from .base import GCRateFunction, REGISTRY
from .het_halide import _make_halide_extractor
from .het_hg import make_hg_registry_entry
from .het_k_mt import make_k_mt_registry_entry
from .het_uptake import _make_uptake_extractor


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
    # 14.8.0 (Travis2025): SO2 aerosol-multiphase uptake — the SUL+ORC
    # resistor pair behind the rh>=50 gate; the 4 limited-educt variants
    # carry state-second-order + kii-limiting in UPTAKE_TABLE
    "SO2uptkbyTMIO2",
    "SO2uptkbyH2O2",
    "SO2uptkbyO3",
    "SO2uptkbyNO2",
    "SO2uptkbyCH2O",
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

# The uptake/halide/n2o5/iepox families use _make_vararg_extractor() closures
# (see registration section below) — no standalone extractor functions needed.

_HET_SINGLETON_FUNCTIONS: frozenset[str] = frozenset({
    "N2O5_InorgOrg",
    "EpoxUptkGamma",
})

# 14.8.0 aerosol multiphase SO2/HMS chemistry (Travis2025) — pure
# scenario-param passthrough (upstream computes KaqHMS/KaqHMS2 in SetStateHet
# from pH/Fe/Mn/ionic-strength/T and hands them over as HetState fields).
_SO2_MP_FUNCTIONS: frozenset[str] = frozenset({
    "HMSDecomp",
    "HMSOxidation",
})

# 14.8.0 cloud methanediol (Yang2025) — K_MDL is a BARE rate name in the
# eqn (`CH2O = MDL : K_MDL;`, no call parens); its closed form lives in the
# Julia kernel (Cloud_CH2O_MDL, fullchem_SulfurChemFuncs.F90:3793).
_HET_CLOUD_MDL_FUNCTIONS: frozenset[str] = frozenset({
    "K_MDL",
})

# Hg mechanism (14.8.0): Holmes 2019 entrainment-limited cloud uptake onto
# organic / inorganic Hg(II) aerosol — call-site driven (gamma literal +
# SR_MW(ind_X); the HET_MW_HG lookup lives in het_hg.py).
_HET_HG_FUNCTIONS: frozenset[str] = frozenset({
    "Het_HgIIP_Org",
    "Het_HgIIP_Inorg",
})

# Union of all heterogeneous function names — consumed by het_reaction_classifier
# to avoid maintaining a duplicate list.
ALL_HET_FUNCTION_NAMES: frozenset[str] = (
    _HET_UPTAKE_FUNCTIONS | _HET_HALIDE_FUNCTIONS | _HET_SINGLETON_FUNCTIONS
    | _SO2_MP_FUNCTIONS | _HET_CLOUD_MDL_FUNCTIONS | _HET_HG_FUNCTIONS
)


def _extract_k_cld(args: list[float]) -> dict:
    """K_CLD(index): aqueous-phase cloud chemistry rate."""
    index = args[0]
    return {"cantera_type": "custom-rate", "class": "gc-het-aqueous", "index": index}


# Family 7 (14.8.0) lookup — function -> the HetState scenario field the row
# constant passes through.  Order is NOT emitted (the transformer derives it
# from the equation): HMSDecomp is order 1 (k = KaqHMS [1/s], no unit fold),
# HMSOxidation order 3 (k = KaqHMS2 [cm6/molec2/s] — the runtime folds
# ODE_X^(3-1) per the P3 unit-fold audit).
_SO2_MP_TABLE: dict[str, str] = {
    "HMSDecomp": "KaqHMS",
    "HMSOxidation": "KaqHMS2",
}


def _extract_so2_mp(function_name: str) -> dict:
    """HMS*(State_Het): kparam passthrough (flat schema, K_CLD precedent)."""
    return {
        "cantera_type": "custom-rate",
        "class": "gc-het-so2-mp",
        "function": function_name,
        "kparam": _SO2_MP_TABLE[function_name],
    }


def _extract_k_mdl(args: list[float]) -> dict:
    """K_MDL: cloud CH2O->MDL conversion (closed form in the Julia kernel)."""
    return {"cantera_type": "custom-rate", "class": "gc-het-cloud-mdl"}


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
# Table-driven extractors: physics parameters come from the hand-authored
# UPTAKE_TABLE (see het_uptake.py) merged with call-site literals; the
# output carries mw/terms/gates/second-order in the YAML het-params.
for _name in _HET_UPTAKE_FUNCTIONS:
    REGISTRY[_name] = _make_uptake_extractor(_name)

# Family 2: halide heterogeneous uptake -> gc-het-halide-uptake
# Table-driven extractors (the UPTAKE_TABLE pattern): physics from the
# hand-authored HALIDE_TABLE (het_halide.py) merged with call-site literals
# (SR_MW/C(ind_X)/gamma for the Ibrkdn family).
for _name in _HET_HALIDE_FUNCTIONS:
    REGISTRY[_name] = _make_halide_extractor(_name)

# Family 3: N2O5 inorganic/organic aerosol -> gc-het-n2o5
REGISTRY["N2O5_InorgOrg"] = _make_vararg_extractor("gc-het-n2o5", "N2O5_InorgOrg")

# Family 4: IEPOX/glyoxal uptake -> gc-het-iepox
REGISTRY["EpoxUptkGamma"] = _make_vararg_extractor("gc-het-iepox", "EpoxUptkGamma")

# Family 5: sulfate & sea-salt -> gc-het-sulfate-seasalt (takes index arg).
# Table-driven (het_k_mt.py, the UPTAKE_TABLE pattern): physics constants
# (gamma, bin, educt, div-o3 flag) transcribed from fullchem_SulfurAqChem.
REGISTRY["K_MT"] = make_k_mt_registry_entry()

# Family 6: aqueous-phase cloud chemistry -> gc-het-aqueous (takes index arg)
REGISTRY["K_CLD"] = GCRateFunction(
    name="K_CLD",
    arg_names=["index"],
    cantera_type="custom-rate",
    extract_params=_extract_k_cld,
)

# Family 7 (14.8.0): aerosol multiphase SO2/HMS -> gc-het-so2-mp.
# FLAT schema (K_CLD precedent): function + kparam ride as top-level
# reaction keys, no het-params block.
for _name in _SO2_MP_FUNCTIONS:
    REGISTRY[_name] = GCRateFunction(
        name=_name,
        arg_names=[],  # State_Het — physics is upstream's SetStateHet
        cantera_type="custom-rate",
        extract_params=lambda _args, _fn=_name: _extract_so2_mp(_fn),
    )

# Family 8 (14.8.0): cloud methanediol -> gc-het-cloud-mdl.
# BARE-name rate (no call parens) — rate_solver synthesizes the call.
REGISTRY["K_MDL"] = GCRateFunction(
    name="K_MDL",
    arg_names=[],
    cantera_type="custom-rate",
    extract_params=_extract_k_mdl,
)

# Family 9 (Hg mechanism, 14.8.0): entrainment-limited cloud uptake onto
# organic/inorganic Hg(II) aerosol -> gc-het-hg.  Call-site driven (the KPP
# call carries the physics: gamma literal + SR_MW(ind_X)); the MW lookup
# and kernel contract live in het_hg.py.
for _name in _HET_HG_FUNCTIONS:
    REGISTRY[_name] = make_hg_registry_entry(_name)
