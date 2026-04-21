"""Registry mapping GEOS-Chem Fortran rate functions to Cantera rate types.

This module is the core bridging layer between GEOS-Chem's rate functions
and Cantera's rate type system (Arrhenius, Falloff/Troe, or custom).

Two strategies are used:
- **Direct parameter extraction**: For Arrhenius and Falloff forms, function
  arguments are directly converted to Cantera-compatible parameters, bypassing
  SymPy entirely.
- **SymPy template expansion**: For custom functions, a template string is
  substituted with actual argument values, producing a SymPy-parseable expression
  that existing detectors can analyze.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class GCRateFunction:
    """A registered GEOS-Chem rate function.

    Attributes
    ----------
    name :
        Fortran function name (e.g. ``"GCARR_ac"``).
    arg_names :
        Parameter names matching the argument positions.
    cantera_type :
        Target Cantera rate type: ``"arrhenius"``, ``"falloff"``, or
        ``"custom"``.
    sympy_template :
        For custom functions, a format string with ``{arg_name}`` placeholders
        that is expanded with actual values.  ``None`` for directly-extracted
        functions or functions that are too complex to template.
    extract_params :
        For ``arrhenius`` and ``falloff`` types, a callable that receives the
        numeric arguments and returns a dict of Cantera-compatible parameters.
        ``None`` for custom functions.
    """

    name: str
    arg_names: list[str]
    cantera_type: str
    extract_params: Callable[[list[float]], dict | list[dict]] | None = field(default=None, repr=False)


# ---------------------------------------------------------------------------
# Arrhenius extractors  k = A * T^b * exp(-Ea / (R*T))
# ---------------------------------------------------------------------------
# In KPP/GEOS-Chem, R=1 (Ea in Kelvin), so exp(-Ea/T).

def _extract_gcarr_ac(args: list[float]) -> dict:
    """GCARR_ac(a, c): k = a * exp(c/T) => A=a, b=0, Ea=-c."""
    a, c = args[0], args[1]
    return {"cantera_type": "arrhenius", "A": a, "b": 0.0, "Ea": -c}


def _extract_gcarr_ab(args: list[float]) -> dict:
    """GCARR_ab(a, b): k = a*(300/T)^b => A=a, b=-b, Ea=0."""
    a, b = args[0], args[1]
    return {"cantera_type": "arrhenius", "A": a, "b": -b, "Ea": 0.0}


def _extract_gcarr_abc(args: list[float]) -> dict:
    """GCARR_abc(a, b, c): k = a*(300/T)^b*exp(c/T) => A=a, b=-b, Ea=-c."""
    a, b, c = args[0], args[1], args[2]
    return {"cantera_type": "arrhenius", "A": a, "b": -b, "Ea": -c}


# ---------------------------------------------------------------------------
# Falloff extractors  (simplified Troe)
# ---------------------------------------------------------------------------
# Troe form: F_cent = A * exp(-T/T3) * exp(-T1/T) * (1 + exp(T2/T))^(-1)
# For simplified: T3=1e-30, T1=1e30, T2=1e30 => F_cent ≈ A (constant)
# Troe broadening factor F = (1-Fc) / (1 + log10(k0/k_inf)^2)^(F_width) ...

_TROE_SIMPLIFIED_T3 = 1e-30
_TROE_SIMPLIFIED_T1 = 1e30
_TROE_SIMPLIFIED_T2 = 1e30


def _falloff_dict(low: dict, high: dict, fv: float) -> dict:
    """Build a standard falloff result dict."""
    return {
        "cantera_type": "falloff",
        "low": low,
        "high": high,
        "Troe": {
            "A": fv,
            "T3": _TROE_SIMPLIFIED_T3,
            "T1": _TROE_SIMPLIFIED_T1,
            "T2": _TROE_SIMPLIFIED_T2,
        },
    }


def _extract_gcjplpr_aa(args: list[float]) -> dict:
    """GCJPLPR_aa(a1, a2, fv): k0=a1*M, k_inf=a2."""
    a1, a2, fv = args[0], args[1], args[2]
    low = {"A": a1, "b": 0.0, "Ea": 0.0}
    high = {"A": a2, "b": 0.0, "Ea": 0.0}
    return _falloff_dict(low, high, fv)


def _extract_gcjplpr_aba(args: list[float]) -> dict:
    """GCJPLPR_aba(a1, b1, a2, fv): k0=a1*(300/T)^b1*M, k_inf=a2."""
    a1, b1, a2, fv = args[0], args[1], args[2], args[3]
    low = {"A": a1, "b": -b1, "Ea": 0.0}
    high = {"A": a2, "b": 0.0, "Ea": 0.0}
    return _falloff_dict(low, high, fv)


def _extract_gcjplpr_abab(args: list[float]) -> dict:
    """GCJPLPR_abab(a1,b1,a2,b2,fv): k0=a1*(300/T)^b1*M, k_inf=a2*(300/T)^b2."""
    a1, b1, a2, b2, fv = args[0], args[1], args[2], args[3], args[4]
    low = {"A": a1, "b": -b1, "Ea": 0.0}
    high = {"A": a2, "b": -b2, "Ea": 0.0}
    return _falloff_dict(low, high, fv)


def _extract_gcjplpr_abcabc(args: list[float]) -> dict:
    """GCJPLPR_abcabc(a1,b1,c1,a2,b2,c2,fv):
    k0=a1*(300/T)^b1*exp(c1/T)*M, k_inf=a2*(300/T)^b2*exp(c2/T)."""
    a1, b1, c1, a2, b2, c2, fv = (
        args[0], args[1], args[2], args[3], args[4], args[5], args[6],
    )
    low = {"A": a1, "b": -b1, "Ea": -c1}
    high = {"A": a2, "b": -b2, "Ea": -c2}
    return _falloff_dict(low, high, fv)


def _extract_gc_pan_abab(args: list[float]) -> dict:
    """GC_PAN_abab(a0,b0,a1,b1,cf): Same structure as GCJPLPR_abab."""
    a0, b0, a1, b1, cf = args[0], args[1], args[2], args[3], args[4]
    low = {"A": a0, "b": -b0, "Ea": 0.0}
    high = {"A": a1, "b": -b1, "Ea": 0.0}
    return _falloff_dict(low, high, cf)


def _extract_gc_pan_acac(args: list[float]) -> dict:
    """GC_PAN_acac(a0,c0,a1,c1,cf):
    k0=a0*exp(c0/T)*M, k_inf=a1*exp(c1/T)."""
    a0, c0, a1, c1, cf = args[0], args[1], args[2], args[3], args[4]
    low = {"A": a0, "b": 0.0, "Ea": -c0}
    high = {"A": a1, "b": 0.0, "Ea": -c1}
    return _falloff_dict(low, high, cf)


# ---------------------------------------------------------------------------
# RO2+NO channel extractors
# ---------------------------------------------------------------------------
# GC_RO2NO_A1_ac: k = a0*exp(c0/T) * FYRNO3_C1  (channel A, primary)
# GC_RO2NO_B1_ac: k = a0*exp(c0/T) * (1-FYRNO3_C1)  (channel B, primary)
# FYRNO3_C1 is a constant yield = 3e-4 from GEOS-Chem.

_FYRNO3_C1 = 3.0e-4
_ONE_MINUS_FYRNO3_C1 = 1.0 - _FYRNO3_C1


def _extract_ro2no_a1_ac(args: list[float]) -> dict:
    """GC_RO2NO_A1_ac(a0, c0): k = a0*exp(c0/T)*3e-4."""
    a0, c0 = args[0], args[1]
    return {"cantera_type": "arrhenius", "A": a0 * _FYRNO3_C1, "b": 0.0, "Ea": -c0}


def _extract_ro2no_b1_ac(args: list[float]) -> dict:
    """GC_RO2NO_B1_ac(a0, c0): k = a0*exp(c0/T)*(1-3e-4)."""
    a0, c0 = args[0], args[1]
    return {"cantera_type": "arrhenius", "A": a0 * _ONE_MINUS_FYRNO3_C1, "b": 0.0, "Ea": -c0}


# ---------------------------------------------------------------------------
# Multi-channel extractors  (return list[dict])
# ---------------------------------------------------------------------------

def _extract_arrplus_ade(args: list[float]) -> list[dict]:
    """ARRPLUS_ade(a0,d0,e0): k = a0*(d0+T*e0) -> 2 arrhenius channels."""
    a0, d0, e0 = args[0], args[1], args[2]
    ch = [
        {"cantera_type": "arrhenius", "A": a0 * d0, "b": 0.0, "Ea": 0.0},
        {"cantera_type": "arrhenius", "A": a0 * e0, "b": 1.0, "Ea": 0.0},
    ]
    for c in ch:
        if c["A"] < 0:
            c["negative-A"] = True
    return ch


def _extract_arrplus_abde(args: list[float]) -> list[dict]:
    """ARRPLUS_abde(a0,b0,d0,e0): k = a0*(d0+T*e0)*exp(-b0/T) -> 2 channels."""
    a0, b0, d0, e0 = args[0], args[1], args[2], args[3]
    ch = [
        {"cantera_type": "arrhenius", "A": a0 * d0, "b": 0.0, "Ea": b0},
        {"cantera_type": "arrhenius", "A": a0 * e0, "b": 1.0, "Ea": b0},
    ]
    for c in ch:
        if c["A"] < 0:
            c["negative-A"] = True
    return ch


# ---------------------------------------------------------------------------
# Custom-rate extractors  (return dict with class name + named params for Cantera)
# ---------------------------------------------------------------------------

def _custom_rate(class_name: str, arg_names: list[str], args: list[float],
                 extra: dict | None = None) -> dict:
    """Return a custom-rate dict with named params for Cantera YAML output.

    Cantera extensible rates expect: type: <name>, param1: val, param2: val, ...
    (no rate-constant wrapper).
    """
    d = {"cantera_type": "custom-rate", "class": class_name}
    for name, val in zip(arg_names, args):
        d[name] = val
    if extra:
        d.update(extra)
    return d


def _extract_gc_ho2ho2(args):      return _custom_rate("gc-ho2ho2", ["a0","c0","a1","c1"], args)
def _extract_gc_tbranch(args):      return _custom_rate("gc-tbranch", ["a0","c0","a1","c1"], args)
def _extract_gc_ro2ho2(args):       return _custom_rate("gc-ro2ho2", ["a0","c0","a1"], args)
def _extract_gc_ro2no_a2(args):     return _custom_rate("gc-ro2no-aca", ["a0","c0","a1"], args, {"branch": "A"})
def _extract_gc_ro2no_b2(args):     return _custom_rate("gc-ro2no-aca", ["a0","c0","a1"], args, {"branch": "B"})
def _extract_gc_iso1(args):         return _custom_rate("gc-iso", ["a0","b0","c0","d0","e0","f0","g0"], args, {"branch": "1"})
def _extract_gc_iso2(args):         return _custom_rate("gc-iso", ["a0","b0","c0","d0","e0","f0","g0"], args, {"branch": "2"})
def _extract_gc_epo(args):          return _custom_rate("gc-epo", ["a1","e1","m1"], args)
def _extract_gc_nit(args):          return _custom_rate("gc-nit-alk", ["a0","b0","c0","n","x0","y0"], args, {"branch": "nit"})
def _extract_gc_alk(args):          return _custom_rate("gc-nit-alk", ["a0","b0","c0","n","x0","y0"], args, {"branch": "alk"})
def _extract_tunplus(args):        return _custom_rate("tunplus", ["a0","b0","c0","d0","e0"], args)
def _extract_gc_dmsoh(args):        return _custom_rate("gc-dmsoh", ["a0","c0","a1","c1"], args)
def _extract_gc_glyxno3(args):      return _custom_rate("gc-glyxno3", ["a0","c0"], args)
def _extract_gc_glycoh_a(args):     return _custom_rate("gc-glycoh", ["a0"], args, {"branch": "A"})
def _extract_gc_glycoh_b(args):     return _custom_rate("gc-glycoh", ["a0"], args, {"branch": "B"})
def _extract_gc_hacoh_a(args):      return _custom_rate("gc-hacoh", ["a0","c0"], args, {"branch": "A"})
def _extract_gc_hacoh_b(args):      return _custom_rate("gc-hacoh", ["a0","c0"], args, {"branch": "B"})
def _extract_gcjplac(args):         return _custom_rate("gc-jplac", ["a1","b1","a2","b2","a3","c3","fv"], args)
def _extract_gcjpleq(args):         return _custom_rate("gc-jpleq", ["a0","c0","a1","b1","a2","b2","fv"], args)


# ---------------------------------------------------------------------------
# REGISTRY: all 26 functions
# ---------------------------------------------------------------------------

REGISTRY: dict[str, GCRateFunction] = {}

# ── Arrhenius family (3) ──────────────────────────────────────────────

REGISTRY["GCARR_ac"] = GCRateFunction(
    name="GCARR_ac",
    arg_names=["a", "c"],
    cantera_type="arrhenius",
    extract_params=_extract_gcarr_ac,
)

REGISTRY["GCARR_ab"] = GCRateFunction(
    name="GCARR_ab",
    arg_names=["a", "b"],
    cantera_type="arrhenius",
    extract_params=_extract_gcarr_ab,
)

REGISTRY["GCARR_abc"] = GCRateFunction(
    name="GCARR_abc",
    arg_names=["a", "b", "c"],
    cantera_type="arrhenius",
    extract_params=_extract_gcarr_abc,
)

# ── JPL pressure-dependent family (4) ─────────────────────────────────

REGISTRY["GCJPLPR_aa"] = GCRateFunction(
    name="GCJPLPR_aa",
    arg_names=["a1", "a2", "fv"],
    cantera_type="falloff",
    extract_params=_extract_gcjplpr_aa,
)

REGISTRY["GCJPLPR_aba"] = GCRateFunction(
    name="GCJPLPR_aba",
    arg_names=["a1", "b1", "a2", "fv"],
    cantera_type="falloff",
    extract_params=_extract_gcjplpr_aba,
)

REGISTRY["GCJPLPR_abab"] = GCRateFunction(
    name="GCJPLPR_abab",
    arg_names=["a1", "b1", "a2", "b2", "fv"],
    cantera_type="falloff",
    extract_params=_extract_gcjplpr_abab,
)

REGISTRY["GCJPLPR_abcabc"] = GCRateFunction(
    name="GCJPLPR_abcabc",
    arg_names=["a1", "b1", "c1", "a2", "b2", "c2", "fv"],
    cantera_type="falloff",
    extract_params=_extract_gcjplpr_abcabc,
)

# ── PAN formation (2) ─────────────────────────────────────────────────

REGISTRY["GC_PAN_abab"] = GCRateFunction(
    name="GC_PAN_abab",
    arg_names=["a0", "b0", "a1", "b1", "cf"],
    cantera_type="falloff",
    extract_params=_extract_gc_pan_abab,
)

REGISTRY["GC_PAN_acac"] = GCRateFunction(
    name="GC_PAN_acac",
    arg_names=["a0", "c0", "a1", "c1", "cf"],
    cantera_type="falloff",
    extract_params=_extract_gc_pan_acac,
)

# ── Custom functions with SymPy templates ─────────────────────────────

REGISTRY["GC_HO2HO2_acac"] = GCRateFunction(
    name="GC_HO2HO2_acac",
    arg_names=["a0", "c0", "a1", "c1"],
    cantera_type="custom-rate",
    extract_params=_extract_gc_ho2ho2,
)

REGISTRY["GC_TBRANCH_1_acac"] = GCRateFunction(
    name="GC_TBRANCH_1_acac",
    arg_names=["a0", "c0", "a1", "c1"],
    cantera_type="custom-rate",
    extract_params=_extract_gc_tbranch,
)

REGISTRY["GC_RO2HO2_aca"] = GCRateFunction(
    name="GC_RO2HO2_aca",
    arg_names=["a0", "c0", "a1"],
    cantera_type="custom-rate",
    extract_params=_extract_gc_ro2ho2,
)

REGISTRY["GC_RO2NO_A1_ac"] = GCRateFunction(
    name="GC_RO2NO_A1_ac",
    arg_names=["a0", "c0"],
    cantera_type="arrhenius",
    extract_params=_extract_ro2no_a1_ac,
)

REGISTRY["GC_RO2NO_B1_ac"] = GCRateFunction(
    name="GC_RO2NO_B1_ac",
    arg_names=["a0", "c0"],
    cantera_type="arrhenius",
    extract_params=_extract_ro2no_b1_ac,
)

REGISTRY["GC_RO2NO_A2_aca"] = GCRateFunction(
    name="GC_RO2NO_A2_aca",
    arg_names=["a0", "c0", "a1"],
    cantera_type="custom-rate",
    extract_params=_extract_gc_ro2no_a2,
)

REGISTRY["GC_RO2NO_B2_aca"] = GCRateFunction(
    name="GC_RO2NO_B2_aca",
    arg_names=["a0", "c0", "a1"],
    cantera_type="custom-rate",
    extract_params=_extract_gc_ro2no_b2,
)

REGISTRY["GC_ISO1"] = GCRateFunction(
    name="GC_ISO1",
    arg_names=["a0", "b0", "c0", "d0", "e0", "f0", "g0"],
    cantera_type="custom-rate",
    extract_params=_extract_gc_iso1,
)

REGISTRY["GC_ISO2"] = GCRateFunction(
    name="GC_ISO2",
    arg_names=["a0", "b0", "c0", "d0", "e0", "f0", "g0"],
    cantera_type="custom-rate",
    extract_params=_extract_gc_iso2,
)

REGISTRY["GC_EPO_a"] = GCRateFunction(
    name="GC_EPO_a",
    arg_names=["a1", "e1", "m1"],
    cantera_type="custom-rate",
    extract_params=_extract_gc_epo,
)

REGISTRY["ARRPLUS_ade"] = GCRateFunction(
    name="ARRPLUS_ade",
    arg_names=["a0", "d0", "e0"],
    cantera_type="arrhenius",
    extract_params=_extract_arrplus_ade,
)

REGISTRY["ARRPLUS_abde"] = GCRateFunction(
    name="ARRPLUS_abde",
    arg_names=["a0", "b0", "d0", "e0"],
    cantera_type="arrhenius",
    extract_params=_extract_arrplus_abde,
)

REGISTRY["TUNPLUS_abcde"] = GCRateFunction(
    name="TUNPLUS_abcde",
    arg_names=["a0", "b0", "c0", "d0", "e0"],
    cantera_type="custom-rate",
    extract_params=_extract_tunplus,
)

REGISTRY["GCJPLAC_ababac"] = GCRateFunction(
    name="GCJPLAC_ababac",
    arg_names=["a1", "b1", "a2", "b2", "a3", "c3", "fv"],
    cantera_type="custom-rate",
    extract_params=_extract_gcjplac,
)

REGISTRY["GCJPLEQ_acabab"] = GCRateFunction(
    name="GCJPLEQ_acabab",
    arg_names=["a0", "c0", "a1", "b1", "a2", "b2", "fv"],
    cantera_type="custom-rate",
    extract_params=_extract_gcjpleq,
)

# ── DMS / GLYX / GLYC / HAC custom functions (6) ──────────────────────

REGISTRY["GC_DMSOH_acac"] = GCRateFunction(
    name="GC_DMSOH_acac",
    arg_names=["a0", "c0", "a1", "c1"],
    cantera_type="custom-rate",
    extract_params=_extract_gc_dmsoh,
)

REGISTRY["GC_GLYXNO3_ac"] = GCRateFunction(
    name="GC_GLYXNO3_ac",
    arg_names=["a0", "c0"],
    cantera_type="custom-rate",
    extract_params=_extract_gc_glyxno3,
)

REGISTRY["GC_GLYCOH_A_a"] = GCRateFunction(
    name="GC_GLYCOH_A_a",
    arg_names=["a0"],
    cantera_type="custom-rate",
    extract_params=_extract_gc_glycoh_a,
)

REGISTRY["GC_GLYCOH_B_a"] = GCRateFunction(
    name="GC_GLYCOH_B_a",
    arg_names=["a0"],
    cantera_type="custom-rate",
    extract_params=_extract_gc_glycoh_b,
)

REGISTRY["GC_HACOH_A_ac"] = GCRateFunction(
    name="GC_HACOH_A_ac",
    arg_names=["a0", "c0"],
    cantera_type="custom-rate",
    extract_params=_extract_gc_hacoh_a,
)

REGISTRY["GC_HACOH_B_ac"] = GCRateFunction(
    name="GC_HACOH_B_ac",
    arg_names=["a0", "c0"],
    cantera_type="custom-rate",
    extract_params=_extract_gc_hacoh_b,
)

# ── Too complex for template (2) ──────────────────────────────────────

REGISTRY["GC_NIT"] = GCRateFunction(
    name="GC_NIT",
    arg_names=["a0", "b0", "c0", "n", "x0", "y0"],
    cantera_type="custom-rate",
    extract_params=_extract_gc_nit,
)

REGISTRY["GC_ALK"] = GCRateFunction(
    name="GC_ALK",
    arg_names=["a0", "b0", "c0", "n", "x0", "y0"],
    cantera_type="custom-rate",
    extract_params=_extract_gc_alk,
)


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def lookup_function(name: str, args: list[float]) -> dict | list[dict]:
    """Look up a GEOS-Chem rate function and convert to Cantera parameters.

    Parameters
    ----------
    name :
        The Fortran function name (e.g. ``"GCARR_ac"``).
    args :
        Numeric arguments extracted from the KPP rate expression.

    Returns
    -------
    dict or list[dict]
        For ``arrhenius``: ``{"cantera_type": "arrhenius", "A": ..., "b": ..., "Ea": ...}``
        For ``falloff``: ``{"cantera_type": "falloff", "low": {...}, "high": {...}, "Troe": {...}}``
        For ``custom-rate``: ``{"cantera_type": "custom-rate", "class": ..., "args": [...], ...}``
        For multi-channel (e.g. ARRPLUS): ``[{...channel1}, {...channel2}]``

    Raises
    ------
    ValueError
        If the function name is not in the registry or the argument count
        does not match.
    """
    if name not in REGISTRY:
        raise ValueError(
            f"Unknown GEOS-Chem rate function: {name}. "
            f"Known functions: {sorted(REGISTRY.keys())}"
        )

    func = REGISTRY[name]

    # Validate argument count
    if len(args) != len(func.arg_names):
        raise ValueError(
            f"{name} expects {len(func.arg_names)} arguments "
            f"({', '.join(func.arg_names)}), but got {len(args)}"
        )

    # All registered functions now use extract_params
    if func.extract_params is not None:
        return func.extract_params(args)

    # Fallback (should not be reached with current registry)
    import warnings
    warnings.warn(
        f"Rate function '{name}' has no extract_params — returning generic custom dict",
        stacklevel=2,
    )
    return {"cantera_type": "custom", "function_name": name, "args": list(args)}
