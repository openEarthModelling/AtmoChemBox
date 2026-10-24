"""Framework and generic rate-function extractors for the rate registry.

This module contains:
- The ``GCRateFunction`` dataclass.
- Generic Arrhenius / Falloff / custom-rate extractors that are
  mechanism-agnostic.
- The shared ``REGISTRY`` dict and ``lookup_function`` public API.

Mechanism-specific plugins (e.g. GEOS-Chem) register their entries into
``REGISTRY`` on import so that ``lookup_function`` sees them all.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class GCRateFunction:
    """A registered rate function.

    Attributes
    ----------
    name :
        Function name (e.g. ``"GCARR_ac"``).
    arg_names :
        Parameter names matching the argument positions.
    cantera_type :
        Target Cantera rate type: ``"arrhenius"``, ``"falloff"``, or
        ``"custom-rate"``.
    extract_params :
        Callable that receives the numeric arguments and returns a dict (or
        list of dicts) of Cantera-compatible parameters.
    """

    name: str
    arg_names: list[str]
    cantera_type: str
    extract_params: Callable[..., dict | list[dict]] | None = field(default=None, repr=False)
    # WRF-style extractors accept (args, raw_args, coef): they need the raw
    # species-name arguments and any absorbed scalar multiplier.
    wants_raw: bool = False


# ---------------------------------------------------------------------------
# Arrhenius extractors  k = A * T^b * exp(-Ea / (R*T))
# ---------------------------------------------------------------------------
# In KPP/GEOS-Chem, R=1 (Ea in Kelvin), so exp(-Ea/T).

def _extract_gcarr_ac(args: list[float]) -> dict:
    """GCARR_ac(a, c): k = a * exp(c/T) => A=a, b=0, Ea=-c."""
    a, c = args[0], args[1]
    return {"cantera_type": "arrhenius", "A": a, "b": 0.0, "Ea": -c}


def _extract_gcarr_ab(args: list[float]) -> dict:
    """GCARR_ab(a, b): k = a*(300/T)^b => A=a*300^b, b=-b, Ea=0."""
    a, b = args[0], args[1]
    return {"cantera_type": "arrhenius", "A": a * (300.0 ** b), "b": -b, "Ea": 0.0}


def _extract_gcarr_abc(args: list[float]) -> dict:
    """GCARR_abc(a, b, c): k = a*(300/T)^b*exp(c/T) => A=a*300^b, b=-b, Ea=-c."""
    a, b, c = args[0], args[1], args[2]
    return {"cantera_type": "arrhenius", "A": a * (300.0 ** b), "b": -b, "Ea": -c}


# ---------------------------------------------------------------------------
# Falloff extractors  (simplified Troe)
# ---------------------------------------------------------------------------
# Troe form: F_cent = A * exp(-T/T3) * exp(-T1/T) * (1 + exp(T2/T))^(-1)
# For simplified: T3=1e-30, T1=1e30, T2=1e30 => F_cent approx A (constant)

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
    low = {"A": a1 * (300.0 ** b1), "b": -b1, "Ea": 0.0}
    high = {"A": a2, "b": 0.0, "Ea": 0.0}
    return _falloff_dict(low, high, fv)


def _extract_gcjplpr_abab(args: list[float]) -> dict:
    """GCJPLPR_abab(a1,b1,a2,b2,fv): k0=a1*(300/T)^b1*M, k_inf=a2*(300/T)^b2."""
    a1, b1, a2, b2, fv = args[0], args[1], args[2], args[3], args[4]
    low = {"A": a1 * (300.0 ** b1), "b": -b1, "Ea": 0.0}
    high = {"A": a2 * (300.0 ** b2), "b": -b2, "Ea": 0.0}
    return _falloff_dict(low, high, fv)


def _extract_gcjplpr_abcabc(args: list[float]) -> dict:
    """GCJPLPR_abcabc(a1,b1,c1,a2,b2,c2,fv):
    k0=a1*(300/T)^b1*exp(c1/T)*M, k_inf=a2*(300/T)^b2*exp(c2/T)."""
    a1, b1, c1, a2, b2, c2, fv = (
        args[0], args[1], args[2], args[3], args[4], args[5], args[6],
    )
    low = {"A": a1 * (300.0 ** b1), "b": -b1, "Ea": -c1}
    high = {"A": a2 * (300.0 ** b2), "b": -b2, "Ea": -c2}
    return _falloff_dict(low, high, fv)


def _extract_gc_pan_abab(args: list[float]) -> dict:
    """GC_PAN_abab(a0,b0,a1,b1,cf): k0=a0*exp(b0/T)*M, k_inf=a1*exp(b1/T)."""
    a0, b0, a1, b1, cf = args[0], args[1], args[2], args[3], args[4]
    low = {"A": a0, "b": 0.0, "Ea": -b0}
    high = {"A": a1, "b": 0.0, "Ea": -b1}
    return _falloff_dict(low, high, cf)


def _extract_gc_pan_acac(args: list[float]) -> dict:
    """GC_PAN_acac(a0,c0,a1,c1,cf):
    k0=a0*(T/300)^c0*M, k_inf=a1*(T/300)^c1."""
    a0, c0, a1, c1, cf = args[0], args[1], args[2], args[3], args[4]
    low = {"A": a0 * (300.0 ** (-c0)), "b": c0, "Ea": 0.0}
    high = {"A": a1 * (300.0 ** (-c1)), "b": c1, "Ea": 0.0}
    return _falloff_dict(low, high, cf)


# ---------------------------------------------------------------------------
# Custom-rate factory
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


# ---------------------------------------------------------------------------
# Generic custom-rate extractors (mechanism-agnostic patterns)
# ---------------------------------------------------------------------------

def _extract_gcjplac(args: list[float]) -> dict:
    """JPL activation-competing falloff."""
    return _custom_rate("gc-jplac", ["a1", "b1", "a2", "b2", "a3", "c3", "fv"], args)


def _extract_gcjpleq(args: list[float]) -> dict:
    """JPL equilibrium falloff."""
    return _custom_rate("gc-jpleq", ["a0", "c0", "a1", "b1", "a2", "b2", "fv"], args)


# ---------------------------------------------------------------------------
# REGISTRY: generic entries (mechanism-specific plugins add more on import)
# ---------------------------------------------------------------------------

REGISTRY: dict[str, GCRateFunction] = {}

REGISTRY["GCARR_ac"] = GCRateFunction("GCARR_ac", ["a", "c"], "arrhenius", extract_params=_extract_gcarr_ac)
REGISTRY["GCARR_ab"] = GCRateFunction("GCARR_ab", ["a", "b"], "arrhenius", extract_params=_extract_gcarr_ab)
REGISTRY["GCARR_abc"] = GCRateFunction("GCARR_abc", ["a", "b", "c"], "arrhenius", extract_params=_extract_gcarr_abc)
REGISTRY["GCJPLPR_aa"] = GCRateFunction("GCJPLPR_aa", ["a1", "a2", "fv"], "falloff", extract_params=_extract_gcjplpr_aa)
REGISTRY["GCJPLPR_aba"] = GCRateFunction("GCJPLPR_aba", ["a1", "b1", "a2", "fv"], "falloff", extract_params=_extract_gcjplpr_aba)
REGISTRY["GCJPLPR_abab"] = GCRateFunction("GCJPLPR_abab", ["a1", "b1", "a2", "b2", "fv"], "falloff", extract_params=_extract_gcjplpr_abab)
REGISTRY["GCJPLPR_abcabc"] = GCRateFunction("GCJPLPR_abcabc", ["a1", "b1", "c1", "a2", "b2", "c2", "fv"], "falloff", extract_params=_extract_gcjplpr_abcabc)
REGISTRY["GC_PAN_abab"] = GCRateFunction("GC_PAN_abab", ["a0", "b0", "a1", "b1", "cf"], "falloff", extract_params=_extract_gc_pan_abab)
REGISTRY["GC_PAN_acac"] = GCRateFunction("GC_PAN_acac", ["a0", "c0", "a1", "c1", "cf"], "falloff", extract_params=_extract_gc_pan_acac)
REGISTRY["GCJPLAC_ababac"] = GCRateFunction("GCJPLAC_ababac", ["a1", "b1", "a2", "b2", "a3", "c3", "fv"], "custom-rate", extract_params=_extract_gcjplac)
REGISTRY["GCJPLEQ_acabab"] = GCRateFunction("GCJPLEQ_acabab", ["a0", "c0", "a1", "b1", "a2", "b2", "fv"], "custom-rate", extract_params=_extract_gcjpleq)


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def lookup_function(name: str, args: list[float], raw_args=None, coef: float = 1.0) -> dict | list[dict]:
    """Look up a rate function and convert to Cantera parameters.

    Parameters
    ----------
    name :
        The function name (e.g. ``"GCARR_ac"``). Matched case-insensitively as a
        fallback (WRF mechanisms use lowercase ``usr_*``/``j`` spellings in .eqn).
    args :
        Numeric arguments extracted from the KPP rate expression (``None`` entries
        for non-numeric arguments such as species names).
    raw_args :
        Original argument strings, for WRF extractors that read species names.
    coef :
        Scalar multiplier absorbed from ``coef * NAME(...)`` rate forms.

    Returns
    -------
    dict or list[dict]
        For ``arrhenius``: ``{"cantera_type": "arrhenius", "A": ..., "b": ..., "Ea": ...}``
        For ``falloff``: ``{"cantera_type": "falloff", "low": {...}, "high": {...}, "Troe": {...}}``
        For ``custom-rate``: ``{"cantera_type": "custom-rate", "class": ..., ...}``
        For multi-channel (e.g. ARRPLUS): ``[{...channel1}, {...channel2}]``

    Raises
    ------
    ValueError
        If the function name is not in the registry or the argument count
        does not match.
    """
    func = REGISTRY.get(name)
    if func is None:
        upper = name.upper()
        for key in REGISTRY:
            if key.upper() == upper:
                func = REGISTRY[key]
                break
    if func is None:
        raise ValueError(
            f"Unknown rate function: {name}. "
            f"Known functions: {sorted(REGISTRY.keys())}"
        )

    # Validate argument count.
    # Functions with empty arg_names accept any number of arguments
    # (used for heterogeneous functions whose real parameters are
    # hardcoded inside the Fortran implementation).
    if func.arg_names and len(args) != len(func.arg_names):
        raise ValueError(
            f"{name} expects {len(func.arg_names)} arguments "
            f"({', '.join(func.arg_names)}), but got {len(args)}"
        )

    # All registered functions now use extract_params
    if func.extract_params is not None:
        if func.wants_raw:
            return func.extract_params(args, raw_args, coef)
        return func.extract_params(args)

    # Fallback (should not be reached with current registry)
    import warnings
    warnings.warn(
        f"Rate function '{name}' has no extract_params -- returning generic custom dict",
        stacklevel=2,
    )
    return {"cantera_type": "custom", "function_name": name, "args": list(args)}
