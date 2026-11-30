"""Framework and generic rate-function extractors for the rate registry.

This module contains:
- The ``GCRateFunction`` dataclass.
- Generic Arrhenius / multi-channel extractors that are mechanism-agnostic.
- The ``_custom_rate`` dict factory used by the plugin modules.
- The shared ``REGISTRY`` dict and ``lookup_function`` public API.

Mechanism-specific plugins (GEOS-Chem gas-phase, WRF, heterogeneous) register
their entries into ``REGISTRY`` on import so that ``lookup_function`` sees
them all.  GEOS-Chem gas-phase functions (including the former simplified-Troe
``GCJPLPR_*`` / ``GC_PAN_*`` falloff entries, now the plain mode of the
``gc-troe-branch`` custom class) live in ``geoschem.py``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable


# ---------------------------------------------------------------------------
# Full-precision emission marker
# ---------------------------------------------------------------------------

class ExactFloat(float):
    """Mark a numeric rate parameter for full-precision YAML emission.

    The writer's default ``ScientificFloat`` representer rounds to 4 decimals
    (5 significant figures); recomputing k from the emitted YAML then deviates
    from the Fortran ground truth by up to ~1e-4 relative for derived scalars
    (e.g. ``N = 0.75 - 1.27*log10(0.3)``, ``X-gamma = -1/73``).  Wrapping a
    parameter in ``ExactFloat`` makes the writer emit ``repr(x)`` — the
    shortest string that round-trips to the same double — so the emitted YAML
    is bit-exact against the extractor output.  Only the consolidated
    ``gc-*`` custom-rate builders wrap their scalars; native Arrhenius rows,
    the heterogeneous registry, and the WRF path stay on ``ScientificFloat``.
    """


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


def _apply_coef(result: dict | list, coef: float) -> dict | list:
    """Apply an absorbed scalar multiplier ``coef * NAME(...)`` to extractor output.

    ``custom-rate`` dicts get an exact ``scale`` key (``k_final = scale * k```,
    exact for any functional form — the Julia-port contract in
    ``parsers/rate_registry/CLAUDE.md``); ``arrhenius`` dicts fold it into ``A``
    (also exact, ``k = A*(T/Tref)^b*exp(-Ea/T)``); multi-channel lists apply
    per channel.  Anything else has no exact scalar fold and raises.
    """
    if isinstance(result, list):
        return [_apply_coef(ch, coef) for ch in result]
    ct = result.get("cantera_type")
    if ct == "custom-rate":
        result["scale"] = ExactFloat(coef * result.get("scale", 1.0))
        return result
    if ct == "arrhenius" and "A" in result:
        result["A"] = result["A"] * coef
        return result
    raise ValueError(
        f"cannot apply scalar rate coefficient {coef} to cantera_type {ct!r}"
    )


# ---------------------------------------------------------------------------
# REGISTRY: generic entries (mechanism-specific plugins add more on import)
# ---------------------------------------------------------------------------

REGISTRY: dict[str, GCRateFunction] = {}
REGISTRY_FAMILIES: dict[str, str] = {}

REGISTRY["GCARR_ac"] = GCRateFunction("GCARR_ac", ["a", "c"], "arrhenius", extract_params=_extract_gcarr_ac)
REGISTRY["GCARR_ab"] = GCRateFunction("GCARR_ab", ["a", "b"], "arrhenius", extract_params=_extract_gcarr_ab)
REGISTRY["GCARR_abc"] = GCRateFunction("GCARR_abc", ["a", "b", "c"], "arrhenius", extract_params=_extract_gcarr_abc)


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def lookup_function(name: str, args: list[float], raw_args=None, coef: float = 1.0, *, family: str | None = None) -> dict | list[dict]:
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
        Scalar multiplier absorbed from ``coef * NAME(...)`` rate forms
        (also ``NAME(...) * coef`` after the transformer hoists a trailing
        factor).  ``wants_raw`` extractors receive it directly; for the rest,
        ``lookup_function`` applies it to the extractor output itself
        (``scale`` key on custom rates, ``A`` fold on Arrhenius).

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
    def allowed(key):
        return family is None or REGISTRY_FAMILIES.get(key) in (None, family)

    func = REGISTRY.get(name) if allowed(name) else None
    if func is None:
        upper = name.upper()
        func = next((entry for key, entry in REGISTRY.items()
                     if key.upper() == upper and allowed(key)), None)
    if func is None:
        raise ValueError(f"Unknown rate function: {name}")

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
        result = func.extract_params(args)
        if coef != 1.0:
            result = _apply_coef(result, coef)
        return result

    # Fallback (should not be reached with current registry)
    import warnings
    warnings.warn(
        f"Rate function '{name}' has no extract_params -- returning generic custom dict",
        stacklevel=2,
    )
    return {"cantera_type": "custom", "function_name": name, "args": list(args)}
