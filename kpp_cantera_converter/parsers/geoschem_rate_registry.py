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
    sympy_template: str | None = None
    extract_params: Callable[[list[float]], dict] | None = field(default=None, repr=False)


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
    cantera_type="custom",
    sympy_template=(
        "({a0}*exp({c0}/TEMP) + {a1}*exp({c1}/TEMP)*M)"
        " * (1 + 1.4e-21*H2O*exp(2200.0/TEMP))"
    ),
)

REGISTRY["GC_TBRANCH_1_acac"] = GCRateFunction(
    name="GC_TBRANCH_1_acac",
    arg_names=["a0", "c0", "a1", "c1"],
    cantera_type="custom",
    sympy_template="{a0}*exp({c0}/TEMP) / (1 + {a1}*exp({c1}/TEMP))",
)

REGISTRY["GC_RO2HO2_aca"] = GCRateFunction(
    name="GC_RO2HO2_aca",
    arg_names=["a0", "c0", "a1"],
    cantera_type="custom",
    sympy_template="{a0}*exp({c0}/TEMP) * (1 - exp(-0.245*{a1}))",
)

REGISTRY["GC_RO2NO_A1_ac"] = GCRateFunction(
    name="GC_RO2NO_A1_ac",
    arg_names=["a0", "c0"],
    cantera_type="custom",
    sympy_template="{a0}*exp({c0}/TEMP)",
)

REGISTRY["GC_RO2NO_B1_ac"] = GCRateFunction(
    name="GC_RO2NO_B1_ac",
    arg_names=["a0", "c0"],
    cantera_type="custom",
    sympy_template="{a0}*exp({c0}/TEMP)",
)

REGISTRY["GC_RO2NO_A2_aca"] = GCRateFunction(
    name="GC_RO2NO_A2_aca",
    arg_names=["a0", "c0", "a1"],
    cantera_type="custom",
    sympy_template="{a0}*exp({c0}/TEMP)",
)

REGISTRY["GC_RO2NO_B2_aca"] = GCRateFunction(
    name="GC_RO2NO_B2_aca",
    arg_names=["a0", "c0", "a1"],
    cantera_type="custom",
    sympy_template="{a0}*exp({c0}/TEMP)",
)

REGISTRY["GC_ISO1"] = GCRateFunction(
    name="GC_ISO1",
    arg_names=["a0", "b0", "c0", "d0", "e0", "f0", "g0"],
    cantera_type="custom",
    sympy_template=(
        "{a0}*exp({b0}/TEMP)"
        " * (1 - {c0}*{d0}*exp({e0}/TEMP)*exp(1.0e8/TEMP**3)"
        " / ({d0}*exp({e0}/TEMP)*exp(1.0e8/TEMP**3)"
        " + {f0}*exp({g0}/TEMP)))"
    ),
)

REGISTRY["GC_ISO2"] = GCRateFunction(
    name="GC_ISO2",
    arg_names=["a0", "b0", "c0", "d0", "e0", "f0", "g0"],
    cantera_type="custom",
    sympy_template=(
        "{a0}*exp({b0}/TEMP)"
        " * {c0}*{d0}*exp({e0}/TEMP)*exp(1.0e8/TEMP**3)"
        " / ({d0}*exp({e0}/TEMP)*exp(1.0e8/TEMP**3)"
        " + {f0}*exp({g0}/TEMP))"
    ),
)

REGISTRY["GC_EPO_a"] = GCRateFunction(
    name="GC_EPO_a",
    arg_names=["a1", "e1", "m1"],
    cantera_type="custom",
    sympy_template="{a1}*exp({e1}/TEMP) / (1 + {m1}*M)",
)

REGISTRY["ARRPLUS_ade"] = GCRateFunction(
    name="ARRPLUS_ade",
    arg_names=["a0", "d0", "e0"],
    cantera_type="custom",
    sympy_template="{a0} * ({d0} + TEMP*{e0})",
)

REGISTRY["ARRPLUS_abde"] = GCRateFunction(
    name="ARRPLUS_abde",
    arg_names=["a0", "b0", "d0", "e0"],
    cantera_type="custom",
    sympy_template="{a0} * ({d0} + TEMP*{e0}) * exp(-{b0}/TEMP)",
)

REGISTRY["TUNPLUS_abcde"] = GCRateFunction(
    name="TUNPLUS_abcde",
    arg_names=["a0", "b0", "c0", "d0", "e0"],
    cantera_type="custom",
    sympy_template=(
        "{a0} * ({d0} + TEMP*{e0}) * exp({b0}/TEMP) * exp({c0}/TEMP**3)"
    ),
)

REGISTRY["GCJPLAC_ababac"] = GCRateFunction(
    name="GCJPLAC_ababac",
    arg_names=["a1", "b1", "a2", "b2", "a3", "c3", "fv"],
    cantera_type="custom",
    sympy_template=(
        "{a3}*exp({c3}/TEMP)"
        " * (1 - {a1}*(300/TEMP)**{b1}*M"
        " * (0.6)**(1/(1 + (log10({a1}*(300/TEMP)**{b1}*M"
        " / {a2}*(300/TEMP)**{b2}))**2))"
        " / (1 + {a1}*(300/TEMP)**{b1}*M"
        " / {a2}*(300/TEMP)**{b2})"
        " / {a2}*(300/TEMP)**{b2})"
    ),
)

REGISTRY["GCJPLEQ_acabab"] = GCRateFunction(
    name="GCJPLEQ_acabab",
    arg_names=["a0", "c0", "a1", "b1", "a2", "b2", "fv"],
    cantera_type="custom",
    sympy_template=(
        "({a1}*(300/TEMP)**{b1}*M"
        " * {fv}**(1/(1 + (log10({a1}*(300/TEMP)**{b1}*M"
        " / {a2}*(300/TEMP)**{b2}))**2))"
        " / (1 + {a1}*(300/TEMP)**{b1}*M/{a2}*(300/TEMP)**{b2}))"
        " / ({a0}*exp({c0}/TEMP))"
    ),
)

# ── DMS / GLYX / GLYC / HAC custom functions (6) ──────────────────────

REGISTRY["GC_DMSOH_acac"] = GCRateFunction(
    name="GC_DMSOH_acac",
    arg_names=["a0", "c0", "a1", "c1"],
    cantera_type="custom",
    sympy_template=(
        "({a0}*EXP({c0}/T)*M*0.2095)"
        " / (1.0 + {a1}*EXP({c1}/T)*0.2095)"
    ),
)

REGISTRY["GC_GLYXNO3_ac"] = GCRateFunction(
    name="GC_GLYXNO3_ac",
    arg_names=["a0", "c0"],
    cantera_type="custom",
    sympy_template=(
        "{a0}*EXP({c0}/T)"
        " * (M*0.2095 + 3.5E+18) / (2.0*M*0.2095 + 3.5E+18)"
    ),
)

REGISTRY["GC_GLYCOH_A_a"] = GCRateFunction(
    name="GC_GLYCOH_A_a",
    arg_names=["a0"],
    cantera_type="custom",
    sympy_template="a0 * MAX(1.0 - 11.0729*EXP(-T/73.0), 0.0)",
)

REGISTRY["GC_GLYCOH_B_a"] = GCRateFunction(
    name="GC_GLYCOH_B_a",
    arg_names=["a0"],
    cantera_type="custom",
    sympy_template="a0 * (1.0 - MAX(1.0 - 11.0729*EXP(-T/73.0), 0.0))",
)

REGISTRY["GC_HACOH_A_ac"] = GCRateFunction(
    name="GC_HACOH_A_ac",
    arg_names=["a0", "c0"],
    cantera_type="custom",
    sympy_template=(
        "{a0}*EXP({c0}/T)"
        " * MAX(1.0 - 23.7*EXP(-T/60.0), 0.0)"
    ),
)

REGISTRY["GC_HACOH_B_ac"] = GCRateFunction(
    name="GC_HACOH_B_ac",
    arg_names=["a0", "c0"],
    cantera_type="custom",
    sympy_template=(
        "{a0}*EXP({c0}/T)"
        " * (1.0 - MAX(1.0 - 23.7*EXP(-T/60.0), 0.0))"
    ),
)

# ── Too complex for template (2) ──────────────────────────────────────

REGISTRY["GC_NIT"] = GCRateFunction(
    name="GC_NIT",
    arg_names=["a0", "b0", "c0", "n", "x0", "y0"],
    cantera_type="custom",
    sympy_template=None,
)

REGISTRY["GC_ALK"] = GCRateFunction(
    name="GC_ALK",
    arg_names=["a0", "b0", "c0", "n", "x0", "y0"],
    cantera_type="custom",
    sympy_template=None,
)


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def _format_float(value: float) -> str:
    """Format a float for insertion into a SymPy expression.

    Uses sufficient precision to avoid loss, but avoids unnecessary trailing
    zeros or scientific notation for simple values.
    """
    # Use repr for full precision, then clean up
    return repr(value)


def lookup_function(name: str, args: list[float]) -> dict:
    """Look up a GEOS-Chem rate function and convert to Cantera parameters.

    Parameters
    ----------
    name :
        The Fortran function name (e.g. ``"GCARR_ac"``).
    args :
        Numeric arguments extracted from the KPP rate expression.

    Returns
    -------
    dict
        For ``arrhenius``: ``{"cantera_type": "arrhenius", "A": ..., "b": ..., "Ea": ...}``
        For ``falloff``: ``{"cantera_type": "falloff", "low": {...}, "high": {...}, "Troe": {...}}``
        For ``custom`` with template: ``{"cantera_type": "custom", "function_name": ..., "sympy_expr": ...}``
        For ``custom`` without template: ``{"cantera_type": "custom", "function_name": ..., "args": [...], "original": ...}``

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

    # Direct extraction for arrhenius and falloff
    if func.extract_params is not None:
        return func.extract_params(args)

    # Custom function
    original = f"{name}({', '.join(func.arg_names)})"

    if func.sympy_template is not None:
        # Build a mapping from arg_names to formatted values
        fmt_map = {
            arg_name: _format_float(val)
            for arg_name, val in zip(func.arg_names, args)
        }
        sympy_expr = func.sympy_template.format(**fmt_map)
        return {
            "cantera_type": "custom",
            "function_name": name,
            "sympy_expr": sympy_expr,
        }

    # Too complex for template
    return {
        "cantera_type": "custom",
        "function_name": name,
        "args": list(args),
        "original": original,
    }
