"""Classifier for heterogeneous vs gas-phase reaction rate expressions.

Classifies KPP rate expression strings into four categories:
- ``'gas'``           — standard gas-phase Arrhenius, function calls, or photolysis
- ``'het_function'``  — heterogeneous uptake functions (identified by name or State_Het)
- ``'k_mt'``          — metal-aerosol rate array references (K_MT(N))
- ``'k_cld'``         — cloud rate array references (K_CLD(N))
"""

from __future__ import annotations

import re

__all__ = ["classify_rate"]

# ---------------------------------------------------------------------------
# Known heterogeneous function names from GEOS-Chem heterogeneous chemistry
# ---------------------------------------------------------------------------
_HET_FUNCTIONS: frozenset[str] = frozenset(
    {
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
        "GLYXuptk1stOrd",
        "MGLYuptk1stOrd",
        "IEPOXuptk1stOrd",
        "VOCuptk1stOrd",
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
        "IbrkdnByAcidBrSALA",
        "IbrkdnByAcidBrSALC",
        "IbrkdnByAcidSALACl",
        "IbrkdnByAcidSALCCl",
        "IONO2uptkByH2O",
        "N2O5_InorgOrg",
        "EpoxUptkGamma",
    }
)

# Regex patterns for array-style rate references
_RE_K_MT = re.compile(r"\bK_MT\s*\(", re.IGNORECASE)
_RE_K_CLD = re.compile(r"\bK_CLD\s*\(", re.IGNORECASE)

# Regex that matches any identifier followed by an opening paren — used to
# extract function names from a rate expression.
_RE_FUNC_NAME = re.compile(r"\b([A-Za-z_][A-Za-z0-9_]*)\s*\(")


def classify_rate(rate_str: str) -> str:
    """Classify a KPP rate expression string into a reaction category.

    Parameters
    ----------
    rate_str:
        The raw rate expression string from a KPP equation (the portion
        after the ``=`` sign).

    Returns
    -------
    str
        One of ``'gas'``, ``'het_function'``, ``'k_mt'``, or ``'k_cld'``.

    Raises
    ------
    ValueError
        If *rate_str* is empty or whitespace-only.
    """
    if not rate_str or not rate_str.strip():
        raise ValueError("rate_str must be a non-empty string")

    # 1. Check for K_MT(N) / K_CLD(N) array patterns first
    if _RE_K_MT.search(rate_str):
        return "k_mt"
    if _RE_K_CLD.search(rate_str):
        return "k_cld"

    # 2. Check for known heterogeneous function names anywhere in the string
    for func_name in _RE_FUNC_NAME.findall(rate_str):
        if func_name in _HET_FUNCTIONS:
            return "het_function"

    # 3. Catch-all: if State_Het appears, treat as heterogeneous
    if "State_Het" in rate_str:
        return "het_function"

    # 4. Default to gas-phase
    return "gas"
