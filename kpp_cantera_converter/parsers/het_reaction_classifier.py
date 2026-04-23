"""Classifier for heterogeneous vs gas-phase reaction rate expressions.

Classifies KPP rate expression strings into four categories:
- ``'gas'``           — standard gas-phase Arrhenius, function calls, or photolysis
- ``'het_function'``  — heterogeneous uptake functions (identified by name or State_Het)
- ``'k_mt'``          — metal-aerosol rate array references (K_MT(N))
- ``'k_cld'``         — cloud rate array references (K_CLD(N))
"""

from __future__ import annotations

import re

from .rate_registry.heterogeneous import ALL_HET_FUNCTION_NAMES

__all__ = ["classify_rate"]

# The set of known heterogeneous function names is imported from the registry
# (single source of truth) to avoid maintaining a duplicate list here.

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
        if func_name in ALL_HET_FUNCTION_NAMES:
            return "het_function"

    # 3. Catch-all: if State_Het appears, treat as heterogeneous
    if "State_Het" in rate_str:
        return "het_function"

    # 4. Default to gas-phase
    return "gas"
