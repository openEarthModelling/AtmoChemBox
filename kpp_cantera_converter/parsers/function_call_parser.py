"""Parse Fortran function calls from KPP rate expression strings.

GEOS-Chem's fullchem mechanism uses function calls like
``GCARR_ac(3.00d-12, -1500.0d0)`` instead of inline mathematical expressions.
This module extracts those calls into structured data for the rate solver.
"""

from __future__ import annotations

import re
from dataclasses import dataclass


@dataclass(frozen=True)
class FunctionCall:
    """A Fortran function call with a name and numeric arguments.

    ``coef`` carries a scalar multiplier absorbed from ``coef * NAME(...)`` forms
    (WRF scaled-photolysis rates like ``3.7*j(Pj_PAN)``); ``raw_args`` keeps the
    original argument strings so WRF extractors can read species-name arguments
    (e.g. ``peroxy(1, CH3O2, ETHP, ...)``) that do not parse as floats.
    """

    name: str
    args: list[float | None]
    coef: float = 1.0
    raw_args: tuple[str, ...] = ()


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

_D_NOTATION_RE = re.compile(r"(?<=[0-9.])[dD](?=[+-]?\d)")

_FUNCTION_CALL_RE = re.compile(r"([A-Za-z_]\w*)\s*\(")


def _convert_d_notation(s: str) -> str:
    """Convert Fortran ``d``/``D`` exponent markers to ``e``/``E``.

    Examples
    --------
    >>> _convert_d_notation("3.00d-12")
    '3.00e-12'
    >>> _convert_d_notation("6.9D+33")
    '6.9e+33'
    """
    return _D_NOTATION_RE.sub("e", s)


def _parse_args(arg_str: str) -> list[float | None]:
    """Split a comma-separated argument string and convert to floats.

    Returns ``None`` for any argument that cannot be converted to a float
    (e.g. ``State_Het``, ``.TRUE.``, ``.FALSE.``, ``SR_MW(ind_HI)``).
    This allows the parser to handle heterogeneous rate expressions whose
    arguments include Fortran variables and logical constants.

    The string should already have ``d``/``D`` notation converted to ``e``/``E``.
    """
    parts = arg_str.split(",")
    result: list[float | None] = []
    for part in parts:
        stripped = part.strip()
        try:
            result.append(float(stripped))
        except ValueError:
            result.append(None)
    return result


def _find_function_calls(expr: str) -> list[tuple[str, str, float]]:
    """Find all ``[coef *] FUNCNAME(args)`` patterns with nested-paren matching.

    Returns a list of ``(name, arg_string, coef)`` tuples; ``coef`` is 1.0 unless
    a scalar multiplier directly precedes the call (``3.7*j(Pj_PAN)``). *expr*
    should already be preprocessed (d-notation converted, trimmed).
    """
    call_re = re.compile(r"(?:(?P<coef>[0-9][0-9.eE+-]*)\s*\*\s*)?(?P<name>[A-Za-z_]\w*)\s*\(")
    results: list[tuple[str, str, float]] = []
    pos = 0

    while pos < len(expr):
        match = call_re.search(expr, pos)
        if match is None:
            break

        name = match.group("name")
        coef_s = match.group("coef")
        try:
            coef = float(coef_s) if coef_s is not None else 1.0
        except ValueError:
            coef = 1.0
        paren_start = match.end()  # index right after '('

        # Match the closing parenthesis, respecting nesting
        depth = 1
        i = paren_start
        while i < len(expr) and depth > 0:
            if expr[i] == "(":
                depth += 1
            elif expr[i] == ")":
                depth -= 1
            i += 1

        if depth != 0:
            # Malformed -- skip
            pos = paren_start
            continue

        arg_str = expr[paren_start : i - 1]  # content between ( and )
        results.append((name, arg_str, coef))
        pos = i  # continue scanning after ')'

    return results


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def parse_rate_expression(rate_str: str) -> dict:
    """Parse a KPP rate expression string into a structured representation.

    Parameters
    ----------
    rate_str :
        A raw rate expression from the KPP equation file, e.g.
        ``"GCARR_ac(3.00d-12, -1500.0d0)"`` or ``"PHOTOL(2)"`` or
        ``"1.80d-12"``.

    Returns
    -------
    dict
        One of:

        * ``{"type": "constant", "value": float}`` -- a simple number.
        * ``{"type": "photolysis", "index": int}`` -- a ``PHOTOL(N)`` lookup.
        * ``{"type": "function_calls", "calls": [...], "operator": "+" | None}``
          -- one or more function calls, optionally summed with ``+``.
    """
    # Trim whitespace and trailing semicolons
    cleaned = rate_str.strip().rstrip(";").strip()

    # Convert Fortran d/D exponent notation
    cleaned = _convert_d_notation(cleaned)

    # Detect multi-channel sum (two or more function calls joined by +)
    operator: str | None = None
    if " + " in cleaned or cleaned.startswith("+ ") or cleaned.endswith(" +"):
        # Split on '+' that is surrounded by whitespace to avoid splitting
        # inside numbers like 1.5e+10
        parts = re.split(r"\s\+\s", cleaned)
        if len(parts) >= 2:
            operator = "+"

    # Find all function calls
    calls_raw = _find_function_calls(cleaned)

    # --- No function calls: treat as plain constant ---
    if not calls_raw:
        return {"type": "constant", "value": float(cleaned)}

    # --- PHOTOL special case ---
    if len(calls_raw) == 1 and calls_raw[0][0] == "PHOTOL":
        arg_str = _convert_d_notation(calls_raw[0][1]).strip()
        index = int(float(arg_str))  # accept "2.0" etc.
        return {"type": "photolysis", "index": index}

    # --- General function calls ---
    calls: list[FunctionCall] = []
    for name, arg_str, coef in calls_raw:
        converted_args = _convert_d_notation(arg_str)
        args = _parse_args(converted_args)
        raw = tuple(p.strip() for p in converted_args.split(","))
        calls.append(FunctionCall(name=name, args=args, coef=coef, raw_args=raw))

    return {
        "type": "function_calls",
        "calls": calls,
        "operator": operator,
    }
