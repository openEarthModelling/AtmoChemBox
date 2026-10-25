# wrf_preprocess.py
"""Preprocessing pass for WRF-Chem KPP mechanism text.

WRF-Chem's KPP dialect (``util/WRF_conform``) differs from GEOS-Chem's in ways the
parser/grammar cannot accept directly. This module rewrites the AGGREGATED text
(after #INCLUDE expansion, before Lark parsing) when WRF markers are detected:

1. ``._dp`` / ``_dp`` Fortran kind suffixes stripped from numeric literals.
2. Leading-dot decimals (``.79``) normalized to ``0.79``.
3. WRF-only root directives dropped/rewritten (``#WRFCONFORM``, ``#HESSIAN``,
   ``#STOICMAT``, ``#INTEGRATOR WRF_conform/rosenbrock``).
4. ``IGNORE + <atoms>`` species compositions reduced to ``IGNORE`` (lumped species
   carry no composition in WRF mechanisms).
5. Dummy reactants ``M {=O2}`` / ``M {=H2}`` (fixed-abundance notations) removed from
   equation sides; their fixed mixing ratios are already folded into the rates.
6. Stoichiometric ``N * SPECIES`` rewritten to ``N SPECIES`` (equation sides only).
7. Host scalars in rate text aliased: C_M/c_m -> M, C_H2O/c_h2o -> H2O, cair -> M,
   temp -> TEMP (rate side only; the solver environment defines M/H2O/TEMP).
8. Special rate forms rewritten to registry-resolvable calls:
   - ``min(cap, s*j(CH))``            -> ``wrfphotcap(cap, s, CH)``
   - ``X + C_H2O*Y`` (water-additive) -> ``wrfh2o(X, Y)``
   - ``RJPL(a,b,c,d,M,T)/(f*exp(g/TEMP))`` -> ``RJPLEQ(a,b,c,d,M,T,f,g)``

``#INLINE F90_RATES ... #ENDINLINE`` blocks are protected verbatim (placeholder
swap) so the Fortran function bodies are never mangled.

The pass is a no-op on GEOS-Chem/MCM input (gated on WRF markers).
"""

from __future__ import annotations

import re

# --- gate: only touch text that carries WRF markers -------------------------------
_WRF_MARK = re.compile(r"_dp\b|Pj_|#WRFCONFORM|RJPL|TROE2|RHO2HO2|usr[0-9]|peroxy\(|Keff\(|ARR3MS")

# --- Fortran literal zoo ----------------------------------------------------------
_DP_SUFFIX = re.compile(r"(?<=[0-9])\._dp\b|(?<=[0-9])_dp\b")
_LEADING_DOT = re.compile(r"(?<![\w.])\.(?=[0-9])")
# D-exponent notation incl. the digit-less-mantissa form `1.D-11` (lookbehind over
# digit OR dot; fixed-width so a valid lookbehind).
_D_NOTATION = re.compile(r"(?<=[0-9.])[dD](?=[+-]?[0-9])")

# --- directives -------------------------------------------------------------------
_DIRECTIVE_DROP = re.compile(r"^\s*#(WRFCONFORM|HESSIAN|STOICMAT)\b.*$", re.IGNORECASE | re.MULTILINE)
_INTEGRATOR_ARG = re.compile(r"^(\s*#INTEGRATOR)\s+\S+/\S+", re.IGNORECASE | re.MULTILINE)

# --- species compositions ---------------------------------------------------------
_IGNORE_COMP = re.compile(r"=\s*IGNORE\s*\+[^;]+?;", re.IGNORECASE)

# --- equation-side fixes ----------------------------------------------------------
# NOTE: dummy-reactant annotations `M {=O2}` / `M {=H2}` are NOT stripped: M is a real
# (#DEFFIX) species and the KPP rate was derived with its mass action; the grammar
# treats the {=...} braces as comments on its own.
_STOICH_ASTERISK = re.compile(r"(?<=[0-9])\s*\*\s*(?=[A-Za-z_])")

# --- rate-side rewrites -----------------------------------------------------------
_NUM = r"([0-9.]+(?:[eE][+-]?[0-9]+)?)"
_MIN_PHOTO = re.compile(r"min\(\s*([^,()]+?)\s*,\s*" + _NUM + r"\s*\*\s*j\(\s*(\w+)\s*\)\s*\)")
# Left boundary (?<![\w.]) so `2.5e-22+...` is not matched starting at the '22'.
_H2O_ADD = re.compile(r"(?<![\w.])" + _NUM + r"\s*\+\s*C_H2O\s*\*\s*" + _NUM, re.IGNORECASE)
_RJPL_EQ = re.compile(
    r"\bRJPL\(([^()]*)\)\s*/\s*\(\s*" + _NUM + r"\s*\*\s*exp\(\s*(-?[0-9.]+)\s*/\s*TEMP\s*\)\s*\)",
    re.IGNORECASE,
)
_HOST_ALIASES = (
    (re.compile(r"\bC_M\b"), "M"),
    (re.compile(r"\bc_m\b"), "M"),
    (re.compile(r"\bC_H2O\b"), "H2O"),
    (re.compile(r"\bc_h2o\b"), "H2O"),
    (re.compile(r"\bcair\b"), "M"),
    (re.compile(r"\btemp\b"), "TEMP"),
)

_INLINE_BLOCK = re.compile(r"#INLINE[^\n]*\n[\s\S]*?#ENDINLINE")

# --- O(+O2)+M quadratic air-density rows ------------------------------------------
# WRF writes O(+O2)+M rows as `X + M = ... : [c]*C_M*k(T)` (or with the C_M factor
# as the last ARR3MS argument): the C_M factor supplies the SECOND air-density
# power, so the physical rate is quadratic in [M] — k0*[X]*[O2]*[M] with the O2
# fraction folded into the numeric prefix. Converted as-is, the emitted rate is
# linear in [M] and ~1e19x too slow (the O3-formation dead-row class that collapsed
# cbmz/racm/mozart ozone). Rewrite: double the M reactant (explicit order-3
# equation, grammar-supported `2 M`) and drop the C_M factor from the rate.
_CM_TOKEN = re.compile(r"\bC_M\b")
_BARE_M = re.compile(r"(?<![A-Za-z0-9_])M(?![A-Za-z0-9_])")
_BRACE_GROUP = re.compile(r"\{[^{}]*\}")
_ARR3MS_CALL = re.compile(
    r"ARR3MS\(\s*([^,()]+?)\s*,\s*([^,()]+?)\s*,\s*TEMP\s*,\s*(?:M|C_M)\s*\)", re.IGNORECASE
)


def _fix_cm_quadratic_m(eq: str, rate: str):
    """Double the M reactant and drop the C_M factor on WRF's quadratic [M] rows.

    Triggered only when the rate carries a C_M factor (or an ARR3MS(..., M) call,
    whose Fortran body is C_M*a0*(T/300)^-b0) AND the reactants contain a bare M
    outside {} comment braces (which keeps the {+M} third-body annotations of the
    falloff families out).
    """
    if not _CM_TOKEN.search(rate) and "ARR3MS" not in rate:
        return eq, rate
    head, sep, tail = eq.partition("=")
    if not _BARE_M.search(_BRACE_GROUP.sub("", head)):
        return eq, rate
    head = _BARE_M.sub(lambda m: "2 " + m.group(0), head, count=1)
    eq = head + sep + tail
    rate = _ARR3MS_CALL.sub(lambda m: f"ARR({m.group(1)}, 0.0, -{m.group(2)}, TEMP)", rate)
    rate = re.sub(r"\(\s*C_M\b\s*\*\s*", "(", rate)   # (C_M * k(...)) -> (k(...))
    rate = re.sub(r"\bC_M\b\s*\*\s*", "", rate)       # C_M * k -> k
    rate = re.sub(r"\s*\*\s*\bC_M\b", "", rate)       # k * C_M -> k
    return eq, rate


def _fix_literals(s: str) -> str:
    """Strip _dp kind suffixes, normalize leading-dot decimals, convert D-exponents."""
    s = _DP_SUFFIX.sub("", s)
    s = _D_NOTATION.sub("e", s)
    return _LEADING_DOT.sub("0.", s)


def _transform_rate(rate: str) -> str:
    """Rewrite special WRF rate forms into registry-resolvable calls, alias host
    scalars, and fix Fortran literals. Applied to the post-':' segment only."""
    rate = _fix_literals(rate)
    rate = _MIN_PHOTO.sub(r"wrfphotcap(\1,\2,\3)", rate)
    rate = _RJPL_EQ.sub(r"RJPLEQ(\1,\2,\3)", rate)
    rate = _H2O_ADD.sub(r"wrfh2o(\1,\2)", rate)
    for pattern, repl in _HOST_ALIASES:
        rate = pattern.sub(repl, rate)
    return rate


def _transform_statement(stmt: str) -> str:
    """Fix one ';'-terminated statement (equation side + rate side)."""
    if stmt.lstrip().startswith("#"):
        return stmt
    # `_dp`/leading-dot fixes apply everywhere first (labels/comments are inert text).
    stmt = _fix_literals(stmt)
    idx = stmt.rfind(":")
    if idx < 0:
        # No rate segment (e.g. species declaration lines): nothing else to do.
        return stmt
    eq, rate = stmt[:idx], stmt[idx:]
    eq = _STOICH_ASTERISK.sub(" ", eq)
    eq, rate = _fix_cm_quadratic_m(eq, rate)
    rate = _transform_rate(rate)
    return eq + rate


def wrf_preprocess(text: str) -> str:
    """Rewrite WRF-Chem KPP dialect text into converter-parsable form.

    No-op (returns *text* unchanged) when no WRF markers are present.
    """
    if not _WRF_MARK.search(text):
        return text

    # Protect #INLINE Fortran blocks verbatim.
    inline_blocks: list[str] = []

    def _stash(m: re.Match) -> str:
        inline_blocks.append(m.group(0))
        return f"\x00WRF_INLINE_{len(inline_blocks) - 1}\x00"

    text = _INLINE_BLOCK.sub(_stash, text)

    # Directive-level fixes.
    text = _DIRECTIVE_DROP.sub("", text)
    text = _INTEGRATOR_ARG.sub(r"\1 rosenbrock", text)
    text = _IGNORE_COMP.sub("= IGNORE ;", text)

    # Statement-level fixes: buffer lines until ';'. Directive lines (no trailing
    # ';' in KPP) must NOT enter the buffer: they would merge with the next real
    # statement and the '#' guard in _transform_statement would skip the whole
    # merge (observed on mozart's '#EQUATIONS' + first photolysis row).
    out: list[str] = []
    buf = ""
    for line in text.splitlines(keepends=True):
        if line.lstrip().startswith("#") and not buf.strip():
            out.append(line)
            continue
        buf += line
        if ";" in line:
            # Only one ';' per statement in KPP eqn/spc text.
            head, _, tail = buf.partition(";")
            out.append(_transform_statement(head) + ";" + tail)
            buf = ""
    if buf.strip():
        out.append(_transform_statement(buf))

    text = "".join(out)

    # Restore INLINE blocks.
    for i, block in enumerate(inline_blocks):
        text = text.replace(f"\x00WRF_INLINE_{i}\x00", block)

    return text
