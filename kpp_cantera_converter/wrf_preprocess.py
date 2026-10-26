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
5. Dummy reactants ``M {=O2}`` / ``M {=H2}`` (fixed-abundance notations) keep their M
   reactant (the KPP rate was derived with its mass action); the braces themselves
   are comments and are stripped by (9).
6. Stoichiometric ``N * SPECIES`` rewritten to ``N SPECIES`` (equation sides only).
7. Host scalars in rate text aliased: C_M/c_m -> M, C_H2O/c_h2o -> H2O, cair -> M,
   temp -> TEMP (rate side only; the solver environment defines M/H2O/TEMP).
8. Special rate forms rewritten to registry-resolvable calls:
   - ``min(cap, s*j(CH))``            -> ``wrfphotcap(cap, s, CH)``
   - ``X + C_H2O*Y`` (water-additive) -> ``wrfh2o(X, Y)``
   - ``RJPL(a,b,c,d,M,T)/(f*exp(g/TEMP))`` -> ``RJPLEQ(a,b,c,d,M,T,f,g)``
9. Species-attached collider braces stripped from BOTH equation sides
   (``O{+O2+M}``, ``hv{+2 O2}``, product-side ``{+ O2}``); statement-leading
   ``{NN:NN}`` tags and non-equation braces keep their KPP comment semantics.
10. Brace-annotated third bodies are mined before stripping: on plain-Arrhenius
   rows a reactant-side ``{+O2+M}`` folds the fixed-O2 0.21 factor into the rate
   and adds ``2 M`` reactants (order-3 O-formation, cbm4); ``_fix_cm_quadratic_m``
   also synthesizes the M reactants a rate's depth-0 ``C_M`` powers need even when
   the equation has none (cb05_sorg_aq ``0.21*C_M*C_M*ARR(...)`` and
   ``ARR2(...)*0.21*C_M`` rows).
11. Photolysis channel tokens inside ``j(...)`` canonicalized to the
   ``Pj_<name>`` casing the WRF host/TUV-x table keys (cbm4 is all-lowercase
   ``pj_no2``; crimech/cri_mosaic mix both spellings in one file).

``#INLINE F90_RATES ... #ENDINLINE`` blocks are protected verbatim (placeholder
swap) so the Fortran function bodies are never mangled.

One helper, ``wrf_fix_includes``, runs earlier — per-file, before #INCLUDE
expansion, which include lines never survive (cbm4's bare ``#include atoms``).

The pass is a no-op on GEOS-Chem/MCM input (gated on WRF markers).
"""

from __future__ import annotations

import os
import re

# --- gate: only touch text that carries WRF markers -------------------------------
_WRF_MARK = re.compile(r"_dp\b|Pj_|#WRFCONFORM|RJPL|TROE2|RHO2HO2|usr[0-9]|peroxy\(|Keff\(|ARR3MS")

# --- stock-dialect ARR2 (cbm4) vs WRF_conform ARR2 ---------------------------------
# WRF's KPP tree ships TWO UserRateLaws ARR2 definitions with opposite sign
# conventions: kpp/kpp-2.1/util/UserRateLaws.f90 has ARR2 = A0*EXP(B0/TEMP)
# (stock: Ea/R = -B0) while util/WRF_conform/WRFUserRateLaws.f90 has
# ARR2 = A0*EXP(-B0/TEMP) (Ea/R = +B0 — what the rate registry implements).
# cbm4 (the KPP-2.1 example lineage) is authored in the STOCK dialect even
# though its .kpp declares WRF_conform: its thermal decays carry large
# negative B with huge A (PAN = ARR2(9.4D+16, -14000) -> 3.4e-4 1/s under
# stock, absurd 2e37 under conform) and its positive-B rows only match JPL
# when read as stock (O{+O2+M}=O3 ARR2(1.4D+3, 1175) -> Ea = -1175 K, the
# (300/T)^2.4 negative T-dependence; HO+NO=HONO -> 6.7e-12 vs JPL ~7e-12).
# Content-based detector, whole-file (mechanism-level dialect): an ARR2 row
# with B <= -2000 AND A >= 1e6 is an unambiguous stock fingerprint (a conform
# reading would mean k >= 1e6*exp(2000/298) ~ 8e8 1/s). Census over all 30
# WRF mechanisms: only cbm4.eqn trips (crimech's -6830 row has A = 3.9e-41;
# radm2/cb05 negative-B rows are small-|B| negative-T-dependence fits).
_ARR2_ARGS = re.compile(r"ARR2\s*\(\s*([0-9.+\-eEdD]+)\s*,\s*([0-9.+\-eEdD]+)")
_ARR2_B = re.compile(r"(ARR2\s*\(\s*[0-9.+\-eEdD]+\s*,\s*)([+\-]?)([0-9.]+(?:[eEdD][+\-]?[0-9]+)?)")


def _fnum(literal: str) -> float:
    return float(literal.replace("D", "E").replace("d", "e"))


def _is_stock_arr2_dialect(text: str) -> bool:
    """True when any ARR2(A, B) row has B <= -2000 and A >= 1e6 (stock fingerprint)."""
    return any(_fnum(b) <= -2000.0 and _fnum(a) >= 1e6
               for a, b in _ARR2_ARGS.findall(text))


def _flip_arr2_b_signs(text: str) -> str:
    """Negate the B literal of every ARR2 call (stock -> registry Ea = -B0)."""

    def _flip(m: re.Match) -> str:
        prefix, sign, mantissa = m.group(1), m.group(2), m.group(3)
        return prefix + ("" if sign == "-" else "-") + mantissa

    return _ARR2_B.sub(_flip, text)


# --- cbm4's legacy bare '#include atoms' (applied before #INCLUDE expansion) -------
# Every WRF mechanism includes its element list as `#include atoms_red`; cbm4 alone
# spells it `#include atoms` while shipping only `atoms_red` (no `atoms`), so the
# aggregator's #INCLUDE expansion skipped the file with a warning and the atom
# definitions were lost. Include lines never survive into the aggregated text this
# module otherwise rewrites, so the alias is a separate helper applied per-file
# before expansion. It is existence-gated: whenever the file named on the line
# exists both spellings pass through unchanged (and when neither exists the
# aggregator keeps its graceful skip — e.g. GEOS-Chem's absent atoms.kpp).
_INCLUDE_ATOMS = re.compile(r"(?im)^([ \t]*#include[ \t]+(?:\./)?)atoms([ \t]*)$")


def wrf_fix_includes(text: str, base_dir: str) -> str:
    """Alias a bare ``#include atoms`` to ``#include atoms_red`` (cbm4).

    Fires only when *base_dir* holds ``atoms_red`` but no ``atoms``; both
    spellings pass through unchanged whenever the named file exists, and when
    neither exists the text is left for the aggregator's graceful skip.
    """
    if os.path.exists(os.path.join(base_dir, "atoms")):
        return text
    if not os.path.exists(os.path.join(base_dir, "atoms_red")):
        return text
    return _INCLUDE_ATOMS.sub(r"\1atoms_red\2", text)

# --- Fortran literal zoo ----------------------------------------------------------
_DP_SUFFIX = re.compile(r"(?<=[0-9])\._dp\b|(?<=[0-9])_dp\b")
_LEADING_DOT = re.compile(r"(?<![\w.])\.(?=[0-9])")
# D-exponent notation incl. the digit-less-mantissa form `1.D-11` (lookbehind over
# digit OR dot; fixed-width so a valid lookbehind).
_D_NOTATION = re.compile(r"(?<=[0-9.])[dD](?=[+-]?[0-9])")

# --- directives -------------------------------------------------------------------
_DIRECTIVE_DROP = re.compile(r"^\s*#(WRFCONFORM|HESSIAN|STOICMAT)\b.*$", re.IGNORECASE | re.MULTILINE)
_INTEGRATOR_ARG = re.compile(r"^(\s*#INTEGRATOR)\s+\S+/\S+", re.IGNORECASE | re.MULTILINE)
# CESM-exported mechanisms spell directives with a space (`# EQUATIONS `,
# t1_mozcart.eqn) — the grammar only knows the joined `#KEYWORD` form.
_SPACED_DIRECTIVE = re.compile(r"^(\s*#)[ \t]+(?=[A-Za-z_])")

# --- species compositions ---------------------------------------------------------
_IGNORE_COMP = re.compile(r"=\s*IGNORE\s*\+[^;]+?;", re.IGNORECASE)

# --- equation-side fixes ----------------------------------------------------------
# NOTE: dummy-reactant annotations `M {=O2}` / `M {=H2}` are NOT stripped: M is a real
# (#DEFFIX) species and the KPP rate was derived with its mass action; the grammar
# treats the {=...} braces as comments on its own.
_STOICH_ASTERISK = re.compile(r"(?<=[0-9])\s*\*\s*(?=[A-Za-z_])")

# --- rate-side rewrites -----------------------------------------------------------
_NUM = r"([0-9.]+(?:[eE][+-]?[0-9]+)?)"
# Photolysis channel tokens: the WRF host / TUV-x table keys channels as
# ``Pj_<name>``, but mechanism files are inconsistent — cbm4 spells every channel
# lowercase (``j(pj_no2)``) and crimech/cri_mosaic mix ``Pj_ch2or`` and
# ``pj_ch2or`` in the same file, so the box driver failed with 'no TUV-x J value
# for channels'. Canonicalize the leading token inside ``j(...)`` calls; the
# remainder's case is preserved. Idempotent; runs BEFORE the min()-to-wrfphotcap
# rewrite so the emitted channel argument is canonical too. j() calls that are
# not ``Pj_*/pj_*`` (MCM numeric indices, bare names) pass through untouched.
_PHOT_CHANNEL = re.compile(r"(?<![A-Za-z0-9_])j\s*\(\s*[Pp]j_(\w*)\s*\)")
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
# --- collider braces and annotated third bodies (cbm4 / cb05_sorg_aq) -------------
# Species-attached brace groups (`O{+O2+M}`, `NO {+0.21M}`, `hv{+2 O2}`, `M{ = O2}`)
# are WRF's collider/annotated-third-body notation. The KPP grammar treats them as
# comments (so they never reach emitted equations); the pass strips them from BOTH
# equation sides and mines the load-bearing content first (see the two fix_*
# functions). Statement-leading `{NN:NN}` tags keep their comment semantics;
# rate-side brace groups are stripped outright (see _transform_statement).
# Same-line attachment only: `[ \t]*` must never cross a newline or a brace
# comment tag at a continuation/statement start (`// photorates\n{001:J01} M+hv=...`
# would otherwise lose its label and merge into the // comment, swallowing the row).
_ATTACHED_BRACE = re.compile(r"(?<=[A-Za-z0-9_])[ \t]*\{[^{}]*\}")
_PHOTOLYSIS_ROW = re.compile(r"(?<![A-Za-z0-9_])hv(?![A-Za-z0-9_])")
_BRACE_O2 = re.compile(r"(?<![A-Za-z0-9_.])O2(?![A-Za-z0-9_])")
_BRACE_WEIGHTED_M = re.compile(
    r"(?<![A-Za-z0-9_.])([0-9]+(?:\.[0-9]+)?)\s*\*?\s*M(?![A-Za-z0-9_])"
)
# WRF's canonical fixed-O2 mole fraction for brace-annotated rows (racm/cbmz spell
# 0.20946 out explicitly in the rate text; brace notation leaves it implicit and
# the WRF Fortran folds 0.21*air).
_BRACE_O2_FRACTION = 0.21
# Law calls a brace-annotated row may use for its braces to be load-bearing: plain
# Arrhenius families and arithmetic EXP. Pressure-dependent laws (TROE/FALL/EP...)
# take their own C_M argument and treat {+M} annotations as documentation.
_PLAIN_ARRHENIUS_CALLS = {"ARR", "ARR2", "ARR3", "EXP"}
_CALL_NAME = re.compile(r"\b([A-Za-z_]\w*)\s*\(")
# A row whose braces genuinely synthesize third-body reactants must carry a
# termolecular-scale leading constant (CGS cm^6/molec^2/s; JPL three-body A's
# are 1e-28..1e-34). A larger leading value means the author already folded the
# braced colliders into the numeric rate, so the braces are documentation:
# cbm4's O{+O2+M}=O3 ARR2(1.4D+3, 1175) is 7.2e4 s^-1 at 298 K under the stock
# dialect — the true 6e-34*(300/T)^2.4*[O2][M] pseudo-first-order rate with
# [O2][M] folded in; CRI's DMS+NO3{+O2} (1.9e-13*exp(520/T) = 1.2e-12, plain
# JPL bimolecular) and CH3SO3{+H2O+O2} (1.36e14*exp(-11071/T) = 9.2e-3 s^-1
# pseudo-unimolecular hydrolysis) are the same documentation style.
_FOLDED_A_MAX = 1e-25
_RATE_NUM = re.compile(r"[0-9]*\.?[0-9]+(?:[eEdD][+\-]?[0-9]+)?")


def _rate_leading_A(rate: str):
    """First numeric literal of a single-term rate with identifiers blanked
    (law-call names like ARR2 must contribute no digits): the leading A of
    ``ARR2(1.4D+3, ...)`` or the bare constant of ``: 1.0d-11 ;``. A letter
    directly after a digit is Fortran exponent notation (``3.3D-31``), not an
    identifier, so the lookbehind keeps it part of the number."""
    blanked = re.sub(r"(?<![0-9.])[A-Za-z_][A-Za-z_0-9]*", " ", rate)
    m = _RATE_NUM.search(blanked)
    return _fnum(m.group(0)) if m else None
# ``NAME(`` opens a call paren; a bare ``(`` is arithmetic grouping. A C_M factor
# is a multiplicative air-density power only outside CALL parens (mozart's
# ``0.20946*(C_M *k(T))`` counts; ``TROE(..., C_M)`` does not).
_PAREN_OR_CM = re.compile(r"[A-Za-z_]\w*\s*\(|[()]|\bC_M\b")
# Hoist a trailing numeric factor into leading position so the function-call
# parser folds it as coef (``ARR2(a,b,TEMP)*0.21`` -> ``0.21*ARR2(a,b,TEMP)``).
# ARR-family arguments are flat, so the pattern never crosses a nested call.
_TRAILING_COEF = re.compile(r"([A-Za-z_]\w*\([^()]*\))\s*\*\s*([0-9][0-9.eE+-]*)")
# CESM "*_M" label family (t1_mozcart): rates whose Fortran body ends in /C_M
# (usr_HO2NO2_M/usr_PAN_M/usr_PBZNIT_M/usr_N2O5_M: "if M is included in
# reactants, must divide TROEE function by [M]") and the two explicit forms
# usr_MCO3_NO2/usr_MPAN_M. The row lists M as an explicit reactant precisely to
# cancel that division — the net law carries no [M] factor of its own.
_CESM_M_RATE = re.compile(r"\busr_[A-Za-z0-9]+_M\s*\(|\busr_MCO3_NO2\s*\(")
_EQ_M_REACTANT = re.compile(r"\s*\+\s*M(?![A-Za-z0-9_])")


def _depth0_cm_count(rate: str) -> int:
    """Number of multiplicative ``C_M`` factors outside any CALL parentheses."""
    n = 0
    stack: list[bool] = []  # per open paren: True when it opened a call
    for m in _PAREN_OR_CM.finditer(rate):
        tok = m.group(0)
        if tok.endswith("(") and not tok.startswith("("):
            stack.append(True)
        elif tok == "(":
            stack.append(False)
        elif tok == ")":
            if stack:
                stack.pop()
        elif not any(stack):
            n += 1
    return n


def _strip_outer_parens(s: str) -> str:
    s = s.strip()
    while s.startswith("("):
        depth = 0
        closes_at_end = False
        for i, ch in enumerate(s):
            if ch == "(":
                depth += 1
            elif ch == ")":
                depth -= 1
                if depth == 0:
                    closes_at_end = i == len(s) - 1
                    break
        if not closes_at_end:
            break
        s = s[1:-1].strip()
    return s


def _has_top_level_plus(rate: str) -> bool:
    """True when the rate sums terms with '+' anywhere outside e-notation
    literals (outer redundant parens stripped, ':' separator removed): in
    ``k1 + C_M*k2`` and ``a*(1 + c*M)`` sums the C_M belongs to ONE term and
    must not be promoted to an equation-side M reactant (cbmz HO2+HO2 and
    racm/radm2 CO+OH Lindemann-sum forms)."""
    body = re.sub(r"^\s*:\s*", "", _strip_outer_parens(rate))
    return re.search(r"(?<![eE])\+", body) is not None


def _append_m_reactants(head: str, count: int) -> str:
    add = "M" if count == 1 else f"{count} M"
    return head.rstrip() + " + " + add


def _fix_annotated_third_bodies(eq: str, rate: str):
    """Mine species-attached brace annotations on plain-Arrhenius rows (cbm4's
    legacy collider notation) where the brace content carries physics the rate
    text lacks::

        {12:01} O{+O2+M}=O3 : ARR2(1.4D+3, 1175.0_dp,TEMP)

    ``{+O2+M}`` = fixed O2 (0.21*air, folded into A like racm's explicit
    ``0.20946e0*`` prefix) + third body M -> ``O + 2 M = O3 : 0.21*ARR2(...)``
    (order 3, A folded x0.21) — but only when the leading constant is
    termolecular-scale (``_FOLDED_A_MAX``): larger A values are folded
    pseudo-constants whose braces are documentation (cbm4's O row is the
    pseudo-first-order O+O2+M rate itself; CRI's sulfur rows are plain
    bimolecular/unimolecular constants) — stripped, nothing synthesized or
    folded. Photolysis rows (``hv`` reactant), rows with an explicit M
    reactant, rows whose rate carries depth-0 C_M/ARR3MS factors
    (``_fix_cm_quadratic_m`` territory), and rows using pressure-dependent law
    calls keep pure documentation semantics: braces are stripped, nothing folded.
    """
    if _CM_TOKEN.search(rate) or "ARR3MS" in rate:
        return eq, rate
    head, sep, tail = eq.partition("=")
    if _PHOTOLYSIS_ROW.search(head):
        return eq, rate
    if _BARE_M.search(_ATTACHED_BRACE.sub("", head)):
        return eq, rate
    calls = {m.group(1).upper() for m in _CALL_NAME.finditer(rate)}
    if calls - _PLAIN_ARRHENIUS_CALLS:
        return eq, rate
    # A-magnitude guard: only termolecular-scale leading constants may
    # synthesize third-body reactants; folded pseudo-constants mean the
    # braces document chemistry the numbers already contain.
    lead_a = _rate_leading_A(rate)
    if lead_a is None or lead_a > _FOLDED_A_MAX:
        return eq, rate
    powers = 0
    fold = 1.0
    for brace in _ATTACHED_BRACE.findall(head):
        if _BRACE_O2.search(brace):
            powers += 1
            fold *= _BRACE_O2_FRACTION
        weighted = _BRACE_WEIGHTED_M.search(brace)
        if weighted:
            fold *= float(weighted.group(1))
            powers += 1
        elif _BARE_M.search(brace):
            powers += 1
    if powers == 0:
        return eq, rate
    head = _append_m_reactants(head, powers)
    if fold != 1.0:
        fold_str = f"{fold:g}"
        rate = re.sub(r"^\s*:\s*", lambda m: m.group(0) + fold_str + "*", rate, count=1)
    return head + sep + tail, rate


def _fix_cm_quadratic_m(eq: str, rate: str):
    """Make the emitted equation carry every air-density power the rate applies.

    WRF writes O(+O2)+M rows as ``X + M = ... : [c]*C_M*k(T)`` (or with the C_M
    factor as the last ARR3MS argument, whose Fortran body is C_M*a0*(T/300)^-b0):
    the C_M factor supplies an air-density power beyond the annotated M reactant,
    so the physical rate is quadratic in [M] — k0*[X]*[O2]*[M] with the O2
    fraction folded into the numeric prefix. Converted as-is, the emitted rate is
    linear in [M] and ~1e19x too slow (the O3-formation dead-row class that
    collapsed cbmz/racm/mozart ozone). Rewrite: add the missing M reactants
    (explicit order-3 equation, grammar-supported ``2 M``) and drop the C_M
    factor from the rate.

    Extended for cb05_sorg_aq's shapes, where the M reactants are missing
    entirely: ``O {+ O2 + M} = O3 : 0.21*C_M*C_M*ARR(...)`` (synthesize ``+ 2 M``)
    and ``NO + NO {+0.21M} : ARR2(...)*0.21*C_M`` (synthesize ``+ M``, hoist the
    trailing ``*0.21`` so the registry folds it into A).

    Single-term rates only: in ``k1 + C_M*k2`` sums the C_M belongs to one term
    and the row is left alone (cbmz HO2+HO2 forms fall to the generic detector).
    """
    n_cm = _depth0_cm_count(rate) + len(_ARR3MS_CALL.findall(rate))
    if n_cm == 0:
        return eq, rate
    # rate still carries the ':' statement separator — strip it or the
    # outer-paren/plus analysis sees one paren level too deep.
    if _has_top_level_plus(re.sub(r"^\s*:\s*", "", rate)):
        return eq, rate
    head, sep, tail = eq.partition("=")
    n_m = len(_BARE_M.findall(_BRACE_GROUP.sub("", head)))
    if n_m == 0:
        head = _append_m_reactants(head, n_cm)
    else:
        head = _BARE_M.sub(lambda m: "2 " + m.group(0), head, count=1)
        if n_cm > 1:
            head = _append_m_reactants(head, n_cm - 1)
    eq = head + sep + tail
    rate = _ARR3MS_CALL.sub(lambda m: f"ARR({m.group(1)}, 0.0, -{m.group(2)}, TEMP)", rate)
    rate = re.sub(r"\(\s*C_M\b\s*\*\s*", "(", rate)   # (C_M * k(...)) -> (k(...))
    rate = re.sub(r"\bC_M\b\s*\*\s*", "", rate)       # C_M * k -> k
    rate = re.sub(r"\s*\*\s*\bC_M\b", "", rate)       # k * C_M -> k
    rate = _TRAILING_COEF.sub(r"\2*\1", rate)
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
    rate = _PHOT_CHANNEL.sub(r"j(Pj_\1)", rate)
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
    # Rate-side brace groups are KPP comments (crimech/cri S18's trailing
    # `{ARR2(1.9d13,8661,TEMP)}` alternative-rate annotation): left in place the
    # grammar swallowed the comment as a SECOND function call and the row was
    # emitted as two duplicate channels, doubling the reaction's loss rate.
    rate = _BRACE_GROUP.sub(" ", rate)
    if _CESM_M_RATE.search(rate):
        eq = _EQ_M_REACTANT.sub("", eq)
    eq = _STOICH_ASTERISK.sub(" ", eq)
    eq, rate = _fix_annotated_third_bodies(eq, rate)
    eq = _ATTACHED_BRACE.sub("", eq)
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

    # Stock-dialect ARR2 flip (cbm4): detect + negate every ARR2 B sign BEFORE
    # the statement transforms (they normalize D-notation/_dp and fold the
    # collider-brace O2 coefficient into A — both must operate on flipped B).
    # #INLINE blocks are already stashed, so Fortran function bodies containing
    # ARR2-like text cannot trip the detector.
    if _is_stock_arr2_dialect(text):
        text = _flip_arr2_b_signs(text)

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
        stripped = line.lstrip()
        # '#' directive lines and CESM '//' comment-only lines (t1_mozcart's
        # tag header) must not fill the statement buffer: with them buffered,
        # a following '# EQUATIONS' merges into the blob and its directive
        # fix never fires. The grammar ignores // comment lines at top level.
        if (stripped.startswith("#") or stripped.startswith("//")) and not buf.strip():
            out.append(_SPACED_DIRECTIVE.sub(r"\1", line))
            continue
        buf += line
        if ";" in line:
            # Only one ';' per statement in KPP eqn/spc text. A stray `;)`
            # (saprc99_mosaic_8bin_vbs2_aq row {237}: `Keff(7.86e-15,...,
            # 0.0038) ;) ;`) closes the statement early and strands a bare ')'
            # no grammar terminal accepts: treat the first ';' as the statement
            # end and drop the parenthetical remnant after it.
            head, _, tail = buf.partition(";")
            if head.rstrip().endswith(")") and re.fullmatch(r"\s*\)\s*;?\s*", tail):
                out.append(_transform_statement(head) + ";"
                           + ("\n" if tail.endswith("\n") else ""))
                buf = ""
                continue
            out.append(_transform_statement(head) + ";" + tail)
            buf = ""
    if buf.strip():
        out.append(_transform_statement(buf))

    text = "".join(out)

    # Restore INLINE blocks.
    for i, block in enumerate(inline_blocks):
        text = text.replace(f"\x00WRF_INLINE_{i}\x00", block)

    return text
