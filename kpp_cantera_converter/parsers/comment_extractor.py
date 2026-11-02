"""
Extracts inline comments from KPP source files.

Two types of comments are preserved:
- Species descriptions:  {CH3C(O)CH3; Acetone}  in #DEFVAR blocks
- Reaction metadata:     {2023/05/14; Brewer2023; JFB}  after reaction rate expressions

Comments are extracted via regex from raw KPP text *before* parsing,
then injected into the intermediate dict during transformation.
"""

import re
from typing import Tuple, Dict


# Regex for species definitions with comments in #DEFVAR blocks
# Captures: species_name = IGNORE; {comment_text}
_SPECIES_COMMENT_RE = re.compile(
    r'^(\w+)\s*=\s*IGNORE\s*;\s*\{([^{}]+)\}',
    re.MULTILINE
)

# Pattern: a reaction ends with '; {comment}' or ';{comment}'
# The comment is everything inside the last {...} that is NOT a third-body modifier {+M}/{-M}
# Handles comma-separated metadata blocks: {ref1},{ref2}
_REACTION_COMMENT_RE = re.compile(
    r';\s*(\{(?!\s*[+-]\s*M\s*\})[^{}]+\}'
    r'(?:\s*,\s*\{[^{}]+\})*)'  # optional additional {blocks} separated by commas
    r'\s*$',
    re.MULTILINE
)


def extract_species_comments(text: str) -> Dict[str, str]:
    """
    Extract species description comments from KPP text.

    Looks for patterns like:  SPECIES = IGNORE; {formula; description}

    Returns a dict mapping species name -> comment text.
    """
    return {
        name.strip(): comment.strip()
        for name, comment in _SPECIES_COMMENT_RE.findall(text)
    }


def extract_reaction_comments(text: str) -> Dict[str, str]:
    """
    Extract reaction metadata comments from KPP text.

    Parses the KPP text to identify reaction blocks (which may span
    multiple lines) and extracts trailing {metadata} comments.

    Returns a dict mapping normalized equation string -> comment text.
    """
    results: Dict[str, str] = {}

    # Strategy: join continuation lines, then find reactions with trailing comments.
    # A new statement starts with a label (<R1>), a species name (capital letter),
    # or a directive (#).

    lines = text.split('\n')
    blocks: list[str] = []
    current_block: list[str] = []

    for line in lines:
        stripped = line.strip()
        # Skip empty lines, comments, directives
        if not stripped or stripped.startswith('//') or stripped.startswith('#'):
            if current_block:
                blocks.append('\n'.join(current_block))
                current_block = []
            continue

        # Check if this line starts a new statement
        starts_new = False
        if stripped and (stripped[0].isalpha() or stripped.startswith('<')):
            if not line[0].isspace() and not stripped.startswith('+'):
                starts_new = True

        if starts_new and current_block:
            blocks.append('\n'.join(current_block))
            current_block = []

        current_block.append(line)

    if current_block:
        blocks.append('\n'.join(current_block))

    # For each block, extract the reaction equation and trailing comment
    for block in blocks:
        _extract_from_block(block, results)

    return results


def _extract_from_block(block: str, results: Dict[str, str]) -> None:
    """Extract reaction comment from a single logical block."""
    # Remove labels like <R123>
    clean = re.sub(r'^<[^>]+>\s*', '', block.strip())

    # Split by ':' to separate equation from rate expression
    # Be careful: there might be ':' in third-body notation like {+M}
    # Find the ':' that separates equation from rate (first ':' not inside {})
    colon_pos = _find_equation_colon(clean)
    if colon_pos < 0:
        return

    equation_part = clean[:colon_pos].strip()

    # Normalize equation: collapse whitespace, remove extra spaces
    normalized = ' '.join(equation_part.split())

    # Extract trailing comment from the rate part
    rate_part = clean[colon_pos + 1:].strip()

    # Find the comment after the last ';'
    match = _REACTION_COMMENT_RE.search(rate_part)
    if match:
        raw = match.group(1).strip()
        if raw:
            # Strip outer braces from each block: "{a},{b}" -> "a,b"
            parts = re.findall(r'\{([^{}]+)\}', raw)
            comment = ','.join(p.strip() for p in parts)
            results[normalized] = comment


def _find_equation_colon(text: str) -> int:
    """Find the ':' that separates the equation from the rate expression.

    Skips colons inside {...} braces (third-body notation).
    Returns -1 if not found.
    """
    depth = 0
    for i, ch in enumerate(text):
        if ch == '{':
            depth += 1
        elif ch == '}':
            depth -= 1
        elif ch == ':' and depth == 0:
            return i
    return -1


def extract_comments_from_kpp(text: str) -> Tuple[Dict[str, str], Dict[str, str]]:
    """
    Extract both species and reaction comments from KPP text.

    Returns:
        (species_comments, reaction_comments) where each is a dict.
    """
    return extract_species_comments(text), extract_reaction_comments(text)


# ---------------------------------------------------------------------------
# Extended extraction (--keep-comments): leading // provenance lines, group
# banners ({OXIDATION BY Br} standalone lines, %%%% TROP CHEM %%%% boxed
# lines), and the file-header description block.  These layers are additive:
# the classic extractors above keep their exact behavior so the flag-off
# pipeline is untouched.
# ---------------------------------------------------------------------------

# A standalone {...} line is a group banner ({OXIDATION BY Br}), unless it is
# a third-body modifier ({+M}).
_BANNER_LINE_RE = re.compile(r'^\{([^{}]+)\}$')

# A // comment whose body is framed by percent runs is a boxed banner title
# (// %%%%%  TROP CHEM   %%%%%); border-only lines yield an empty title.
_PERCENT_BANNER_RE = re.compile(r'^//\s*%+\s*(.*?)\s*%+\s*$')

# Species statement with optional trailing comment (for banner-prefix merge)
_SPECIES_STMT_RE = re.compile(r'^(\w+)\s*=\s*IGNORE\s*(?:;\s*\{([^{}]+)\})?\s*;?\s*$')

_THIRD_BODY_RE = re.compile(r'^[+-]\s*M\s*$')


def extract_header_comment(text: str):
    """
    Return the file-header description block: the leading multi-line
    {...} block at the very top of the file, before any # directive.
    Returns None when the file does not start with such a block.
    """
    lines = text.split('\n')
    i = 0
    # skip leading blank lines
    while i < len(lines) and not lines[i].strip():
        i += 1
    if i >= len(lines) or not lines[i].lstrip().startswith('{'):
        return None
    body = [lines[i].lstrip()[1:]]  # drop the opening '{'
    i += 1
    while i < len(lines):
        stripped = lines[i].strip()
        if stripped == '}':
            return '\n'.join(body).strip()
        if stripped.startswith('#'):
            return None  # malformed: directive before the block closed
        body.append(lines[i])
        i += 1
    return None


def extract_leading_comments(text: str) -> Tuple[Dict[str, str], Dict[str, str]]:
    """
    Extract leading provenance comments and group banners.

    Walks the file line by line, tracking the active group banner
    (standalone {BANNER} lines or // %%%% TITLE %%%% boxed lines, persistent
    until replaced) and any pending // prose since the last statement.  Each
    statement inherits the banner (rendered as ``==== TITLE ====`` for
    reactions, ``[TITLE]`` for species) followed by the pending prose.

    Returns:
        (species_notes, reaction_notes) — species notes are banner-prefixed
        (merged with the trailing {comment} when present); reaction notes are
        multi-line strings with the banner line first.  Statements with no
        banner and no prose get no entry (the classic extractors already
        cover trailing comments).
    """
    species_notes: Dict[str, str] = {}
    reaction_notes: Dict[str, str] = {}
    current_banner = None
    banner_consumed = False  # a statement has closed under current_banner
    pending_prose: list[str] = []
    block: list[str] = []
    # // framing state: a comment block opened after a bare // (or percent
    # border) separator and CLOSED by another one before its statement is a
    # SECTION HEADING (Hg's "// Photolysis reactions"); a block glued
    # directly to its following statement (carbon's per-reaction
    # references) is that statement's own prose.
    after_sep = False
    block_started_after_sep = False
    block_has_prose = False

    def close_block() -> None:
        nonlocal block, banner_consumed, after_sep, block_has_prose
        if block:
            _process_statement('\n'.join(block), current_banner,
                               pending_prose, species_notes, reaction_notes)
            pending_prose.clear()
            banner_consumed = True
            block = []
            # only a REAL statement closes the comment-block context;
            # comment/blank/banner lines call close_block on an empty block
            # and must not disturb the // framing state
            after_sep = False
            block_has_prose = False

    lines = text.split('\n')
    i = 0
    while i < len(lines):
        line = lines[i]
        stripped = line.strip()

        if not stripped:
            close_block()
        elif stripped.startswith('#'):
            # Section directive: banners do not leak across sections.
            close_block()
            current_banner = None
            banner_consumed = False
            pending_prose.clear()
            after_sep = True
            block_has_prose = False
        elif stripped.startswith('//'):
            close_block()
            m = _PERCENT_BANNER_RE.match(stripped)
            if m is not None:
                title = m.group(1).strip()
                if title:
                    # Boxed banner title: supersedes pending prose.
                    current_banner = title
                    banner_consumed = False
                    pending_prose.clear()
                    block_has_prose = False
                else:
                    # Border-only lines frame a heading block like a bare //.
                    after_sep = True
            else:
                prose = stripped[2:].strip()
                if prose:
                    if not block_has_prose:
                        block_started_after_sep = after_sep
                    block_has_prose = True
                    after_sep = False
                    pending_prose.append(prose)
                else:
                    # Bare // separator: if it closes a content block that
                    # opened after a separator, that block was a SECTION
                    # HEADING — it supersedes an already-consumed banner
                    # (Hg's photolysis rows must not inherit the cloud
                    # banner).  Carbon's reference blocks are never closed
                    # this way: they glue to their statement, banner kept.
                    if block_has_prose and block_started_after_sep \
                            and banner_consumed:
                        current_banner = None
                        banner_consumed = False
                    after_sep = True
        elif (banner_m := _BANNER_LINE_RE.match(stripped)) is not None:
            inner = banner_m.group(1)
            if _THIRD_BODY_RE.match(inner):
                block.append(line)  # {+M} on its own line: statement content
            elif _find_equation_colon(inner) >= 0:
                # A braced EQUATION (Hg.eqn :174 comments out a whole
                # reaction as `{HgCl2 + hv = Hg0 + 2Cl : PHOTOL(5);}`) — a
                # commented-out statement, not a section banner: skip it
                # without touching the pending banner/prose state.
                pass
            else:
                close_block()
                current_banner = inner.strip()
                banner_consumed = False
                pending_prose.clear()
        elif stripped.startswith('{'):
            # Open brace without closing on this line: file-header block.
            # Skip to the closing '}' line.
            close_block()
            i += 1
            while i < len(lines) and lines[i].strip() != '}':
                i += 1
        else:
            starts_new = ((stripped[0].isalpha() or stripped.startswith('<'))
                          and not line[0].isspace()
                          and not stripped.startswith('+'))
            if starts_new:
                close_block()
            block.append(line)
        i += 1
    close_block()

    return species_notes, reaction_notes


def _process_statement(block_text: str, banner, prose: list[str],
                       species_notes: Dict[str, str],
                       reaction_notes: Dict[str, str]) -> None:
    """Attach the active banner and pending prose to one statement."""
    clean = re.sub(r'^<[^>]+>\s*', '', block_text.strip())

    sp = _SPECIES_STMT_RE.match(clean)
    if sp is not None:
        name, trailing = sp.group(1), sp.group(2)
        parts = []
        if banner:
            parts.append(f'[{banner}]')
        if trailing:
            parts.append(trailing.strip())
        if parts:  # trailing-only is the classic extractor's job
            species_notes[name] = ' '.join(parts)
        return

    colon_pos = _find_equation_colon(clean)
    if colon_pos < 0:
        return
    equation_part = clean[:colon_pos].strip()
    if '=' not in equation_part:
        return
    key = ' '.join(equation_part.split())
    lines = ([f'==== {banner} ===='] if banner else []) + list(prose)
    if lines:
        reaction_notes[key] = '\n'.join(lines)


def merge_reaction_comments(trailing: Dict[str, str],
                            leading: Dict[str, str]) -> Dict[str, str]:
    """
    Merge trailing {metadata} comments with leading banner/provenance notes.

    Leading content comes first (banner as the opening line); trailing
    metadata is appended after a newline.  Keys present in only one dict
    pass through unchanged.

    Equation keys are normalized to the transformer's ``kpp_equation_str``
    rendering (``format_species``: hv/SUN dropped — "not a mass species" —
    glued/decimal coefficients as ``N name``), because the transformer
    attaches notes by that key: raw-text keys like ``NO2 + hv = NO + O3``
    or ``O2 + hv = 2.000O`` would otherwise never match.  This runs only
    under --keep-comments, so the flag-off pipeline is untouched.  Keys the
    term parser cannot read pass through verbatim.
    """
    merged = {_normalize_equation_key(k): v for k, v in trailing.items()}
    for key, value in leading.items():
        key = _normalize_equation_key(key)
        if key in merged and merged[key]:
            merged[key] = f'{value}\n{merged[key]}'
        else:
            merged[key] = value
    return merged


# One equation term: optional (possibly glued) numeric coefficient + name.
_TERM_RE = re.compile(r'^([0-9]*\.?[0-9]+)?([A-Za-z_]\w*)$')


def _normalize_equation_key(key: str) -> str:
    """Render an equation key the way ``format_species`` does.

    Splits each side into signed (coefficient, name) terms, drops hv/SUN,
    and re-renders coefficients as format_species would (``1`` omitted,
    integral ``2.000`` -> ``2``, glued ``0.9X`` -> ``0.9 X``, negative
    stoichiometry as `` - part`` — the KPP net-consumption dialect).
    Returns the key unchanged when anything fails to parse.
    """
    if '=' not in key:
        return key
    lhs, rhs = key.split('=', 1)

    def render(side: str):
        out = ''
        sign = 1.0
        for tok in re.split(r'([+-])', side):
            tok = tok.strip()
            if not tok:
                continue
            if tok == '+':
                continue
            if tok == '-':
                sign = -sign
                continue
            m = _TERM_RE.match(tok)
            if m is None:
                return None
            coef_s, name = m.group(1), m.group(2)
            if name.upper() in ('HV', 'SUN'):
                continue  # drops without consuming the pending sign
            mag = float(coef_s) if coef_s else 1.0
            signed = sign * mag
            sign = 1.0
            if abs(signed) == 1.0:
                part = name
            elif abs(signed).is_integer():
                part = f"{int(abs(signed))} {name}"
            else:
                part = f"{abs(signed)} {name}"
            if not out:
                out = f"- {part}" if signed < 0 else part
            else:
                out += f" - {part}" if signed < 0 else f" + {part}"
        return out or None

    left, right = render(lhs), render(rhs)
    if left is None or right is None:
        return key
    return f"{left} = {right}"

