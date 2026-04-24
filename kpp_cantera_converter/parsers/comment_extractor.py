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
