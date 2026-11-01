"""MCM peroxy-radical (RO2) extraction.

In the Master Chemical Mechanism, ``RO2`` inside a rate expression denotes
the SUM of all peroxy-radical species (defined in the ``#INLINE F90_RCONST``
Fortran block as ``RO2 = ind_CH3O2 + ind_C2H5O2 + ...``).  Reactions whose
rate depends on RO2 lower as pseudo-third-body rows: every RO2 member gets
efficiency 1.0, every other species 0.0, so ``[M_eff] == [RO2_sum]``.

Extracted verbatim from KPPtoCanteraDictTransformer (MCM-specific logic
that did not belong in the mechanism-generic transformer).
"""

from __future__ import annotations

import logging
import re

from lark import Tree

logger = logging.getLogger(__name__)

_RE_RO2_ASSIGN = re.compile(r'RO2\s*=\s*(.+)', re.IGNORECASE)
_RE_RO2_LINE = re.compile(r'^RO2\s*=', re.IGNORECASE)
_RE_IND_SPECIES = re.compile(r'ind_([A-Z0-9_]+)', re.IGNORECASE)


def extract_ro2_from_fortran(content: str) -> set[str]:
    """Parse the ``RO2 = ...`` summation out of an F90_RCONST code block.

    Handles Fortran line continuation (``&``) and trailing ``!`` comments.
    Returns an empty set when no RO2 definition is present.
    """
    try:
        if not _RE_RO2_ASSIGN.search(content):
            return set()

        definition_str = ""
        found = False
        for line in content.split('\n'):
            clean_line = line.split('!')[0].strip()
            if not clean_line:
                continue
            if not found:
                if _RE_RO2_LINE.match(clean_line):
                    found = True
                    definition_str += clean_line
            else:
                # Handle Fortran line continuation ('&')
                if definition_str.endswith('&'):
                    definition_str = definition_str[:-1] + clean_line
                else:
                    break
        return set(_RE_IND_SPECIES.findall(definition_str))
    except Exception as e:
        logger.warning(f"Failed to extract RO2: {e}")
        return set()


def extract_ro2_species(tree: Tree) -> set[str]:
    """Find the RO2 definition in ``#INLINE F90_RCONST`` blocks of the tree."""
    for inline_node in tree.find_data('inline_code'):
        name = ""
        content = ""
        for child in inline_node.children:
            if hasattr(child, 'type') and child.type == 'CNAME':
                name = child.value
            elif isinstance(child, Tree) and child.data == 'code_content':
                if child.children:
                    content = child.children[0].value

        if name == 'F90_RCONST' and content:
            ro2 = extract_ro2_from_fortran(content)
            logger.debug(f"Found {len(ro2)} RO2 species.")
            return ro2

    logger.info("RO2 definition not found in parse tree #INLINE blocks.")
    return set()


def build_ro2_efficiencies(species_names, ro2_species: set[str]) -> dict[str, float]:
    """Efficiency map for the RO2 pseudo-third-body: members 1.0, others 0.0.

    ``M`` is excluded (it is the third-body token, never a summed member).
    An empty RO2 set yields an empty map -- no definition, no map, matching
    the transformer's original guard.
    """
    if not ro2_species:
        return {}
    return {
        name: (1.0 if name in ro2_species else 0.0)
        for name in species_names
        if name != 'M'
    }
