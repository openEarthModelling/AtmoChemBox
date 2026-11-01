"""Regression test: the Assaf et al. 2017 radical-radical reactions
(CH3O2 + OH -> products, C2H5O2 + OH -> products) are intentionally ABSENT from
the converted Cantera chamber YAML and the MCM source .eqn extract.

Background: these standalone reactions are not present in our base MCM v3.3.1
extract (CH3O2+OH appears only as a product of CH3CO3 + HO2 and CH3CO3H + hv;
C2H5O2 is not in the isoprene subset). The reference F0AM box-model run also
lacks them yet reproduces ISOPOOH via constraint methodology, so they are NOT
the cause of the ISOPOOH underprediction gap. Adding them would deviate from
the base MCM reference, so they are intentionally not added.

This test documents the intentional absence so a future converter/mechanism
change cannot silently add them without a deliberate decision (and an update
to this test).
"""
import re
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]

# Converted Cantera chamber mechanism (the one used by fixcit_simulate.py default).
CHAMBER_YAML = REPO_ROOT / "cantera_runner" / "examples" / "mcm" / "mcm_isoprene_ch3ono_chamber.yaml"

# MCM source extracts (input to the converter). Vendored upstream sources
# moved to origin_mechanisms/ on 2026-11-01 (cantera_runner/examples/mcm/ now holds only
# converted outputs and configs).
MCM_EQN_SOURCES = [
    REPO_ROOT / "origin_mechanisms" / "mcm_v3.3.1" / "mcm_isoprene.eqn",
    REPO_ROOT / "origin_mechanisms" / "mcm_v3.3.1" / "mcm_full.eqn",
    REPO_ROOT / "origin_mechanisms" / "mcm_v3.3.1" / "mcm_export_0530.eqn",
]

# The standalone Assaf reactant patterns. We match CH3O2 / C2H5O2 as REACTANTS
# directly before the reaction arrow ('=>' in YAML, '=' in .eqn) -- the bimolecular
# Assaf form. Anchoring on the arrow (not '+') avoids false-positives on product
# channels such as "=> CH3O2 + OH + O2". The word-boundary-ish prefix prevents
# matching CH3CO3, C2H5CO3, etc.
ASSAF_PATTERNS = [
    re.compile(r"(?:^|[^A-Za-z0-9])CH3O2\s*\+\s*OH\s*(?:=>|=)"),
    re.compile(r"(?:^|[^A-Za-z0-9])C2H5O2\s*\+\s*OH\s*(?:=>|=)"),
]


def _reactant_matches(text):
    """Return the list of Assaf reactant patterns that match anywhere in text."""
    hits = []
    for pat in ASSAF_PATTERNS:
        if pat.search(text):
            hits.append(pat.pattern)
    return hits


@pytest.mark.skipif(
    not CHAMBER_YAML.exists(),
    reason=f"chamber YAML not found at {CHAMBER_YAML}",
)
def test_assaf_reactions_absent_from_chamber_yaml():
    """The converted Cantera YAML must NOT contain CH3O2+OH or C2H5O2+OH as
    standalone reactant reactions (matching the base MCM reference)."""
    text = CHAMBER_YAML.read_text()
    hits = _reactant_matches(text)
    assert hits == [], (
        f"Unexpected Assaf reactant reaction(s) found in {CHAMBER_YAML.name}: {hits}. "
        f"If these were added intentionally, update this test to document the decision."
    )


@pytest.mark.parametrize("eqn_path", MCM_EQN_SOURCES)
def test_assaf_reactions_absent_from_mcm_source(eqn_path):
    """The MCM source .eqn extract must NOT contain the Assaf reactant reactions."""
    if not eqn_path.exists():
        pytest.skip(f"{eqn_path} not present")
    text = eqn_path.read_text()
    hits = _reactant_matches(text)
    assert hits == [], (
        f"Unexpected Assaf reactant reaction(s) found in {eqn_path.name}: {hits}."
    )


def test_chamber_yaml_still_has_ch3o2_as_product():
    """Sanity: CH3O2 + OH DOES appear as a product channel (CH3CO3 + HO2 => ...).
    This confirms the reactant-pattern grep is not matching the product form
    (otherwise the absence test would be meaningless)."""
    text = CHAMBER_YAML.read_text()
    assert "CH3CO3 + HO2 => CH3O2 + OH" in text, (
        "Expected the CH3CO3 + HO2 => CH3O2 + OH product channel to be present; "
        "if the mechanism changed, revisit the Assaf-absence rationale."
    )
