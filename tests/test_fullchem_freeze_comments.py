"""The fullchem freeze pipeline ships its comment layers (2026-11-02 re-freeze).

Both freeze scripts (``scripts/geoschem_het_freeze.py`` for the het twins,
``scripts/geoschem_tuvx_photolysis.py`` for the gas/TUV-x twins) convert
in-process through ``geoschem_tuvx_photolysis.convert_mech`` — the Phase-4
re-freeze runs that path WITH the ``--keep-comments`` layers: fullchem.eqn's
boxed banners (``==== Photolysis reactions ====``, ...) and trailing
``{date; author}`` provenance land in reaction ``note`` fields, the file
header (DESCRIPTION / FILE HISTORY block) in the description.  Reaction
counts and rate parameters stay byte-for-byte what the flag-off freeze
produced — comments are purely additive rows-level metadata.

The non-trivial interaction is the PHOTOL(N) hosting rewrite: photo rows now
carry a ``note:`` line between ``equation:`` and ``order:`` (single-line
plain or a ``|-`` block scalar when banner + trailing ref merge), so
``PHOTO_ROW_RE`` must tolerate the note and ``_hosted_row`` must MERGE the
hosted provenance line into it instead of clobbering it.
"""

from pathlib import Path
import re
import sys

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))

import geoschem_tuvx_photolysis as gtp          # noqa: E402

FULLCHEM_EQN = REPO_ROOT / "origin_mechanisms" / "geoschem_14.5.0" / "fullchem.eqn"
RATELAW_F90 = REPO_ROOT / "origin_mechanisms" / "geoschem_14.5.0" / "fullchem_RateLawFuncs.F90"

FROZEN = [
    REPO_ROOT / "mechanisms" / "geoschem_14.5.0" / "geoschem_fullchem_het.yaml",
    REPO_ROOT / "mechanisms" / "geoschem_14.5.0" / "geoschem_fullchem_tuvx.yaml",
    REPO_ROOT / "mechanisms" / "geoschem_14.8.0" / "geoschem_fullchem_het_1480.yaml",
    REPO_ROOT / "mechanisms" / "geoschem_14.8.0" / "geoschem_fullchem_tuvx_1480.yaml",
]


@pytest.fixture(scope="module")
def converted():
    """One in-process fullchem.eqn conversion (~3 s) — the exact call the het
    freeze makes."""
    return gtp.convert_mech(str(FULLCHEM_EQN), str(RATELAW_F90))


class TestConvertMechComments:
    def test_header_in_description(self, converted):
        head = converted.split("species:")[0]
        assert "GEOS-Chem KPP file containing species and equations" in head
        assert "FILE HISTORY" in head

    def test_banner_notes_on_reactions(self, converted):
        assert "==== Photolysis reactions ====" in converted
        assert "==== Gas-phase chemistry reactions ====" in converted
        assert "==== Heterogeneous chemistry reactions ====" in converted
        assert "==== Reactions extracted from sulfate_mod.F90" in converted

    def test_trailing_reference_provenance_in_notes(self, converted):
        # {2014/02/03; Eastham2014; SDE} rides with the O2/O3 photolysis rows
        assert re.search(r"Eastham2014", converted)

    def test_photo_rows_carry_notes(self, converted):
        # every PHOTOL(N) placeholder row (pre-hosting) has a note line
        # between equation: and order:
        n_index = len(re.findall(r"^    photolysis-index: \d+$", converted, re.M))
        noted = len(re.findall(
            r"^  - equation: .+\n    note: ", converted, re.M))
        assert n_index == 177
        assert noted >= n_index

    def test_census_unchanged(self, converted):
        n_eq = len(re.findall(r"^  - equation: ", converted, re.M))
        assert n_eq == 1080          # same count as the flag-off freeze


class TestHostPhotolysisMerge:
    def test_hosting_succeeds_on_noted_rows(self, converted):
        # flag-off photo rows matched PHOTO_ROW_RE rigidly (equation directly
        # followed by order:); a note line must not count as "pattern drift"
        _, tiers = gtp.host_photolysis(converted)
        assert sum(tiers.values()) == 177

    def test_hosted_note_merges_kpp_comment(self, converted):
        hosted, _ = gtp.host_photolysis(converted)
        rows = re.findall(
            r"  - equation: O2 => 2 O\n(.*?)    order: 1\n", hosted, re.S)
        assert rows, "O2 photolysis row not found"
        block = rows[0]
        assert "geoschem PHOTOL(1);" in block      # hosted provenance line
        assert "Photolysis reactions" in block     # KPP banner survived
        assert "Eastham2014" in block              # trailing ref survived

    def test_no_photolysis_index_left(self, converted):
        hosted, _ = gtp.host_photolysis(converted)
        assert "photolysis-index" not in hosted


@pytest.mark.parametrize("path", FROZEN, ids=lambda p: p.name)
def test_frozen_yaml_carries_comment_layers(path):
    """Pin the re-frozen artifacts: banners + hosted photo notes present in
    all four fullchem outputs."""
    if not path.exists():
        pytest.skip(f"{path.name} not frozen yet")
    text = path.read_text()
    assert "note: " in text
    assert "==== Photolysis reactions ====" in text
    assert "geoschem PHOTOL(" in text


def test_frozen_het_yaml_keeps_header():
    """The het twins convert the FULL fullchem.eqn, so their descriptions
    carry the upstream DESCRIPTION / FILE HISTORY header block."""
    for path in (FROZEN[0], FROZEN[2]):
        if not path.exists():
            pytest.skip(f"{path.name} not frozen yet")
        head = path.read_text().split("species:")[0]
        assert "FILE HISTORY" in head
