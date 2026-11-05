"""Fix ④ (2026-11-04) — the ``--keep-educts`` freeze variant
(``mechanisms/geoschem_14.8.0/geoschem_fullchem_het_1480_unstripped.yaml``).

docs/het_parity_closeout_design.md §6 step 1: a NEW sibling YAML of the
shipped 14.8.0 het freeze — same conversion pipeline and output counts, but
the 42 option-B strip rows KEEP their educt as a state reactant (the P2
gas-educt-keeper shape): equation and ``order:`` stay the converter's own
pre-strip emission (the K_MT SO2+O3 rows carry their original
``SO2 + SALAAL + O3 => SO4 - SALAAL`` equations at order 3, the negative
product tokens netting nu=2 educt consumption in the Julia ODE), and the
het-params key renames ``second-order:`` -> ``state-second-order:``.

The shipped YAMLs and their byte gates are untouched (the in-process
pipeline test below regenerates the variant from origin and md5-compares
against the frozen file — the same gate ``main()`` runs).
"""

from pathlib import Path
import re
import sys

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))

import geoschem_het_freeze as ghf          # noqa: E402

SHIPPED = (REPO_ROOT / "mechanisms" / "geoschem_14.8.0"
           / "geoschem_fullchem_het_1480.yaml")
VARIANT = Path(ghf.VARIANT_OUT_YAML)

# 6-space anchored: the keys sit inside each row's het-params block (the
# provenance prose also mentions the strings — a naive grep overcounts)
N_STATE = re.compile(r"^      state-second-order: \S+$", re.M)
N_PRESC = re.compile(r"^      second-order: \S+$", re.M)


@pytest.fixture(scope="module")
def variant_text():
    if not VARIANT.exists():
        pytest.skip("unstripped variant not frozen yet")
    return VARIANT.read_text()


class TestFrozenVariantCensus:
    """Artifact pins — the variant's census differs from the shipped freeze
    in exactly three numbers (duplicate 92 -> 56, strips 42 -> 0,
    state-second-order 19 -> 61); everything else is identical."""

    def test_row_and_species_counts(self, variant_text):
        assert len(re.findall(r"^  - equation: ", variant_text, re.M)) == 1089
        # species count: one `  - name:` entry in the top-level species
        # section (the phase's own `- name: gas` and its flow-style species
        # list sit under phases:, before it)
        section = variant_text.split("\nspecies:", 1)[1].split("\nreactions:", 1)[0]
        n_sp = len(re.findall(r"^  - name: \S+", section, re.M))
        assert n_sp == 363

    def test_keeper_key_census(self, variant_text):
        assert len(N_PRESC.findall(variant_text)) == 0
        assert len(N_STATE.findall(variant_text)) == 61

    def test_duplicate_flags_drop_by_the_strip_collisions(self, variant_text):
        # 36 of the 92 shipped duplicate flags came from strip-collisions
        # (two rows collapsing onto the same stripped equation) — the keeper
        # equations keep their distinguishing educt, so 56 remain
        assert len(re.findall(r"^\s+duplicate: true$", variant_text, re.M)) == 56

    def test_kmt_keeper_rows_verbatim(self, variant_text):
        """The 6 K_MT rows in pre-strip shape: educt a reactant, order 3 on
        the div-o3 rows with the alkalinity-return product token."""
        blocks = re.split(r"(?=^  - equation: )", variant_text, flags=re.M)
        kmt = [b for b in blocks if b.startswith("  - equation: ")
               and "    type: gc-het-sulfate-seasalt" in b]
        assert len(kmt) == 6
        div_rows = [b for b in kmt if "div-o3: true" in b]
        assert len(div_rows) == 2
        for b in div_rows:
            assert re.match(r"  - equation: SO2 \+ SAL[AC]AL \+ O3 => "
                            r"SO4s? - SAL[AC]AL\n", b)
            assert re.search(r"^    order: 3$", b, re.M)
        plain = [b for b in kmt if "div-o3: true" not in b]
        assert len(plain) == 4
        for b in plain:
            assert re.search(r"^    order: 2$", b, re.M)
        for b in kmt:
            assert re.search(r"^      state-second-order: SAL(A|C)AL$",
                             b, re.M)

    def test_provenance_names_the_variant(self, variant_text):
        head = variant_text.split("species:")[0]
        assert "geoschem_fullchem_het_1480_unstripped" in head
        assert "--keep-educts" in head


class TestShippedUntouched:
    """The variant is a NEW sibling — the shipped freeze keeps its option-B
    shape (42 prescribed strips, 19 state keepers, 92 duplicate flags)."""

    def test_shipped_census_unchanged(self):
        text = SHIPPED.read_text()
        assert len(N_PRESC.findall(text)) == 42
        assert len(N_STATE.findall(text)) == 19
        assert len(re.findall(r"^\s+duplicate: true$", text, re.M)) == 92


@pytest.fixture(scope="module")
def regenerated():
    """One in-process keeper-mode regeneration (~3 s convert) — the exact
    pipeline ``main(['--family', 'geoschem_14.8.0', '--keep-educts'])`` runs,
    minus the file write."""
    import geoschem_tuvx_photolysis as gtp

    ghf.set_family("geoschem_14.8.0")
    yaml_text = gtp.convert_mech(ghf.SOURCE_EQN, ghf.SOURCE_F90)
    hosted, _ = gtp.host_photolysis(yaml_text)
    filtered, _ = ghf.drop_unsupported_het(hosted)
    kept, n_renamed, n_state = ghf.keep_second_order_educts(filtered)
    flagged, n_flagged = ghf.flag_strip_collisions(kept)
    out = flagged.replace(gtp.DESC_ANCHOR,
                          gtp.DESC_ANCHOR + ghf.VARIANT_PROVENANCE)
    return out, n_renamed, n_state, n_flagged


class TestInProcessPipeline:
    def test_rename_counts(self, regenerated):
        _, n_renamed, n_state, n_flagged = regenerated
        assert n_renamed == 42          # every option-B strip reverted
        assert n_state == 61            # 19 shipped + 42 reverted keepers
        assert n_flagged == 0           # keeper equations never collide

    def test_byte_identical_to_frozen(self, regenerated):
        if not VARIANT.exists():
            pytest.skip("unstripped variant not frozen yet")
        out, *_ = regenerated
        # Stage 6 of the 2026-11-05 family restructure renamed the module
        # path the freeze generator embeds in its provenance header; the
        # FROZEN variant keeps its original bytes (RESTRUCTURE_PLAN.md §0.7),
        # so map that one known line forward before the byte compare — any
        # other drift, or the old line vanishing from the frozen file,
        # still fails here.
        frozen = VARIANT.read_text().replace(
            "  layer — julia/GeosHetRates.jl).",
            "  layer — julia_runner/src/GEOS_Chem/GEOS_Chem_Het.jl).",
        )
        assert out == frozen

    def test_keeper_variant_never_flags(self):
        """flag_strip_collisions in keeper mode must add 0 — generate()
        hard-exits otherwise (the 92 shipped flags are the writer's own
        duplicate markings, counted on different equations)."""
        assert ghf._expected_het_1480_unstripped() == {
            **ghf._expected_het_1480(),
            "duplicate": 56,
            "second_order_stripped": 0,
            "state_second_order": 61,
        }


def test_cli_rejects_keep_educts_on_1450(capsys):
    """--keep-educts is the 14.8.0 keeper variant only."""
    with pytest.raises(SystemExit):
        ghf.main(["--family", "geoschem_14.5.0", "--keep-educts"])
