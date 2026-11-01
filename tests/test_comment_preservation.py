"""Integration test for KPP comment preservation through the full pipeline."""
import pytest
from pathlib import Path
import json


class TestCommentPreservation:
    """End-to-end tests that verify KPP comments survive the full conversion pipeline."""

    @pytest.fixture
    def output_path(self, tmp_path):
        return str(tmp_path / "test_output.yaml")

    @pytest.fixture
    def fullchem_path(self):
        p = Path(__file__).parent.parent / 'origin_mechanisms' / 'geoschem_14.5.0' / 'fullchem.eqn'
        if not p.exists():
            pytest.skip("fullchem.eqn not available")
        return p

    def test_species_comments_appear_in_yaml(self, fullchem_path, output_path):
        """Species description comments from KPP should appear in YAML output."""
        from kpp_cantera_converter import convert_kpp_to_cantera
        convert_kpp_to_cantera(str(fullchem_path), output_path)

        with open(output_path) as f:
            content = f.read()

        assert 'Acetone' in content
        assert 'Atomic bromine' in content
        assert 'Formaldehyde' in content

    def test_reaction_metadata_appears_in_yaml(self, fullchem_path, output_path):
        """Reaction metadata comments from KPP should appear as Reference in YAML."""
        from kpp_cantera_converter import convert_kpp_to_cantera
        convert_kpp_to_cantera(str(fullchem_path), output_path)

        with open(output_path) as f:
            content = f.read()

        assert 'Reference: ' in content
        assert 'Parrella2012' in content
        assert 'Bates2023' in content
        assert 'Brewer2023' in content
        assert 'JPL Eval' in content
        assert 'MCM' in content

    def test_bromine_reaction_has_reference(self, fullchem_path, output_path):
        """Br + O3 reaction should have Parrella2012 reference."""
        from kpp_cantera_converter import convert_kpp_to_cantera
        convert_kpp_to_cantera(str(fullchem_path), output_path)

        with open(output_path) as f:
            lines = f.readlines()

        for i, line in enumerate(lines):
            if 'Br + O3' in line and '=>' in line:
                preceding = '\n'.join(lines[max(0, i-5):i])
                assert 'Parrella2012' in preceding
                return
        pytest.fail("Br + O3 reaction not found in YAML output")

    def test_ir_contains_kpp_comment_keys(self, fullchem_path, output_path):
        """Intermediate representation should contain kpp-comment keys."""
        from kpp_cantera_converter import convert_kpp_to_cantera
        ir_path = output_path.replace('.yaml', '.ir.txt')
        convert_kpp_to_cantera(str(fullchem_path), output_path, save_ir=True)

        with open(ir_path) as f:
            ir = json.load(f)

        species_with_comments = [
            sp for sp in ir['species'] if 'kpp-comment' in sp
        ]
        assert len(species_with_comments) > 100

        reactions_with_comments = [
            r for r in ir['reactions'] if 'kpp-comment' in r
        ]
        assert len(reactions_with_comments) > 300

    def test_no_kpp_comment_keys_in_yaml(self, fullchem_path, output_path):
        """kpp-comment keys should NOT appear as YAML keys in the output."""
        from kpp_cantera_converter import convert_kpp_to_cantera
        convert_kpp_to_cantera(str(fullchem_path), output_path)

        with open(output_path) as f:
            content = f.read()

        assert 'kpp-comment' not in content

    def test_no_duplicate_species_entries(self, fullchem_path, output_path):
        """Adding comments should not create duplicate species entries."""
        from kpp_cantera_converter import convert_kpp_to_cantera
        convert_kpp_to_cantera(str(fullchem_path), output_path)

        with open(output_path) as f:
            content = f.read()

        species_count = content.count('- name: ')
        assert 200 < species_count < 400
