"""Tests for comment extraction from KPP files."""
import pytest
from kpp_cantera_converter.parsers.comment_extractor import (
    extract_species_comments,
    extract_reaction_comments,
    extract_comments_from_kpp,
)


class TestExtractSpeciesComments:
    def test_simple_species_comment(self):
        text = 'ACET       = IGNORE; {CH3C(O)CH3; Acetone}'
        result = extract_species_comments(text)
        assert result == {'ACET': 'CH3C(O)CH3; Acetone'}

    def test_species_without_comment(self):
        text = 'ACET       = IGNORE;'
        result = extract_species_comments(text)
        assert result == {}

    def test_multiple_species(self):
        text = (
            'A3O2       = IGNORE; {CH3CH2CH2OO; Primary RO2 from C3H8}\n'
            'ACR        = IGNORE; {C3H4O, Acrolein}\n'
            'ACRO2      = IGNORE; {C3H5O4}\n'
        )
        result = extract_species_comments(text)
        assert result == {
            'A3O2': 'CH3CH2CH2OO; Primary RO2 from C3H8',
            'ACR': 'C3H4O, Acrolein',
            'ACRO2': 'C3H5O4',
        }

    def test_species_comment_with_equals(self):
        text = 'ACET       = IGNORE; {CH3C(O)CH3; Acetone}'
        result = extract_species_comments(text)
        assert result['ACET'] == 'CH3C(O)CH3; Acetone'

    def test_full_defvar_block(self):
        text = (
            '#DEFVAR\n'
            'Br         = IGNORE; {Br; Atomic bromine}\n'
            'Br2        = IGNORE; {Br2; Molecular bromine}\n'
            '#ENDVAR\n'
        )
        result = extract_species_comments(text)
        assert result == {
            'Br': 'Br; Atomic bromine',
            'Br2': 'Br2; Molecular bromine',
        }

    def test_third_body_braces_not_species_comment(self):
        """Ensure {+M} and {-M} are not captured as species comments."""
        text = 'SO2 {+O2} = SO4 : K_CLD(3);'
        result = extract_species_comments(text)
        assert result == {}


class TestExtractReactionComments:
    def test_simple_reaction_comment(self):
        text = 'Br + O3 = BrO + O2 :                         GCARR_ac(1.60d-11, -780.0d0);                                                     {2012/06/07; Parrella2012; JPP}'
        result = extract_reaction_comments(text)
        assert 'Br + O3 = BrO + O2' in result
        assert result['Br + O3 = BrO + O2'] == '2012/06/07; Parrella2012; JPP'

    def test_reaction_without_comment(self):
        text = 'Br + O3 = BrO + O2 : GCARR_ac(1.60d-11, -780.0d0);'
        result = extract_reaction_comments(text)
        assert result == {}

    def test_mcm_reference(self):
        text = 'BUTO2 + HO2 = 0.659GLYC + 0.894RCHO :        GCARR_ac(1.82d-13,1300d0); {MCM}'
        result = extract_reaction_comments(text)
        assert result['BUTO2 + HO2 = 0.659GLYC + 0.894RCHO'] == 'MCM'

    def test_multi_line_reaction(self):
        text = (
            'R4O2 + NO = NO2 + 0.340ACET + 0.190MEK +\n'
            ' 0.190MO2 + 0.270HO2 + 0.340ALD2 +\n'
            ' 0.150RCHO + 0.050A3O2 + 0.190B3O2 +\n'
            ' 0.340OTHRO2 :                               GC_RO2NO_B2_aca(2.70d-12, 350.0d0, 4.5d0);                                        {2023/04/18; Bates2023; KHB}'
        )
        result = extract_reaction_comments(text)
        key = 'R4O2 + NO = NO2 + 0.340ACET + 0.190MEK + 0.190MO2 + 0.270HO2 + 0.340ALD2 + 0.150RCHO + 0.050A3O2 + 0.190B3O2 + 0.340OTHRO2'
        assert key in result
        assert result[key] == '2023/04/18; Bates2023; KHB'

    def test_heterogeneous_reaction(self):
        text = 'SO2  + SALAAL + O3  = SO4 - SALAAL       : K_MT(1);'
        result = extract_reaction_comments(text)
        assert result == {}

    def test_reaction_with_multiple_metadata_blocks(self):
        text = 'KO2 + NO = 0.928NO2 + 0.919ALD2 + 0.919MCO3 + 0.072ALK4N2 :                   GCARR_ac(2.70d-12, 350.0d0);                                                       {2023/04/18; Bates2023; KHB},{2023/05/14; Brewer2023; JFB}'
        result = extract_reaction_comments(text)
        key = 'KO2 + NO = 0.928NO2 + 0.919ALD2 + 0.919MCO3 + 0.072ALK4N2'
        assert key in result
        assert '2023/04/18' in result[key]
        assert '2023/05/14' in result[key]

    def test_fullchem_eqn_scale(self):
        """Test that extraction works on actual fullchem.eqn scale (>1000 comments)."""
        from pathlib import Path
        eqn_path = Path(__file__).parent.parent / 'origin_mechanisms' / 'geoschem_14.5.0' / 'fullchem.eqn'
        if not eqn_path.exists():
            pytest.skip("fullchem.eqn not available")
        text = eqn_path.read_text()
        species_comments = extract_species_comments(text)
        reaction_comments = extract_reaction_comments(text)
        # fullchem.eqn has ~200 species with comments, ~1187 reaction comments
        assert len(species_comments) > 150, f"Expected >150 species comments, got {len(species_comments)}"
        assert len(reaction_comments) > 800, f"Expected >800 reaction comments, got {len(reaction_comments)}"
        # Spot-check known entries
        assert 'ACET' in species_comments
        assert 'CH3C(O)CH3' in species_comments['ACET']
        # Check a reaction with known metadata
        br_keys = [k for k in reaction_comments if 'Br + O3' in k]
        assert len(br_keys) == 1
        assert 'Parrella2012' in reaction_comments[br_keys[0]]


class TestExtractCommentsFromKpp:
    def test_combined_extraction(self):
        text = (
            '#DEFVAR\n'
            'ACET = IGNORE; {CH3C(O)CH3; Acetone}\n'
            '#ENDVAR\n'
            'ACET + OH = ATO2 + H2O : 1.33d-13; {JPL Eval 17, p1-62-D31; EVF}\n'
        )
        species_comments, reaction_comments = extract_comments_from_kpp(text)
        assert species_comments == {'ACET': 'CH3C(O)CH3; Acetone'}
        assert 'ACET + OH = ATO2 + H2O' in reaction_comments
