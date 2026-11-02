"""Tests for comment extraction from KPP files."""
import pytest
from kpp_cantera_converter.parsers.comment_extractor import (
    extract_species_comments,
    extract_reaction_comments,
    extract_comments_from_kpp,
    extract_header_comment,
    extract_leading_comments,
    merge_reaction_comments,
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


# ---------------------------------------------------------------------------
# Extended extraction (--keep-comments): leading // provenance lines, group
# banners ({OXIDATION BY Br} standalone blocks and %%%% TROP CHEM %%%% style),
# and the file-header description block. Snippets below are verbatim from
# geos-chem 14.8.0 KPP/carbon/carbon.eqn and KPP/Hg/Hg.eqn.
# ---------------------------------------------------------------------------

CARBON_SNIPPET = """{ carbon.eqn
===============================================================================
DESCRIPTION
===============================================================================

GEOS-Chem KPP file containing species and equations for the carbon
chemistry mechanism
}

#include atoms.kpp     { Periodic table information               }

#DEFVAR
CH4         = IGNORE;  { Active methane species                   }
CO          = IGNORE;  { Active carbon monoxide species           }

#EQUATIONS
//
// %%%%%%%%%%%%%%%%%%%%%%%%
// %%%%%  TROP CHEM   %%%%%
// %%%%%%%%%%%%%%%%%%%%%%%%
//
// Rate [1/s] is from JPL 1997
CH4 + FixedOH = LCH4byOH             : 2.45d-12*EXP(-1775.0d0/TEMP)*TROP;
//
// Rate [1/s] is from Kirschke et al, 2013 (Nature Geosci.)
CH4 + FixedCl = LCH4byCl             : 9.60d-12*EXP(-1360.0d0/TEMP)*TROP;
//
// DummyNMVOC is a placeholder species set to 1 molec/cm3.
// This is a KPP "trick" in order to set the final CO concentration
// to k_Trop(3) [molec/cm3/s] * dt [s], where dt is the chemistry
// timestep.  k_Trop(3) contains externally-supplied P(CO) from NMVOC.
DummyNMVOC    = CO    + PCOfromNMVOC : k_Trop(3);
"""

HG_SNIPPET = """{ Hg.eqn

-------------------------------------------------------------------------------
DESCRIPTION
-------------------------------------------------------------------------------

GEOS-Chem KPP Hg chemistry file containing species and equations.

===============================================================================
NOTES
===============================================================================

Comment format is
 Species   - Molecular formula; full name
 Equations - Date modified; Reference; Developer initials
}

#include atoms.kpp

#DEFVAR
Hg0        = IGNORE;
HgBr       = IGNORE;

#DEFFIX
{PRESCRIBED CONCS FROM HEMCO}
Br         = IGNORE;
Cl         = IGNORE;

#EQUATIONS
//
// Gas-phase reactions
//
{OXIDATION BY Br}
Hg0     + Br     = HgBr :     GCARR_ab(1.46d-32, 1.86d0) * NUMDEN;
HgBr             = Hg0 :      GCARR_abc(1.6d-9, 1.86d0, -7801.0d0) * NUMDEN;
//
// Heterogeneous reactions
//
{In liquid clouds}
HgBrNO2 = Hg2ORGP :  Het_HgIIP_Org( State_Het, 0.1d0, SR_MW(ind_HgBrNO2) );

//
// Photolysis reactions
//
NO2     + hv = NO + O3 :                 PHOTOL(25);
BrO     + hv = Br + O3 :                 PHOTOL(26);

{Cl}
{HgCl2   + hv = Hg0 + 2Cl :               PHOTOL(5);}
HgClNO2 + hv = 0.9HgClO + 0.1HgCl +
 0.9NO + 0.1NO2 :                        PHOTOL(14);
"""


class TestExtractHeaderComment:
    def test_carbon_header(self):
        header = extract_header_comment(CARBON_SNIPPET)
        assert header is not None
        assert 'GEOS-Chem KPP file containing species and equations for the carbon' in header
        assert 'DESCRIPTION' in header

    def test_hg_header(self):
        header = extract_header_comment(HG_SNIPPET)
        assert header is not None
        assert 'GEOS-Chem KPP Hg chemistry file' in header
        assert 'Developer initials' in header

    def test_no_header_returns_none(self):
        assert extract_header_comment('#DEFVAR\nA = IGNORE;\n') is None

    def test_brace_banners_mid_file_are_not_the_header(self):
        # The header is only the leading block before any # directive.
        header = extract_header_comment(CARBON_SNIPPET)
        assert header is not None
        assert 'OXIDATION' not in header


class TestExtractLeadingComments:
    def test_carbon_percent_banner_and_provenance(self):
        _, reactions = extract_leading_comments(CARBON_SNIPPET)
        assert reactions['CH4 + FixedOH = LCH4byOH'] == (
            '==== TROP CHEM ====\nRate [1/s] is from JPL 1997'
        )

    def test_banner_persists_across_reactions(self):
        # No banner line between the first and second carbon equations, so the
        # second inherits TROP CHEM.
        _, reactions = extract_leading_comments(CARBON_SNIPPET)
        assert reactions['CH4 + FixedCl = LCH4byCl'].startswith('==== TROP CHEM ====')
        assert 'Kirschke et al, 2013' in reactions['CH4 + FixedCl = LCH4byCl']

    def test_multi_line_provenance_joined(self):
        _, reactions = extract_leading_comments(CARBON_SNIPPET)
        note = reactions['DummyNMVOC = CO + PCOfromNMVOC']
        assert note.startswith('==== TROP CHEM ====')
        assert 'placeholder species set to 1 molec/cm3' in note
        assert 'KPP "trick"' in note
        assert note.count('\n') >= 4   # banner + the 4 comment lines

    def test_hg_brace_banner(self):
        _, reactions = extract_leading_comments(HG_SNIPPET)
        assert reactions['Hg0 + Br = HgBr'] == '==== OXIDATION BY Br ===='

    def test_new_banner_replaces_old(self):
        _, reactions = extract_leading_comments(HG_SNIPPET)
        assert reactions['HgBr = Hg0'].startswith('==== OXIDATION BY Br ====')
        # After the "Heterogeneous reactions" banner switch, the cloud row
        # carries the new banner (not OXIDATION BY Br).
        assert reactions['HgBrNO2 = Hg2ORGP'].startswith('==== In liquid clouds ====')

    def test_prose_before_banner_is_dropped_when_banner_arrives(self):
        # "// Gas-phase reactions" is a plain provenance comment that arrives
        # BEFORE the first banner; the banner line supersedes it, so the
        # pending queue is flushed on the banner, not stuck to it.
        _, reactions = extract_leading_comments(HG_SNIPPET)
        assert 'Gas-phase reactions' not in reactions['Hg0 + Br = HgBr']

    def test_commented_out_equation_braces_are_not_a_banner(self):
        # Hg.eqn :174 comments out a whole EQUATION with braces:
        #   {HgCl2   + hv = Hg0 + 2Cl :               PHOTOL(5);}
        # A braced statement containing an equation (`=` before the `:` rate
        # separator) is a commented-out reaction, NOT a section banner — it
        # must not replace the pending {Cl} banner or leak into any note.
        _, reactions = extract_leading_comments(HG_SNIPPET)
        note = reactions['HgClNO2 + hv = 0.9HgClO + 0.1HgCl + 0.9NO + 0.1NO2']
        assert note == '==== Cl ===='

    def test_consumed_banner_reset_by_new_heading_block(self):
        # Once statements have CONSUMED a banner, a fresh // heading block
        # opens a NEW group — the heading prose must not be stamped with the
        # stale banner (Hg.eqn's photolysis rows used to inherit
        # "==== In liquid clouds ====").  Prose arriving BEFORE any
        # statement (carbon's banner+reference layout) keeps the banner.
        text = (
            '#EQUATIONS\n{In liquid clouds}\nA = B : 1.0d-11;\n'
            '\n//\n// Photolysis reactions\n//\nC + hv = D : PHOTOL(1);\n'
        )
        _, reactions = extract_leading_comments(text)
        assert reactions['C + hv = D'] == 'Photolysis reactions'

    def test_hg_photolysis_rows_not_stamped_with_cloud_banner(self):
        _, reactions = extract_leading_comments(HG_SNIPPET)
        assert reactions['NO2 + hv = NO + O3'] == 'Photolysis reactions'
        # rows after the heading carry no stale banner either
        assert 'BrO + hv = Br + O3' not in reactions

    def test_unconsumed_banner_kept_for_prose(self):
        # Regression pin: prose immediately after the banner (zero statements
        # between) still merges banner+prose (carbon's TROP CHEM layout).
        text = '#EQUATIONS\n{TROP CHEM}\n// Rate from JPL 1997\nA = B : 1.0d-11;\n'
        _, reactions = extract_leading_comments(text)
        assert reactions['A = B'] == '==== TROP CHEM ====\nRate from JPL 1997'

    def test_species_section_banner_prefixes_species(self):
        species, _ = extract_leading_comments(HG_SNIPPET)
        assert species['Br'] == '[PRESCRIBED CONCS FROM HEMCO]'
        assert species['Cl'] == '[PRESCRIBED CONCS FROM HEMCO]'

    def test_species_banner_prefix_merges_with_trailing_comment(self):
        text = (
            '#DEFFIX\n{PRESCRIBED CONCS FROM HEMCO}\n'
            'Br = IGNORE; {Br; Atomic bromine}\n'
        )
        species, _ = extract_leading_comments(text)
        assert species['Br'] == '[PRESCRIBED CONCS FROM HEMCO] Br; Atomic bromine'

    def test_bare_separator_lines_ignored(self):
        text = (
            '#EQUATIONS\n//\n// Real comment\n//\nA = B : 1.0d-11;\n'
        )
        _, reactions = extract_leading_comments(text)
        assert reactions['A = B'] == 'Real comment'

    def test_equation_without_comments_gets_no_entry(self):
        text = '#EQUATIONS\nA = B : 1.0d-11;\nC = D : GCARR_ac(1.0d-12, 0.0d0);\n'
        _, reactions = extract_leading_comments(text)
        assert reactions == {}

    def test_fullchem_real_file_leading_extraction_no_drift(self):
        """Flag-off safety: the classic extractors must return exactly what
        they returned before the extension (trailing style only)."""
        from pathlib import Path
        from kpp_cantera_converter.parsers.comment_extractor import (
            _normalize_equation_key)
        eqn_path = Path(__file__).parent.parent / 'origin_mechanisms' / 'geoschem_14.5.0' / 'fullchem.eqn'
        if not eqn_path.exists():
            pytest.skip("fullchem.eqn not available")
        text = eqn_path.read_text()
        trailing = extract_reaction_comments(text)
        # The leading pass finds entries too (fullchem has {...} section
        # banners and // comments), but merge never drops trailing content
        # (keys normalize to the transformer's rendering — see
        # TestMergeReactionComments.test_hv_stripped_from_keys).
        _, leading = extract_leading_comments(text)
        merged = merge_reaction_comments(trailing, leading)
        for k, v in trailing.items():
            assert v in merged[_normalize_equation_key(k)]


class TestMergeReactionComments:
    def test_merge_leading_and_trailing(self):
        merged = merge_reaction_comments(
            {'A + B = C': '2023/04/18; Bates2023; KHB'},
            {'A + B = C': '==== OXIDATION BY Br ====\nSome provenance'},
        )
        assert merged['A + B = C'] == (
            '==== OXIDATION BY Br ====\nSome provenance\n2023/04/18; Bates2023; KHB'
        )

    def test_merge_disjoint_keys(self):
        merged = merge_reaction_comments(
            {'A = B :': 'x'}, {'C = D': 'y'})
        assert merged == {'A = B :': 'x', 'C = D': 'y'}

    def test_hv_stripped_from_keys(self):
        # The transformer's kpp_equation_str drops hv (not a mass species),
        # so extractor keys written `+ hv` must normalize to match: without
        # this, photolysis rows never receive their notes (Hg's 23 PHOTOL
        # rows, fullchem's photo block).
        merged = merge_reaction_comments(
            {'NO2 + hv = NO + O3': '2014/02/03; Eastham2014; SDE'},
            {'NO2 + hv = NO + O3': 'Photolysis reactions'})
        assert merged == {
            'NO2 = NO + O3':
                'Photolysis reactions\n2014/02/03; Eastham2014; SDE',
        }

    def test_coefficient_forms_normalized_to_transformer_rendering(self):
        # format_species renders '2.000O' as '2 O' and glued decimals
        # '0.9HgBrO' as '0.9 HgBrO' — extractor keys carry the raw text.
        merged = merge_reaction_comments(
            {'O2 + hv = 2.000O': 'ref'},
            {'O2 + hv = 2.000O': 'banner'})
        assert merged == {'O2 = 2 O': 'banner\nref'}
        merged = merge_reaction_comments(
            {'HgBrNO2 + hv = 0.9HgBrO + 0.1HgBr': 'ref'}, {})
        assert merged == {'HgBrNO2 = 0.9 HgBrO + 0.1 HgBr': 'ref'}

    def test_unparseable_keys_pass_through_unchanged(self):
        # Anything the term parser cannot read (WRF net-consumption
        # dialect, stray punctuation) keeps its key verbatim — safe no-op.
        merged = merge_reaction_comments({'A + B = C - D': 'x'}, {})
        assert 'A + B = C - D' in merged
        merged = merge_reaction_comments({'A = B :': 'x'}, {})
        assert merged == {'A = B :': 'x'}
