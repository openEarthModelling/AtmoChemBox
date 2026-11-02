"""End-to-end conversion of the GEOS-Chem carbon mechanism (14.8.0).

carbon.eqn is the CH4/CO budget-tracking mechanism: 15 species (10 #DEFVAR
diagnostics + 5 #DEFFIX prescribed/placeholder), 8 equations in two banner
groups (TROP CHEM / STRAT CHEM).  Two conversion contracts are pinned here:

- the 2 inline Arrhenius rows carry a trailing ``TROP`` 0/1 troposphere
  toggle — folded to 1 (SUN precedent), NEVER promoted into the equation as
  a pseudo-species;
- the 6 host-slot rows reference the HEMCO-supplied array elements
  ``k_Trop(1..3)`` / ``k_Strat(1..3)`` — converted as ``geoschem-host-rate``
  custom-rate placeholders (scenario inputs, default 0), never minting
  ``K_TROP_*`` pseudo-species.
"""
import pytest
import re
from pathlib import Path

CARBON_EQN = (Path(__file__).parent.parent / 'origin_mechanisms'
              / 'geoschem_14.8.0' / 'carbon' / 'carbon.eqn')


def _has_species(yaml_text, name):
    """Species entry present (EOL comment after the name is allowed)."""
    return re.search(rf'- name: {re.escape(name)}\s*(?:#|$)', yaml_text,
                     re.MULTILINE) is not None


@pytest.fixture(scope='module')
def carbon_yaml(tmp_path_factory):
    if not CARBON_EQN.exists():
        pytest.skip('carbon.eqn not vendored')
    from kpp_cantera_converter import convert_kpp_to_cantera
    out = tmp_path_factory.mktemp('carbon') / 'carbon.yaml'
    convert_kpp_to_cantera(str(CARBON_EQN), str(out), keep_comments=True)
    return out.read_text()


class TestCarbonSpecies:
    def test_census_20_species(self, carbon_yaml):
        # 15 declared (10 DEFVAR diagnostics + 5 DEFFIX prescribed) + the 5
        # common species the pipeline always ensures (O2/N2/H2O/M/PROD).
        assert carbon_yaml.count('- name: ') == 21  # incl. the phase 'gas'
        species_block = carbon_yaml.split('\nspecies:', 1)[-1]
        assert species_block.count('- name: ') == 20

    def test_no_pseudo_species_from_rate_symbols(self, carbon_yaml):
        # TROP (troposphere toggle) and K_TROP_*/K_STRAT_* (host array
        # elements) must stay OUT of the species list.
        for bad in ('TROP', 'K_TROP_1', 'K_TROP_2', 'K_TROP_3',
                    'K_STRAT_1', 'K_STRAT_2', 'K_STRAT_3'):
            assert not _has_species(carbon_yaml, bad), bad

    def test_deffix_species_survive(self, carbon_yaml):
        for sp in ('FixedOH', 'FixedCl', 'DummyCH4trop', 'DummyCH4strat',
                   'DummyNMVOC'):
            assert _has_species(carbon_yaml, sp), sp

    def test_defvar_diagnostics_survive(self, carbon_yaml):
        for sp in ('CH4', 'CO', 'CO2', 'PCOfromCH4', 'PCOfromNMVOC',
                   'LCH4byOH', 'LCH4byCl', 'LCH4inStrat', 'LCObyOH',
                   'LCOinStrat'):
            assert _has_species(carbon_yaml, sp), sp


class TestCarbonReactions:
    def test_census_8_reactions(self, carbon_yaml):
        assert carbon_yaml.count('- equation:') == 8

    def test_no_rate_symbol_in_any_equation(self, carbon_yaml):
        for line in carbon_yaml.splitlines():
            if line.strip().startswith('- equation:'):
                assert 'TROP' not in line, line
                assert 'K_TROP' not in line, line
                assert 'K_STRAT' not in line, line

    def test_arrhenius_rows_are_clean(self, carbon_yaml):
        # CH4 + FixedOH = LCH4byOH : 2.45d-12*EXP(-1775.0d0/TEMP)*TROP
        assert 'equation: CH4 + FixedOH => LCH4byOH' in carbon_yaml
        # CH4 + FixedCl = LCH4byCl : 9.60d-12*EXP(-1360.0d0/TEMP)*TROP
        assert 'equation: CH4 + FixedCl => LCH4byCl' in carbon_yaml

    def test_arrhenius_params(self, carbon_yaml):
        # TROP folded to 1: A and Ea are the bare JPL/Kirschke values.
        assert 'A: 2.4500e-12' in carbon_yaml
        assert 'Ea: 1775.0' in carbon_yaml
        assert 'A: 9.6000e-12' in carbon_yaml
        assert 'Ea: 1360.0' in carbon_yaml

    def test_host_slot_rows(self, carbon_yaml):
        assert carbon_yaml.count('type: geoschem-host-rate') == 6
        for slot in ('k_Trop(1)', 'k_Trop(2)', 'k_Trop(3)',
                     'k_Strat(1)', 'k_Strat(2)', 'k_Strat(3)'):
            assert f'slot: {slot}' in carbon_yaml, slot

    def test_host_slot_equations(self, carbon_yaml):
        # The dummy-trick rows keep their real stoichiometry.
        assert 'equation: DummyCH4trop => CO + PCOfromCH4' in carbon_yaml
        assert 'equation: DummyNMVOC => CO + PCOfromNMVOC' in carbon_yaml
        assert 'equation: DummyCH4strat => CO' in carbon_yaml
        assert 'equation: CH4 => LCH4inStrat' in carbon_yaml
        assert 'equation: CO => LCOinStrat' in carbon_yaml
        assert 'equation: CO + FixedOH => LCObyOH' in carbon_yaml


class TestCarbonComments:
    def test_banner_groups_in_notes(self, carbon_yaml):
        assert '==== TROP CHEM ====' in carbon_yaml
        assert '==== STRAT CHEM ====' in carbon_yaml

    def test_provenance_lines_in_notes(self, carbon_yaml):
        assert 'Rate [1/s] is from JPL 1997' in carbon_yaml
        assert 'Kirschke et al, 2013' in carbon_yaml

    def test_header_in_description(self, carbon_yaml):
        # The phrase wraps across two lines in the source header.
        assert 'chemistry mechanism' in carbon_yaml
