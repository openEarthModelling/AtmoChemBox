"""End-to-end conversion of the vendored GEOS-Chem Hg mechanism (14.8.0).

Census ground truth: ``KPP/Hg/gckpp_Rates.F90`` at tag 14.8.0 — RCONST(1..36)
gas rows, RCONST(37..71) the 35 heterogeneous rows (the Inorg block has NO
``HgCl2`` twin — upstream ships 18 Org + 17 Inorg), RCONST(72..94) the 23
photolysis rows (PHOTOL 4-14, 15-21, 23-27; ``{HgCl2 + hv ... PHOTOL(5);}``
is commented out upstream).  27 #DEFVAR + 11 #DEFFIX species + the pipeline's
unconditional O2/N2/H2O/M/PROD + the gas phase entry = 44 ``- name:`` lines.
"""

from pathlib import Path
import re

import pytest

from kpp_cantera_converter import convert_kpp_to_cantera

HG_EQN = (Path(__file__).parent.parent
          / "origin_mechanisms" / "geoschem_14.8.0" / "Hg" / "Hg.eqn")


@pytest.fixture(scope="module")
def hg_text(tmp_path_factory):
    if not HG_EQN.exists():
        pytest.skip("vendored Hg.eqn not available")
    out = tmp_path_factory.mktemp("hg") / "hg.yaml"
    convert_kpp_to_cantera(str(HG_EQN), str(out), keep_comments=True)
    return out.read_text()


def _has_species(text: str, name: str) -> bool:
    # species entries carry trailing EOL comments after the name
    return re.search(rf'^\s+- name: {name}\s*(?:#|$)', text, re.M) is not None


class TestHgCensus:
    def test_reaction_census(self, hg_text):
        equations = re.findall(r'^\s+- equation: ', hg_text, re.M)
        assert len(equations) == 94

    def test_type_census(self, hg_text):
        types = re.findall(r'^\s+type: (\S+)', hg_text, re.M)
        counts = {}
        for t in types:
            counts[t] = counts.get(t, 0) + 1
        # 36 gas rows: 5 NUMDEN-folded three-body + 16 plain/GCARR Arrhenius
        # + 15 GCJPLPR_abab; 35 cloud rows; the 23 photo rows carry their
        # type inside the flow-style rate-constant map, not a type: key.
        assert counts == {"three-body": 5, "arrhenius": 16,
                          "gc-troe-branch": 15, "gc-het-hg": 35}

    def test_photo_rows(self, hg_text):
        n = len(re.findall(r'^\s+photolysis-index: \d+$', hg_text, re.M))
        assert n == 23
        # host-supplied J placeholders: A=0 arrhenius + the PHOTOL channel
        # (note: the merge layer strips hv from comment keys, so photo rows
        # receive their notes — 'Photolysis reactions', '==== Br ====' ...)
        assert re.search(
            r'equation: NO2 => NO \+ O3\n'
            r'\s+note: Photolysis reactions\n'
            r'\s+order: 1\n'
            r'\s+rate-constant: \{type: arrhenius, A: 0\.0000e\+00, '
            r'b: 0\.0, Ea: 0\.0\}\n'
            r'\s+photolysis-index: 25', hg_text)

    def test_species_census(self, hg_text):
        names = re.findall(r'^\s+- name: ', hg_text, re.M)
        assert len(names) == 44  # 27 DEFVAR + 11 DEFFIX + 5 baseline + phase
        for s in ("Hg0", "HgBrNO2", "Hg2ORGP", "Hg2ClP", "Br", "CH4"):
            assert _has_species(hg_text, s), s

    def test_no_pseudo_species(self, hg_text):
        for bad in ("NUMDEN", "TROP", "PHOTOL", "State_Het", "SR_MW",
                    "ind_Hg", "hv"):
            assert not re.search(
                rf'^\s+- name: \S*{re.escape(bad)}', hg_text, re.M), bad


class TestHgHetRows:
    def test_org_row_shape(self, hg_text):
        # single-line note stays plain (block scalar only for multi-line)
        m = re.search(
            r'^\s+- equation: HgBrNO2 => Hg2ORGP\n'
            r'\s+note: ==== In liquid clouds ====\n'
            r'\s+order: 1\n'
            r'\s+type: gc-het-hg\n'
            r'\s+het-params:\n'
            r'\s+function: Het_HgIIP_Org\n'
            r'\s+product: organic\n'
            r'\s+gamma: 0\.1\n'
            r'\s+mw: 200\.59\n'
            r'\s+mw-species: HgBrNO2\s*$',
            hg_text, re.M)
        assert m is not None

    def test_inorg_row_shape(self, hg_text):
        m = re.search(
            r'^\s+- equation: HgBrNO2 => Hg2ClP\n.*?'
            r'\s+type: gc-het-hg\n'
            r'\s+het-params:\n'
            r'\s+function: Het_HgIIP_Inorg\n'
            r'\s+product: inorganic\n'
            r'\s+gamma: 0\.1\n'
            r'\s+mw: 200\.59\n'
            r'\s+mw-species: HgBrNO2\s*$',
            hg_text, re.M | re.S)
        assert m is not None

    def test_every_het_reactant_resolved(self, hg_text):
        species = ["HgBrNO2", "HgBrHO2", "HgBrOH", "HgBrBrO", "HgBrClO",
                   "HgBr2", "HgClNO2", "HgClHO2", "HgClOH", "HgClBrO",
                   "HgClClO", "HgClBr", "HgCl2", "HgOHNO2", "HgOHHO2",
                   "HgOHOH", "HgOHBrO", "HgOHClO"]
        for s in species:
            assert re.search(
                rf'^\s+mw-species: {s}$', hg_text, re.M), s
        assert len(re.findall(r'^\s+mw: 200\.59$', hg_text, re.M)) == 35

    def test_hetstate_header_is_hg_specific(self, hg_text):
        head = hg_text.split("species:")[0]
        assert "fracOrgAer" in head
        assert "cloudBox" in head
        # the fullchem uptake-field appendix must NOT be appended
        assert "Area_SSA" not in head
        assert "pHSSA" not in head


class TestHgGasRows:
    def test_three_body_numden_fold(self, hg_text):
        m = re.search(
            r'^\s+- equation: Hg0 \+ Br \+ M => HgBr \+ M\n'
            r'.*?\s+type: three-body\n'
            r'\s+rate-constant:\n'
            r'\s+A: 5\.9129e-28\n'
            r'\s+b: -1\.86\n'
            r'\s+Ea: 0\.0',
            hg_text, re.M | re.S)
        assert m is not None

    def test_gcjplpr_rows(self, hg_text):
        m = re.search(
            r'^\s+- equation: HgBr \+ NO2 => HgBrNO2\n.*?'
            r'\s+type: gc-troe-branch',
            hg_text, re.M | re.S)
        assert m is not None

    def test_plain_arrhenius(self, hg_text):
        m = re.search(
            r'^\s+- equation: HgBr \+ Br => Hg0 \+\s*HgBr2|'
            r'^\s+- equation: HgBr \+ Br => HgBr2\n',
            hg_text, re.M)
        assert m is not None


class TestHgComments:
    def test_banners_and_provenance_in_notes(self, hg_text):
        for banner in ("==== OXIDATION BY Br ====",
                       "==== OXIDATION BY Cl ====",
                       "==== OXIDATION BY OH ====",
                       "==== In liquid clouds ====",
                       "==== Br ====", "==== Cl ====", "==== OH ====",
                       "==== ORG ===="):
            assert banner in hg_text, banner

    def test_photolysis_heading_not_stamped_with_cloud_banner(self, hg_text):
        m = re.search(
            r'^\s+- equation: NO2 => NO \+ O3\n'
            r'\s+note: Photolysis reactions\n', hg_text, re.M)
        assert m is not None
        # the section's {Br}/{Cl}/{OH} banner rows carry their own banner
        assert re.search(
            r'^\s+- equation: HgBr => Hg0 \+ Br\n'
            r'\s+note: ==== Br ====\n', hg_text, re.M)

    def test_header_description(self, hg_text):
        head = hg_text.split("species:")[0]
        assert "Hg.eqn" in head
        assert "KPP Hg chemistry file" in head

    def test_prescribed_species_banner(self, hg_text):
        # EOL comment: two spaces before the # (yaml_add_eol_comment)
        m = re.search(r'^\s+- name: Br\s+# \[PRESCRIBED CONCS FROM HEMCO\]',
                      hg_text, re.M)
        assert m is not None

    def test_commented_out_hgcl2_photolysis_absent(self, hg_text):
        assert "HgCl2 + hv" not in hg_text
        assert "equation: HgCl2 => Hg0 + 2 Cl" not in hg_text
