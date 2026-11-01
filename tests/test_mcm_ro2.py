"""MCM RO2 extraction: the peroxy-radical sum logic as pure functions.

Extracted from KPPtoCanteraDictTransformer (methods _load_ro2_species /
_extract_ro2_from_string / _build_ro2_map), which had no direct test
coverage -- only indirect exercise via full MCM mechanism conversions.
"""

from kpp_cantera_converter.parsers.mcm_ro2 import (
    build_ro2_efficiencies,
    extract_ro2_from_fortran,
)

SIMPLE = """
RO2 = ind_CH3O2 + ind_C2H5O2 + ind_CH3CO3
"""

CONTINUED = """
RO2 = ind_CH3O2 + ind_C2H5O2 + &
      ind_CH3CO3 + ind_IC3H7O2
"""

COMMENTED = """
RO2 = ind_CH3O2 + ! first member
      ind_CH3O2NIT
"""
# A trailing !-comment ends the statement line; only an '&' continues it
# (real MCM definitions use & continuations), so the second member is NOT
# part of the definition.


class TestExtractRO2FromFortran:
    def test_simple_sum(self):
        assert extract_ro2_from_fortran(SIMPLE) == {"CH3O2", "C2H5O2", "CH3CO3"}

    def test_ampersand_continuation(self):
        assert extract_ro2_from_fortran(CONTINUED) == {
            "CH3O2", "C2H5O2", "CH3CO3", "IC3H7O2"}

    def test_fortran_trailing_comment_stripped(self):
        assert extract_ro2_from_fortran(COMMENTED) == {"CH3O2"}

    def test_no_ro2_definition_gives_empty_set(self):
        assert extract_ro2_from_fortran("K1 = 2.0d-12\n") == set()

    def test_lowercase_ind_prefix_matches_case_preserved(self):
        # IGNORECASE matches the prefix; the captured name keeps its case
        assert extract_ro2_from_fortran("RO2 = ind_ch3o2\n") == {"ch3o2"}


class TestBuildRO2Efficiencies:
    def test_members_one_others_zero(self):
        effs = build_ro2_efficiencies(["A", "B", "C"], {"A", "C"})
        assert effs == {"A": 1.0, "B": 0.0, "C": 1.0}

    def test_third_body_m_excluded(self):
        effs = build_ro2_efficiencies(["A", "M"], {"A"})
        assert effs == {"A": 1.0}

    def test_empty_ro2_set_gives_empty_map(self):
        # mirrors the transformer: no RO2 definition -> no efficiency map
        assert build_ro2_efficiencies(["A", "B"], set()) == {}
