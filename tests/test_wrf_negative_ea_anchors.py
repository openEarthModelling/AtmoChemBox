"""Anchor pins for negative-activation-energy rows (closes docs/summary.md §7 flag ②).

Negative Ea is NOT a typo or a dialect misread: these are literature values
with genuinely negative apparent activation energies (radical recombination
and water-complex channels — cold temperatures stabilize the pre-equilibrium
adduct, so the overall rate rises as T falls). Anchors verified against the
published sources:

  IUPAC             HO2+HO2+H2O  3.08e-34·exp(2800/T) + 2.66e-54·[M]·exp(3180/T)
  CB05 doc (2005)   R81 HCO3+HO2 5.6e-15·exp(2300/T);  R91 C2O3+HO2 4.3e-13·exp(1040/T)
  Stockwell (1990)  RADM2 HO2+ACO3 7.7e-14·exp(1300/T)
  Jayne et al 1997  SO3+2H2O 3.9e-41·exp(6830.6/T)  (citation rides the source row)

The WRF files write these as ARR2/ARR3(A, -B) (WRF dialect k = A·exp(-B/T)) or
as inline EXP(B/TEMP). A stock-dialect reading (k = A·exp(+B/T)) would invert
every one of them and contradict the published values — cbm4's whole-file
stock flip (Batch6) is the opposite case and must stay the only flip.

These pins guard the signs: any future dialect-detector change that flips
them fails here.
"""

import pytest

from kpp_cantera_converter.wrf_preprocess import wrf_preprocess


@pytest.fixture(autouse=True)
def _reset_wrf_flag():
    from kpp_cantera_converter import wrf_preprocess as wp

    wp._wrf_active = False
    yield
    wp._wrf_active = False


def _convert(tmp_path, snippet):
    from pathlib import Path

    from lark import Lark
    from kpp_cantera_converter.kpp_aggregator import aggregate_kpp_files
    from kpp_cantera_converter.transformer import KPPtoCanteraDictTransformer
    from kpp_cantera_converter.writer import CanteraYamlWriter

    defn = tmp_path / "neg_ea.def"
    defn.write_text(snippet)
    content, _, _ = aggregate_kpp_files(str(defn))
    content = wrf_preprocess(content)
    grammar_path = Path(__file__).resolve().parents[1] / "kpp_cantera_converter" / "KPP.lark"
    parser = Lark(grammar_path.read_text(), parser="lalr", start="program")
    tree = parser.parse(content)
    transformer = KPPtoCanteraDictTransformer(root_dir=str(tmp_path))
    cantera_dict = transformer.process(tree)
    return cantera_dict, CanteraYamlWriter().to_yaml(cantera_dict)


def _eas(reactions, needle):
    """Ea of every arrhenius/three-body channel whose equation mentions needle."""
    out = []
    for r in reactions:
        if needle in r["equation"]:
            rc = r.get("rate-constant", r)
            ea = rc.get("Ea", rc.get("activation-energy"))
            if ea is not None:
                out.append(float(ea))
    return out


class TestNegativeEaAnchors:
    def test_cb05_hco3_ho2_jaynee_free_anchor(self, tmp_path):
        """cb05 R81: ARR2(5.6D-15, -2300) = CB05 doc 5.6e-15·exp(2300/T)."""
        snippet = (
            "#ATOMS\nC; H; O;\n#SPECIES\nHCO3; HO2; MEPX;\n#EQUATIONS\n"
            "< R81> HCO3 + HO2 = MEPX : ARR2(5.6D-15, -2300.0_dp, TEMP) ;\n"
        )
        d, _ = _convert(tmp_path, snippet)
        eas = _eas(d["reactions"], "HCO3")
        assert eas == [-2300.0]
        rx = d["reactions"][0]["rate-constant"]
        assert float(rx["A"]) == pytest.approx(5.6e-15)

    def test_radm2_ho2_ho2_h2o_iupac_channels(self, tmp_path):
        """radm2 {34:013}: the two IUPAC water-channel terms keep exp(+2800/T)
        and exp(+3180/T) — negative Ea on BOTH channels after the C_M split."""
        snippet = (
            "#ATOMS\nH; O;\n#SPECIES\nHO2; H2O; H2O2; M;\n#EQUATIONS\n"
            "{ 34:013 } HO2+HO2+H2O=H2O2 : (3.08D-34* EXP(2800._dp/TEMP)"
            "+ 2.66D-54* C_M *EXP(3180._dp/TEMP)) ;\n"
        )
        d, _ = _convert(tmp_path, snippet)
        eas = sorted(_eas(d["reactions"], "H2O2"))
        assert -2800.0 in eas and -3180.0 in eas

    def test_crimech_so3_hydration_jayne_anchor(self, tmp_path):
        """crimech {134:039}: ARR2(3.9d-41, -6830.6) carries its own citation in
        the source (`{Jayne et al (1997) rate}`) — the deepest negative Ea in
        the whole fleet is a deliberate literature fit."""
        snippet = (
            "#ATOMS\nS; H; O;\n#SPECIES\nSO3; H2O; H2SO4;\n#EQUATIONS\n"
            "{134:039} SO3 + H2O + H2O = H2SO4 :	 ARR2(3.9d-41,-6830.6_dp,TEMP) ;"
            "			{Jayne et al (1997) rate}\n"
        )
        d, _ = _convert(tmp_path, snippet)
        eas = _eas(d["reactions"], "SO3")
        assert eas == [-6830.6]
        rx = d["reactions"][0]["rate-constant"]
        assert float(rx["A"]) == pytest.approx(3.9e-41)

    def test_positive_ea_sibling_unchanged(self, tmp_path):
        """Guard the guard: an ordinary positive-Ea WRF-dialect row stays
        positive (this is what a wrong whole-fleet flip would break)."""
        snippet = (
            "#ATOMS\nH; O;\n#SPECIES\nOH; O3; HO2;\n#EQUATIONS\n"
            "{048:010} HO2+O3=OH{+O2+O2} : ARR2(1.0e-14_dp, 490.0_dp, TEMP) ;\n"
        )
        d, _ = _convert(tmp_path, snippet)
        eas = _eas(d["reactions"], "HO2")
        assert eas == [490.0]
