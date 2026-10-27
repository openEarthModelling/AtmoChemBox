"""Batch8 AIR dereference: the fixed-air species M becomes real carriers.

WRF writes its bath species literally as ``M`` (aliased from ``C_M``/``cair``),
which the Batch1-7 pipeline renamed to a carrier species ``AIR``. Batch8
deletes AIR entirely:

  * M-annotated/folded rows  → real ``O2``/``N2`` reactants (fold stripped, or
    the rate divided by the standard O2 fraction when the source omits it)
  * bath rows (plain ``M``)  → native three-body ``+ M`` tokens with standard
    carrier efficiencies {N2: 1, O2: 1, H2O: 1}, default 0
  * product ``M{2O2}``/``0.21 M``/bare sink ``M`` → ``2 O2``/``O2``/``PROD``
  * the ``M`` species is dropped from the species list

Numerics are preserved against the WRF integrator (rate_WRF = k*prod[M_tokens]
with every depth-0 C_M an extra [M]): carrier rows trade the fold for real
[O2]/[N2] mass action; bath rows trade the [M] mass-action token for [M]_eff.
The one systematic deviation: runtime X_O2 = 0.209 vs the standard 0.20946
(~0.2% on carrier rows) — pre-registered in the Batch8 shift audit.
"""

from pathlib import Path

import pytest

from kpp_cantera_converter.wrf_preprocess import wrf_preprocess

O2 = 0.20946


@pytest.fixture(autouse=True)
def _reset_wrf_flag():
    from kpp_cantera_converter import wrf_preprocess as wp

    wp._wrf_active = False
    yield
    wp._wrf_active = False


# --- text-level: single statements through wrf_preprocess ---------------------


class TestTextRewrites:
    def test_racm_no_fold_annotated_row_divides_by_o2_fraction(self):
        """racm {024:001}: the {O2} annotation marks the M token as [O2] but the
        rate carries no 0.20946 fold (WRF-as-run is [M]^2*k); the fold is
        recovered by dividing the leading constant, and the remaining C_M is
        synthesized as the third-body `+ M` by the cm-quadratic pass."""
        out = wrf_preprocess(
            "{024:001} O3P+M{O2}=O3 : (C_M *6.00D-34*(TEMP/300.0_dp)**(-2.3)) ;\n")
        assert "O3P+O2 + M=O3" in out
        assert "{O2}" not in out and "C_M" not in out
        assert "(2.86451e-33*(TEMP/300.0)**(-2.3))" in out

    def test_folded_annotated_row_strips_fold(self):
        """radm2/mozart {22:001}-style: fold present -> strip it, keep the rate.
        (A `_dp` literal stands in for the rest of the file to trip the
        WRF-dialect gate.)"""
        out = wrf_preprocess(
            "{ 22:001 } O3P+M{=O2}=O3 : .20946e0*(C_M *6.00D-34*(TEMP/300.0_dp)**(-2.3)) ;\n")
        assert "O3P+O2 + M=O3" in out
        assert "0.20946" not in out and "C_M" not in out
        assert "(6.00e-34*(TEMP/300.0)**(-2.3))" in out

    def test_cbmz_arr3ms_plus_brace(self):
        out = wrf_preprocess(
            "{023:003} O3P+M{+O2} = O3 : .21*ARR3MS(6.0D-34,2.3_dp,TEMP,C_M) ;\n")
        assert "O3P+O2 + M= O3" in out
        assert "0.21*" not in out and "ARR3MS" not in out and "C_M" not in out
        assert "ARR(6.0e-34, 0.0, -2.3, TEMP)" in out

    def test_bare_m_with_single_o2_fold(self):
        out = wrf_preprocess(
            "{027:004} O1D + M = O3P{+O2} : .20946*ARR2( 3.20D-11 , -70.0_dp, TEMP ) ;\n")
        assert "O1D + O2 = O3P" in out
        assert "0.20946" not in out
        assert "ARR2( 3.20e-11 , -70.0, TEMP )" in out

    def test_bare_m_with_single_n2_fold(self):
        out = wrf_preprocess(
            "{026:003} O1D + M = O3{+O2} : .78084*ARR2(1.8D-11,-110._dp, TEMP);\n")
        assert "O1D + N2 = O3" in out
        assert "ARR2(1.8e-11,-110, TEMP)" in out

    def test_mixed_sum_quench_row_keeps_bath_m(self):
        """Two folded channels (.79 N2 + .21 O2) sum to a bath quench: M stays."""
        out = wrf_preprocess(
            "{ 41:003 } O1D+M{=O2,N2}=O{+O2,N2} : "
            ".79_dp*ARR2(2.1e-11_dp, -115.0_dp, TEMP) + .21_dp*ARR2(3.2e-11_dp, -70.0_dp, TEMP);\n")
        assert "O1D+M=O" in out
        assert "O1D+O2" not in out and "O1D+N2" not in out

    def test_h2_and_air_annotations_are_bath(self):
        out = wrf_preprocess(
            "{056:033} HO+M{=H2}=H2O+HO2 : (5.31D-7*ARR2( 5.50D-12 , 2000.0_dp, TEMP )) ;\n"
            "{20} O1D + M {AIR} = O3P : ARR(2.09D-11,-95.0_dp,0.0_dp,TEMP) ;\n")
        assert "HO+M=H2O+HO2" in out  # M untouched (bath)
        assert "O1D + M = O3P" in out

    def test_product_two_o2_recovery(self):
        out = wrf_preprocess(
            "{025:002} O3P+O3=M {2O2} : ARR2( 8.00D-12 , 2060.0_dp, TEMP) ;\n")
        assert "O3P+O3= 2 O2" in out or "O3P+O3=2 O2" in out

    def test_product_o2_plus_weighted_product(self):
        out = wrf_preprocess(
            "{235:212} XO2+XO2=M{O2} : ARR2( 7.13D-17 , -2950.0_dp, TEMP ) ;\n"
            "< R58>  XO2  + XO2         = 0.21 M                   : 6.8D-14;\n")
        assert "XO2+XO2= O2" in out or "XO2+XO2=O2" in out
        assert "= O2" in out
        assert "0.21 M" not in out and "= M" not in out

    def test_product_mixed_o2_n2(self):
        out = wrf_preprocess(
            "{ 55:017 } N2O+O1D_CB4=M{=O2+N2} : 4.9e-11_dp ;\n")
        assert "N2O+O1D_CB4= N2 + O2" in out or "N2O+O1D_CB4=N2 + O2" in out

    def test_product_bare_m_sink_becomes_prod(self):
        out = wrf_preprocess(
            "{195:155 } NH3+OH=M : ARR2(1.7e-12_dp, 710._dp, TEMP) ;\n")
        assert "NH3+OH=PROD" in out

    def test_photolysis_o2_reactant_strips_fold(self):
        out = wrf_preprocess(
            "{001:J01} M{=O2}+hv=O+O : .20946_dp*j(Pj_o2) ;\n")
        assert "O2 + hv=O+O" in out or "O2+hv=O+O" in out
        assert "0.20946" not in out

    def test_photolysis_min_cap_scales_cap(self):
        """nmhc9 {4}: rate = min(1e-11, .20946*J)*[M] -> J_eff = min(cap/0.20946, J)."""
        out = wrf_preprocess(
            "{4} M {=O2} + hv = 2 O3 : min(1.D-11,.20946_dp*j(Pj_O2));\n")
        assert "O2 + hv = 2 O3" in out
        import re
        m = re.search(r"wrfphotcap\(\s*([0-9.e+-]+)\s*,\s*([0-9.e+-]+)\s*,\s*(\w+)\s*\)", out)
        assert m, out
        assert float(m.group(1)) == pytest.approx(1.0e-11 / O2)
        assert float(m.group(2)) == pytest.approx(1.0)
        assert m.group(3) == "Pj_O2"

    def test_cb05_r2_brace_mines_o2_and_single_m(self):
        out = wrf_preprocess(
            "<  R2>  O   {+ O2    + M}  = O3       {+ M}           : "
            "0.21*C_M*C_M*ARR(6.0D-34, 0.0_dp, -2.4_dp, TEMP);\n")
        assert "O + O2 + M= O3" in out
        assert "0.21*" not in out
        # one C_M consumed by the O2 carrier, the other synthesized into + M
        # by cm-quadratic, whose C_M strip leaves a clean folded-arg ARR call
        assert "ARR(6.0e-34, 0.0, -2.4, TEMP)" in out
        assert "C_M" not in out

    def test_cb05_r22_weighted_brace(self):
        out = wrf_preprocess(
            "< R22>  NO   + NO {+0.21M} = 2 NO2                    : "
            "ARR2(3.3D-39, -530.0_dp, TEMP)*0.21*C_M; \n")
        assert "{+0.21M}" not in out
        assert "NO   + NO + O2= 2 NO2" in out
        assert "0.21" not in out
        assert "C_M" not in out
        assert "ARR2(3.3e-39, -530.0, TEMP)" in out

    def test_saprc99_o2_air_annotation(self):
        out = wrf_preprocess(
            "{2} O3P + M {O2+air} = O3 : "
            "0.20946e0*C_M*ARR(5.68D-34,0.0_dp,-2.80_dp,TEMP) ;\n")
        # the C_M is a second air factor: real O2 carrier + synthesized M
        assert "O3P + O2 + M= O3" in out
        assert "ARR(5.68e-34,0.0,-2.80,TEMP)" in out
        assert "0.20946" not in out

    def test_cbmz_weighted_glued_product_with_two_o2_brace(self):
        """cbmz {024:004} writes the weighted carrier product GLUED and twice
        the O2 fold: ``=0.42M {2O2}``. The `{2O2}` annotation is authoritative
        (0.42 = 2 x 0.21); consuming only the M half would leave ``0.422 O2``.
        Must become a plain ``2 O2`` product."""
        out = wrf_preprocess(
            "{024:004} O3P + O3 =0.42M {2O2} 			: ARR3(8.0D-12, 2060._dp, TEMP) ;\n")
        assert "O3P + O3 = 2 O2" in out
        assert "M" not in out.split(":")[0] and "0.42" not in out

    def test_cbmz_glued_weighted_product_m(self):
        """cbmz {039:019}: ``H2O +0.21M`` glued — the weighted-product rule
        required a space, so the M survived as a product on an M-less row (the
        loader-breaking shape). Same fold value as the spaced form -> O2."""
        out = wrf_preprocess(
            "{039:019} OH + HO2 = H2O +0.21M			: ARR3(4.8D-11, -250._dp, TEMP) ;\n")
        assert "OH + HO2 = H2O + O2" in out
        assert "M" not in out.split(":")[0]

    def test_inert_self_rows_dropped(self):
        """``HCl = HCl : 1.0`` (cbmz/crimech) and ``R2O2 + R2O2 = R2O2 +
        R2O2 : 0.0_dp`` (saprc99) are placeholder no-ops for the KPP system —
        exact zeros in the ODE. Under Batch8 semantics they degenerate to
        unloadable/meaningless ``M => M`` rows, so they are dropped."""
        out = wrf_preprocess("{124:104} HCl = HCl					: 1.0_dp ; \n")
        assert "HCl" not in out
        out = wrf_preprocess("{61} R2O2 + R2O2 = R2O2 + R2O2 : 0.0_dp ; \n")
        assert "R2O2" not in out

    def test_catalytic_row_survives_self_drop(self):
        """saprc99 {57}: HO2 is catalytic but the row has real chemistry
        (R2O2 loss) — the writer's catalytic workaround keeps it."""
        row = "{57} R2O2 + HO2 = HO2 : 1.0_dp*ARR(1.90D-13,-1300.0_dp,0.0_dp,TEMP) ;\n"
        out = wrf_preprocess(row)
        assert "R2O2" in out and "HO2" in out

    def test_geoschem_input_untouched(self):
        geos = "{ 1} NO2 + hv = NO + O3P : PHOTOL(JNO2);\n"
        assert wrf_preprocess(geos) == geos


# --- end-to-end: full pipeline ------------------------------------------------

RACM_SNIPPET = """
#ATOMS
O; N; C; H;
#SPECIES
O3P; O3; O1D; N2; O2; NO; NO2; HO; HO2; H2O; XO2; ADDT; TOLP; CSL; M;
#EQUATIONS
{024:001} O3P+M{O2}=O3 : (C_M *6.00D-34*(TEMP/300.0_dp)**(-2.3)) ;
{025:002} O3P+O3=M {2O2} : ARR2( 8.00D-12 , 2060.0_dp, TEMP) ;
{026:003} O1D + M = O3{+O2} : .78084*ARR2(1.8D-11,-110._dp, TEMP);
{027:004} O1D + M = O3P{+O2} : .20946*ARR2( 3.20D-11 , -70.0_dp, TEMP ) ;
{050:027} NO+NO+M{O2}=NO2+NO2 : (.20946e0*ARR2( 3.30D-39 , -530.0_dp, TEMP )) ;
{056:033} HO+M{=H2}=H2O+HO2 : (5.31D-7*ARR2( 5.50D-12 , 2000.0_dp, TEMP )) ;
{119:096} ADDT+M {O2}=0.98 TOLP+0.02 CSL+0.02 HO2 : (.20946e0*ARR2( 1.66D-17 , -1044.0_dp, TEMP )) ;
{235:212} XO2+XO2=M{O2} : ARR2( 7.13D-17 , -2950.0_dp, TEMP ) ;
"""

MOZART_SNIPPET = """
#ATOMS
O; N; C; H;
#SPECIES
O; O3; O1D_CB4; O2; N2; N2O; N2O5; HNO3; EO; GLYALD; HO2; NH3; OH; M;
#EQUATIONS
{001:J01} M{=O2}+hv=O+O 		: .20946_dp*j(Pj_o2) ;
{ 39:001 } O+M{=O2}=O3 : 0.20946*(C_M *6.00e-34_dp*(TEMP/300._dp)**(-2.3_dp)) ;
{ 40:002 } O+O3=M{=O2+O2} : ARR2(8.0e-12_dp, 2060.0_dp, TEMP);
{ 41:003 } O1D_CB4+M{=O2,N2}=O{+O2,N2} : .79_dp*ARR2(2.1e-11_dp, -115.0_dp, TEMP) + .21_dp*ARR2(3.2e-11_dp, -70.0_dp, TEMP);
{ 55:017 } N2O+O1D_CB4=M{=O2+N2} : 4.9e-11_dp ;
{ 69:031 } N2O5+M=2.00 HNO3{+M} : usr16( rh, temp ) ;
{ 87:048 } EO+M{=O2}=GLYALD+HO2 : 1e-14_dp ;
{195:155 } NH3+OH=M : ARR2(1.7e-12_dp, 710._dp, TEMP) ;
"""

CB05_SNIPPET = """
#ATOMS
O; N; C; H;
#SPECIES
o; o3; o1d; no; no2; xo2; M;
#EQUATIONS
<  R2>  O   {+ O2    + M}  = O3       {+ M}           : 0.21*C_M*C_M*ARR(6.0D-34, 0.0_dp, -2.4_dp, TEMP);
< R10>  O1D  + M           = O         + M            : ARR2(2.1D-11, -102.0_dp, TEMP);
< R22>  NO   + NO {+0.21M} = 2 NO2                    : ARR2(3.3D-39, -530.0_dp, TEMP)*0.21*C_M;
< R58>  XO2  + XO2         = 0.21 M                   : 6.8D-14;
"""

CBMZ_SNIPPET = """
#ATOMS
O; N; C; H; Cl;
#SPECIES
O1D; O3P; O3; OH; HO2; H2O; HCl; M;
#EQUATIONS
{021:001} O1D+M=O3P : .79* ARR3(1.8D-11, -110.0_dp, TEMP) + .21* ARR3(3.2D-11, -70.0_dp, TEMP) ;
{023:003} O3P+M{+O2} = O3 : .21*ARR3MS(6.0D-34,2.3_dp,TEMP,C_M) ;
{024:004} O3P+O3 =0.42M {2O2} 			: ARR3(8.0D-12, 2060._dp, TEMP) ;
{032:012} OH+M = HO2+H2O			 : 5.8D-7*ARR3(5.5D-12, 2000._dp, TEMP) ;
{039:019} OH+HO2 =H2O +0.21M			: ARR3(4.8D-11, -250._dp, TEMP) ;
{124:104} HCl = HCl					: 1.0 ;
"""

T1_SNIPPET = """
#ATOMS
O; N; C; H;
#SPECIES
O; O2; O3; MBONO3O2; HO2; PROD; M;
#EQUATIONS
{71:7656} O+O+M=O2+M : usr_O_O_M( temp );
{243:8186} MBONO3O2+HO2=M : ARR2(4.300000e-13_dp, -1040.00_dp, TEMP) ;
"""


def _convert(tmp_path, snippet):
    from lark import Lark
    from kpp_cantera_converter.kpp_aggregator import aggregate_kpp_files
    from kpp_cantera_converter.transformer import KPPtoCanteraDictTransformer
    from kpp_cantera_converter.writer import CanteraYamlWriter

    defn = tmp_path / "air_deref.def"
    defn.write_text(snippet)
    content, _, _ = aggregate_kpp_files(str(defn))
    content = wrf_preprocess(content)
    grammar_path = Path(__file__).resolve().parents[1] / "kpp_cantera_converter" / "KPP.lark"
    tree = Lark(grammar_path.read_text(), parser="lalr", start="program").parse(content)
    cantera_dict = KPPtoCanteraDictTransformer(root_dir=str(tmp_path)).process(tree)
    yaml_str = CanteraYamlWriter().to_yaml(cantera_dict)
    return cantera_dict, yaml_str


def _find(cantera_dict, equation):
    for r in cantera_dict["reactions"]:
        if r.get("equation") == equation:
            return r
    raise AssertionError(f"no reaction {equation!r}; have " +
                         ", ".join(repr(r.get("equation")) for r in cantera_dict["reactions"]))


def _loader_unsafe(cantera_dict):
    """Mimic ChemMechSim's equation parser: M is stripped from both sides only
    when it appears as a reactant; every remaining token must be a declared
    species. Returns the offending equation strings."""
    import re as _re

    names = {s["name"] if isinstance(s, dict) else str(s) for s in cantera_dict["species"]}
    bad = []
    for r in cantera_dict["reactions"]:
        sides = _re.split(r"\s*(?:<=>|=>)\s*", r["equation"])
        terms = []
        for side in sides:
            d = {}
            for t in side.split(" + "):
                m = _re.fullmatch(r"(?:(\d+(?:\.\d+)?) )?(\S+)", t.strip())
                if m is None:
                    d[f"<unparsed {t}>"] = 1.0
                    continue
                d[m.group(2)] = float(m.group(1) or 1)
            terms.append(d)
        lhs, rhs = terms
        if "M" in lhs:                      # third-body slot: loader drops M
            lhs.pop("M")
            rhs.pop("M", None)
        unknown = (set(lhs) | set(rhs)) - names
        if unknown:
            bad.append(f"{r['equation']} -> {sorted(unknown)}")
    return bad


class TestRacmFamily:
    def test_o3_formation_three_body_with_o2(self, tmp_path):
        d, _ = _convert(tmp_path, RACM_SNIPPET)
        rxn = _find(d, "O3P + O2 + M => O3 + M")
        rc = rxn["rate-constant"]
        assert rc["type"] == "three-body"
        # fold stripped (not divided): k = 6e-34*(300/T)^2.3 * [O3P][O2][M]
        assert rc["A"] == pytest.approx(6.0e-34 * 300.0 ** 2.3)
        assert rc["b"] == pytest.approx(-2.3)
        assert rc["efficiencies"] == {"N2": 1.0, "O2": 1.0, "H2O": 1.0}
        assert rc["default-efficiency"] == 0.0
        assert rxn["id"] == "R024"

    def test_o3_destruction_recovers_two_o2(self, tmp_path):
        d, _ = _convert(tmp_path, RACM_SNIPPET)
        rxn = _find(d, "O3P + O3 => 2 O2")
        rc = rxn["rate-constant"]
        assert rc["type"] == "arrhenius"
        assert rc["A"] == pytest.approx(8.0e-12)
        assert rc["Ea"] == pytest.approx(2060.0)

    def test_o1d_quench_n2_and_o2_channels(self, tmp_path):
        d, _ = _convert(tmp_path, RACM_SNIPPET)
        n2 = _find(d, "O1D + N2 => O3")
        assert n2["rate-constant"]["A"] == pytest.approx(1.8e-11)
        assert n2["rate-constant"]["Ea"] == pytest.approx(-110.0)
        o2 = _find(d, "O1D + O2 => O3P")
        assert o2["rate-constant"]["A"] == pytest.approx(3.2e-11)
        assert o2["rate-constant"]["Ea"] == pytest.approx(-70.0)

    def test_no_oxidation_uses_real_o2(self, tmp_path):
        d, _ = _convert(tmp_path, RACM_SNIPPET)
        rxn = _find(d, "2 NO + O2 => 2 NO2")
        rc = rxn["rate-constant"]
        assert rc["type"] == "arrhenius"
        assert rc["A"] == pytest.approx(3.3e-39)
        assert rc["Ea"] == pytest.approx(-530.0)

    def test_h2_annotated_bath_row_is_three_body_with_folded_a(self, tmp_path):
        d, _ = _convert(tmp_path, RACM_SNIPPET)
        rxn = _find(d, "HO + M => H2O + HO2 + M")
        rc = rxn["rate-constant"]
        assert rc["type"] == "three-body"
        assert rc["A"] == pytest.approx(5.31e-7 * 5.5e-12)
        assert rc["Ea"] == pytest.approx(2000.0)

    def test_addt_o2_carrier_unfolded(self, tmp_path):
        d, _ = _convert(tmp_path, RACM_SNIPPET)
        rxn = _find(d, "ADDT + O2 => 0.98 TOLP + 0.02 CSL + 0.02 HO2")
        assert rxn["rate-constant"]["A"] == pytest.approx(1.66e-17)
        assert rxn["rate-constant"]["Ea"] == pytest.approx(-1044.0)

    def test_xo2_product_o2(self, tmp_path):
        d, _ = _convert(tmp_path, RACM_SNIPPET)
        rxn = _find(d, "2 XO2 => O2")
        assert rxn["rate-constant"]["A"] == pytest.approx(7.13e-17)

    def test_species_list_has_no_air_or_m(self, tmp_path):
        d, _ = _convert(tmp_path, RACM_SNIPPET)
        names = {s["name"] for s in d["species"]}
        assert "AIR" not in names
        assert "M" not in names
        assert {"N2", "O2", "H2O"} <= names


class TestMozartFamily:
    def test_o2_photolysis_reactant(self, tmp_path):
        d, _ = _convert(tmp_path, MOZART_SNIPPET)
        rxn = _find(d, "O2 => 2 O")
        assert rxn["rate-constant"]["rate_class"] == "wrf-photolysis"
        assert rxn["rate-constant"]["channels"] == [{"name": "Pj_o2", "scale": 1.0}]

    def test_o3_formation_folded_no_division(self, tmp_path):
        d, _ = _convert(tmp_path, MOZART_SNIPPET)
        rxn = _find(d, "O + O2 + M => O3 + M")
        rc = rxn["rate-constant"]
        assert rc["type"] == "three-body"
        assert rc["A"] == pytest.approx(6.0e-34 * 300.0 ** 2.3)

    def test_o3_destruction_two_o2(self, tmp_path):
        d, _ = _convert(tmp_path, MOZART_SNIPPET)
        _find(d, "O + O3 => 2 O2")

    def test_o1d_mixed_quench_two_channels_three_body(self, tmp_path):
        d, _ = _convert(tmp_path, MOZART_SNIPPET)
        rows = [r for r in d["reactions"] if r["equation"] == "O1D_CB4 + M => O + M"]
        assert len(rows) == 2
        assert all(r["rate-constant"]["type"] == "three-body" for r in rows)
        a_vals = sorted(r["rate-constant"]["A"] for r in rows)
        assert a_vals[0] == pytest.approx(0.21 * 3.2e-11)
        assert a_vals[1] == pytest.approx(0.79 * 2.1e-11)
        assert {r.get("id") for r in rows} == {"R041-a", "R041-b"}

    def test_n2o_o1d_recovers_n2_and_o2(self, tmp_path):
        d, _ = _convert(tmp_path, MOZART_SNIPPET)
        rxn = _find(d, "N2O + O1D_CB4 => N2 + O2")
        assert rxn["rate-constant"]["A"] == pytest.approx(4.9e-11)

    def test_usr16_row_promotes_m(self, tmp_path):
        d, _ = _convert(tmp_path, MOZART_SNIPPET)
        rxn = _find(d, "N2O5 + M => 2 HNO3 + M")
        assert rxn["id"] == "R069"

    def test_eo_no_fold_divides(self, tmp_path):
        d, _ = _convert(tmp_path, MOZART_SNIPPET)
        rxn = _find(d, "EO + O2 => GLYALD + HO2")
        assert rxn["rate-constant"]["A"] == pytest.approx(1.0e-14 / O2)

    def test_nh3_sink_becomes_prod(self, tmp_path):
        d, _ = _convert(tmp_path, MOZART_SNIPPET)
        rxn = _find(d, "NH3 + OH => PROD")
        assert rxn["rate-constant"]["A"] == pytest.approx(1.7e-12)
        assert rxn["id"] == "R195"

    def test_spaced_tags_still_numbered(self, tmp_path):
        d, _ = _convert(tmp_path, MOZART_SNIPPET)
        rxn = _find(d, "O + O2 + M => O3 + M")
        assert rxn["id"] == "R039"


class TestCb05Family:
    def test_r2_o3_formation_unfolded(self, tmp_path):
        d, _ = _convert(tmp_path, CB05_SNIPPET)
        rxn = _find(d, "o + O2 + M => o3 + M")
        rc = rxn["rate-constant"]
        assert rc["type"] == "three-body"
        assert rc["A"] == pytest.approx(6.0e-34 * 300.0 ** 2.4)
        assert rc["b"] == pytest.approx(-2.4)

    def test_r10_bath_quench_three_body(self, tmp_path):
        d, _ = _convert(tmp_path, CB05_SNIPPET)
        rxn = _find(d, "o1d + M => o + M")
        rc = rxn["rate-constant"]
        assert rc["type"] == "three-body"
        assert rc["A"] == pytest.approx(2.1e-11)
        assert rc["Ea"] == pytest.approx(-102.0)

    def test_r22_no_oxidation_unfolded(self, tmp_path):
        d, _ = _convert(tmp_path, CB05_SNIPPET)
        rxn = _find(d, "2 no + O2 => 2 no2")
        assert rxn["rate-constant"]["A"] == pytest.approx(3.3e-39)
        assert rxn["rate-constant"]["Ea"] == pytest.approx(-530.0)

    def test_r58_weighted_product_o2(self, tmp_path):
        d, _ = _convert(tmp_path, CB05_SNIPPET)
        rxn = _find(d, "2 xo2 => O2")
        assert rxn["rate-constant"]["A"] == pytest.approx(6.8e-14)
        assert rxn["id"] == "R58"  # cb05 angle labels pass through verbatim


class TestCbzFamily:
    def test_mixed_quench_bath(self, tmp_path):
        d, _ = _convert(tmp_path, CBMZ_SNIPPET)
        rows = [r for r in d["reactions"] if r["equation"] == "O1D + M => O3P + M"]
        assert len(rows) == 2
        assert all(r["rate-constant"]["type"] == "three-body" for r in rows)

    def test_arr3ms_row(self, tmp_path):
        d, _ = _convert(tmp_path, CBMZ_SNIPPET)
        rxn = _find(d, "O3P + O2 + M => O3 + M")
        rc = rxn["rate-constant"]
        assert rc["type"] == "three-body"
        assert rc["A"] == pytest.approx(6.0e-34 * 300.0 ** 2.3)
        assert rc["b"] == pytest.approx(-2.3)

    def test_oh_h2_fold_bath(self, tmp_path):
        d, _ = _convert(tmp_path, CBMZ_SNIPPET)
        rxn = _find(d, "OH + M => HO2 + H2O + M")
        rc = rxn["rate-constant"]
        assert rc["type"] == "three-body"
        assert rc["A"] == pytest.approx(5.8e-7 * 5.5e-12)

    def test_weighted_glued_products_recovered(self, tmp_path):
        d, _ = _convert(tmp_path, CBMZ_SNIPPET)
        o3_form = _find(d, "O3P + O3 => 2 O2")
        assert o3_form["id"] == "R024" and o3_form["note"] == "{24:004}"
        assert o3_form["rate-constant"]["A"] == pytest.approx(8.0e-12)
        ho2_row = _find(d, "OH + HO2 => H2O + O2")
        assert ho2_row["id"] == "R039"
        assert ho2_row["rate-constant"]["A"] == pytest.approx(4.8e-11)

    def test_inert_self_row_gone_species_stays(self, tmp_path):
        d, _ = _convert(tmp_path, CBMZ_SNIPPET)
        assert not any("HCl" in r["equation"] for r in d["reactions"])
        names = {s["name"] if isinstance(s, dict) else str(s) for s in d["species"]}
        assert "HCl" in names

    @pytest.mark.parametrize("snippet", [
        pytest.param(RACM_SNIPPET, id="racm"),
        pytest.param(MOZART_SNIPPET, id="mozart"),
        pytest.param(CB05_SNIPPET, id="cb05"),
        pytest.param(CBMZ_SNIPPET, id="cbmz"),
        pytest.param(T1_SNIPPET, id="t1_mozcart"),
    ])
    def test_written_rows_are_loader_safe(self, tmp_path, snippet):
        """Every family snippet must convert with zero rows the Julia loader
        would reject (the cbmz ``0.42 M`` product regression)."""
        d, _ = _convert(tmp_path, snippet)
        assert _loader_unsafe(d) == []


class TestT1Mozcart:
    def test_usr_o_o_m_promotes_with_product_m_kept(self, tmp_path):
        d, _ = _convert(tmp_path, T1_SNIPPET)
        rxn = _find(d, "2 O + M => O2 + M")
        rc = rxn["rate-constant"]
        assert rc["type"] == "three-body"
        assert rc["A"] == pytest.approx(2.76e-34)
        assert rc["Ea"] == pytest.approx(-720.0)

    def test_sink_row_prod(self, tmp_path):
        d, _ = _convert(tmp_path, T1_SNIPPET)
        rxn = _find(d, "MBONO3O2 + HO2 => PROD")
        assert rxn["rate-constant"]["A"] == pytest.approx(4.3e-13)


class TestYamlSerialization:
    def test_promoted_rows_serialize_with_efficiencies(self, tmp_path):
        _, yaml_str = _convert(tmp_path, RACM_SNIPPET)
        import ruamel.yaml

        parsed = ruamel.yaml.YAML().load(yaml_str)
        rxn = next(r for r in parsed["reactions"]
                   if r.get("equation") == "O3P + O2 + M => O3 + M")
        assert rxn["type"] == "three-body"
        assert rxn["efficiencies"] == {"N2": 1.0, "O2": 1.0, "H2O": 1.0}
        assert float(rxn["rate-constant"]["A"]) == pytest.approx((6.0e-34 / O2) * 300.0 ** 2.3)
        species_names = [s["name"] for s in parsed["species"]]
        assert "AIR" not in species_names and "M" not in species_names
        for r in parsed["reactions"]:
            assert "AIR" not in r.get("equation", "")
            assert "{" not in r.get("equation", "")
