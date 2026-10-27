"""Reaction ids and notes from WRF `.eqn` statement tags (Batch8 decision B).

WRF mechanisms number every equation with a statement-leading ``{NNN:TAG}``
(or bare ``{N}``) tag, which the KPP grammar lexes away as a comment. The
preprocess rewrites the tag into the grammar's ``<...>`` label slot so the
transformer can emit:

  * ``id: R024``  — source row number, zero-padded to 3 digits
  * ``note: '{24:011}'`` — the normalized source tag, verbatim
  * multi-channel splits get ``-a``/``-b`` suffixes on the id

cb05-family ``< R2>`` angle labels pass through as ids verbatim (``id: R2``);
mechanisms with no tags at all (mozart_mosaic twins) get sequential ids.
GEOS-Chem/MCM outputs gain no ids (WRF-only decision).
"""

import pytest

from kpp_cantera_converter.wrf_preprocess import wrf_preprocess


@pytest.fixture(autouse=True)
def _reset_wrf_flag():
    """Isolate the module-level WRF-active flag between tests."""
    from kpp_cantera_converter import wrf_preprocess as wp

    wp._wrf_active = False
    yield
    wp._wrf_active = False


class TestTagRewrite:
    def test_brace_tag_becomes_angle_label(self):
        out = wrf_preprocess("{024:011} O3P+NO=NO2 : TROE(9.0D-32,1.5_dp,3.0D-11,0.0,TEMP,M);\n")
        assert "<024:011> O3P+NO=NO2" in out

    def test_bare_number_tag(self):
        out = wrf_preprocess("{43} OH + HO2 = H2O {O2} : ARR2(4.8e-11,-250.0_dp,TEMP);\n")
        assert "<43> OH + HO2 = H2O" in out

    def test_tag_after_comment_line(self):
        # t1_mozcart style: a '//' header line, then the tagged statement.
        text = "// photorates\n{001:J01} M+hv=2 O : j(Pj_o2);\n"
        out = wrf_preprocess(text)
        assert "<001:J01> M+hv=2 O" in out

    def test_semicolon_glued_tag_becomes_label(self):
        """saprc99 {236} rides the previous statement's tail (`... ;{236} SESQ
        + OH = ...`): re-buffered so the tag reaches the label rewrite (id
        R236) instead of passing through as a KPP comment — with it dropped,
        every later sequential id shifted by one."""
        text = "{60} A + B = C : 1.0_dp ;{236} D + E = F : 2.0_dp ;\n"
        out = wrf_preprocess(text)
        assert "<60> A + B = C" in out
        assert "<236> D + E = F" in out

    def test_species_declaration_tag_stays_a_comment(self):
        # nmhc9's spc section tags declarations (`{1} O3 = 3O`, including the
        # non-numeric `{8b}`); the grammar has no label slot there, so the tag
        # rewrite must only fire on rate-carrying equations.
        text = ("{1}   O3          = 3O ;\n"
                "{8b}  MeO2NO2     = C + 3H + 4O + N ;\n"
                "{2}  O3 + hv = O1D : j(Pj_o31d) ;\n")
        out = wrf_preprocess(text)
        assert out.startswith("{1}   O3")
        assert "{8b}" in out
        assert "<2>  O3 + hv" in out

    def test_product_braces_untouched(self):
        out = wrf_preprocess("{5:001} O3P+O3=M {2O2} : ARR2(8.0D-12,2060.0_dp,TEMP);\n")
        # Only the statement-leading tag becomes a label; the interior {2O2}
        # product annotation is left to the separate brace pass (never itself
        # rewritten into an angle label).
        assert out.startswith("<5:001>")
        assert "<2O2>" not in out

    def test_no_rewrite_without_wrf_markers(self):
        geos = "{ 1} NO2 + hv = NO + O3P : PHOTOL(JNO2);\n"
        assert wrf_preprocess(geos) == geos

    def test_wrf_flag_set(self):
        from kpp_cantera_converter import wrf_preprocess as wp

        wrf_preprocess("{024:011} O3P+NO=NO2 : TROE(9.0D-32,1.5_dp,3.0D-11,0.0,TEMP,M);\n")
        assert wp._wrf_active is True


KPP_TAGGED = """
#ATOMS
O; N; C; H;
#SPECIES
NO; NO2; O3P; HO2; H2O; H2O2; M;
#EQUATIONS
{024:011} O3P+NO=NO2 : TROE( 9.00D-32 , 1.5_dp , 3.00D-11 , 0.0 , TEMP, M) ;
{033:010} HO2+HO2=H2O2 : (2.3D-13*EXP(600./TEMP) + 1.7D-33* M *EXP(1000./TEMP)) ;
"""

KPP_BARE = """
#ATOMS
O; N; C; H;
#SPECIES
A; B; M;
#EQUATIONS
A + B = 2 A : 1.0D-12_dp ;
"""

KPP_GEOS = """
#ATOMS
O; N; C; H;
#SPECIES
NO2; NO; O3P;
#EQUATIONS
<r1> NO2 + hv = NO + O3P : PHOTOL(JNO2) ;
"""


def _convert(tmp_path, snippet):
    from pathlib import Path

    from lark import Lark
    from kpp_cantera_converter.kpp_aggregator import aggregate_kpp_files
    from kpp_cantera_converter.transformer import KPPtoCanteraDictTransformer
    from kpp_cantera_converter.writer import CanteraYamlWriter
    from kpp_cantera_converter.wrf_preprocess import wrf_preprocess

    defn = tmp_path / "ids_test.def"
    defn.write_text(snippet)
    content, _, _ = aggregate_kpp_files(str(defn))
    content = wrf_preprocess(content)

    grammar_path = Path(__file__).resolve().parents[1] / "kpp_cantera_converter" / "KPP.lark"
    parser = Lark(grammar_path.read_text(), parser="lalr", start="program")
    tree = parser.parse(content)

    transformer = KPPtoCanteraDictTransformer(root_dir=str(tmp_path))
    cantera_dict = transformer.process(tree)
    yaml_str = CanteraYamlWriter().to_yaml(cantera_dict)
    return cantera_dict, yaml_str


class TestEndToEndIds:
    def test_equations_empty_brace_directive_does_not_swallow_photo_block(self, tmp_path):
        """racm-family regression: `#EQUATIONS {}` starts a brace comment whose
        `}` body char runs it to the next `}` — with tags as `<NNN:JNN>` labels
        that was row 56's `{fixed H2 ...}` tail, so the whole photolysis block
        (R001-R056) vanished and the first surviving id was R057."""
        snippet = (
            "#ATOMS\nO; N; C; H;\n#SPECIES\nNO2; NO; O3P; HO; HNO3; H2O; HO2;\n"
            "#EQUATIONS {}\n"
            "{001:J01} NO2+hv=O3P+NO : j(Pj_no2) ;\n"
            "{056:033} HO+NO2=HNO3 : 5.31D-7_dp ;{fixed H2 Novelli '99}\n"
            "{057:034} HO+H2O=H2O+HO2 : 1.0D-12_dp ;\n"
        )
        cantera_dict, _ = _convert(tmp_path, snippet)
        ids = [r.get("id") for r in cantera_dict["reactions"]]
        assert "R001" in ids and "R056" in ids and "R057" in ids
        assert any(r["id"] == "R001" and r["equation"] == "NO2 => O3P + NO"
                   for r in cantera_dict["reactions"])

    def test_numeric_tag_id_and_note(self, tmp_path):
        cantera_dict, yaml_str = _convert(tmp_path, KPP_TAGGED)
        rxn = next(r for r in cantera_dict["reactions"] if r["equation"].endswith("NO2"))
        assert rxn["id"] == "R024"
        assert rxn["note"] == "{24:011}"
        assert "id: R024" in yaml_str

    def test_multichannel_suffixes(self, tmp_path):
        # The HO2+HO2 Lindemann sum converts as two channels (2.3e-13 direct +
        # 1.7e-33*M three-body): both carry R033 with -a/-b suffixes.
        cantera_dict, _ = _convert(tmp_path, KPP_TAGGED)
        h2o2_rows = [r for r in cantera_dict["reactions"] if "H2O2" in r["equation"]]
        ids = sorted(r["id"] for r in h2o2_rows if r.get("id"))
        assert "R033-a" in ids and "R033-b" in ids

    def test_untagged_wrf_mechanism_gets_sequential_ids(self, tmp_path):
        cantera_dict, _ = _convert(tmp_path, KPP_BARE)
        rxn = cantera_dict["reactions"][0]
        assert rxn["id"] == "R001"
        # No tag note — the only note allowed is the writer's catalytic-fix
        # annotation ("A + B = 2 A" is catalytic in A).
        import re
        assert not re.search(r"\{\d+(:\w+)?\}", rxn.get("note", ""))

    def test_geoschem_output_gains_no_ids(self, tmp_path):
        cantera_dict, yaml_str = _convert(tmp_path, KPP_GEOS)
        for r in cantera_dict["reactions"]:
            assert "id" not in r
        assert "\nid:" not in yaml_str

    def test_writer_note_survives_serialization(self, tmp_path):
        _, yaml_str = _convert(tmp_path, KPP_TAGGED)
        import ruamel.yaml

        parsed = ruamel.yaml.YAML().load(yaml_str)
        rxn = next(r for r in parsed["reactions"] if r["equation"].endswith("NO2"))
        assert rxn["id"] == "R024"
        assert rxn["note"] == "{24:011}"
