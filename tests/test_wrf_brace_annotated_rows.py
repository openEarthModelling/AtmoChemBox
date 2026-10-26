"""End-to-end regression: WRF collider braces and the cb05 M-quadratic rate.

The verbatim cbm4 / cb05_sorg_aq rows must convert with correct types and
folded rate parameters:

  1. ``HCHO+hv{+2 O2}= 2 HO2+CO : j(pj_ch2or)``  — documentation braces on a
     photolysis row are stripped; the row stays wrf-photolysis with no 0.21
     factor folded in.
  2. ``{12:01} O{+O2+M}=O3 : ARR2(1.4D+3, 1175.0_dp,TEMP)`` — the leading
     ``{NN:NN}`` tag must not break the parser; the species-attached
     ``{+O2+M}`` is load-bearing: fixed O2 (0.21*air) folded into A and
     order-3 via two synthesized M reactants -> ``O + 2 AIR => O3``,
     A = 0.21*1.4e3 = 294.0, Ea = 1175 K (racm's 'NO+NO{O2}' precedent).
  3. ``O {+ O2 + M} = O3 {+ M} : 0.21*C_M*C_M*ARR(...)`` — both C_M powers
     become ``+ 2 M`` (order 3); A = 0.21*6.0e-34*300**2.4.
  4. ``NO + NO {+0.21M} = 2 NO2 : ARR2(...)*0.21*C_M`` — three-body semantics
     with one synthesized M reactant; the trailing *0.21 folds into A
     (A = 0.21*3.3e-39 = 6.93e-40, the cb05 sibling of racm's pinned
     6.9122e-40 row), and the detector path must NOT fall into an A=0
     placeholder.
"""

from pathlib import Path

import pytest

KPP_SNIPPET = """
#ATOMS
O; N; C; H;
#SPECIES
HCHO; HO2; CO; O3; O; NO; NO2; M;
#EQUATIONS
{07:J07} HCHO+hv{+2 O2}= 2 HO2+CO             :  j(pj_ch2or) ;
{12:01} O{+O2+M}=O3                           :  ARR2(1.4e+3, 1175.0_dp,TEMP) ;
<  R2>  O   {+ O2    + M}  = O3       {+ M}           : 0.21*C_M*C_M*ARR(6.0D-34, 0.0_dp, -2.4_dp, TEMP);
< R22>  NO   + NO {+0.21M} = 2 NO2                    : ARR2(3.3D-39, -530.0_dp, TEMP)*0.21*C_M;
"""


def _convert(tmp_path):
    """Run the full Aggregate -> Parse -> Transform -> Write pipeline."""
    from lark import Lark
    from kpp_cantera_converter.kpp_aggregator import aggregate_kpp_files
    from kpp_cantera_converter.transformer import KPPtoCanteraDictTransformer
    from kpp_cantera_converter.writer import CanteraYamlWriter

    defn = tmp_path / "wrf_braces.def"
    defn.write_text(KPP_SNIPPET)
    kpp_content, _, _ = aggregate_kpp_files(str(defn))

    # Step 1b of the CLI entry: the WRF dialect pass runs on the aggregated text
    # before Lark parsing (no-op for GEOS-Chem/MCM input).
    from kpp_cantera_converter.wrf_preprocess import wrf_preprocess
    kpp_content = wrf_preprocess(kpp_content)

    grammar_path = Path(__file__).resolve().parents[1] / "kpp_cantera_converter" / "KPP.lark"
    parser = Lark(grammar_path.read_text(), parser="lalr", start="program")
    tree = parser.parse(kpp_content)

    transformer = KPPtoCanteraDictTransformer(root_dir=str(tmp_path))
    cantera_dict = transformer.process(tree)
    yaml_str = CanteraYamlWriter().to_yaml(cantera_dict)
    return cantera_dict, yaml_str


def _find_reaction(cantera_dict, rate_str):
    for r in cantera_dict["reactions"]:
        if r.get("rate_str") == rate_str:
            return r
    raise AssertionError(f"no reaction with rate_str {rate_str!r}")


def test_photolysis_braces_are_documentation_only(tmp_path):
    """The {+2 O2} brace vanishes; the row stays wrf-photolysis, scale 1.0."""
    cantera_dict, _ = _convert(tmp_path)
    rxn = _find_reaction(cantera_dict, "j(pj_ch2or)")

    lhs, rhs = rxn["equation"].split("=>")
    assert lhs.strip() == "HCHO"
    rc = rxn["rate-constant"]
    assert rc["type"] == "custom-rate"
    assert rc["rate_class"] == "wrf-photolysis"
    assert rc["channels"] == [{"name": "pj_ch2or", "scale": 1.0}]


def test_cbm4_o_row_fixed_o2_fold_and_order3(tmp_path):
    """{+O2+M}: A folded x0.21 (294.0), order 3, plain arrhenius type."""
    cantera_dict, _ = _convert(tmp_path)
    rxn = _find_reaction(cantera_dict, "0.21*ARR2(1.4e+3, 1175.0,TEMP)")

    assert rxn["equation"] == "O + 2 AIR => O3"
    rc = rxn["rate-constant"]
    assert rc["type"] == "arrhenius"
    assert rc["A"] == pytest.approx(0.21 * 1.4e3)
    assert rc["b"] == 0.0
    assert rc["Ea"] == pytest.approx(1175.0)
    assert "efficiencies" not in rc


def test_cb05_r2_cm_squared_row_order3(tmp_path):
    """0.21*C_M*C_M*ARR(...): two synthesized M reactants, coef folded by the
    registry's _scaled path -> A = 0.21*6.0e-34*300**2.4, b = -2.4."""
    cantera_dict, _ = _convert(tmp_path)
    rxn = _find_reaction(cantera_dict, "0.21*ARR(6.0e-34, 0.0, -2.4, TEMP)")

    assert rxn["equation"] == "O + 2 AIR => O3"
    rc = rxn["rate-constant"]
    assert rc["type"] == "arrhenius"
    assert rc["A"] == pytest.approx(0.21 * 6.0e-34 * 300.0 ** 2.4)
    assert rc["b"] == pytest.approx(-2.4)
    assert rc["Ea"] == 0.0


def test_cb05_r22_three_body_semantics_with_folded_a(tmp_path):
    """ARR2(...)*0.21*C_M: one synthesized M reactant (three-body semantics in M),
    trailing coef hoisted and folded -> A = 6.93e-40, Ea = -530 K. Regression
    guard: this must not fall into an A=0 placeholder."""
    cantera_dict, _ = _convert(tmp_path)
    rxn = _find_reaction(cantera_dict, "0.21*ARR2(3.3e-39, -530.0, TEMP)")

    assert rxn["equation"] == "2 NO + AIR => 2 NO2"
    rc = rxn["rate-constant"]
    assert rc["type"] == "arrhenius"
    assert rc["A"] == pytest.approx(0.21 * 3.3e-39)
    assert rc["b"] == 0.0
    assert rc["Ea"] == pytest.approx(-530.0)


def test_yaml_output_types_and_pins(tmp_path):
    """Written YAML: the two O-formation rows coexist (duplicate-marked), the
    photolysis row keeps its channel, and every A pin survives serialization."""
    _, yaml_str = _convert(tmp_path)

    import ruamel.yaml

    parsed = ruamel.yaml.YAML().load(yaml_str)
    rxns = parsed["reactions"]

    o_rows = [r for r in rxns if r["equation"] == "O + 2 AIR => O3"]
    assert len(o_rows) == 2
    assert any(r.get("duplicate") for r in o_rows)
    a_values = sorted(float(r["rate-constant"]["A"]) for r in o_rows)
    assert a_values[0] == pytest.approx(0.21 * 6.0e-34 * 300.0 ** 2.4)
    assert a_values[1] == pytest.approx(294.0)
    for r in o_rows:
        assert r["order"] == 3
        assert r["rate-constant"]["type"] == "arrhenius"

    no_row = [r for r in rxns if r["equation"] == "2 NO + AIR => 2 NO2"]
    assert len(no_row) == 1
    assert float(no_row[0]["rate-constant"]["A"]) == pytest.approx(0.21 * 3.3e-39)
    assert no_row[0]["rate-constant"]["Ea"] == pytest.approx(-530.0)
    assert no_row[0]["order"] == 3

    photo = [r for r in rxns if r["equation"] == "HCHO => 2 HO2 + CO"]
    assert len(photo) == 1
    assert photo[0]["type"] == "wrf-photolysis"
    assert photo[0]["channels"] == [{"name": "pj_ch2or", "scale": 1.0}]

    # no raw brace annotations may leak into any emitted equation
    for r in rxns:
        assert "{" not in r["equation"]
