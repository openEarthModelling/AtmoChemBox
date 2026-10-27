"""End-to-end regression: WRF collider braces and the cb05 M-quadratic rate.

Verbatim cbm4 / CRI / cb05_sorg_aq rows must convert with correct types:

  1. ``HCHO+hv{+2 O2}= 2 HO2+CO : j(pj_ch2or)``  — documentation braces on a
     photolysis row are stripped; the row stays wrf-photolysis with no 0.21
     factor folded in.
  2. ``{12:01} O{+O2+M}=O3 : ARR2(1.4D+3, 1175.0_dp,TEMP)`` — the braces are
     documentation: cbm4 folds [O2][M] into the numeric constant (stock
     dialect k = 1.4e3*exp(1175/298) = 7.2e4 s^-1, the true
     6e-34*(300/T)^2.4*[O2][M] pseudo-first-order rate). Nothing synthesized:
     ``O => O3`` order 1, A = 1.4e3, Ea = -1175 K after the whole-file stock
     sign flip (the PAN decay row in the same fixture trips the detector).
  3. CRI sulfur rows (``DMS + NO3 {+O2}``, ``CH3SO3 {+H2O+O2}``) — same
     documentation semantics: plain bimolecular 1.9e-13*exp(520/T) = 1.2e-12
     and pseudo-unimolecular 1.36e14*exp(-11071/T) = 9.2e-3 s^-1 survive
     un-mined (no M reactant, no 0.21 fold). cbm4 has no M species, so a
     synthesized ``+ 2 M`` would dangle as an unsupplied AIR species and kill
     the row (the O3-annihilation bug this guards against).
  4. ``X + Y {+O2+M} = Z : ARR2(3.3D-31, -960)`` — a termolecular-scale A
     (<= 1e-25) IS load-bearing: ``X + Y + O2 + M => Z + M`` (order 4) with
     real [O2] mass action and the promoted M bath, A = 3.3e-31 unfolded.
  5. ``O {+ O2 + M} = O3 : 0.21*C_M*C_M*ARR(...)`` — one C_M powers the O2
     carrier (fold stripped), the other the promoted M bath: three-body,
     A = 6.0e-34*300**2.4, b = -2.4.
  6. ``NO + NO {+0.21M} = 2 NO2 : ARR2(...)*0.21*C_M`` — the weighted-M brace
     names the O2 carrier: ``2 NO + O2 => 2 NO2`` with the trailing fold+C_M
     consumed (no M reactant at all), A = 3.3e-39; the detector path must NOT
     fall into an A=0 placeholder.
"""

from pathlib import Path

import pytest

# cbm4 context: the PAN thermal-decay row trips the stock-dialect detector, so
# the O row converts with flipped B (1175 -> Ea = -1175 K).
KPP_SNIPPET_CBM4 = """
#ATOMS
O; N; C; H;
#SPECIES
HCHO; HO2; CO; O3; O; NO; NO2; PAN; XO2; PROD;
#EQUATIONS
{07:J07} HCHO+hv{+2 O2}= 2 HO2+CO                    :  j(pj_ch2or) ;
{10:J10} PAN=XO2+NO2                                  :  ARR2(9.4D+16, -14000.0_dp,TEMP) ;
{12:01} O{+O2+M}=O3                                   :  ARR2(1.4D+3, 1175.0_dp,TEMP) ;
"""

# CRI + cb05 + genuine-termolecular context: no stock fingerprint rows.
KPP_SNIPPET = """
#ATOMS
O; N; C; H; S;
#SPECIES
HCHO; HO2; CO; O3; O; NO; NO2; M; NO3;
DMS; CH3SCH2OO; HNO3; CH3SO3; CH3OO; H2SO4; X; Y; Z;
#EQUATIONS
{07:J07} HCHO+hv{+2 O2}= 2 HO2+CO                    :  j(pj_ch2or) ;
{624:S06} DMS + NO3 {+O2} = CH3SCH2OO + HNO3         : ARR2(1.9d-13,-520._dp,temp) ;
{635:S22} CH3SO3 {+H2O+O2} = CH3OO + H2SO4           : ARR2(1.36d14,11071._dp,temp) ;
< RX1>  X + Y {+O2+M} = Z                            : ARR2(3.3D-31, -960.0_dp, TEMP);
<  R2>  O   {+ O2    + M}  = O3       {+ M}           : 0.21*C_M*C_M*ARR(6.0D-34, 0.0_dp, -2.4_dp, TEMP);
< R22>  NO   + NO {+0.21M} = 2 NO2                    : ARR2(3.3D-39, -530.0_dp, TEMP)*0.21*C_M;
"""


def _convert(tmp_path, snippet):
    """Run the full Aggregate -> Parse -> Transform -> Write pipeline."""
    from lark import Lark
    from kpp_cantera_converter.kpp_aggregator import aggregate_kpp_files
    from kpp_cantera_converter.transformer import KPPtoCanteraDictTransformer
    from kpp_cantera_converter.writer import CanteraYamlWriter

    defn = tmp_path / "wrf_braces.def"
    defn.write_text(snippet)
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


def _find_by_equation(cantera_dict, equation):
    for r in cantera_dict["reactions"]:
        if r.get("equation") == equation:
            return r
    raise AssertionError(f"no reaction with equation {equation!r}")


def test_photolysis_braces_are_documentation_only(tmp_path):
    """The {+2 O2} brace vanishes; the row stays wrf-photolysis, scale 1.0."""
    cantera_dict, _ = _convert(tmp_path, KPP_SNIPPET)
    rxn = _find_by_equation(cantera_dict, "HCHO => 2 HO2 + CO")

    rc = rxn["rate-constant"]
    assert rc["type"] == "custom-rate"
    assert rc["rate_class"] == "wrf-photolysis"
    assert rc["channels"] == [{"name": "Pj_ch2or", "scale": 1.0}]


def test_cbm4_o_row_braces_are_folded_pseudo_constant(tmp_path):
    """cbm4's O{+O2+M} stays pseudo-first-order: `O => O3`, A = 1.4e3,
    Ea = -1175 K (stock flip via the PAN fingerprint row), order 1, no
    synthesized AIR third body (cbm4 declares no M species)."""
    cantera_dict, _ = _convert(tmp_path, KPP_SNIPPET_CBM4)
    rxn = _find_by_equation(cantera_dict, "O => O3")

    rc = rxn["rate-constant"]
    assert rc["type"] == "arrhenius"
    assert rc["A"] == pytest.approx(1.4e3)
    assert rc["b"] == 0.0
    assert rc["Ea"] == pytest.approx(-1175.0)
    # no dangling AIR anywhere: cbm4's species list has no M to rename
    for r in cantera_dict["reactions"]:
        assert "AIR" not in r["equation"]


def test_stock_fingerprint_row_flips_in_same_pass(tmp_path):
    """The PAN decay row that trips the detector converts to Ea = +14000 K
    (k(298) = 3.4e-4 s^-1 under both stock and flipped-conform readings)."""
    cantera_dict, _ = _convert(tmp_path, KPP_SNIPPET_CBM4)
    rxn = _find_by_equation(cantera_dict, "PAN => XO2 + NO2")

    rc = rxn["rate-constant"]
    assert rc["type"] == "arrhenius"
    assert rc["A"] == pytest.approx(9.4e16)
    assert rc["Ea"] == pytest.approx(14000.0)


def test_cri_sulfur_braces_are_documentation_only(tmp_path):
    """DMS+NO3{+O2}: plain bimolecular (A = 1.9e-13, Ea = -520 K, order 2);
    CH3SO3{+H2O+O2}: pseudo-unimolecular (A = 1.36e14, Ea = 11071 K, order 1).
    Neither gains an M reactant nor a 0.21 fold."""
    cantera_dict, _ = _convert(tmp_path, KPP_SNIPPET)

    dms = _find_by_equation(cantera_dict, "DMS + NO3 => CH3SCH2OO + HNO3")
    rc = dms["rate-constant"]
    assert rc["type"] == "arrhenius"
    assert rc["A"] == pytest.approx(1.9e-13)
    assert rc["b"] == 0.0
    assert rc["Ea"] == pytest.approx(-520.0)

    msia = _find_by_equation(cantera_dict, "CH3SO3 => CH3OO + H2SO4")
    rc = msia["rate-constant"]
    assert rc["type"] == "arrhenius"
    assert rc["A"] == pytest.approx(1.36e14)
    assert rc["Ea"] == pytest.approx(11071.0)


def test_termolecular_scale_braces_still_mine(tmp_path):
    """A <= 1e-25 keeps load-bearing semantics: real O2 carrier plus the
    promoted M bath (order 4), A = 3.3e-31 unfolded."""
    cantera_dict, _ = _convert(tmp_path, KPP_SNIPPET)
    rxn = _find_by_equation(cantera_dict, "X + Y + O2 + M => Z + M")

    rc = rxn["rate-constant"]
    assert rc["type"] == "three-body"
    assert rc["A"] == pytest.approx(3.3e-31)
    assert rc["Ea"] == pytest.approx(-960.0)
    assert rc["efficiencies"] == {"N2": 1.0, "O2": 1.0, "H2O": 1.0}
    assert rc["default-efficiency"] == 0.0


def test_cb05_r2_cm_squared_row_order3(tmp_path):
    """0.21*C_M*C_M*ARR(...): one C_M powers the O2 carrier (fold stripped),
    the other the promoted M bath -> three-body, A = 6.0e-34*300**2.4, b = -2.4."""
    cantera_dict, _ = _convert(tmp_path, KPP_SNIPPET)
    rxn = _find_by_equation(cantera_dict, "O + O2 + M => O3 + M")

    rc = rxn["rate-constant"]
    assert rc["type"] == "three-body"
    assert rc["A"] == pytest.approx(6.0e-34 * 300.0 ** 2.4)
    assert rc["b"] == pytest.approx(-2.4)
    assert rc["Ea"] == 0.0


def test_cb05_r22_three_body_semantics_with_folded_a(tmp_path):
    """ARR2(...)*0.21*C_M with a {+0.21M} brace: the weighted M is the O2
    carrier — fold stripped, C_M dropped, no M reactant at all:
    ``2 NO + O2 => 2 NO2``, A = 3.3e-39, Ea = -530 K. Regression guard:
    this must not fall into an A=0 placeholder."""
    cantera_dict, _ = _convert(tmp_path, KPP_SNIPPET)
    rxn = _find_by_equation(cantera_dict, "2 NO + O2 => 2 NO2")

    rc = rxn["rate-constant"]
    assert rc["type"] == "arrhenius"
    assert rc["A"] == pytest.approx(3.3e-39)
    assert rc["b"] == 0.0
    assert rc["Ea"] == pytest.approx(-530.0)


def test_yaml_output_types_and_pins(tmp_path):
    """Written YAML: types, orders, and every A pin survive serialization, and
    no raw brace annotations leak into any emitted equation."""
    _, yaml_str = _convert(tmp_path, KPP_SNIPPET)

    import ruamel.yaml

    parsed = ruamel.yaml.YAML().load(yaml_str)
    rxns = parsed["reactions"]

    o_row = [r for r in rxns if r["equation"] == "O + O2 + M => O3 + M"]
    assert len(o_row) == 1
    assert float(o_row[0]["rate-constant"]["A"]) == pytest.approx(6.0e-34 * 300.0 ** 2.4)
    assert float(o_row[0]["rate-constant"]["b"]) == pytest.approx(-2.4)
    assert o_row[0]["type"] == "three-body"  # hoisted to the reaction level

    xy_row = [r for r in rxns if r["equation"] == "X + Y + O2 + M => Z + M"]
    assert len(xy_row) == 1
    assert float(xy_row[0]["rate-constant"]["A"]) == pytest.approx(3.3e-31)
    assert xy_row[0]["type"] == "three-body"

    dms_row = [r for r in rxns if r["equation"] == "DMS + NO3 => CH3SCH2OO + HNO3"]
    assert len(dms_row) == 1
    assert float(dms_row[0]["rate-constant"]["A"]) == pytest.approx(1.9e-13)
    assert dms_row[0]["order"] == 2

    no_row = [r for r in rxns if r["equation"] == "2 NO + O2 => 2 NO2"]
    assert len(no_row) == 1
    assert float(no_row[0]["rate-constant"]["A"]) == pytest.approx(3.3e-39)
    assert float(no_row[0]["rate-constant"]["Ea"]) == pytest.approx(-530.0)
    assert no_row[0]["order"] == 3

    photo = [r for r in rxns if r["equation"] == "HCHO => 2 HO2 + CO"]
    assert len(photo) == 1
    assert photo[0]["type"] == "wrf-photolysis"
    assert photo[0]["channels"] == [{"name": "Pj_ch2or", "scale": 1.0}]

    # no raw brace annotations may leak into any emitted equation
    for r in rxns:
        assert "{" not in r["equation"]
