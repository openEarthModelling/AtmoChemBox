"""End-to-end regression: KPP negative product stoichiometric coefficients.

cbm4-style rows (`PAR+HO=0.87 XO2+...+0.76 ROR-0.11 PAR`, `HO+OLE=...-PAR`)
use KPP's net-consumption semantics: a negative product coefficient means the
species is consumed, not produced. The pipeline must

  1. keep the sign through parse -> transform -> write (`- 0.11 PAR` in the
     emitted equation — the representation ChemMechSim's _parse_terms accepts
     as a negative product coefficient, folded into its net stoichiometry),
  2. keep the rate law over the true reactants only (`orders` stays
     {PAR: 1, HO: 1}; PAR must NOT appear in the rate expression),
  3. NOT trigger the writer's catalytic-species -> three-body workaround,
     which previously fired because the sign was dropped (PAR looked present
     on both sides) and deleted PAR from the reactants, destroying the
     net stoichiometry.
"""

import re
from pathlib import Path

import pytest

KPP_SNIPPET = """
#ATOMS
O; H; C;
#SPECIES
PAR; HO; XO2; XO2N; HO2; ALD2; ROR; HCHO; OLE;
#EQUATIONS
PAR+HO=0.87 XO2+0.13 XO2N
              +0.11 HO2+0.11 ALD2
              +0.76 ROR-0.11 PAR              : 8.1e-13 ;
HO+OLE=HCHO+ALD2+XO2+HO2-PAR                  : 5.2e-12 ;
"""


def _convert(tmp_path):
    """Run the full Aggregate -> Parse -> Transform -> Write pipeline on the snippet."""
    from lark import Lark
    from kpp_cantera_converter.kpp_aggregator import aggregate_kpp_files
    from kpp_cantera_converter.transformer import KPPtoCanteraDictTransformer
    from kpp_cantera_converter.writer import CanteraYamlWriter

    defn = tmp_path / "neg.def"
    defn.write_text(KPP_SNIPPET)
    kpp_content, _, _ = aggregate_kpp_files(str(defn))

    grammar_path = Path(__file__).resolve().parents[1] / "kpp_cantera_converter" / "KPP.lark"
    parser = Lark(grammar_path.read_text(), parser="lalr", start="program")
    tree = parser.parse(kpp_content)

    transformer = KPPtoCanteraDictTransformer(root_dir=str(tmp_path))
    cantera_dict = transformer.process(tree)
    yaml_str = CanteraYamlWriter().to_yaml(cantera_dict)
    return cantera_dict, yaml_str


def _parse_terms(side_str):
    """Python mirror of ChemMechSim's _parse_terms (the downstream consumer).

    Accepts ` - `-separated negative terms and leading-sign terms, exactly like
    src/io/cantera_yaml.jl does. A failure here means the emitted equation is
    not parseable by the simulator.
    """
    s = re.sub(r"\s-\s", " + -", side_str)
    out = {}
    for term in s.split("+"):
        term = term.strip()
        if not term:
            continue
        m = re.match(r"^(-)?\s*((?:\d+\.?\d*|\.\d+))?\s*([A-Za-z][A-Za-z0-9()\-*,#]*)$", term)
        assert m is not None, f"consumer-style parse failed on term {term!r} (from {side_str!r})"
        mag = float(m.group(2)) if m.group(2) else 1.0
        coef = -mag if m.group(1) else mag
        out[m.group(3)] = out.get(m.group(3), 0.0) + coef
    return out


def _find_reaction(cantera_dict, rate_str):
    for r in cantera_dict["reactions"]:
        if r.get("rate_str") == rate_str:
            return r
    raise AssertionError(f"no reaction with rate_str {rate_str!r}")


def test_fractional_negative_product_keeps_sign(tmp_path):
    """`+0.76 ROR-0.11 PAR` must yield product coefficient PAR = -0.11."""
    cantera_dict, _ = _convert(tmp_path)
    rxn = _find_reaction(cantera_dict, "8.1e-13")
    lhs, rhs = rxn["equation"].split("=>")
    reactants = _parse_terms(lhs)
    products = _parse_terms(rhs)

    assert reactants == {"PAR": 1.0, "HO": 1.0}
    assert products["XO2"] == pytest.approx(0.87)
    assert products["XO2N"] == pytest.approx(0.13)
    assert products["HO2"] == pytest.approx(0.11)
    assert products["ALD2"] == pytest.approx(0.11)
    assert products["ROR"] == pytest.approx(0.76)
    assert products["PAR"] == pytest.approx(-0.11)

    # Net stoichiometry (ChemMechSim lowering: products - reactants):
    # PAR is consumed at 1.11 per reaction, per KPP net-consumption semantics.
    net_par = products.get("PAR", 0.0) - reactants.get("PAR", 0.0)
    assert net_par == pytest.approx(-1.11)


def test_rate_law_excludes_negative_product(tmp_path):
    """The rate stays k[PAR][HO]; PAR must not enter the rate expression."""
    cantera_dict, _ = _convert(tmp_path)
    rxn = _find_reaction(cantera_dict, "8.1e-13")

    assert rxn["orders"] == {"PAR": 1.0, "HO": 1.0}
    assert rxn["rate-constant"]["type"] == "arrhenius"
    assert rxn["rate-constant"]["A"] == pytest.approx(8.1e-13)
    assert "efficiencies" not in rxn["rate-constant"]


def test_bare_negative_product(tmp_path):
    """`HO+OLE=HCHO+ALD2+XO2+HO2-PAR`: PAR coefficient -1 on the product side."""
    cantera_dict, _ = _convert(tmp_path)
    rxn = _find_reaction(cantera_dict, "5.2e-12")
    lhs, rhs = rxn["equation"].split("=>")

    assert _parse_terms(lhs) == {"HO": 1.0, "OLE": 1.0}
    products = _parse_terms(rhs)
    assert products["PAR"] == -1.0
    assert rxn["orders"] == {"HO": 1.0, "OLE": 1.0}


def test_yaml_output_no_catalytic_false_trigger(tmp_path):
    """Written YAML keeps the signed equation and the plain arrhenius rate.

    Regression for the cascading bug: dropping the sign made PAR appear on
    both sides, the writer's catalyst detection converted the reaction to
    three-body with efficiencies {PAR: 1.0} and removed PAR from reactants.
    """
    _, yaml_str = _convert(tmp_path)

    import ruamel.yaml
    parsed = ruamel.yaml.YAML().load(yaml_str)
    par_ho = [r for r in parsed["reactions"] if r["equation"].startswith("PAR + HO =>")]
    assert len(par_ho) == 1, f"expected the PAR+HO reaction intact, got {par_ho}"
    rxn = par_ho[0]

    assert "- 0.11 PAR" in rxn["equation"]
    assert "efficiencies" not in rxn
    assert rxn["rate-constant"]["type"] == "arrhenius"
    assert float(rxn["rate-constant"]["A"]) == pytest.approx(8.1e-13)


def test_writer_parse_side_signed_terms():
    """writer.parse_side understands signed terms; format_side round-trips."""
    from kpp_cantera_converter.writer import format_side, parse_side

    counts = parse_side("0.87 XO2 + 0.13 XO2N - 0.11 PAR")
    assert counts == {"XO2": 0.87, "XO2N": 0.13, "PAR": -0.11}

    assert parse_side("HO + OLE - PAR")["PAR"] == -1.0
    assert format_side(counts) == "0.87 XO2 + 0.13 XO2N - 0.11 PAR"
    # positive-only sides are unchanged from the historical formatting
    assert format_side({"HO": 1.0, "OLE": 2.0}) == "HO + 2 OLE"
