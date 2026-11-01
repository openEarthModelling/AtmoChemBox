"""End-to-end test: fullchem.eqn -> YAML with heterogeneous reactions.

Converts the full GEOS-Chem fullchem.eqn (gas + heterogeneous) through
the complete Aggregate -> Parse -> Transform -> Write pipeline and
verifies that:
  - Gas-phase reactions are still extracted correctly (>= 900)
  - Heterogeneous reactions produce custom-rate entries with het-params
  - The YAML output is structurally valid and contains expected markers
  - The existing gas-phase-only conversion is not broken (regression)
"""

import pytest
from pathlib import Path


def test_fullchem_eqn_produces_valid_yaml_with_het_reactions():
    """Convert fullchem.eqn and verify heterogeneous reactions appear in output."""
    from kpp_cantera_converter.kpp_aggregator import aggregate_kpp_files
    from kpp_cantera_converter.transformer import KPPtoCanteraDictTransformer
    from kpp_cantera_converter.writer import CanteraYamlWriter
    from lark import Lark

    # Stage 1: Aggregate -- fullchem.eqn is standalone (no includes)
    eqn_path = Path("origin_mechanisms/geoschem_14.5.0/fullchem.eqn")
    kpp_content, species_comments, reaction_comments = aggregate_kpp_files(str(eqn_path), encoding="utf-8")

    # Stage 2: Parse
    grammar_path = Path("kpp_cantera_converter/KPP.lark")
    with open(grammar_path) as f:
        parser = Lark(f.read(), parser="lalr", start="program")
    tree = parser.parse(kpp_content)

    # Stage 3: Transform
    transformer = KPPtoCanteraDictTransformer(root_dir=".")
    cantera_dict = transformer.process(tree, species_comments=species_comments, reaction_comments=reaction_comments)

    # Count heterogeneous vs gas-phase reactions
    het_reactions = [
        r for r in cantera_dict["reactions"]
        if r.get("rate-constant", {}).get("function_name")
    ]
    gas_reactions = [
        r for r in cantera_dict["reactions"]
        if not r.get("rate-constant", {}).get("function_name")
        and not r.get("rate-constant", {}).get("is_unrecognized")
    ]

    # fullchem.eqn has 945 gas + 113 heterogeneous reactions
    assert len(gas_reactions) >= 900, (
        f"Expected >= 900 gas reactions, got {len(gas_reactions)}"
    )
    assert len(het_reactions) >= 50, (
        f"Expected >= 50 heterogeneous reactions, got {len(het_reactions)}"
    )

    # Stage 4: Write YAML
    writer = CanteraYamlWriter()
    yaml_str = writer.to_yaml(cantera_dict)

    # Verify heterogeneous markers in output
    assert "gc-het-uptake" in yaml_str, (
        "Expected 'gc-het-uptake' rate class in YAML output"
    )
    assert "het-params" in yaml_str, (
        "Expected 'het-params' section in YAML output"
    )
    assert "HetState" in yaml_str, (
        "Expected 'HetState' in YAML output (should appear in description schema)"
    )

    # Verify the YAML is parseable
    import ruamel.yaml
    yaml = ruamel.yaml.YAML()
    parsed = yaml.load(yaml_str)
    assert parsed is not None, "YAML parsing returned None"

    # Spot-check: at least one reaction should have het-params in the parsed output
    het_in_yaml = [
        r for r in parsed["reactions"]
        if "het-params" in r
    ]
    assert len(het_in_yaml) >= 50, (
        f"Expected >= 50 reactions with het-params in parsed YAML, got {len(het_in_yaml)}"
    )


def test_fullchem_gas_kpp_still_works():
    """Regression: existing gas-phase-only conversion still works."""
    from kpp_cantera_converter.kpp_aggregator import aggregate_kpp_files
    from kpp_cantera_converter.transformer import KPPtoCanteraDictTransformer
    from kpp_cantera_converter.writer import CanteraYamlWriter
    from lark import Lark

    gas_path = Path("origin_mechanisms/geoschem_14.5.0/fullchem_gas.kpp")
    if not gas_path.exists():
        pytest.skip("fullchem_gas.kpp not found")

    kpp_content, species_comments, reaction_comments = aggregate_kpp_files(str(gas_path), encoding="utf-8")
    grammar_path = Path("kpp_cantera_converter/KPP.lark")
    with open(grammar_path) as f:
        parser = Lark(f.read(), parser="lalr", start="program")
    tree = parser.parse(kpp_content)

    transformer = KPPtoCanteraDictTransformer(root_dir=".")
    cantera_dict = transformer.process(tree, species_comments=species_comments, reaction_comments=reaction_comments)

    # No heterogeneous reactions in gas-only file
    het_reactions = [
        r for r in cantera_dict["reactions"]
        if r.get("rate-constant", {}).get("function_name")
    ]
    assert len(het_reactions) == 0, (
        f"Expected 0 heterogeneous reactions in gas-only file, got {len(het_reactions)}"
    )
    assert len(cantera_dict["reactions"]) >= 900, (
        f"Expected >= 900 total reactions in gas-only file, got {len(cantera_dict['reactions'])}"
    )

    # Verify YAML is valid
    writer = CanteraYamlWriter()
    yaml_str = writer.to_yaml(cantera_dict)
    assert "het-params" not in yaml_str, (
        "Gas-only output should not contain het-params"
    )
    assert "HetState" not in yaml_str, (
        "Gas-only output should not contain HetState"
    )
