"""Tests for the species reaction-flux graph analysis.

Pure-function tests need no Cantera. Integration tests (_load_gas) load the
real mechanism and are slower.
"""
import sys
from pathlib import Path

TESTS_DIR = Path(__file__).resolve().parent
CONVERTER_ROOT = TESTS_DIR.parent                       # kpp-cantera-converter_geoschem
REPOS_DIR = CONVERTER_ROOT.parent                       # REPOS
CANTERA_SIM_DIR = REPOS_DIR / "cantera-simulator"
FIXCIT_SRC = CONVERTER_ROOT / "examples" / "fixcit" / "src"
MECH_PATH = CONVERTER_ROOT / "examples" / "mcm" / "mcm_isoprene_ch3ono_chamber.yaml"

sys.path.insert(0, str(FIXCIT_SRC))
import reaction_flux_graph as rfg  # noqa: E402


def _load_gas():
    import cantera as ct
    sys.path.insert(0, str(CONVERTER_ROOT))
    import custom_rates.generic as _cr_converter  # noqa: F401
    sys.path.pop(0)
    sys.path.insert(0, str(CANTERA_SIM_DIR))
    import custom_rates.generic  # noqa: F401
    return ct.Solution(str(MECH_PATH))


def test_node_sets_are_subset_of_species_names():
    gas = _load_gas()
    names = set(gas.species_names)
    for sp in rfg.CORE_NODES:
        assert sp in names, f"CORE node {sp!r} missing from mechanism"
    for sp in rfg.EXTENDED_NODES:
        assert sp in names, f"EXTENDED node {sp!r} missing from mechanism"
    assert 20 <= len(rfg.CORE_NODES) <= 26
    assert 40 <= len(rfg.EXTENDED_NODES) <= 50
    assert set(rfg.CORE_NODES).issubset(set(rfg.EXTENDED_NODES))


def test_edge_construction_basic():
    reactions = [
        {"reactants": {"A": 1}, "products": {"B": 1}, "avg_rop": 1.0},
        {"reactants": {"B": 1}, "products": {"C": 1}, "avg_rop": 2.0},
    ]
    edges = rfg.build_edges(reactions, {"A", "B", "C"})
    assert edges == {("A", "B"): 1.0, ("B", "C"): 2.0}


def test_parallel_reactions_aggregate():
    reactions = [
        {"reactants": {"A": 1}, "products": {"B": 1}, "avg_rop": 1.0},
        {"reactants": {"A": 1}, "products": {"B": 1}, "avg_rop": 2.0},
    ]
    edges = rfg.build_edges(reactions, {"A", "B"})
    assert edges == {("A", "B"): 3.0}


def test_self_loop_and_nonnode_skipped():
    reactions = [
        # self-loop A->A must drop; co-product B is a node
        {"reactants": {"A": 1}, "products": {"A": 1, "B": 1}, "avg_rop": 1.0},
        # only product is a non-node -> no edge at all
        {"reactants": {"A": 1, "X": 1}, "products": {"Y": 1}, "avg_rop": 5.0},
    ]
    edges = rfg.build_edges(reactions, {"A", "B"})
    assert edges == {("A", "B"): 1.0}


def test_zero_or_negative_rop_skipped():
    reactions = [
        {"reactants": {"A": 1}, "products": {"B": 1}, "avg_rop": 0.0},
        {"reactants": {"A": 1}, "products": {"B": 1}, "avg_rop": -1.0},
        {"reactants": {"A": 1}, "products": {"B": 1}, "avg_rop": 3.0},
    ]
    edges = rfg.build_edges(reactions, {"A", "B"})
    assert edges == {("A", "B"): 3.0}
