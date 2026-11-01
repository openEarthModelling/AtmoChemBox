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
FIXCIT_SRC = CONVERTER_ROOT / "cantera_runner" / "examples" / "fixcit" / "src"
MECH_PATH = CONVERTER_ROOT / "cantera_runner" / "examples" / "mcm" / "mcm_isoprene_ch3ono_chamber.yaml"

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
    # common species are excluded — the figure tracks isoprene degradation
    # products only (no radicals / generic small species)
    excluded = {"OH", "HO2", "NO", "NO2", "CH3O2", "HCHO"}
    for sp in excluded:
        assert sp not in rfg.CORE_NODES, f"{sp} must not be a CORE node"
        assert sp not in rfg.EXTENDED_NODES, f"{sp} must not be an EXTENDED node"
    assert 18 <= len(rfg.CORE_NODES) <= 26
    assert 28 <= len(rfg.EXTENDED_NODES) <= 38
    assert set(rfg.CORE_NODES).issubset(set(rfg.EXTENDED_NODES))


def test_compute_generations():
    edges = {("A", "B"): 1.0, ("B", "C"): 1.0, ("X", "Y"): 1.0}  # X->Y unreachable from A
    gen = rfg.compute_generations(edges, root="A")
    assert gen == {"A": 0, "B": 1, "C": 2}, gen
    # unreachable nodes (X, Y) are omitted
    assert "X" not in gen and "Y" not in gen
    # root not present in any edge -> empty
    assert rfg.compute_generations({("A", "B"): 1.0}, root="Z") == {}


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


def test_threshold_edges_drops_minor():
    edges = {("A", "B"): 100.0, ("C", "D"): 0.05, ("E", "F"): 1.0}
    kept = rfg.threshold_edges(edges, threshold_pct=0.1)
    # cutoff = 0.1% of 100 = 0.1; 0.05 dropped, 1.0 kept
    assert ("A", "B") in kept
    assert ("E", "F") in kept
    assert ("C", "D") not in kept


def test_threshold_edges_empty():
    assert rfg.threshold_edges({}, 0.1) == {}


def test_time_average():
    import numpy as np
    rop = np.array([[1.0, 2.0], [3.0, 4.0]])
    avg = rfg.time_average(rop)
    np.testing.assert_allclose(avg, [2.0, 3.0])


def test_convert_units():
    import numpy as np
    T, P = 298.15, 101325.0
    r = np.array([1.0, 2.0])
    molec, ppbv_h = rfg.convert_units(r, T, P)
    expected_molec = r * 1e3 * 6.02214076e23 / 1e6
    np.testing.assert_allclose(molec, expected_molec, rtol=1e-9)
    C_total = P / (8.314462618 * T) / 1e3  # kmol/m^3
    expected_ppbv_h = r / C_total * 1e9 * 3600
    np.testing.assert_allclose(ppbv_h, expected_ppbv_h, rtol=1e-9)
    # sanity: 1 kmol/m^3/s ~= 6.022e20 molec/cm^3/s
    assert abs(molec[0] - 6.02214076e20) < 1e11


def test_build_dot_source_structure():
    edges = {("A", "B"): 10.0, ("B", "C"): 1.0}
    generations = {"A": 0, "B": 1, "C": 2}
    dot = rfg.build_dot_source(edges, {"A", "B", "C"}, generations,
                               top_labels=5, threshold_pct=0.0)
    assert dot.startswith("digraph flux")
    assert "rankdir=LR" in dot
    assert '"A" -> "B"' in dot
    assert '"B" -> "C"' in dot
    for sp in ("A", "B", "C"):
        assert f'"{sp}"' in dot
    # hierarchical: one rank=same group per generation column
    assert "rank=same" in dot
    # labeled edges must carry their unit so the figure is self-describing
    assert "ppbv/h" in dot, "edge labels must show the ppbv/h unit"


def test_write_edge_list(tmp_path):
    import csv
    edges = {("A", "B"): 10.0, ("B", "C"): 2.0}
    out = tmp_path / "edge_list.csv"
    rfg.write_edge_list(edges, out, T=298.15, P=101325.0)
    with open(out) as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 2
    assert (rows[0]["from"], rows[0]["to"]) == ("A", "B")  # largest first
    assert (rows[1]["from"], rows[1]["to"]) == ("B", "C")
    assert abs(float(rows[0]["avg_rop_kmol_m3_s"]) - 10.0) < 1e-9
    assert abs(float(rows[0]["frac_of_max"]) - 1.0) < 1e-9


def test_write_top_edges(tmp_path):
    edges = {("A", "B"): 10.0, ("B", "C"): 2.0, ("C", "D"): 0.5}
    out = tmp_path / "top.txt"
    rfg.write_top_edges(edges, out, top_n=2, T=298.15, P=101325.0)
    text = out.read_text()
    assert "A -> B" in text
    assert "B -> C" in text
    assert "C -> D" not in text  # only top 2


def test_replay_avg_rop_smoke(tmp_path):
    """Replay a 2-step synthetic state through the real mechanism."""
    import numpy as np
    import pandas as pd
    gas = _load_gas()
    names = gas.species_names
    X = np.zeros(gas.n_species)
    X[gas.species_index("N2")] = 0.999
    X[gas.species_index("C5H8")] = 0.001
    # Build the wide DataFrame in one pass (column-at-a-time fragments it and
    # raises pandas PerformanceWarnings — one per column).
    data = {"time": [0.0, 60.0]}
    for k, nm in enumerate(names):
        data[nm] = [float(X[k]), float(X[k])]
    df = pd.DataFrame(data)
    csv_path = tmp_path / "all_species_concentrations.csv"
    df.to_csv(csv_path, index=False)

    avg_rop, meta = rfg.replay_avg_rop(gas, csv_path)
    assert avg_rop.shape == (gas.n_reactions,)
    assert len(meta) == gas.n_reactions
    sample = meta[:5]
    assert all("equation" in m and "reactants" in m and "products" in m for m in sample)


def test_build_scheme_end_to_end(tmp_path):
    """build_scheme on the real all-species run produces the expected files."""
    results = CONVERTER_ROOT / "cantera_runner" / "examples" / "fixcit" / "results" / "sim_isoprene_constrained_nodil_allspec"
    csv_path = results / "all_species_concentrations.csv"
    if not csv_path.exists():
        import pytest
        pytest.skip("all-species re-run not present; run Task 2 first")
    gas = _load_gas()
    cache = tmp_path / "avg_rop.csv"
    avg_rop, meta = rfg.replay_avg_rop(gas, csv_path, cache_path=cache)
    out = tmp_path / "core"
    rfg.build_scheme(avg_rop, meta, rfg.CORE_NODES, out,
                     threshold_pct=0.1, top_labels=20)
    assert (out / "flux_graph.dot").exists()
    assert (out / "edge_list.csv").exists()
    assert (out / "top_edges.txt").exists()
    dot = (out / "flux_graph.dot").read_text()
    assert '"C5H8"' in dot
    assert "->" in dot
