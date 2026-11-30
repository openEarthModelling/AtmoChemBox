import sys
from pathlib import Path

import pandas as pd
import pytest


SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import fig_6_flux_graph


def test_recorded_rate_edges_keep_original_flux_graph_edge_set():
    edges = pd.DataFrame(
        {
            "from": ["A", "B", "C"],
            "to": ["B", "A", "D"],
            "avg_rop_kmol_m3_s": [1.0, 2.0, 3.0],
            "ppbv_h": [10.0, 20.0, 30.0],
        }
    )

    out = fig_6_flux_graph._keep_original_edge_set(edges, [("A", "B"), ("B", "A")])

    assert list(zip(out["from"], out["to"])) == [("A", "B"), ("B", "A")]


def test_display_edges_do_not_show_negative_node_net():
    edges = pd.DataFrame(
        {
            "from": ["A", "B", "B", "C"],
            "to": ["B", "C", "A", "D"],
            "avg_rop_kmol_m3_s": [4.0, 5.0, 1.0, 5.0],
            "ppbv_h": [4.0, 5.0, 1.0, 5.0],
        }
    )

    out = fig_6_flux_graph._clip_display_edges_to_nonnegative_node_net(edges, exempt_nodes={"A"})
    rows = out.set_index(["from", "to"])

    assert rows.loc[("B", "C"), "raw_ppbv_h"] == 5.0
    assert rows.loc[("B", "A"), "raw_ppbv_h"] == 1.0
    assert rows.loc[("B", "C"), "ppbv_h"] == pytest.approx(5.0 * 4.0 / 6.0)
    assert rows.loc[("B", "A"), "ppbv_h"] == pytest.approx(1.0 * 4.0 / 6.0)
    assert out.loc[out["from"].eq("B"), "ppbv_h"].sum() == pytest.approx(out.loc[out["to"].eq("B"), "ppbv_h"].sum())
    assert out.loc[out["from"].eq("C"), "ppbv_h"].sum() == pytest.approx(out.loc[out["to"].eq("C"), "ppbv_h"].sum())


def test_public_edge_table_can_drop_raw_columns():
    edges = pd.DataFrame(
        {
            "from": ["A"],
            "to": ["B"],
            "avg_rop_kmol_m3_s": [1.0],
            "ppbv_h": [2.0],
            "raw_avg_rop_kmol_m3_s": [3.0],
            "raw_ppbv_h": [4.0],
            "raw_molec_cm3_s": [5.0],
        }
    )

    out = fig_6_flux_graph._public_edge_table(edges)

    assert not any(col.startswith("raw_") for col in out.columns)
    assert out.loc[0, "ppbv_h"] == 2.0


def test_build_dot_source_uses_original_ellipse_nodes_not_budget_tables():
    edges = pd.DataFrame(
        {
            "from": ["A"],
            "to": ["B"],
            "avg_rop_kmol_m3_s": [1.0e-12],
            "ppbv_h": [1.23],
        }
    )

    dot = fig_6_flux_graph.build_dot_source(edges)

    assert "shape=ellipse" in dot
    assert "<TABLE" not in dot
    assert "P " not in dot
    assert "Net " not in dot


def test_edge_labels_show_values_without_repeated_units():
    edges = pd.DataFrame(
        {
            "from": ["A"],
            "to": ["B"],
            "avg_rop_kmol_m3_s": [1.0e-12],
            "ppbv_h": [1.23],
        }
    )

    dot = fig_6_flux_graph.build_dot_source(edges)

    assert 'label="1.2"' in dot
    assert "ppbv/h" not in dot


def test_inset_has_separate_unit_with_superscript():
    svg = '<svg width="500pt" height="400pt" viewBox="0.00 0.00 500.00 400.00"></svg>'

    out = fig_6_flux_graph._inset_svg(svg)

    assert "Observable map" in out
    assert "ISOPOOH: ISOP34OOH, ISOPAOOH, ISOPBOOH" in out
    assert "ISOPCOOH, ISOPDOOH, NISOPOOH" in out
    assert "IEPOX: IEPOXA, IEPOXB, IEPOXC" in out
    assert "Unit:" in out
    assert 'width="470.0"' in out
    assert "baseline-shift=\"super\"" in out
    assert "Edge labels:" not in out
    assert "h^-1" not in out
