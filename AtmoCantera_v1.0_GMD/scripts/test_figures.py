import sys
from pathlib import Path

import pandas as pd
import pytest


SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import archive
import fig5
import fig6
import fig6_edges


def test_recorded_rate_edges_keep_original_flux_graph_edge_set():
    edges = pd.DataFrame(
        {
            "from": ["A", "B", "C"],
            "to": ["B", "A", "D"],
            "avg_rop_kmol_m3_s": [1.0, 2.0, 3.0],
            "ppbv_h": [10.0, 20.0, 30.0],
        }
    )

    out = fig6._keep_original_edge_set(edges, [("A", "B"), ("B", "A")])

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

    out = fig6._clip_display_edges_to_nonnegative_node_net(edges, exempt_nodes={"A"})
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

    out = fig6._public_edge_table(edges)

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

    dot = fig6.build_dot_source(edges)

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

    dot = fig6.build_dot_source(edges)

    assert 'label="1.2"' in dot
    assert "ppbv/h" not in dot


def test_inset_has_separate_unit_with_superscript():
    svg = '<svg width="500pt" height="400pt" viewBox="0.00 0.00 500.00 400.00"></svg>'

    out = fig6._inset_svg(svg)

    assert "Observable map" in out
    assert "ISOPOOH: ISOP34OOH, ISOPAOOH, ISOPBOOH" in out
    assert "ISOPCOOH, ISOPDOOH, NISOPOOH" in out
    assert "IEPOX: IEPOXA, IEPOXB, IEPOXC" in out
    assert "Unit:" in out
    assert 'width="470.0"' in out
    assert "baseline-shift=\"super\"" in out
    assert "Edge labels:" not in out
    assert "h^-1" not in out


ONE_BILLION_PPBV_PER_HOUR = fig6_edges.M_AIR / 3600.0        # in molec cm-3 s-1
NODES = ("A", "C")


def test_an_edge_is_the_time_mean_of_the_recorded_net_rate():
    table = pd.DataFrame({"time": [0.0, 1800.0, 3600.0], "ROP_Rxn_1_A = C": [ONE_BILLION_PPBV_PER_HOUR] * 3})
    edges = fig6_edges.compute_visible_edges_from_rate_table(table, node_set=NODES, time_window_h=(0.0, 1.0))

    assert list(zip(edges["from"], edges["to"])) == [("A", "C")]
    assert edges["ppbv_h"].tolist() == pytest.approx([1e9])


def test_a_negative_net_rate_gives_the_edge_the_other_way_round():
    table = pd.DataFrame({"time": [0.0, 1800.0, 3600.0], "ROP_Rxn_1_A = C": [-ONE_BILLION_PPBV_PER_HOUR] * 3})
    edges = fig6_edges.compute_visible_edges_from_rate_table(table, node_set=NODES, time_window_h=(0.0, 1.0))

    assert list(zip(edges["from"], edges["to"])) == [("C", "A")]
    assert edges["ppbv_h"].tolist() == pytest.approx([1e9])


def test_species_outside_the_node_set_do_not_make_edges():
    table = pd.DataFrame({"time": [0.0, 1800.0, 3600.0],
                          "ROP_Rxn_1_A + X = C + Y": [ONE_BILLION_PPBV_PER_HOUR] * 3})
    edges = fig6_edges.compute_visible_edges_from_rate_table(table, node_set=NODES, time_window_h=(0.0, 1.0))

    assert list(zip(edges["from"], edges["to"])) == [("A", "C")]


def test_edges_average_only_the_rows_inside_the_time_window():
    fast, slow = 50 * ONE_BILLION_PPBV_PER_HOUR, ONE_BILLION_PPBV_PER_HOUR
    table = pd.DataFrame({"time": [0.0, 1800.0, 3600.0, 5400.0, 7200.0],
                          "ROP_Rxn_1_A = C": [fast, fast, slow, slow, slow]})
    edges = fig6_edges.compute_visible_edges_from_rate_table(table, node_set=NODES, time_window_h=(1.0, 2.0))

    assert edges["ppbv_h"].tolist() == pytest.approx([1e9])


def test_tables_that_differ_only_in_the_written_digits_agree(tmp_path):
    old = tmp_path / "archived.csv"
    new = tmp_path / "redrawn.csv"
    old.write_text("t,x\n0.0,0.2567333643555142\n1.0,1.5\n")
    new.write_text("t,x\n0.0,0.25673336435551414\n1.0,1.5\n")

    assert archive.compare_files(old, new)[0] == "same numbers"


def test_a_changed_number_fails_the_comparison(tmp_path):
    old = tmp_path / "archived.csv"
    new = tmp_path / "redrawn.csv"
    old.write_text("t,x\n0.0,1.0\n1.0,2.0\n")
    new.write_text("t,x\n0.0,1.0\n1.0,2.1\n")

    assert archive.compare_files(old, new)[0].startswith("DIFFERENT")


def test_after_a_full_rerun_only_tables_had_to_be_redrawn(tmp_path, monkeypatch):
    archived = {"source_data/table.csv": b"x\n1\n", "figures/Fig3.png": b"png", "figures/Fig5.png": b"png"}
    for rel, content in archived.items():
        path = tmp_path / "archive" / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)
    redrawn = tmp_path / "redrawn"
    (redrawn / "figures").mkdir(parents=True)
    (redrawn / "figures/Fig5.png").write_bytes(b"png")
    monkeypatch.setattr(archive, "PAPER", tmp_path / "archive")
    monkeypatch.setattr(archive, "archived_files", lambda: [tmp_path / "archive" / rel for rel in archived])

    assert archive.compare_figures(redrawn) is True
    assert archive.compare_figures(redrawn, complete=True) is False

    (redrawn / "source_data").mkdir()
    (redrawn / "source_data/table.csv").write_bytes(b"x\n1\n")

    assert archive.compare_figures(redrawn, complete=True) is True


def test_figure_panels_use_species_with_peak_definitions():
    for panel in fig5.PANELS:
        for name in panel:
            assert name in fig5.SPECIES


def test_the_archive_takes_its_files_from_the_runs_the_examples_declare():
    from cantera_runner.cantera_sim.config import ENVIRONMENT_FILE, OUTPUT_FILES, RUN_MANIFEST
    from cantera_runner.examples.fixcit import case as fixcit
    from cantera_runner.examples.small_strato import case as strato

    files = archive.example_files()
    chamber = [Path(rel) for rel in (*files.fixcit_files.values(), *(
        f"{run_dir}/{name}" for run_dir in files.sensitivity.values() for name in files.sensitivity_files))]
    stratospheric = [Path(rel) for rel in files.strato_files]
    names_of_files = {*OUTPUT_FILES.values(), RUN_MANIFEST, ENVIRONMENT_FILE,
                      fixcit.PEAK_RATIOS_TABLE, strato.ENSEMBLE_TABLE}

    assert {path.parent.as_posix() for path in chamber} == {run.output for run in fixcit.RUNS.values()}
    assert {path.parent.as_posix() for path in stratospheric} == {strato.ENSEMBLE, *strato.RUNS}
    assert {path.name for path in chamber + stratospheric} <= names_of_files
    assert {Path(rel).parts[0] for rel in files.fixcit_files} == {"fixcit"}   # as archived
    assert files.strato_run == strato.OUTPUT and files.fixcit_paper == fixcit.PAPER.directory


def test_collect_takes_from_a_redraw_only_what_the_archive_holds(tmp_path, monkeypatch):
    archived = {"source_data/table.csv": b"old", "figures/panel.png": b"old", "figures/Fig5.png": b"manuscript"}
    for rel, content in archived.items():
        path = tmp_path / "archive" / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)
    redrawn = tmp_path / "redrawn"
    for rel, content in {"source_data/table.csv": b"new", "figures/panel.png": b"new",
                         "figures/panel.pdf": b"not archived", "figures/Fig5.png": b"redrawn"}.items():
        path = redrawn / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)
    monkeypatch.setattr(archive, "PAPER", tmp_path / "archive")
    monkeypatch.setattr(archive, "archived_files", lambda: [tmp_path / "archive" / rel for rel in archived])

    assert archive.copy_redrawn(redrawn) == 2

    root = tmp_path / "archive"
    assert (root / "source_data/table.csv").read_bytes() == b"new"
    assert (root / "figures/panel.png").read_bytes() == b"new"
    assert (root / "figures/Fig5.png").read_bytes() == b"manuscript"      # the file of the manuscript
    assert not (root / "figures/panel.pdf").exists()                      # nothing is added


def test_diurnal_source_tables_from_raw_checkpoints():
    from cantera_runner.examples.mcm_diurnal import benchmark, report, run_ensemble

    initial, pairs = report.figure_tables(archive.DATA / "mcm_diurnal/ensemble")
    expected = run_ensemble.initial_conditions()
    assert len(expected) == len(initial) == 32
    for row in initial:
        for species, value in expected[row["case"]].items():
            assert float(row[f"{species}_ppbv"]) == value
    assert initial == benchmark.read_rows(archive.SOURCE_DATA / "fig4_initial_conditions.csv")
    assert len(pairs) == len({(p["case"], p["time_s"], p["species"]) for p in pairs}) == 1024
    assert {p["time_s"] for p in pairs} == {10800, 32400, 54000, 75600}
    assert [{k: str(v) for k, v in p.items()} for p in pairs] == benchmark.read_rows(
        archive.SOURCE_DATA / "fig4_concentration_pairs.csv")
    maximum = max(pairs, key=lambda p: abs(p["delta_ppbv"]))
    assert maximum["species"] == "O3"
    assert f'{abs(maximum["delta_ppbv"]):.2e}' == "2.39e-05"
    assert max(abs(p["delta_ppbv"]) for p in pairs if p["species"] != "O3") < 7e-6


def test_day_one_medians_are_from_archived_continuous_runs():
    from cantera_runner.examples.mcm_diurnal import report

    times = report.day_one_seconds(archive.DATA / "mcm_diurnal/timing")
    assert {name: round(value, 2) for name, value in times.items()} == {"kpp": 0.39, "atmo": 2.35}


def test_fixcit_smoothing_never_crosses_lighting_boundaries():
    seconds = pd.Series([3995, 3996, 3997, 14795, 14796, 14797])
    values = pd.Series([1., 10., 10., 10., 2., 2.])
    assert list(fig5.smooth_inorganic_curve(seconds, values)) == list(values)


def test_compare_png_counts_a_pixel_once_even_if_multiple_channels_change(tmp_path):
    from PIL import Image

    original, redraw = tmp_path / "old.png", tmp_path / "new.png"
    img = Image.new("RGBA", (2, 2), "white")
    img.save(original)
    img.save(redraw, compress_level=0)
    assert archive.pixels_differ(redraw, original) == "metadata"
    img.putpixel((1, 1), (253, 254, 255, 250))
    img.save(redraw)
    assert archive.pixels_differ(redraw, original) == "25.0 % of the pixels, by at most 5/255"
