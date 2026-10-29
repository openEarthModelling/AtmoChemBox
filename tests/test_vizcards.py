"""Tests for ``webapp.vizcards`` — the pure visualization layer (Task 7).

Fixtures are two tiny run CSVs on DIFFERENT time grids and lengths
(600 s diurnal-style, 13 rows vs 1800 s frozen-style, 7 rows) with
mechanism-typical species casing (upper-case ``O3``/``NO`` vs lower-case
``o3``/``no``).  They cover:

- unit conversions pinned by the plan's Global Constraints (ppb round trip
  at ``C_AIR`` = 40.875 mol/m³, molec/cm³ factor, mol/m³ identity),
- carrier pseudo-species (``M_eff_*``) and ``t_s`` hidden from pickers,
  ``NO`` kept verbatim as a string,
- concept→species resolution through the crosswalk (per-mech, raw
  passthrough, unmapped → ``None``),
- Review Focus 3: mixed-grid series keep their native ``t_s`` axes — no
  interpolation, no reindexing — and ``export_csv`` carries both runs' rows
  on their own grids,
- the Panel card smoke: ``panel()`` returns a viewable, forced Bokeh
  renders succeed, and toggling ``log_y`` / ``view`` rebuilds without error.
"""

from __future__ import annotations

import io

import bokeh.plotting as bokeh_plotting
import holoviews as hv
import numpy as np
import pandas as pd
import pytest
from bokeh.models import Legend
from panel.viewable import Viewable

from webapp.vizcards import (
    SeriesSpec,
    VisualizationCard,
    convert,
    export_csv,
    picker_species,
    read_run_csv,
    resolve_selection,
)

#: run A grid — diurnal-style 600 s saveat, 13 rows (0..7200 s)
GRID_A = np.arange(0, 7200 + 1, 600, dtype=float)

#: run B grid — frozen-style 1800 s saveat, 7 rows (0..10800 s)
GRID_B = np.arange(0, 10800 + 1, 1800, dtype=float)


def _write_run_csv(path, grid, species_columns):
    """Deterministic tiny run CSV: ``t_s,<SPECIES>`` in mol/m³."""
    data = {"t_s": grid}
    for name, base_mol_m3 in species_columns.items():
        data[name] = base_mol_m3 * (1.0 + 0.25 * np.sin(grid / 1800.0))
    pd.DataFrame(data).to_csv(path, index=False)


@pytest.fixture(scope="module")
def csv_a(tmp_path_factory):
    path = tmp_path_factory.mktemp("viz_a") / "runA_box_states.csv"
    _write_run_csv(
        path,
        GRID_A,
        {
            "O3": 40e-9 * 40.875,  # 40 ppb at the default C_AIR
            "NO": 0.5e-9 * 40.875,
            "OH": 2e-13 * 40.875,
            "M_eff_175": 1.0e-6,  # internal carrier — never pickable
        },
    )
    return path


@pytest.fixture(scope="module")
def csv_b(tmp_path_factory):
    path = tmp_path_factory.mktemp("viz_b") / "runB_box_states.csv"
    _write_run_csv(
        path,
        GRID_B,
        {"o3": 40e-9 * 40.875, "no": 0.5e-9 * 40.875, "oh": 2e-13 * 40.875},
    )
    return path


# --------------------------------------------------------------------- pure


def test_read_run_csv(csv_a, csv_b):
    df = read_run_csv(csv_a)
    assert isinstance(df, pd.DataFrame)
    assert list(df.columns) == ["t_s", "O3", "NO", "OH", "M_eff_175"]
    assert len(df) == 13
    assert df["t_s"].iloc[0] == 0.0 and df["t_s"].iloc[-1] == 7200.0

    df_b = read_run_csv(csv_b)
    assert list(df_b.columns) == ["t_s", "o3", "no", "oh"]  # case untouched
    assert len(df_b) == 7


def test_convert_units():
    x = 40e-9 * 40.875  # 40 ppb expressed as mol/m³ at the default C_AIR
    assert convert([x], "ppb")[0] == pytest.approx(40.0)
    assert convert(np.array([1.0]), "molec_cm3")[0] == pytest.approx(6.02214076e17)
    arr = np.array([1.0, 2.5])
    assert np.array_equal(convert(arr, "mol_m3"), arr)  # identity
    # C_AIR is a knob: halving it doubles the ppb reading
    assert convert([x], "ppb", c_air=40.875 / 2.0)[0] == pytest.approx(80.0)
    with pytest.raises(ValueError):
        convert([x], "ppm")


def test_picker_species_hides_carriers(csv_a, csv_b):
    # M_eff_175 and t_s excluded, order preserved, NO present as a string
    assert picker_species(read_run_csv(csv_a)) == ["O3", "NO", "OH"]
    assert picker_species(read_run_csv(csv_b)) == ["o3", "no", "oh"]


def test_resolve_selection_via_crosswalk():
    crosswalk = {"ISOP_PARENT": {"racm": "ISO", "cbm4": "ISOP"}}
    assert resolve_selection("racm", "ISOP_PARENT", crosswalk) == "ISO"
    assert resolve_selection("cbm4", "ISOP_PARENT", crosswalk) == "ISOP"
    # concept known but unmapped for this mechanism -> None
    assert resolve_selection("saprc99", "ISOP_PARENT", crosswalk) is None
    # raw species name (not a crosswalk concept) passes through verbatim
    assert resolve_selection("racm", "OH", crosswalk) == "OH"


def test_mixed_grid_series_keep_native_axes(csv_a, csv_b):
    df_a = read_run_csv(csv_a)
    df_b = read_run_csv(csv_b)
    spec_a = SeriesSpec(
        run_id="runA",
        species="O3",
        label="runA: O3",
        t_s=df_a["t_s"].to_numpy(dtype=float),
        values=convert(df_a["O3"].to_numpy(dtype=float), "ppb"),
    )
    spec_b = SeriesSpec(
        run_id="runB",
        species="o3",
        label="runB: o3",
        t_s=df_b["t_s"].to_numpy(dtype=float),
        values=convert(df_b["o3"].to_numpy(dtype=float), "ppb"),
    )

    # each series keeps its OWN t_s array, unchanged, at its own length
    assert (len(spec_a.t_s), len(spec_b.t_s)) == (13, 7)
    assert np.array_equal(spec_a.t_s, GRID_A)
    assert np.array_equal(spec_b.t_s, GRID_B)

    out = export_csv([spec_a, spec_b], "ppb")
    back = pd.read_csv(io.StringIO(out))
    assert list(back.columns) == ["run", "species", "t_s", "ppb"]
    rows_a = back[back["run"] == "runA"]
    rows_b = back[back["run"] == "runB"]
    # both runs' rows present, on their own grids, nothing interpolated
    assert len(rows_a) == 13 and len(rows_b) == 7
    assert np.array_equal(rows_a["t_s"].to_numpy(), GRID_A)
    assert np.array_equal(rows_b["t_s"].to_numpy(), GRID_B)
    assert set(rows_a["t_s"]) <= set(GRID_A)
    assert set(rows_b["t_s"]) <= set(GRID_B)
    assert np.allclose(rows_a["ppb"].to_numpy(), spec_a.values)
    assert np.allclose(rows_b["ppb"].to_numpy(), spec_b.values)


# --------------------------------------------------------------------- card


def test_card_smoke(csv_a, csv_b):
    dfs = {"runA": read_run_csv(csv_a), "runB": read_run_csv(csv_b)}
    card = VisualizationCard(
        run_ids=["runA", "runB"],
        picks=["NO", "O3"],  # concept/raw mix; runB spells them lowercase
        data_fn=lambda run_id: dfs[run_id],
    )

    view = card.panel()
    assert isinstance(view, Viewable)
    overlay_plot = hv.renderer("bokeh").get_plot(view.object)
    legends = overlay_plot.state.select(Legend)
    assert legends, "legend present for a multi-series overlay"
    assert len(legends[0].items) == 4  # 2 runs x 2 picks
    assert legends[0].click_policy == "mute"  # Bokeh default, untouched
    assert any("Hover" in t.__class__.__name__ for t in overlay_plot.state.tools)

    # toggling log_y rebuilds without error (linear companion of the log view)
    card.log_y = False
    view_linear = card.panel()
    assert isinstance(view_linear, Viewable)
    assert view_linear.object is not view.object
    linear_plot = hv.renderer("bokeh").get_plot(view_linear.object)
    assert type(linear_plot.state.yaxis[0]).__name__ != "LogAxis"

    # ... and back to log: the rebuilt plot's y axis really is a Bokeh
    # LogAxis (pins the log half of the toggle; the linear half is above)
    card.log_y = True
    log_plot = hv.renderer("bokeh").get_plot(card.panel().object)
    assert type(log_plot.state.yaxis[0]).__name__ == "LogAxis"

    # toggling view switches to small multiples and rebuilds without error
    card.view = "small"
    view_small = card.panel()
    assert isinstance(view_small, Viewable)
    small_plot = hv.renderer("bokeh").get_plot(view_small.object)
    small_figs = list(small_plot.state.select({"type": bokeh_plotting.figure}))
    assert len(small_figs) == 4  # one mini panel per (run, pick) combination

    # and back to overlay, still fine
    card.view = "overlay"
    assert isinstance(card.panel(), Viewable)


def test_card_c_air_fn_converts_per_run_temperature(csv_a, csv_b):
    """ppb display uses each run's own air concentration when ``c_air_fn``
    is wired: the same mol/m³ input reads in the exact ``c_air`` ratio
    (40.875 is 101325/(R·298.15); a 310 K run converts with its own)."""
    dfs = {"runA": read_run_csv(csv_a), "runB": read_run_csv(csv_b)}
    c_air_a = 101325.0 / (8.314462618 * 298.15)  # runA's temperature
    c_air_b = 101325.0 / (8.314462618 * 310.0)  # runB's temperature
    card = VisualizationCard(
        run_ids=["runA", "runB"],
        picks=["O3", "o3"],  # raw names both runs spell differently
        unit="ppb",
        data_fn=lambda run_id: dfs[run_id],
        c_air_fn=lambda run_id: c_air_a if run_id == "runA" else c_air_b,
    )
    specs = {s.run_id: s for s in card._series()}
    assert set(specs) == {"runA", "runB"}
    mol_m3 = 40e-9 * 40.875  # both CSVs' t=0 value for O3/o3, mol/m³
    assert specs["runA"].values[0] == pytest.approx(mol_m3 / c_air_a * 1e9)
    assert specs["runB"].values[0] == pytest.approx(mol_m3 / c_air_b * 1e9)
    # same input, ppb readings in the exact inverse c_air ratio
    ratio = specs["runA"].values[0] / specs["runB"].values[0]
    assert ratio == pytest.approx(c_air_b / c_air_a)


def test_card_without_c_air_fn_keeps_298K_constant(csv_a):
    """Default ``c_air_fn=None`` keeps the fixed 40.875 mol/m³ behavior."""
    dfs = {"runA": read_run_csv(csv_a)}
    card = VisualizationCard(
        run_ids=["runA"],
        picks=["O3"],
        unit="ppb",
        data_fn=lambda run_id: dfs[run_id],
    )
    (spec,) = card._series()
    assert spec.values[0] == pytest.approx(40.0)  # 40e-9*40.875 at c_air 40.875
