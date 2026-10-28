"""Tests for scripts/tuv_photolysis.py — pure helpers, TUV-x mocked out.

The real calculator is never built: build_evaluator / get_tuvx_calculator are
monkeypatched, so these tests pin the mapping validation, the unified
surface-layer rule, and the shared CSV schema without touching musica.
"""

import importlib
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
tuv_photolysis = importlib.import_module("tuv_photolysis")


class FakeVar:
    """Minimal xarray-like variable: .dims, .isel, .values."""

    def __init__(self, values, dims):
        self.values = values
        self.dims = dims

    def isel(self, indexers=None, **kwargs):
        mapping = indexers if indexers is not None else kwargs
        (idx,) = mapping.values()
        return FakeVar(self.values[idx], self.dims[1:])


class FakeDataset(dict):
    pass


class FakeCalculator:
    """Returns a (n_vert, n_label) rate-constant table per run()."""

    photolysis_rate_names = sorted(
        {t for t in tuv_photolysis.CHANNEL_MAP.values() if t is not None})

    def __init__(self, values=None, dims=("vertical_midpoint", "label")):
        n = len(self.photolysis_rate_names)
        self.table = values if values is not None else [[1.0e-4] * n, [2.0e-4] * n]
        self.dims = dims
        self.calls = []

    def run(self, sza, earth_sun_distance):
        self.calls.append((sza, earth_sun_distance))
        ds = FakeDataset()
        ds["photolysis_rate_constants"] = FakeVar(self.table, self.dims)
        return ds


@pytest.fixture
def column():
    return {label: i for i, label in enumerate(FakeCalculator.photolysis_rate_names)}


def test_channel_map_covers_exactly_the_mechanism_union():
    """The 42 entries are the exact Pj_* union referenced by the WRF
    mechanisms — the provenance contract documented in the module docstring."""
    assert len(tuv_photolysis.CHANNEL_MAP) == 42
    assert "Pj_no2" in tuv_photolysis.CHANNEL_MAP
    assert "Pj_o31d" in tuv_photolysis.CHANNEL_MAP
    assert "Pj_O2" in tuv_photolysis.CHANNEL_MAP
    # chlorine block: exact TUV-x labels exist for Cl2/HOCl/ClNO2
    assert tuv_photolysis.CHANNEL_MAP["Pj_cl2"] == "Cl2+hv->Cl+Cl"
    assert tuv_photolysis.CHANNEL_MAP["Pj_hocl"] == "HOCl+hv->HO+Cl"
    assert tuv_photolysis.CHANNEL_MAP["Pj_clno2"] == "ClNO2+hv->Cl+NO2"
    # FMCL = formyl chloride: no ClCHO channel in TUV-x -> pinned to zero
    assert tuv_photolysis.CHANNEL_MAP["Pj_fmcl"] is None


def test_surface_j_night_is_zero_without_evaluating(column):
    calc = FakeCalculator()
    row = tuv_photolysis.surface_j(calc, column, sza_deg=95.0, esd_au=1.014)
    assert row == {ch: 0.0 for ch in tuv_photolysis.CHANNEL_MAP}
    assert calc.calls == []          # night short-circuits before tuvx.run


def test_surface_j_daylight_uses_unified_lowest_layer_rule(column):
    """Midpoint grid: index 0 = surface (bottom-up), same rule as diurnal."""
    n = len(column)
    calc = FakeCalculator(values=[[1.0e-4] * n, [5.0e-4] * n])
    row = tuv_photolysis.surface_j(calc, column, sza_deg=30.0, esd_au=1.014)
    assert row["Pj_no2"] == pytest.approx(1.0e-4)     # surface layer, not layer 1
    assert row["Pj_fmcl"] == 0.0                      # None-mapped channel
    assert len(calc.calls) == 1
    sza, esd = calc.calls[0]
    assert sza == pytest.approx(0.5236, abs=1e-3)     # 30 deg in radians
    assert esd == pytest.approx(1.014)


def test_surface_j_falls_back_to_edge_grid(column):
    n = len(column)
    calc = FakeCalculator(values=[[7.0e-4] * n], dims=("vertical_edge", "label"))
    row = tuv_photolysis.surface_j(calc, column, sza_deg=30.0, esd_au=1.014)
    assert row["Pj_no2"] == pytest.approx(7.0e-4)


def test_build_evaluator_rejects_unknown_labels(monkeypatch):
    class BadCalculator:
        photolysis_rate_names = ["NO2+hv->NO+O(3P)"]   # one label only

    monkeypatch.setattr(tuv_photolysis, "get_tuvx_calculator", BadCalculator)
    with pytest.raises(SystemExit, match="not in the TUV-x config"):
        tuv_photolysis.build_evaluator()


def test_write_table_schema_is_shared_between_modes(tmp_path):
    out = tmp_path / "table.csv"
    channels = sorted(tuv_photolysis.CHANNEL_MAP)
    row = {ch: 1.0e-5 for ch in channels}
    tuv_photolysis.write_table(str(out), [(0.0, row), (3600.0, row)])
    lines = out.read_text().strip().splitlines()
    assert lines[0] == "t_s," + ",".join(channels)
    assert lines[1].startswith("0,")                  # t_s formatted %.0f
    assert lines[2].startswith("3600,")


def test_run_frozen_writes_exactly_one_row(tmp_path, monkeypatch, column):
    calc = FakeCalculator()
    monkeypatch.setattr(tuv_photolysis, "build_evaluator", lambda: (calc, column))
    out = tmp_path / "photolysis_j.csv"
    args = type("Args", (), {"out": str(out), "sza_deg": 30.0, "esd_au": 1.014})()
    tuv_photolysis.run_frozen(args)
    lines = out.read_text().strip().splitlines()
    assert len(lines) == 2                            # header + one data row
    assert lines[1].startswith("0,")


def test_write_solar_schema(tmp_path):
    """Sidecar: the pvlib solar geometry that drove each J row, persisted at
    generation time (never recomputed downstream)."""
    out = tmp_path / "solar.csv"
    tuv_photolysis.write_solar(
        str(out), [(0.0, 30.0, 1.014), (3600.0, 95.123456, 1.016692)])
    lines = out.read_text().strip().splitlines()
    assert lines[0] == "t_s,apparent_zenith_deg,earth_sun_distance_au"
    assert lines[1] == "0,30.000000,1.0140000000"
    assert lines[2] == "3600,95.123456,1.0166920000"


def test_run_frozen_writes_solar_sidecar(tmp_path, monkeypatch, column):
    """Frozen sidecar lands next to the J table with the scenario SZA/ESD."""
    calc = FakeCalculator()
    monkeypatch.setattr(tuv_photolysis, "build_evaluator", lambda: (calc, column))
    out = tmp_path / "photolysis_j.csv"
    args = type("Args", (), {"out": str(out), "sza_deg": 30.0, "esd_au": 1.014})()
    tuv_photolysis.run_frozen(args)
    lines = (tmp_path / "photolysis_solar.csv").read_text().strip().splitlines()
    assert len(lines) == 2
    assert lines[1] == "0,30.000000,1.0140000000"
