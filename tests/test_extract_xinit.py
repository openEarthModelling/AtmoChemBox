"""Tests for scripts/extract_xinit_defaults.py — X_INIT externalization.

extract() re-derives the per-mechanism initial-condition tables from
julia_runner/drivers/wrf_box.jl (32 X_INIT blocks) plus the geoschem alias
mirror (geoschem_fullchem_tuvx_1480 = the 14.5.0 entry, wrf_box.jl's
`xinit_key` fallback made explicit — 33 keys); the committed julia_runner/data/xinit_defaults.json
artifact is its flat-JSON serialization.  Species keys keep the case each
mechanism's spc file uses (cb05_* are lowercase) — quoting in the JSON is
what keeps keys like "no" from being read as booleans by YAML 1.1 loaders.
"""

import importlib
import json
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
extract_xinit = importlib.import_module("extract_xinit_defaults")

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
with open(os.path.join(REPO, "julia_runner", "drivers", "wrf_box.jl"), encoding="utf-8") as f:
    WRF_BOX_SRC = f.read()
ARTIFACT = os.path.join(REPO, "julia_runner", "data", "xinit_defaults.json")


def _xinit():
    return extract_xinit.extract(WRF_BOX_SRC)


def test_extract_finds_all_32_mechanisms():
    # 32 X_INIT blocks + the geoschem_fullchem_tuvx_1480 alias mirror
    assert len(_xinit()) == 33


def test_cbm4_spot_values():
    x = _xinit()
    assert x["cbm4"]["O3"] == 40e-9
    assert "CH4" not in x["cbm4"]


def test_racm_spot_values():
    x = _xinit()
    assert x["racm"]["NO"] == 0.5e-9
    assert x["racm"]["ISO"] == 2e-9


def test_cb05_sorg_aq_keeps_lowercase_species():
    assert _xinit()["cb05_sorg_aq"]["o3"] == 40e-9


def test_geoschem_fullchem_tuvx_moh():
    assert _xinit()["geoschem_fullchem_tuvx"]["MOH"] == 1e-9


def test_every_mechanism_carries_the_standard_carrier_set():
    for name, species in _xinit().items():
        assert species["N2"] == 0.779, name
        assert species["H2O"] == 1.2e-2, name
        assert species["O2"] == 0.209, name


def test_xinit_defaults_preserve_species_case():
    x = _xinit()
    assert all(isinstance(mech, str) for mech in x)
    assert all(isinstance(k, str) for species in x.values() for k in species)
    assert "NO" in x["racm"]
    assert "no" in x["cb05_sorg_aq"]


def test_committed_artifact_roundtrips_with_case_preserved():
    with open(ARTIFACT, encoding="utf-8") as f:
        text = f.read()
    assert "\n" not in text
    parsed = json.loads(text)
    x = _xinit()
    assert set(parsed) == set(x)
    for mech, species in x.items():
        assert set(parsed[mech]) == set(species), mech
        for k, v in species.items():
            # f"{v:.12e}" carries 13 significant digits: doubles are recovered
            # to within ~1e-12 relative, not necessarily bit-exact.
            assert math.isclose(parsed[mech][k], v, rel_tol=1e-12), (mech, k)
    assert "NO" in parsed["racm"]
    assert "no" in parsed["cb05_sorg_aq"]
