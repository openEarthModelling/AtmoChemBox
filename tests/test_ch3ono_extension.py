"""The reference MCM intermediate regenerates the shipped FIXCIT mechanism."""
from pathlib import Path

from kpp_cantera_converter.postprocess.chamber import postprocess_for_chamber
from kpp_cantera_converter.postprocess.extend import add_ch3ono

ROOT = Path(__file__).resolve().parents[1]


def test_frozen_chamber_mechanism_is_reproducible(tmp_path):
    converted = ROOT / "mechanisms/mcm_v3.3.1/mcm_isoprene_converted_v2.yaml"
    expected = ROOT / "cantera_runner/examples/fixcit/mechanism/mcm_isoprene_ch3ono_chamber.yaml"
    extended = tmp_path / "ch3ono.yaml"
    extended.write_text(add_ch3ono(converted.read_text(encoding="utf-8")), encoding="utf-8")
    chamber = tmp_path / "chamber.yaml"
    postprocess_for_chamber(extended, chamber)
    assert chamber.read_bytes() == expected.read_bytes()
