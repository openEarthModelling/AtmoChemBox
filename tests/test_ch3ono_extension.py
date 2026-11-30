"""Byte compatibility of the FIXCIT mechanism extension."""
from pathlib import Path

from kpp_cantera_converter.postprocess.extend import add_ch3ono

ROOT = Path(__file__).resolve().parents[1]


def test_ch3ono_extension_preserves_reference_bytes():
    mechanisms = ROOT / "cantera_runner/examples/mcm"
    converted = (ROOT / "mechanisms/mcm_v3.3.1/mcm_isoprene_converted_v2.yaml").read_bytes().decode()
    expected = (mechanisms / "mcm_isoprene_ch3ono_v2.yaml").read_bytes().decode()
    assert add_ch3ono(converted) == expected
