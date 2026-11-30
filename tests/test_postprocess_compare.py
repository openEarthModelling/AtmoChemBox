"""The comparison behind the conversion gates (``scripts/convert_*.sh``).

A gate must accept a mechanism that a different numerical library wrote: floats
and the numbers inside provenance notes may differ in their last digit, nothing
else may.
"""
import subprocess
import sys

import pytest

from kpp_cantera_converter.postprocess.compare import same_text, same_yaml

NOTE = "mcm-zenith l=5.804e-06,m=1.092,n=0.377;tier=fit;scale=0.6325849439158224"
RTOL = 1e-12


def test_floats_compare_within_the_tolerance():
    left = {"Troe": {"A": 0.3000000000000009}, "low": [1.9e-31, 0.0]}
    assert same_yaml(left, {"Troe": {"A": 0.3}, "low": [1.9e-31, 0.0]}, RTOL)
    assert not same_yaml(left, {"Troe": {"A": 0.3}, "low": [1.9e-31 * (1 + 1e-9), 0.0]}, RTOL)


@pytest.mark.parametrize("other, equal", [
    # the last digit of a fitted scale, or of a parameter: the same note
    ("mcm-zenith l=5.804e-06,m=1.092,n=0.377;tier=fit;scale=0.6325849439158225", True),
    ("mcm-zenith l=5.8040000000000004e-06,m=1.092,n=0.377;tier=fit;scale=0.6325849439158224", True),
    # other words, another integer, a number beyond the tolerance: different notes
    ("mcm-zenith l=5.804e-06,m=1.092,n=0.377;tier=anchor;scale=0.6325849439158224", False),
    ("mcm-zenith l=5.804e-06,m=1.092,n=0.377;tier=fit;scale=0.7325849439158224", False),
    ("geoschem PHOTOL(77);tier=fit;scale=1.5", False),
])
def test_numbers_inside_a_string(other, equal):
    assert same_text(NOTE, other, RTOL) is equal


def test_integers_inside_a_string_are_compared_exactly():
    assert same_text("C51NO3 Pj_77 scale=1.5", "C51NO3 Pj_77 scale=1.5000000000000002", RTOL)
    assert not same_text("C51NO3 Pj_77", "C52NO3 Pj_77", RTOL)
    assert not same_text("Pj_77", "Pj_78", RTOL)


def test_structure_must_agree():
    reaction = {"equation": "A => B", "type": "wrf-photolysis", "channels": [{"name": "Pj_a", "scale": 1.5}],
                "note": NOTE}
    assert same_yaml(reaction, {**reaction, "note": NOTE.replace("8224", "8225")}, RTOL)
    assert not same_yaml(reaction, {**reaction, "note": NOTE, "duplicate": True}, RTOL)
    assert not same_yaml(reaction, {**reaction, "channels": reaction["channels"] * 2}, RTOL)
    assert not same_yaml(reaction, {k: v for k, v in reaction.items() if k != "note"}, RTOL)
    assert not same_yaml({"a": 1}, {"a": True}, RTOL)


def test_command_line(tmp_path):
    def gate(left, right):
        a, b = tmp_path / "a.yaml", tmp_path / "b.yaml"
        a.write_text(left)
        b.write_text(right)
        return subprocess.run([sys.executable, "-m", "kpp_cantera_converter.postprocess.compare",
                               str(a), str(b), "--rtol", "1e-12"], capture_output=True, text=True)
    body = "reactions:\n- equation: A => B\n  note: '" + NOTE + "'\n"
    done = gate(body, body.replace("8224", "8225"))
    assert done.returncode == 0 and "YAML-equivalent within rtol=1e-12" in done.stdout
    failed = gate(body, body.replace("tier=fit", "tier=anchor"))
    assert failed.returncode == 1 and failed.stderr.startswith("DIFF: ")
