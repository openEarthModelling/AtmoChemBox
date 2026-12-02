"""Species constraints used by the FIXCIT hybrid case."""

from cantera_runner.examples.fixcit.case import resolve_constraint_config


def test_hybrid_mode_prescribes_isoprene_and_initializes_radicals():
    initial, constrained = resolve_constraint_config("hybrid")

    assert constrained["isoprene"][0] == "C5H8"
    assert "isoprene" not in initial
    assert initial["oh"][0] == "OH"
    assert "oh" not in constrained
