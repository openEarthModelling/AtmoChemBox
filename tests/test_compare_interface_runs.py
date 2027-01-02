import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from compare_interface_runs import BASELINE, CASES, verify_revisions, worst


def test_original_noise_and_peak_set_the_species_limit():
    legacy = pd.DataFrame({"A": [0.0, 1.0], "B": [0.0, 0.0]}, index=[0, 60])
    baseline = {key: legacy.copy() for key in CASES}
    baseline["noise"].loc[60, "A"] += 1e-5
    new = legacy.copy()
    new.loc[60, "A"] += 4e-5
    new.loc[60, "B"] = 1e-11
    assert worst("states", baseline, new, "interfaces")["passed"]
    new.loc[60, "A"] += 2e-5
    result = worst("states", baseline, new, "interfaces")
    assert (result["passed"], result["name"], result["sample"]) == (False, "A", "60")
    with pytest.raises(ValueError, match="identities"):
        worst("states", baseline, new.rename(columns={"A": "X"}), "interfaces")


@pytest.mark.parametrize("field", ["flux", "alkalinity", "withdrawals"])
def test_small_integrals_do_not_inherit_the_concentration_floor(field):
    expected = pd.DataFrame({"active": [1e-20], "off": [0.0]})
    baseline = {key: expected for key in CASES}
    for key in expected:
        actual = expected.copy()
        actual.loc[0, key] += 1e-21
        result = worst(field, baseline, actual, "legacy")
        assert not result["passed"] and result["name"] == key


def test_full_runs_must_use_the_three_requested_revision_pairs():
    host, cms = "a" * 40, "b" * 40
    adapted = dict(host=host, cms=BASELINE["cms"])
    candidate = dict(host=host, cms=cms)
    verify_revisions((BASELINE, adapted, candidate), host, cms)
    for heads in (
        (BASELINE, adapted, adapted),
        (BASELINE, BASELINE, candidate),
        (BASELINE, candidate, adapted),
        (adapted, adapted, candidate),
        (BASELINE, adapted, dict(candidate, host="c" * 40)),
        (BASELINE, adapted, dict(candidate, cms="d" * 40)),
    ):
        with pytest.raises(ValueError, match="revisions"):
            verify_revisions(heads, host, cms)
    with pytest.raises(ValueError, match="revisions"):
        verify_revisions((BASELINE, adapted, adapted), host, BASELINE["cms"])
    with pytest.raises(ValueError, match="revisions"):
        verify_revisions((BASELINE, BASELINE, dict(candidate, host=BASELINE["host"])),
                         BASELINE["host"], cms)
