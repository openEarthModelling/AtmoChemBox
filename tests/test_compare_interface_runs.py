import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from compare_interface_runs import CASES, worst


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
