"""Peak mixing ratios of a FIXCIT run against the observations."""
import numpy as np
import pandas as pd
import pytest

from cantera_runner.cantera_sim.config import OUTPUT_FILES
from cantera_runner.examples.fixcit.analysis import M_AIR, SPECIES, peak_ratios


def test_peaks_are_taken_inside_the_experiment_window_and_in_ppbv(tmp_path):
    run = tmp_path / "run"
    run.mkdir()
    # isoprene peaks at 1 h, O3 at 2 h; every other compared species follows O3
    time = np.array([0.0, 3600.0, 7200.0])
    ppbv = {"C5H8": [1.0, 2.0, 1.0]}
    for name, (components, _) in SPECIES.items():
        ppbv.setdefault(components[0], [1.0, 1.0, 3.0])
    table = pd.DataFrame({"time": time, **{name: M_AIR * 1e-9 * np.array(values) for name, values in ppbv.items()}})
    for components, _ in SPECIES.values():
        for component in components[1:]:
            table[component] = 0.0
    table.to_csv(run / OUTPUT_FILES["selected_species"], index=False)
    doy = np.array([10.0, 10.04, 10.06, 10.60])
    window = (10.0, 10.5)                      # 12 h
    obs = {"isoprene": pd.DataFrame({"doy": doy, "value": [1.0, 8.0, 4.0, 50.0]}),
           "o3": pd.DataFrame({"doy": doy, "value": [1.0, 2.0, 6.0, 9.0]})}
    for _, (_, obs_key) in SPECIES.items():
        obs.setdefault(obs_key, pd.DataFrame({"doy": doy, "value": [1.0, 1.0, 1.0, 1.0]}))

    table = peak_ratios(run, obs, window).set_index("species")

    assert table.loc["isoprene", "sim_peak_ppbv"] == pytest.approx(2.0)
    assert table.loc["isoprene", "t_sim_peak_h"] == pytest.approx(1.0)
    assert table.loc["isoprene", "obs_peak_ppbv"] == 8.0            # the 50 at 0.60 lies outside the window
    assert table.loc["isoprene", "t_obs_peak_h"] == pytest.approx(0.04 * 24.0)
    assert table.loc["isoprene", "sim_obs"] == pytest.approx(0.25)
    assert table.loc["O3", "sim_peak_ppbv"] == pytest.approx(3.0)
    assert table.loc["O3", "obs_peak_ppbv"] == 6.0
    assert list(table.index) == list(SPECIES)
