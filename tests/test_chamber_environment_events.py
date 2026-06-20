"""Tests for ChamberEnvironment event-boundary detection and OH/HO2 reset."""
import math
import numpy as np
import pandas as pd
from cantera_sim.environment import ChamberEnvironment


def _df(values, doys):
    return pd.DataFrame({"doy": doys, "value": values})


def _make_obs_data(j_no2_values, doys, ch3ono_values=None, oh_values=None, ho2_values=None):
    """Build a minimal obs_data dict that satisfies ChamberEnvironment._load_data
    (requires 'temperature' and 'h2o') plus event-detection signals."""
    data = {
        "temperature": _df([25.0] * len(doys), doys),
        "h2o": _df([0.01] * len(doys), doys),
        "j_no2": _df(j_no2_values, doys),
    }
    if ch3ono_values is not None:
        data["ch3ono"] = _df(ch3ono_values, doys)
    if oh_values is not None:
        data["oh"] = _df(oh_values, doys)
    if ho2_values is not None:
        data["ho2"] = _df(ho2_values, doys)
    return data


def test_detect_j_no2_lights_on_event():
    """A rising edge in J_NO2 (lights on) at doy 28.2 must be detected."""
    doys = [28.0, 28.1, 28.2, 28.3, 28.4]
    j_no2 = [0.0, 0.0, 0.008, 0.008, 0.008]
    obs_data = _make_obs_data(j_no2, doys)
    env = ChamberEnvironment(obs_data=obs_data, t_start_doy=28.0, t_end_doy=28.4)
    events = env._detect_events()
    assert any(math.isclose(e, 28.2, abs_tol=1e-9) for e in events), (
        f"expected lights-on event at doy 28.2, got {events}"
    )


def test_detect_j_no2_lights_off_event():
    """A falling edge in J_NO2 (lights off) must be detected."""
    doys = [28.0, 28.1, 28.2, 28.3, 28.4]
    j_no2 = [0.008, 0.008, 0.008, 0.0, 0.0]
    obs_data = _make_obs_data(j_no2, doys)
    env = ChamberEnvironment(obs_data=obs_data, t_start_doy=28.0, t_end_doy=28.4)
    events = env._detect_events()
    assert any(math.isclose(e, 28.3, abs_tol=1e-9) for e in events), (
        f"expected lights-off event at doy 28.3, got {events}"
    )


def test_detect_no_event_when_j_no2_flat():
    """Constant J_NO2 produces no events."""
    doys = [28.0, 28.1, 28.2, 28.3, 28.4]
    j_no2 = [0.008, 0.008, 0.008, 0.008, 0.008]
    obs_data = _make_obs_data(j_no2, doys)
    env = ChamberEnvironment(obs_data=obs_data, t_start_doy=28.0, t_end_doy=28.4)
    events = env._detect_events()
    assert events == []


def test_detect_ch3ono_injection_event():
    """A sharp rise in CH3ONO (injection) must be detected."""
    doys = [28.0, 28.1, 28.2, 28.3, 28.4]
    j_no2 = [0.008, 0.008, 0.008, 0.008, 0.008]  # flat -> no light events
    ch3ono = [0.0, 0.0, 50.0, 50.0, 50.0]  # injection at doy 28.2
    obs_data = _make_obs_data(j_no2, doys, ch3ono_values=ch3ono)
    env = ChamberEnvironment(obs_data=obs_data, t_start_doy=28.0, t_end_doy=28.4)
    events = env._detect_events()
    assert any(math.isclose(e, 28.2, abs_tol=1e-9) for e in events), (
        f"expected CH3ONO injection event at doy 28.2, got {events}"
    )


class _FakeGas:
    """Minimal stand-in for ct.Solution: enough for _reset_event_species to work
    (species_names, species_index, X get/set)."""

    P = 101325.0

    def __init__(self, species_names):
        self._names = list(species_names)
        self._X = np.zeros(len(species_names))

    @property
    def species_names(self):
        return self._names

    def species_index(self, name):
        return self._names.index(name)

    def reactions(self):
        return []

    @property
    def X(self):
        return self._X

    @X.setter
    def X(self, value):
        self._X = np.array([float(v) for v in value])

    @property
    def TP(self):
        return (298.15, 101325.0)

    @TP.setter
    def TP(self, value):
        pass  # no-op for tests


def test_set_gas_builds_event_reset_indices():
    """set_gas() must map event_reset_species to gas species indices."""
    doys = [28.0, 28.1, 28.2, 28.3, 28.4]
    obs_data = _make_obs_data(
        [0.0, 0.0, 0.008, 0.008, 0.008], doys,
        oh_values=[0.1, 0.2, 0.3, 0.4, 0.5],
        ho2_values=[10.0, 20.0, 30.0, 40.0, 50.0],
    )
    env = ChamberEnvironment(
        obs_data=obs_data,
        t_start_doy=28.0,
        t_end_doy=28.4,
        event_reset_species={
            "oh": ("OH", "pptv", 1e-5),
            "ho2": ("HO2", "pptv", 1e-5),
        },
    )
    gas = _FakeGas(["OH", "HO2", "N2"])
    env.set_gas(gas)
    assert env._event_reset_indices == {"oh": 0, "ho2": 1}
    assert set(env._event_interpolators.keys()) == {"oh", "ho2"}


def test_update_resets_oh_ho2_at_event_boundary():
    """When update() is called at/after an event DOY, OH and HO2 must be reset
    to their observed interpolation values exactly once per event."""
    doys = [28.0, 28.1, 28.2, 28.3, 28.4]
    obs_data = _make_obs_data(
        [0.0, 0.0, 0.008, 0.008, 0.008], doys,  # lights on at doy 28.2
        oh_values=[0.1, 0.2, 0.3, 0.4, 0.5],
        ho2_values=[10.0, 20.0, 30.0, 40.0, 50.0],
    )
    env = ChamberEnvironment(
        obs_data=obs_data,
        t_start_doy=28.0,
        t_end_doy=28.4,
        dt_step=60.0,
        kdil=0.0,
        wall_loss_iepox=False,
        event_reset_species={
            "oh": ("OH", "pptv", 1e-5),
            "ho2": ("HO2", "pptv", 1e-5),
        },
    )
    gas = _FakeGas(["OH", "HO2", "H2O", "N2", "O2", "AR"])
    env.set_gas(gas)

    # Before the event (doy 28.1 = t = 0.1*86400 = 8640 s): no reset yet.
    env.update(8640.0, gas)
    # OH/HO2 were never set; FakeGas starts at 0. No reset means still 0.
    assert gas.X[0] == 0.0
    assert gas.X[1] == 0.0
    assert env._applied_events == set()

    # Cross the event at doy 28.2 (t = 0.2*86400 = 17280 s): reset fires.
    env.update(17280.0, gas)
    # Observed OH at doy 28.2 = 0.3 pptv -> mole fraction 0.3e-12.
    assert math.isclose(gas.X[0], 0.3e-12, rel_tol=1e-9), gas.X[0]
    # Observed HO2 at doy 28.2 = 30.0 pptv -> mole fraction 30.0e-12.
    assert math.isclose(gas.X[1], 30.0e-12, rel_tol=1e-9), gas.X[1]
    assert len(env._applied_events) == 1

    # Call again at the same event DOY: must NOT reset twice (idempotent).
    gas._X[0] = 0.0  # simulate drift
    env.update(17290.0, gas)
    # Still marked applied; the reset did NOT re-fire (OH stays at drifted 0).
    assert len(env._applied_events) == 1
    assert gas.X[0] == 0.0  # proves the reset did not re-fire


def test_update_no_reset_without_event_reset_species():
    """If event_reset_species is empty, update() never touches OH/HO2."""
    doys = [28.0, 28.1, 28.2, 28.3, 28.4]
    obs_data = _make_obs_data([0.0, 0.0, 0.008, 0.008, 0.008], doys)
    env = ChamberEnvironment(obs_data=obs_data, t_start_doy=28.0, t_end_doy=28.4)
    gas = _FakeGas(["OH", "HO2", "N2"])
    env.set_gas(gas)
    env.update(17280.0, gas)
    assert env._event_reset_indices == {}
    assert env._applied_events == set()


def test_detect_light_transitions_with_window_relative_threshold():
    """J_NO2 light transitions must be detected relative to the EXPERIMENT window,
    not the global series. An experiment whose window J_NO2 is small relative to a
    larger global series must still have its own light on/off edges detected."""
    # Experiment window: doy 28.0 -> 28.4 (small J_NO2, peak 0.0008).
    doys = [28.0, 28.1, 28.2, 28.3, 28.4]
    j_no2_window = [0.0, 0.0, 0.0008, 0.0008, 0.0]  # lights on @28.2, off @28.4

    # Global series (outside the window) has MUCH larger J_NO2.
    global_doys = [10.0, 10.1, 10.2, 10.3]
    global_j = [0.0, 0.0045, 0.0045, 0.0]  # global max 0.0045 >> window max 0.0008

    all_doys = global_doys + doys
    all_j = global_j + j_no2_window
    obs_data = {
        "temperature": pd.DataFrame({"doy": all_doys, "value": [25.0] * len(all_doys)}),
        "h2o": pd.DataFrame({"doy": all_doys, "value": [0.01] * len(all_doys)}),
        "j_no2": pd.DataFrame({"doy": all_doys, "value": all_j}),
    }
    # With a GLOBAL threshold (0.3 * 0.0045 = 0.00135), the window's 0.0008 never
    # crosses it, so light transitions would be missed. The fix uses a WINDOW-
    # relative threshold (0.3 * 0.0008 = 0.00024), so the transitions ARE detected.
    env = ChamberEnvironment(obs_data=obs_data, t_start_doy=28.0, t_end_doy=28.4)
    events = env._detect_events()
    # Light-on at doy 28.2 and light-off at doy 28.4 must both be detected.
    assert any(math.isclose(e, 28.2, abs_tol=1e-9) for e in events), (
        f"lights-on @28.2 missed (window-relative threshold broken): {events}"
    )
    assert any(math.isclose(e, 28.4, abs_tol=1e-9) for e in events), (
        f"lights-off @28.4 missed: {events}"
    )
    # Global events (doy 10.x) must NOT appear (outside window).
    assert all(e >= 28.0 for e in events), f"events outside window leaked: {events}"
