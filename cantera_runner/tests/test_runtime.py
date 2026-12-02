"""Regression tests of the Cantera runtime (cantera_runner/) and its paper cases.

They check the contracts the paper relies on: every custom rate class
evaluates its formula, the Chapman mechanism reproduces Table 2, a short
simulation writes its outputs and run manifest, chamber wall-loss settings
behave as documented, the CLI resolves configuration paths, and the chamber
mechanism loads the rate families used in the paper.

Run from the repository root:

    pytest cantera_runner/tests
"""
import copy
import json
import math
from pathlib import Path

import cantera as ct
import numpy as np
import pandas as pd
import pytest

import custom_rates  # noqa: F401  (registers the extensible rate types)
import custom_rates.generic as cr
from cantera_sim import cli, simulator
from cantera_sim.config import DEFAULT_CONFIG, ConfigError, GenericConfig, load_config
from cantera_sim.environment import (ChamberEnvironment, ConstantSunEnvironment,
                                     build_environment)
from cantera_sim.simulator import CanteraSimulator

RUNNER_DIR = Path(__file__).resolve().parents[1]        # cantera_runner/
REPO_ROOT = RUNNER_DIR.parent
SMALL_STRATO = RUNNER_DIR / "examples" / "small_strato"
FIXCIT = RUNNER_DIR / "examples" / "fixcit"
N_A_CM3 = ct.avogadro / 1e6                             # molecules/cm3 per kmol/m3


# --------------------------------------------------------------------------
# Custom rate classes
# --------------------------------------------------------------------------

_THERMO = "thermo: {model: constant-cp, T0: 298.15, h0: 0, s0: 0, cp0: 0}"
RATE_CLASSES_YAML = f"""
units: {{length: cm, time: s, quantity: molec, activation-energy: K}}
phases:
  - name: gas
    thermo: ideal-gas
    kinetics: gas
    species: [A, B, C]
species:
  - name: A
    composition: {{C: 1}}
    {_THERMO}
  - name: B
    composition: {{C: 1}}
    {_THERMO}
  - name: C
    composition: {{C: 1}}
    {_THERMO}
reactions:
  - equation: A => B
    type: sun-power-photolysis
    C: 1.0e-3
    n: 2.0
  - equation: A => C
    type: zenith-angle-photolysis
    l: 1.0e-4
    m: 0.5
    n: 0.2
  - equation: B => C
    type: external-input-photolysis
    j-name: J_TEST
  - equation: A + B => 2 C
    type: tunneling-arrhenius
    A: 1.0e-12
    b: 0.0
    Ea: 100.0
    C: 1.0e5
  - equation: A + C => 2 B
    type: sigmoid-branching
    A: 1.0e-12
    B: -500.0
    C: 10.0
    D: -1000.0
    is_complement: true
"""


def test_rate_classes_evaluate_their_formulas(tmp_path):
    path = tmp_path / "rate_classes.yaml"
    path.write_text(RATE_CLASSES_YAML)
    gas = ct.Solution(str(path))
    T, P = 298.15, ct.one_atm
    gas.TPX = T, P, "A:1.0, B:0.5, C:0.2"
    cr.ENV_STATE.update(sun=0.5, zenith=0.0, J_TEST=7.0e-4)

    k_si = np.array(gas.forward_rate_constants)
    k = k_si / N_A_CM3 ** np.array([0, 0, 0, 1, 1])      # CGS rate constants

    assert k[0] == pytest.approx(1.0e-3 * 0.5 ** 2, rel=1e-12)          # C * SUN^n
    assert k[1] == pytest.approx(1.0e-4 * math.exp(-0.2), rel=1e-12)    # l cos^m exp(-n/cos)
    assert k[2] == pytest.approx(7.0e-4, rel=1e-12)                     # J_obs
    assert k[3] == pytest.approx(1.0e-12 * math.exp(-100.0 / T + 1.0e5 / T ** 3), rel=1e-10)
    k_arr = 1.0e-12 * math.exp(-500.0 / T)
    F = 1.0 + 10.0 * math.exp(-1000.0 / T)
    assert k[4] == pytest.approx(k_arr * (1.0 - 1.0 / F), rel=1e-12)


def test_external_input_photolysis_follows_environment_state(tmp_path):
    path = tmp_path / "rate_classes.yaml"
    path.write_text(RATE_CLASSES_YAML)
    gas = ct.Solution(str(path))
    gas.TPX = 298.15, ct.one_atm, "A:1.0, B:1.0, C:1.0"
    first = gas.forward_rate_constants[2]            # first order: SI == CGS rate constant
    cr.ENV_STATE["J_TEST"] = 1.0e-2
    second = gas.forward_rate_constants[2]
    assert first == pytest.approx(7.0e-4, rel=1e-12)
    assert second == pytest.approx(1.0e-2, rel=1e-12)
    cr.ENV_STATE["J_TEST"] = 0.0


# --------------------------------------------------------------------------
# Chapman + NOx mechanism (Table 2)
# --------------------------------------------------------------------------

def test_small_strato_mechanism_matches_table_2():
    gas = ct.Solution(str(SMALL_STRATO / "mechanism" / "small_strato.yaml"))
    assert gas.n_species == 8 and gas.n_reactions == 10
    assert "M" not in gas.species_names                 # M is the bath gas, not a species
    air = 8.12e16                                      # molec/cm3
    gas.TD = 270.0, air / N_A_CM3 * gas.mean_molecular_weight
    cr.ENV_STATE.update(sun=1.0)
    k = np.array(gas.forward_rate_constants)
    table2 = [2.643e-10, 8.018e-17, 6.120e-4, 1.576e-15, 1.070e-3,
              7.110e-11, 1.200e-10, 6.062e-15, 1.069e-11, 1.289e-2]
    order = [1, 2, 1, 2, 1, 2, 2, 2, 2, 1]             # R6 carries the third-body factor
    for i, (expected, n) in enumerate(zip(table2, order)):
        assert k[i] / N_A_CM3 ** (n - 1) == pytest.approx(expected, rel=3e-3), f"R{i + 1}"


def test_simulator_writes_outputs_and_run_manifest(tmp_path):
    cfg = GenericConfig(copy.deepcopy(DEFAULT_CONFIG["sim"]))
    cfg._data.update({
        "yaml_file": str(SMALL_STRATO / "mechanism" / "small_strato.yaml"),
        "output_dir": str(tmp_path),
        "environment": {"type": "constant", "sun_value": 1.0},
        "disabled_reactions": [],
        "T": 270.0,
        "pressure_mode": "air_density_cgs_derived",
        "air_density_cgs": 8.112e16,
        "t_start": 0.0, "t_end": 2 * 86400.0, "dt_output": 3600.0, "dt_step": 300.0,
        "X_init": {"O2": 0.209, "N2": 0.79092, "O3": 6.5591e-06, "NO": 1.0745e-08,
                   "NO2": 2.7586e-09, "O": 8.1576e-09, "O1D": 1.22e-15},
        "monitor_reaction_eqs": [],
        "save_all_species": True, "save_selected_species": True,
        "save_all_rates": False, "save_selected_rates": False,
        "save_photolysis_rates": False,
    })
    env = build_environment(cfg.get("environment"), custom_rates_module="custom_rates")
    sim = CanteraSimulator(cfg, tmp_path, env_model=env)
    sim.run()
    sim.save()

    out = pd.read_csv(tmp_path / "all_species_concentrations.csv")
    assert len(out) in (48, 49)
    assert out["O3"].iloc[0] == pytest.approx(6.5591e-06 * 8.112e16, rel=1e-4)
    assert out["O3"].iloc[-1] > out["O3"].iloc[0]                 # O3 builds up under constant SUN

    manifest = json.loads((tmp_path / "run_manifest.json").read_text())
    assert manifest["mechanism"]["n_reactions"] == 10 and len(manifest["mechanism"]["sha256"]) == 64
    assert manifest["settings"]["t_end"] == 2 * 86400.0
    assert manifest["environment"] == {"type": "constant", "sun": 1.0}
    assert manifest["X_init"]["O3"] == pytest.approx(6.5591e-06)
    assert manifest["software"]["cantera"] == ct.__version__


def test_simulator_rejects_unknown_modes(tmp_path):
    cfg = GenericConfig(copy.deepcopy(DEFAULT_CONFIG["sim"]))
    cfg._data.update({"yaml_file": str(SMALL_STRATO / "mechanism" / "small_strato.yaml"),
                      "output_dir": str(tmp_path), "pressure_mode": "nonsense"})
    with pytest.raises(ValueError, match="pressure_mode"):
        CanteraSimulator(cfg, tmp_path, env_model=ConstantSunEnvironment())


# --------------------------------------------------------------------------
# Chamber environment
# --------------------------------------------------------------------------

def _chamber_env(**kwargs):
    doy = np.linspace(28.75, 29.10, 50)
    obs = {"temperature": pd.DataFrame({"doy": doy, "value": 25.8}),
           "h2o": pd.DataFrame({"doy": doy, "value": 0.0009})}
    return ChamberEnvironment(obs, **kwargs)


def test_iepox_wall_loss_follows_the_brune2024_scripts():
    env = _chamber_env()
    assert env._iepox_wall_loss(0.0009) == pytest.approx(1.0 / (48.0 * 3600.0))
    assert env._iepox_wall_loss(0.0084) == pytest.approx(1.0 / (2.0 * 3600.0))
    assert env._iepox_wall_loss(0.004) == pytest.approx(1.0 / (2.0 * 3600.0))     # threshold inclusive


def test_iepox_wall_loss_can_be_constant_or_off():
    env = _chamber_env(iepox_wall_loss_constant=2.2e-4)
    assert env._iepox_wall_loss(0.0009) == pytest.approx(2.2e-4)
    assert env.describe()["iepox_wall_loss"] == {"constant_s-1": 2.2e-4}
    assert _chamber_env(wall_loss_iepox=False).describe()["iepox_wall_loss"] == "off"


def test_event_boundaries_are_detected_from_the_observations():
    doy = np.linspace(28.75, 29.10, 200)
    hour = (doy - 28.75) * 24.0
    j_no2 = np.where((hour > 1.1) & (hour < 4.1), 8.0e-4, 0.0)
    ch3ono = np.where((hour > 0.6) & (hour < 7.7), 200.0, 1.0e-5)
    obs = {"temperature": pd.DataFrame({"doy": doy, "value": 25.8}),
           "h2o": pd.DataFrame({"doy": doy, "value": 0.0009}),
           "j_no2": pd.DataFrame({"doy": doy, "value": j_no2}),
           "ch3ono": pd.DataFrame({"doy": doy, "value": ch3ono})}
    env = ChamberEnvironment(obs, t_start_doy=28.75, t_end_doy=29.10)
    events = env._detect_events()
    assert len(events) == 3
    hours = [(e - 28.75) * 24.0 for e in events]
    assert hours[0] == pytest.approx(0.6, abs=0.05)      # CH3ONO on
    assert hours[1] == pytest.approx(1.1, abs=0.05)      # lights on
    assert hours[2] == pytest.approx(4.1, abs=0.05)      # lights off


# --------------------------------------------------------------------------
# Configuration file, simulation and command line
# --------------------------------------------------------------------------

def test_load_config_fills_the_defaults_and_keeps_what_the_file_states(tmp_path):
    cfg_dir = tmp_path / "configs"
    cfg_dir.mkdir()
    (cfg_dir / "case.yaml").write_text(
        'sim:\n  yaml_file: "../mech.yaml"\n  output_dir: "../output/case"\n  t_end: 10.0\n'
        '  dt_output: 5.0\n  X_init:\n    O3: 1.0e-8\n  output_files:\n    all_species: s.csv\n')
    config = load_config(cfg_dir / "case.yaml")

    assert config["sim"]["linear_solver"] == DEFAULT_CONFIG["sim"]["linear_solver"]   # default filled in
    assert config["sim"]["X_init"] == {"O3": 1.0e-8}                                  # not merged with the defaults
    assert config["sim"]["output_files"] == {"all_species": "s.csv"}                  # not merged either
    assert Path(config["sim"]["yaml_file"]) == tmp_path / "mech.yaml"                 # relative to the file
    assert Path(config["sim"]["output_dir"]) == tmp_path / "output" / "case"


def test_load_config_applies_overrides_and_names_what_an_incomplete_file_lacks(tmp_path):
    (tmp_path / "case.yaml").write_text(
        'sim:\n  yaml_file: "mech.yaml"\n  t_end: 10.0\n  dt_output: 5.0\n')
    assert load_config(tmp_path / "case.yaml", {"t_end": 20.0})["sim"]["t_end"] == 20.0

    (tmp_path / "bad.yaml").write_text("sim:\n  t_end: 10.0\n")
    with pytest.raises(ConfigError) as stopped:
        load_config(tmp_path / "bad.yaml")
    assert any("yaml_file" in error for error in stopped.value.errors)


def test_simulate_builds_the_environment_unless_one_is_given(monkeypatch, tmp_path):
    received = []

    class Simulator:
        def __init__(self, cfg, output, env_model=None):
            received.append((output, env_model))

        def run(self):
            pass

        def save(self):
            pass

    monkeypatch.setattr(simulator, "CanteraSimulator", Simulator)
    cfg = GenericConfig({**copy.deepcopy(DEFAULT_CONFIG["sim"]), "output_dir": str(tmp_path),
                         "environment": {"type": "constant", "sun_value": 0.5}})

    simulator.simulate(cfg)
    given = ConstantSunEnvironment(sun_value=0.25)
    simulator.simulate(cfg, given)

    assert [type(env) for _, env in received] == [ConstantSunEnvironment, ConstantSunEnvironment]
    assert received[0][1].describe()["sun"] == 0.5                 # from the configuration
    assert received[1][1] is given                                  # the one passed
    assert all(Path(output) == tmp_path for output, _ in received)


def test_cli_resolves_relative_paths_against_the_config_file(tmp_path):
    cfg_dir = tmp_path / "configs"
    cfg_dir.mkdir()
    (cfg_dir / "case.yaml").write_text(
        'sim:\n  yaml_file: "../mech.yaml"\n  output_dir: "../output/case"\n  t_end: 10.0\n'
        '  dt_output: 5.0\n  X_init:\n    O3: 1.0e-8\nplot:\n  input_dir: "../output/case"\n')
    config = cli.parse_arguments_and_update_config(["--config", str(cfg_dir / "case.yaml")])
    assert Path(config.sim.yaml_file) == (tmp_path / "mech.yaml")
    assert Path(config.sim.output_dir) == (tmp_path / "output" / "case")
    assert Path(config.plot.input_dir) == (tmp_path / "output" / "case")


def test_cli_merges_defaults_but_not_X_init(tmp_path):
    (tmp_path / "case.yaml").write_text(
        'sim:\n  yaml_file: "/elsewhere/mech.yaml"\n  t_end: 10.0\n  dt_output: 5.0\n'
        '  X_init:\n    O3: 1.0e-8\n')
    config = cli.parse_arguments_and_update_config(
        ["--config", str(tmp_path / "case.yaml"), "--rtol", "1.0e-6"])
    assert config.sim.linear_solver == DEFAULT_CONFIG["sim"]["linear_solver"]  # default filled in
    assert config.sim.rtol == 1.0e-6                                           # CLI beats YAML
    assert config.sim._data["X_init"] == {"O3": pytest.approx(1.0e-8)}         # not merged with defaults


def test_cli_exits_on_an_invalid_config_file(tmp_path, capsys):
    (tmp_path / "bad.yaml").write_text("sim:\n  t_end: 10.0\n")
    with pytest.raises(SystemExit) as stopped:
        cli.parse_arguments_and_update_config(["--config", str(tmp_path / "bad.yaml")])

    assert stopped.value.code == 1
    assert "yaml_file" in capsys.readouterr().out


def test_paper_configs_state_their_mechanism():
    for name in ("chapman_constant", "full_constant", "full_diurnal"):
        text = (SMALL_STRATO / "configs" / f"{name}.yaml").read_text()
        assert 'yaml_file: "../mechanism/small_strato.yaml"' in text
    assert (SMALL_STRATO / "mechanism" / "small_strato.yaml").is_file()


# --------------------------------------------------------------------------
# Paper mechanisms
# --------------------------------------------------------------------------

def test_paper_mechanism_sizes():
    chamber = FIXCIT / "mechanism" / "mcm_isoprene_ch3ono_chamber.yaml"
    text = chamber.read_text()
    assert text.count("  - equation:") == 1982
    for family, n in (("arrhenius", 1233), ("three-body", 321), ("falloff", 111),
                      ("external-input-photolysis", 309), ("tunneling-arrhenius", 6),
                      ("sigmoid-branching", 2)):
        assert len([ln for ln in text.splitlines() if ln.strip() == f"type: {family}"]) == n, family
