"""What a FIXCIT run hands to the runtime, and how the command line states a run."""

import argparse
import dataclasses
import json
from dataclasses import fields
from pathlib import Path
import sys

import pandas as pd
import pytest

from cantera_runner.cantera_sim.config import OUTPUT_FILES
from cantera_runner.examples.fixcit import case, run

ARCHIVE = Path(__file__).resolve().parents[2] / "AtmoCantera_v1.0_GMD" / "data"


def settings_handed_to_the_runtime(monkeypatch, tmp_path, *arguments):
    """The configuration and the environment of one run; nothing is simulated, the
    peak table goes to a temporary directory."""
    received = {}

    def fake_simulate(cfg, environment):
        received["cfg"], received["env"] = cfg, environment

    monkeypatch.setattr(run, "simulate", fake_simulate)
    monkeypatch.setattr(run, "peak_ratios", lambda *args: pd.DataFrame())
    options, = run.parse_args(arguments)
    run.run(dataclasses.replace(options, output_dir=tmp_path))
    return received


@pytest.mark.parametrize("name, archived", [
    ("paper", "fixcit/output"),
    ("no-dilution", "fixcit/sensitivity/kdil0"),
    ("no-dilution-60s", "fixcit/sensitivity/kdil0_dt60"),
])
def test_a_published_run_states_what_its_archived_manifest_records(monkeypatch, tmp_path, name, archived):
    recorded = json.loads((ARCHIVE / archived / "run_manifest.json").read_text())

    handed = settings_handed_to_the_runtime(monkeypatch, tmp_path, "--case", name)

    cfg = handed["cfg"]
    assert {key: cfg.get(key) for key in recorded["settings"]} == recorded["settings"]
    bound_to_the_gas = ("photolysis_groups", "photolysis_groups_with_data")   # set when the simulator binds the gas
    assert {key: value for key, value in handed["env"].describe().items() if key not in bound_to_the_gas} == {
        key: value for key, value in recorded["environment"].items() if key not in bound_to_the_gas}
    assert cfg._data["X_init"] == recorded["X_init"]
    assert cfg.save_selected_species and not cfg.save_photolysis_rates
    assert cfg.output_files["all_rates"] == OUTPUT_FILES["all_rates"]


def test_an_option_changes_one_setting_and_nothing_else(monkeypatch, tmp_path):
    handed = settings_handed_to_the_runtime(
        monkeypatch, tmp_path, "--kdil", "0", "--dt", "60", "--no-rate-table", "--all-species")

    cfg = handed["cfg"]
    assert cfg.dt_output == cfg.dt_step == 60.0 and cfg.save_all_species and not cfg.save_all_rates
    assert handed["env"].describe()["kdil_s-1"] == 0.0
    assert cfg.rtol == 1e-8 and cfg.pressure_mode == "given_pressure"    # as in the configuration file


def test_a_constant_iepox_wall_loss_needs_its_rate(monkeypatch, tmp_path):
    with pytest.raises(ValueError, match="constant needs iepox_wall_loss_rate"):
        settings_handed_to_the_runtime(monkeypatch, tmp_path, "--iepox-wall-loss", "constant")

    handed = settings_handed_to_the_runtime(
        monkeypatch, tmp_path, "--iepox-wall-loss", "constant", "--iepox-wall-loss-rate", "2.2e-4")

    assert handed["env"].describe()["iepox_wall_loss"] == {"constant_s-1": 2.2e-4}


def test_a_published_case_takes_no_other_option():
    with pytest.raises(SystemExit) as stopped:
        run.parse_args(["--case", "paper", "--kdil", "0"])

    assert stopped.value.code == 2


def test_an_unknown_experiment_ends_the_run_with_a_message(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["run", "--experiment", "99"])

    with pytest.raises(SystemExit, match="FIXCIT run: experiment must be in"):
        run.main()


def test_the_published_cases_differ_as_the_paper_states():
    paper, = run.parse_args(["--case", "paper"])
    nodil, nodil_60s = run.parse_args(["--case", "sensitivity"])

    assert [(o.experiment, o.kdil, o.dt, o.rate_table) for o in (paper, nodil, nodil_60s)] == [
        (14, 1.2e-5, 10.0, True), (14, 0.0, 10.0, False), (14, 0.0, 60.0, False)]
    assert {o.output_dir.name for o in (paper, nodil, nodil_60s)} == {
        "sim_ch3ono_hybrid_dil", "sim_ch3ono_hybrid_nodil", "sim_ch3ono_hybrid_nodil_dt60"}
    assert all(o.constraints == "hybrid" and o.iepox_wall_loss == "brune2024" and o.event_reset
               and o.peak_ratios for o in (paper, nodil, nodil_60s))


def test_a_custom_run_starts_from_the_paper_configuration_under_its_own_directory():
    plain, = run.parse_args([])
    diluted, = run.parse_args(["--kdil", "0"])

    assert (plain.experiment, plain.kdil, plain.constraints, plain.dt, plain.rate_table) == (
        14, 1.2e-5, "hybrid", 10.0, True)
    assert plain.output_dir is None                          # named from the settings, not a published directory
    assert run.output_directory(diluted) == case.OUTPUT_ROOT / "custom" / "sim_ch3ono_hybrid_nodil"
    assert run.output_directory(plain).parent == case.OUTPUT_ROOT / "custom"


def test_every_setting_is_an_option():
    parser = argparse.ArgumentParser()
    run.add_options(parser)
    flags = {option for action in parser._actions for option in action.option_strings} - {"-h", "--help"}

    names = ["--" + setting.name.replace("_", "-") for setting in fields(case.RunOptions)]
    booleans = [name for setting, name in zip(fields(case.RunOptions), names) if setting.type is bool]
    assert len(names) == len(set(names))                      # no two settings share an option
    assert flags == set(names) | {"--no-" + name[2:] for name in booleans}
