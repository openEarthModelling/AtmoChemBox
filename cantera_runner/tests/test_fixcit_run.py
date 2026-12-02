"""Output and time-step settings passed from FIXCIT to the simulator."""

import sys

import pytest

from cantera_runner.examples.fixcit import run


def run_with_fake_simulator(monkeypatch, tmp_path, *arguments):
    """The settings that one run hands to the simulator."""
    received = {}

    class Simulator:
        def __init__(self, cfg, output, env_model):
            received["cfg"] = cfg
            received["env"] = env_model

        def run(self):
            pass

        def save(self):
            pass

    monkeypatch.setattr(run, "CanteraSimulator", Simulator)
    options, = run.parse_args(["--output-dir", str(tmp_path), *arguments])
    run.run(options)
    return received


def test_default_run_records_the_ten_second_rate_table(monkeypatch, tmp_path):
    received = run_with_fake_simulator(monkeypatch, tmp_path)
    cfg = received["cfg"]
    assert cfg.dt_output == cfg.dt_step == received["env"].describe()["dt_step_s"] == 10.0
    assert cfg.output_index_mode == "cantera"
    assert cfg.save_all_rates
    assert cfg.output_files.all_rates == "all_reaction_rates.csv"
    assert not cfg.save_all_species
    assert not cfg.save_selected_rates


def test_output_options_for_the_rate_table_and_all_species(monkeypatch, tmp_path):
    cfg = run_with_fake_simulator(monkeypatch, tmp_path, "--no-rate-table", "--save-all-species")["cfg"]

    assert not cfg.save_all_rates
    assert cfg.save_all_species


def test_a_published_case_takes_no_other_option():
    with pytest.raises(SystemExit) as stopped:
        run.parse_args(["--case", "paper", "--kdil", "0"])

    assert stopped.value.code == 2


def test_an_unknown_experiment_ends_the_run_with_a_message(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["run", "--experiment", "99"])

    with pytest.raises(SystemExit, match="experiment must be in"):
        run.main()


def test_published_cases_use_distinct_outputs_and_the_expected_settings():
    paper, = run.parse_args(["--case", "paper"])
    nodil, nodil_60s = run.parse_args(["--case", "sensitivity"])

    assert [(case.experiment, case.kdil, case.dt) for case in (paper, nodil, nodil_60s)] == [
        (14, 1.2e-5, 10.0), (14, 0.0, 10.0), (14, 0.0, 60.0),
    ]
    assert {case.output_dir.name for case in (paper, nodil, nodil_60s)} == {
        "sim_ch3ono_hybrid_dil", "sim_ch3ono_hybrid_nodil", "sim_ch3ono_hybrid_nodil_dt60",
    }
    assert paper.peak_ratios and not paper.no_rate_table
    assert all(case.peak_ratios and case.no_rate_table for case in (nodil, nodil_60s))
    assert all(case.mode == "hybrid" and case.iepox_wall_loss == "brune2024" for case in (paper, nodil, nodil_60s))
