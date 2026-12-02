"""Derived quantities of the Chapman + NOx verification and the runs it declares."""
import numpy as np
import pandas as pd
import pytest

from cantera_runner.examples.small_strato import case
from cantera_runner.examples.small_strato.analysis import (
    chapman_o3_ss, ensemble_terminal_error, leighton_ratio, leighton_relative_error,
    relative_error, steady_tail)


def test_chapman_o3_ss_known_value():
    # Validated against Run-1: [O2]=1.6969e16 -> [O3]_ss = 2.5153e12 (within 0.18%)
    val = chapman_o3_ss(1.6969e16, sun=1.0)
    assert abs(val - 2.5153e12) / 2.5153e12 < 1e-3


def test_chapman_o3_ss_linear_in_sun():
    # [O3]_ss carries a single SUN factor outside the sqrt -> linear in SUN
    base = chapman_o3_ss(1.7e16, sun=1.0)
    half = chapman_o3_ss(1.7e16, sun=0.5)
    assert abs(half - 0.5 * base) / base < 1e-12


def test_leighton_ratio_formula_exact():
    # Structural check with round numbers; k8=6.062e-15, k9=1.069e-11, k10=1.289e-2
    O3, O, sun = 1.0e12, 1.0e8, 1.0
    expected = 6.062e-15 * O3 / (1.069e-11 * O + 1.289e-2 * sun)
    got = leighton_ratio(O3, O, sun)
    assert abs(got - expected) <= 1e-15 * abs(expected)


def test_terminal_error_takes_the_last_row_of_every_member_only():
    ensemble = pd.DataFrame({"time_days": [0.0, 1.0], "run_00": [1e9, 101.0], "run_01": [1e9, 99.0],
                             "O3_ss": [100.0, 100.0], "note": [1.0, 2.0]})

    error = ensemble_terminal_error(ensemble)

    assert error == pytest.approx([0.01, 0.01])
    assert relative_error(np.array([90.0, 110.0]), 100.0) == pytest.approx([0.1, 0.1])


def test_leighton_error_compares_no_over_no2_with_the_inverted_ratio():
    species = pd.DataFrame({"O3": [1.0e12, 2.0e12], "O": [1.0e8, 1.0e8], "NO": [1.0, 1.0], "NO2": [1.0, 1.0]})
    sun = np.array([1.0, 1.0])
    expected = 1.0 / leighton_ratio(species["O3"], species["O"], sun)

    error = leighton_relative_error(species, sun).values

    assert error == pytest.approx((np.abs(1.0 - expected) / expected).values)


def test_steady_tail_is_the_mean_of_the_last_tenth():
    series = pd.Series(np.arange(1.0, 101.0))            # 1 .. 100
    assert steady_tail(series) == pytest.approx(95.5)
    assert steady_tail(pd.Series([7.0])) == 7.0          # a short series is all tail


def test_each_configuration_run_is_named_after_its_file_under_one_output_root():
    assert case.RUNS == ("chapman_constant", "full_constant", "full_diurnal")
    assert all((case.CONFIGS / f"{name}.yaml").is_file() for name in case.RUNS)
    assert case.ENSEMBLE_CONFIG in case.RUNS
    assert case.OUTPUT == case.HERE / "output"
