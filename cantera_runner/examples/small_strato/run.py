"""Run the Chapman and NOx benchmark, then check it against the analytical relations.

    bash cantera_runner/examples/small_strato/run_all.sh          (from any directory)
    python -m cantera_runner.examples.small_strato.run            (from the repository root)

1. The three configurations in configs/, each one run of the runtime.
2. The pure-Chapman ensemble of Figure 3a: 20 runs from log-spaced initial [O3],
   aggregated into output/chapman_ensemble/chapman_ensemble.csv.
3. The analytical checks of Sect. 3.2. The exit code is non-zero when a tolerance
   is violated.
"""
import numpy as np
import pandas as pd

from cantera_runner.cantera_sim.config import (ENVIRONMENT_FILE, OUTPUT_FILES, GenericConfig,
                                               load_config)
from cantera_runner.cantera_sim.simulator import simulate

from . import case
from .analysis import (chapman_o3_ss, ensemble_terminal_error, leighton_ratio,
                       leighton_relative_error, steady_tail)

SUN = 1.0                 # the constant-photolysis runs


def run_configurations():
    for name in case.RUNS:
        print(f"=== {name} ===", flush=True)
        simulate(GenericConfig(load_config(case.CONFIGS / f"{name}.yaml")["sim"]))


def run_ensemble():
    """Figure 3a: the pure-Chapman configuration from log-spaced initial [O3], in one table."""
    base = load_config(case.CONFIGS / f"{case.ENSEMBLE_CONFIG}.yaml", {"t_end": case.ENSEMBLE_T_END})["sim"]
    directory = case.OUTPUT / case.ENSEMBLE
    species_table = base["output_files"]["all_species"]
    days = case.ENSEMBLE_T_END / 86400.0
    times, series = None, {}
    print(f"=== {case.ENSEMBLE} ({len(case.INITIAL_O3)} runs x {days:.0f} days) ===")
    print(f"Running {len(case.INITIAL_O3)} pure-Chapman sims ({days:.0f} d each); "
          f"initial [O3] log-spaced {case.INITIAL_O3[0]:.2e} .. {case.INITIAL_O3[-1]:.2e} molec/cm3",
          flush=True)
    for index, o3_init in enumerate(case.INITIAL_O3):
        member = f"run_{index:02d}"
        print(f"  run {index:02d}: [O3]_0 = {o3_init:.3e}", flush=True)
        settings = {**base, "output_dir": str(directory / member),
                    "X_init": {**base["X_init"], "O3": float(o3_init / base["air_density_cgs"])}}
        simulate(GenericConfig(settings))
        table = pd.read_csv(directory / member / species_table)
        if times is None:
            times = table["time"].values
        series[member] = table["O3"].values

    # Analytical [O3]_ss from the self-consistent [O2] tail mean of run 0.
    first = pd.read_csv(directory / "run_00" / species_table)
    O2_tail = steady_tail(first["O2"])
    O3_ss = float(chapman_o3_ss(O2_tail, sun=1.0))
    print(f"[O2] (tail mean) = {O2_tail:.4e}  ->  analytical [O3]_ss = {O3_ss:.4e}")

    # Convergence check: every run's final [O3] within 1% of analytical.
    table = pd.DataFrame({"time_days": times / 86400.0, **series})
    table["O3_ss"] = O3_ss
    rel_err = ensemble_terminal_error(table)
    print(f"max rel err vs [O3]_ss = {rel_err.max()*100:.3f}%   "
          f"median = {np.median(rel_err)*100:.3f}%")
    assert rel_err.max() < 1e-2, (
        f"ensemble did not converge within 1%: max rel err = {rel_err.max()}")

    path = directory / case.ENSEMBLE_TABLE
    table.to_csv(path, index=False)
    print(f"wrote {path}  ({table.shape[0]} rows, {table.shape[1]} cols)")


def run_table(name, table):
    """One of the tables a configuration run wrote, by its file name."""
    return pd.read_csv(case.OUTPUT / name / table)


def check_chapman_steady_state():
    """Fig. 3a: every ensemble member ends at the analytical [O3]_ss."""
    ensemble = run_table(case.ENSEMBLE, case.ENSEMBLE_TABLE)
    members = [column for column in ensemble.columns if column.startswith("run_")]
    O3_ss = float(ensemble["O3_ss"].iloc[0])
    rel = ensemble_terminal_error(ensemble)
    print(f"[1] Pure Chapman, constant SUN, {len(members)} initial [O3]: "
          f"[O3]_ss = {O3_ss:.4e} molec/cm3")
    print(f"    terminal relative error: max {100*rel.max():.3f}%, "
          f"median {100*np.median(rel):.3f}%")
    assert rel.max() < 0.01, f"Chapman steady state not reached: {rel.max():.3e}"

    # Single run (configs/chapman_constant.yaml): compare with the formula
    # evaluated at the simulated [O2].
    df = run_table(case.CHAPMAN_CONSTANT, OUTPUT_FILES["all_species"])
    O2_actual, O3_sim = steady_tail(df["O2"]), steady_tail(df["O3"])
    O3_formula = float(chapman_o3_ss(O2_actual, sun=SUN))
    rel1 = abs(O3_sim - O3_formula) / O3_formula
    print(f"    single run: [O2] = {O2_actual:.4e}, [O3] sim = {O3_sim:.4e}, "
          f"formula = {O3_formula:.4e}, error = {100*rel1:.3f}%")
    assert rel1 < 0.05, f"Chapman SS mismatch > 5%: {rel1}"


def check_leighton_steady_state():
    """Constant SUN, full mechanism: steady-state [NO2]/[NO] equals the Leighton ratio."""
    df = run_table(case.FULL_CONSTANT, OUTPUT_FILES["all_species"])
    O3, O, NO, NO2 = (steady_tail(df[c]) for c in ("O3", "O", "NO", "NO2"))
    ratio_sim = NO2 / NO
    ratio_formula = float(leighton_ratio(O3, O, SUN))
    rel = abs(ratio_sim - ratio_formula) / ratio_formula
    print(f"[2] Full mechanism, constant SUN, steady state: "
          f"[NO2]/[NO] sim = {ratio_sim:.5e}, Leighton = {ratio_formula:.5e}, "
          f"error = {100*rel:.3e}%")
    assert rel < 0.05, f"Leighton ratio mismatch > 5%: {rel}"


def check_leighton_diurnal():
    """Diurnal forcing: simulated [NO]/[NO2] against the inverted Leighton ratio."""
    sp = run_table(case.FULL_DIURNAL, OUTPUT_FILES["all_species"])
    sun = run_table(case.FULL_DIURNAL, ENVIRONMENT_FILE)["sun"].values
    rel = leighton_relative_error(sp, sun).values
    print("[3] Full mechanism, diurnal forcing: [NO]/[NO2] vs inverted Leighton ratio")
    for lo, hi, label in ((0.1, 1.01, "daytime, SUN >= 0.1"),
                          (0.1, 0.3, "dawn/dusk, 0.1 <= SUN < 0.3"),
                          (0.5, 1.01, "SUN >= 0.5"),
                          (0.9, 1.01, "near noon, SUN >= 0.9")):
        m = (sun >= lo) & (sun < hi)
        print(f"    {label:28s} n = {int(m.sum()):5d}: mean {100*rel[m].mean():6.2f}%, "
              f"median {100*np.median(rel[m]):6.2f}%, max {100*rel[m].max():6.2f}%")
        if label.startswith("near noon"):
            noon_max = rel[m].max()
    assert noon_max < 0.01, f"near-noon Leighton deviation too large: {noon_max:.3e}"


def main():
    run_configurations()
    print()
    run_ensemble()
    print()
    print("=== analytical checks ===")
    print("=" * 72)
    print("Chapman + NOx verification against analytical relations")
    print("=" * 72)
    check_chapman_steady_state()
    print()
    check_leighton_steady_state()
    print()
    check_leighton_diurnal()
    print("\nAll analytical checks PASSED.")


if __name__ == "__main__":
    main()
