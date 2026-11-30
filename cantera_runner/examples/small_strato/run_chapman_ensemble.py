#!/usr/bin/env python3
"""Pure-Chapman steady-state ensemble (Sect. 3.2.1, Fig. 3a).

Runs 20 pure-Chapman simulations (R1-R4 only, constant SUN = 1) with
log-spaced initial [O3] from 1e9 to 1e14 molec/cm3 for 30 days, aggregates the
O3 time series into chapman_ensemble.csv and asserts that every trajectory ends
at the analytical Chapman steady state.

Usage (from the repository root):
    python cantera_runner/examples/small_strato/run_chapman_ensemble.py

Output: cantera_runner/examples/small_strato/output/chapman_ensemble/
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# Co-located modules (script dir is sys.path[0])
from analytical import chapman_o3_ss

# Make cantera_runner/ importable so `cantera_sim` and the `custom_rates`
# package (which registers the `sun-power-photolysis` rate type) resolve.
HERE = Path(__file__).resolve().parent            # examples/small_strato
RUNNER_DIR = HERE.parents[1]                      # cantera_runner
if str(RUNNER_DIR) not in sys.path:
    sys.path.insert(0, str(RUNNER_DIR))

from cantera_sim.config import GenericConfig       # noqa: E402
from cantera_sim.environment import build_environment  # noqa: E402
from cantera_sim.simulator import CanteraSimulator     # noqa: E402

M = 8.120e16                              # air number density [molec/cm^3]
YAML_FILE = str(HERE / "small_strato.yaml")
ENSEMBLE_DIR = HERE / "output" / "chapman_ensemble"
ENSEMBLE_DIR.mkdir(parents=True, exist_ok=True)

N_RUNS = 20
O3_INIT = np.logspace(9, 14, N_RUNS)      # [molec/cm^3], log-spaced
T_END = 2_592_000.0                        # 30 days (extremes need > 14 d to merge)


def base_sim_config(o3_init_molec):
    """Sim config dict for one pure-Chapman run; only X_init.O3 varies."""
    return {
        "output_dir": "",                 # set per-run by caller
        "yaml_file": YAML_FILE,
        "custom_rates_module": "custom_rates",
        "environment": {"type": "constant", "sun_value": 1.0},
        "disabled_reactions": [5, 6, 7, 8, 9, 10],   # pure Chapman R1-R4
        "T": 270.0,
        "pressure_mode": "air_density_cgs_derived",
        "air_density_cgs": M,
        "t_start": 0.0,
        "t_end": T_END,
        "dt_output": 3600.0,
        "dt_step": 5.0,
        "linear_solver": "DENSE",
        "rtol": 1.0e-8,
        "atol": 1.0e-18,
        "output_units": "cgs",
        "output_index_mode": "kpp_id",
        "output_files": {
            "all_species": "all_species_concentrations.csv",
            "all_rates": "all_reaction_rates.csv",
            "selected_species": "selected_species_concentrations.csv",
            "photolysis_rates": "all_photolysis_rates.csv",
            "selected_rates": "selected_reaction_rates.csv",
        },
        "X_init": {
            "O2": 0.2090,
            "O3": float(o3_init_molec / M),   # the only varied initial value
            "NO": 1.0745e-08,
            "NO2": 2.7586e-09,
            "O": 8.1576e-09,
            "O1D": 1.2200e-15,
            "N2": 0.79092,
        },
        "monitor_species_names": ["O3", "O", "O2"],
        "monitor_reaction_eqs": [],
        "save_all_species": True,
        "save_all_rates": False,
        "save_selected_species": True,
        "save_photolysis_rates": False,
        "save_selected_rates": False,
    }


def run_one(i, o3_init_molec):
    out_dir = ENSEMBLE_DIR / f"run_{i:02d}"
    out_dir.mkdir(parents=True, exist_ok=True)
    sim_dict = base_sim_config(o3_init_molec)
    sim_dict["output_dir"] = str(out_dir)
    root = GenericConfig({"mode": "sim", "sim": sim_dict, "plot": {}})
    env = build_environment(
        root.sim.get("environment"),
        custom_rates_module=root.sim.get("custom_rates_module"),
    )
    sim = CanteraSimulator(root.sim, root.sim.output_dir, env_model=env)
    sim.run()
    sim.save()
    df = pd.read_csv(out_dir / "all_species_concentrations.csv")
    return df["time"].values, df["O3"].values


def main():
    times = None
    series = {}
    print(f"Running {N_RUNS} pure-Chapman sims (30 d each); "
          f"initial [O3] log-spaced {O3_INIT[0]:.2e} .. {O3_INIT[-1]:.2e} molec/cm^3",
          flush=True)
    for i, o3i in enumerate(O3_INIT):
        print(f"  run {i:02d}: [O3]_0 = {o3i:.3e}", flush=True)
        t, o3 = run_one(i, o3i)
        if times is None:
            times = t
        series[f"run_{i:02d}"] = o3

    # Analytical [O3]_ss from the self-consistent [O2] tail mean of run 0.
    df0 = pd.read_csv(ENSEMBLE_DIR / "run_00" / "all_species_concentrations.csv")
    O2_tail = float(np.mean(df0["O2"].iloc[-max(1, len(df0) // 10):]))
    O3_ss = float(chapman_o3_ss(O2_tail, sun=1.0))
    print(f"[O2] (tail mean) = {O2_tail:.4e}  ->  analytical [O3]_ss = {O3_ss:.4e}")

    # Convergence check: every run's final [O3] within 1% of analytical.
    finals = np.array([series[f"run_{i:02d}"][-1] for i in range(N_RUNS)])
    rel_err = np.abs(finals - O3_ss) / O3_ss
    print(f"max rel err vs [O3]_ss = {rel_err.max()*100:.3f}%   "
          f"median = {np.median(rel_err)*100:.3f}%")
    assert rel_err.max() < 1e-2, (
        f"ensemble did not converge within 1%: max rel err = {rel_err.max()}")

    out = pd.DataFrame({"time_days": times / 86400.0, **series})
    out["O3_ss"] = O3_ss
    agg = ENSEMBLE_DIR / "chapman_ensemble.csv"
    out.to_csv(agg, index=False)
    print(f"wrote {agg}  ({out.shape[0]} rows, {out.shape[1]} cols)")


if __name__ == "__main__":
    main()
