#!/usr/bin/env python3
"""Pure-Chapman steady-state ensemble (Sect. 3.2.1, Fig. 3a).

Runs 20 pure-Chapman simulations (R1-R4 only, constant SUN = 1) with
log-spaced initial [O3] from 1e9 to 1e14 molec/cm3 for 30 days, aggregates the
O3 time series into chapman_ensemble.csv and asserts that every trajectory ends
at the analytical Chapman steady state.

Usage (from the repository root):
    python -m cantera_runner.examples.small_strato.run_chapman_ensemble

Output: cantera_runner/examples/small_strato/output/chapman_ensemble/
"""
from pathlib import Path

import numpy as np
import pandas as pd

from ruamel.yaml import YAML

from cantera_runner.cantera_sim.config import GenericConfig
from cantera_runner.cantera_sim.environment import build_environment
from cantera_runner.cantera_sim.simulator import CanteraSimulator

from .analytical import chapman_o3_ss


HERE = Path(__file__).resolve().parent
CHAPMAN_CONFIG = HERE / "configs" / "chapman_constant.yaml"
ENSEMBLE_DIR = HERE / "output" / "chapman_ensemble"

N_RUNS = 20
O3_INIT = np.logspace(9, 14, N_RUNS)      # [molec/cm^3], log-spaced
T_END = 2_592_000.0                        # 30 days (extremes need > 14 d to merge)


def run_one(config, index, o3_init_molec):
    output = ENSEMBLE_DIR / f"run_{index:02d}"
    cfg = GenericConfig({
        **config,
        "output_dir": str(output),
        "X_init": {**config["X_init"], "O3": float(o3_init_molec / config["air_density_cgs"])},
    })
    env = build_environment(
        cfg.get("environment"),
        custom_rates_module=cfg.get("custom_rates_module"),
    )
    sim = CanteraSimulator(cfg, cfg.output_dir, env_model=env)
    sim.run()
    sim.save()
    df = pd.read_csv(output / cfg.output_files.all_species)
    return df["time"].values, df["O3"].values


def main():
    config = YAML(typ="safe").load(CHAPMAN_CONFIG)["sim"]
    config["yaml_file"] = str((CHAPMAN_CONFIG.parent / config["yaml_file"]).resolve())
    config["t_end"] = T_END
    times = None
    series = {}
    print(f"Running {N_RUNS} pure-Chapman sims (30 d each); "
          f"initial [O3] log-spaced {O3_INIT[0]:.2e} .. {O3_INIT[-1]:.2e} molec/cm^3",
          flush=True)
    for i, o3i in enumerate(O3_INIT):
        print(f"  run {i:02d}: [O3]_0 = {o3i:.3e}", flush=True)
        t, o3 = run_one(config, i, o3i)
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
