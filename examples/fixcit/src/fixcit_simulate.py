#!/usr/bin/env python3
"""FIXCIT d789025 chamber simulation entry point.

Single continuous simulation for FIXCIT chamber experiments:
- Initialize once from observations at experiment start
- Run freely for the entire experiment duration
- T, H2O, J-values, dilution, IEPOX wall loss applied each step
"""

import sys
from pathlib import Path

# Add repo root to path for imports
REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))

import cantera as ct
from cantera_sim.simulator import CanteraSimulator
from cantera_sim.environment import ChamberEnvironment
from cantera_sim.config import GenericConfig

from data_extractor import load_from_wide_csv, get_experiment_bounds_from_csv


# Path to the MCM mechanism file (relative to this script)
MECH_PATH = Path(__file__).resolve().parents[2] / "mcm" / "mcm_isoprene_ch3ono.yaml"


# --- Species mapping: observation name -> MCM name ---
SPECIES_MAP = {
    "isoprene": "C5H8",
    "hcho": "HCHO",
    "macr": "MACR",
    "mvk": "MVK",
    "hac": "ACETOL",
    "oh": "OH",
    "ho2": "HO2",
    "o3": "O3",
    "no": "NO",
    "no2": "NO2",
    "h2o2": "H2O2",
    "ch3ono": "CH3ONO",
}

# Species that need summation of multiple MCM species
SPECIES_SUM = {
    "iepox": ["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"],
    "isopooh": ["ISOP34OOH", "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH"],
}


def _convert_to_mole_fraction(value: float, unit: str, M_air: float) -> float:
    """Convert observed concentration to mole fraction."""
    unit = unit.lower().strip()
    if unit in ("ppbv", "ppb"):
        return value * 1e-9
    elif unit in ("pptv", "ppt"):
        return value * 1e-12
    elif unit in ("1e6_cm-3", "1e6cm-3", "10^6_cm-3"):
        return value * 1e6 / M_air
    elif unit in ("molec/cm3", "molecules/cm3", "molecules/cm^3"):
        return value / M_air
    else:
        raise ValueError(f"Unknown unit: {unit}")


def _get_unit(species_key: str) -> str:
    """Infer unit from species key."""
    if species_key == "oh":
        return "pptv"
    elif species_key in ("ho2", "h2o2"):
        return "pptv"
    else:
        return "ppbv"


def build_initial_conditions(data: dict, gas: ct.Solution, doy_start: float):
    """Build X_init dict from observational data at experiment start."""
    M_air = gas.density_mole * ct.avogadro / 1e6  # molec/cm3

    X_init = {}

    # Background species (fixed)
    X_init["N2"] = 0.78
    X_init["O2"] = 0.21

    # Set ALL observed species from measurements
    for obs_name, mcm_name in SPECIES_MAP.items():
        if obs_name not in data:
            continue
        df = data[obs_name]
        idx = (df["doy"] - doy_start).abs().idxmin()
        value = df.loc[idx, "value"]
        if float(value) < 0:
            print(
                f"  Warning: {obs_name} = {value} at DOY={df.loc[idx, 'doy']:.4f} is negative, setting to 0"
            )
            value = 0.0
        unit = _get_unit(obs_name)
        X_init[mcm_name] = _convert_to_mole_fraction(float(value), unit, M_air)

    # Map summed species (IEPOX, ISOPOOH)
    for obs_name, mcm_names in SPECIES_SUM.items():
        if obs_name not in data:
            continue
        df = data[obs_name]
        idx = (df["doy"] - doy_start).abs().idxmin()
        value = df.loc[idx, "value"]
        if float(value) < 0:
            value = 0.0
        unit = _get_unit(obs_name)

        total_mf = _convert_to_mole_fraction(float(value), unit, M_air)
        available_species = set(gas.species_names)
        existing_mcm_names = [s for s in mcm_names if s in available_species]
        if existing_mcm_names:
            for mcm_name in existing_mcm_names:
                X_init[mcm_name] = total_mf / len(existing_mcm_names)

    # H2O from wv (water vapor mixing ratio)
    if "h2o" in data:
        df_h2o = data["h2o"]
        idx = (df_h2o["doy"] - doy_start).abs().idxmin()
        wv = float(df_h2o.loc[idx, "value"])
        if wv < 0:
            wv = 0.0
        X_init["H2O"] = wv

    # HONO: not measured, set to typical chamber value (0.1 ppbv)
    # This is the primary OH source via HONO + hv -> OH + NO
    if "HONO" in gas.species_names:
        X_init["HONO"] = 0.1e-9

    return X_init


def main():
    # Load observational data
    print("Loading observational data from wide CSV...")
    obs_data = load_from_wide_csv()

    # Get experiment bounds (Exp 14 = Figure 2, Twenty-eight January moderate-NOx)
    bounds = get_experiment_bounds_from_csv()
    experiment_idx = 14
    t_start_doy, t_end_doy = bounds[experiment_idx - 1]
    exp_duration = (t_end_doy - t_start_doy) * 86400.0

    print(f"Experiment {experiment_idx}: DOY {t_start_doy:.4f} -> {t_end_doy:.4f} ({exp_duration/3600:.2f} h)")

    # Pre-load mechanism
    print("\nLoading mechanism...")
    import custom_rates.generic  # noqa: F401
    gas_template = ct.Solution(str(MECH_PATH))

    # Build initial conditions at experiment start
    X_init = build_initial_conditions(obs_data, gas_template, t_start_doy)
    print(f"Initial species ({len(X_init)}): {sorted(X_init.keys())}")

    # Temperature at start
    df_t = obs_data["temperature"]
    idx_t = (df_t["doy"] - t_start_doy).abs().idxmin()
    T_init = float(df_t.loc[idx_t, "value"]) + 273.15
    print(f"Initial temperature: {T_init:.2f} K")

    # Monitor all species of interest (constrained + free-evolving)
    monitor_names = sorted(set(
        # Constrained species (will track observations exactly)
        list(SPECIES_MAP.values()) +
        # Free-evolving species (model-measurement comparison targets)
        ["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB",
         "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH"]
    ))

    # Output directory
    output_dir = Path(__file__).resolve().parent.parent / "results" / "sim_output"

    # Build config — single continuous run
    cfg = GenericConfig({
        'yaml_file': str(MECH_PATH),
        'output_dir': str(output_dir),
        'custom_rates_module': 'custom_rates',
        'T': T_init,
        'pressure_mode': 'given_pressure',
        'given_pressure_value': 101325.0,
        't_start': 0.0,
        't_end': exp_duration,
        'dt_output': 60.0,
        'dt_step': 60.0,
        'linear_solver': 'DENSE',
        'rtol': 1e-8,
        'atol': 1e-15,
        'output_units': 'cgs',
        'output_index_mode': 'sequential',
        'X_init': X_init,
        'monitor_species_names': monitor_names,
        'monitor_reaction_eqs': [],
        'save_all_species': False,
        'save_selected_species': True,
        'save_all_rates': False,
        'save_selected_rates': False,
        'save_photolysis_rates': False,
        'output_files': {'selected_species': 'selected_species_concentrations.csv'},
    })

    # Build environment (T, H2O, J-values, dilution, wall loss)
    env = ChamberEnvironment(
        obs_data=obs_data,
        t_start_doy=t_start_doy,
        t_end_doy=t_end_doy,
        kdil=1.0 / (24.0 * 3600.0),
        dt_step=60.0,
        wall_loss_iepox=True,
    )

    # Run simulation
    print(f"\nRunning single continuous simulation: 0 -> {exp_duration:.0f} s ({exp_duration/3600:.2f} h)")
    sim = CanteraSimulator(cfg, cfg.output_dir, env_model=env)
    env.set_gas(sim.gas)
    sim.run()
    sim.save()

    print(f"\nSimulation complete. Output directory: {output_dir}")


if __name__ == "__main__":
    main()
