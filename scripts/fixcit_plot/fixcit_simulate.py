#!/usr/bin/env python3
"""FIXCIT d789025 chamber simulation entry point."""

import sys
from pathlib import Path

# Add repo root to path for imports
REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

import cantera as ct
from cantera_sim.simulator import CanteraSimulator
from cantera_sim.environment import ChamberEnvironment
from cantera_sim.config import GenericConfig

from scripts.fixcit_plot.data_extractor import extract_figure4_data


# --- Species mapping: observation name -> MCM name ---
# NOTE: keys must match the names used in data_extractor.py / extract_figure4_data()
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
}

# Species that need summation of multiple MCM species
SPECIES_SUM = {
    "iepox": ["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"],
    "isopooh": ["NISOPOOH"],
}


def _convert_to_mole_fraction(value: float, unit: str, M_air: float) -> float:
    """Convert observed concentration to mole fraction."""
    unit = unit.lower().strip()
    if unit in ("ppbv", "ppb"):
        return value * 1e-9
    elif unit in ("pptv", "ppt"):
        return value * 1e-12
    elif unit in ("molec/cm3", "molec/cm^3", "molecules/cm3", "molecules/cm^3"):
        return value / M_air
    else:
        raise ValueError(f"Unknown unit: {unit}")


def _get_unit(value_col: str) -> str:
    """Infer unit from column name."""
    col = value_col.lower()
    if "ppbv" in col or "ppb" in col:
        return "ppbv"
    elif "pptv" in col or "ppt" in col:
        return "pptv"
    elif "chem" in col and "oh" in col:
        return "molec/cm3"
    else:
        return "ppbv"


def build_initial_conditions(data: dict, gas: ct.Solution, doy_start: float = 21.9):
    """Build X_init dict from observational data at experiment start."""
    M_air = gas.density_mole * ct.avogadro / 1e6  # molec/cm3

    X_init = {}

    # Background species (fixed)
    X_init["N2"] = 0.78
    X_init["O2"] = 0.21

    # Map single-species observations
    for obs_name, mcm_name in SPECIES_MAP.items():
        if obs_name not in data:
            continue
        df = data[obs_name]
        value_col = [c for c in df.columns if c != "doy"][0]

        # Find closest data point to doy_start
        idx = (df["doy"] - doy_start).abs().idxmin()
        value = df.loc[idx, value_col]
        unit = _get_unit(value_col)

        X_init[mcm_name] = _convert_to_mole_fraction(float(value), unit, M_air)

    # Map summed species (IEPOX, ISOPOOH)
    for obs_name, mcm_names in SPECIES_SUM.items():
        if obs_name not in data:
            continue
        df = data[obs_name]
        value_col = [c for c in df.columns if c != "doy"][0]
        idx = (df["doy"] - doy_start).abs().idxmin()
        value = df.loc[idx, value_col]
        unit = _get_unit(value_col)

        total_mf = _convert_to_mole_fraction(float(value), unit, M_air)
        # Distribute equally among MCM species that exist in mechanism
        available_species = set(gas.species_names)
        existing_mcm_names = [s for s in mcm_names if s in available_species]
        if existing_mcm_names:
            for mcm_name in existing_mcm_names:
                X_init[mcm_name] = total_mf / len(existing_mcm_names)

    return X_init


def main():
    data_dir = Path(
        "/home/zhangfan/Project/20251130_KPP2Cantera/KPP2Cantera/REPOS/cantera-simulator"
        "/data/fixcit/d789025/Datasets"
    )

    # Load observational data
    print("Loading observational data...")
    obs_data = extract_figure4_data(data_dir)

    # Pre-load mechanism to get available species and build initial conditions
    print("Loading mechanism...")
    # Must import custom_rates first to register zenith-angle-photolysis type
    import custom_rates.generic  # noqa: F401
    gas = ct.Solution("mcm_converted.yaml")

    print("Building initial conditions...")
    X_init = build_initial_conditions(obs_data, gas, doy_start=21.9)
    print(f"Initial species ({len(X_init)}): {sorted(X_init.keys())}")

    # Monitor all mapped species
    monitor_names = list(SPECIES_MAP.values())
    for sublist in SPECIES_SUM.values():
        monitor_names.extend(sublist)
    monitor_names = sorted(set(monitor_names))

    # Build config
    cfg = GenericConfig({
        'yaml_file': 'mcm_converted.yaml',
        'output_dir': './scripts/fixcit_plot/sim_output',
        'custom_rates_module': 'custom_rates',
        'T': 298.15,
        'pressure_mode': 'given_pressure',
        'given_pressure_value': 101325.0,
        't_start': 0.0,
        't_end': 0.4 * 86400.0,  # ~10 hours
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

    # Build environment
    env = ChamberEnvironment(
        data_dir=data_dir,
        t_start_doy=21.9,
        t_end_doy=22.3,
    )

    # Run simulation
    print("\nStarting simulation...")
    sim = CanteraSimulator(cfg, cfg.output_dir, env_model=env)
    sim.run()
    sim.save()

    print(f"\nSimulation complete. Output: {cfg.output_dir}")


if __name__ == "__main__":
    main()
