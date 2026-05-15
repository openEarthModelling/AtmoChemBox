#!/usr/bin/env python3
"""FIXCIT d789025 chamber simulation entry point."""

import sys
from pathlib import Path

# Add repo root to path for imports
REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))

import cantera as ct
from cantera_sim.simulator import CanteraSimulator
from cantera_sim.environment import ChamberEnvironment
from cantera_sim.config import GenericConfig

from data_extractor import extract_figure4_data


# Path to the MCM mechanism file (relative to this script)
MECH_PATH = Path(__file__).resolve().parents[2] / "mcm" / "mcm_converted.yaml"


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
    elif unit in ("1e6_cm-3", "1e6cm-3", "10^6_cm-3"):
        return value * 1e6 / M_air
    elif unit in ("molec/cm3", "molecules/cm3", "molecules/cm^3"):
        return value / M_air
    else:
        raise ValueError(f"Unknown unit: {unit}")


def _get_unit(species_key: str) -> str:
    """Infer unit from species key."""
    if species_key == "oh":
        return "1e6_cm-3"
    elif species_key in ("ho2", "h2o2"):
        return "pptv"
    else:
        return "ppbv"


def build_initial_conditions(data: dict, gas: ct.Solution, doy_start: float = 22.0):
    """Build X_init dict from observational data at experiment start."""
    M_air = gas.density_mole * ct.avogadro / 1e6  # molec/cm3

    X_init = {}

    # Background species (fixed)
    X_init["N2"] = 0.78
    X_init["O2"] = 0.21

    # H2O2 from observational data (required — photolytic OH source)
    if "h2o2" not in data:
        raise ValueError("H2O2 data required for chamber simulation (OH source)")
    df = data["h2o2"]
    idx = (df["doy"] - doy_start).abs().idxmin()
    value = float(df.loc[idx, "value"])
    if value < 0:
        value = 0.0
    unit = _get_unit("h2o2")
    X_init["H2O2"] = _convert_to_mole_fraction(value, unit, M_air)
    print(f"  Initial H2O2: {value:.1f} pptv (X={X_init['H2O2']:.3e})")

    # Map single-species observations
    for obs_name, mcm_name in SPECIES_MAP.items():
        if obs_name not in data:
            continue
        df = data[obs_name]

        # Find closest data point to doy_start
        idx = (df["doy"] - doy_start).abs().idxmin()
        value = df.loc[idx, "value"]
        # Filter negative values (measurement noise below detection limit)
        if float(value) < 0:
            print(f"  Warning: {obs_name} = {value} at DOY={df.loc[idx, 'doy']:.4f} is negative, setting to 0")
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
            print(f"  Warning: {obs_name} = {value} at DOY={df.loc[idx, 'doy']:.4f} is negative, setting to 0")
            value = 0.0
        unit = _get_unit(obs_name)

        total_mf = _convert_to_mole_fraction(float(value), unit, M_air)
        # Distribute equally among MCM species that exist in mechanism
        available_species = set(gas.species_names)
        existing_mcm_names = [s for s in mcm_names if s in available_species]
        if existing_mcm_names:
            for mcm_name in existing_mcm_names:
                X_init[mcm_name] = total_mf / len(existing_mcm_names)

    # --- H2O from wv (water vapor mixing ratio) ---
    if "h2o" in data:
        df_h2o = data["h2o"]
        idx = (df_h2o["doy"] - doy_start).abs().idxmin()
        wv = float(df_h2o.loc[idx, "value"])
        if wv < 0:
            wv = 0.0
        X_init["H2O"] = wv
        print(f"  Initial H2O from wv: X_H2O={wv:.3e}")

    return X_init


def main():
    # Load observational data
    print("Loading observational data...")
    obs_data = extract_figure4_data()

    # Pre-load mechanism to get available species and build initial conditions
    print("Loading mechanism...")
    # Must import custom_rates first to register zenith-angle-photolysis type
    import custom_rates.generic  # noqa: F401
    gas = ct.Solution(str(MECH_PATH))

    print("Building initial conditions...")
    X_init = build_initial_conditions(obs_data, gas, doy_start=22.0)
    print(f"Initial species ({len(X_init)}): {sorted(X_init.keys())}")

    # Monitor all mapped species
    monitor_names = list(SPECIES_MAP.values())
    for sublist in SPECIES_SUM.values():
        monitor_names.extend(sublist)
    monitor_names = sorted(set(monitor_names))

    # Use observed temperature at DOY=22.0 for initial state
    df_t = obs_data["temperature"]
    idx_t = (df_t["doy"] - 22.0).abs().idxmin()
    T_init = float(df_t.loc[idx_t, "value"]) + 273.15
    print(f"Initial temperature: {T_init:.2f} K (from observation at DOY={df_t.loc[idx_t, 'doy']:.4f})")

    # Build config
    cfg = GenericConfig({
        'yaml_file': str(MECH_PATH),
        'output_dir': str(Path(__file__).resolve().parent.parent / "results" / "sim_output"),
        'custom_rates_module': 'custom_rates',
        'T': T_init,
        'pressure_mode': 'given_pressure',
        'given_pressure_value': 101325.0,
        't_start': 0.0,
        't_end': 0.25 * 86400.0,  # 6 hours (22.0 -> 22.25)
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
        obs_data=obs_data,
        t_start_doy=22.0,
        t_end_doy=22.25,
    )

    # Run simulation
    print("\nStarting simulation...")
    sim = CanteraSimulator(cfg, cfg.output_dir, env_model=env)
    sim.run()
    sim.save()

    print(f"\nSimulation complete. Output: {cfg.output_dir}")


if __name__ == "__main__":
    main()
