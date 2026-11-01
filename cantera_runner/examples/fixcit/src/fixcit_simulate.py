#!/usr/bin/env python3
"""FIXCIT d789025 chamber simulation entry point.

Single continuous simulation for FIXCIT chamber experiments:
- Initialize once from observations at experiment start
- Run freely for the entire experiment duration
- T, H2O, J-values, dilution, IEPOX wall loss applied each step

Usage:
    python fixcit_simulate.py                    # default: mcm_isoprene_ch3ono.yaml
    python fixcit_simulate.py --mech fzj         # use mcm_isoprene_fzj.yaml
    python fixcit_simulate.py --mech fzj_cit     # use mcm_isoprene_fzj_cit.yaml
    python fixcit_simulate.py --mech noisom      # use mcm_isoprene_noisom.yaml
    python fixcit_simulate.py --mech path/to/custom.yaml
"""

import sys
import argparse
from pathlib import Path

# Add repo root to path for imports
RUNNER_DIR = Path(__file__).resolve().parents[3]  # = cantera_runner (cantera_sim/custom_rates)
sys.path.insert(0, str(RUNNER_DIR))

import cantera as ct
from cantera_sim.simulator import CanteraSimulator
from cantera_sim.environment import ChamberEnvironment
from cantera_sim.config import GenericConfig

from data_extractor import load_from_wide_csv, get_experiment_bounds_from_csv


# Default path to the MCM mechanism file (relative to this script)
MECH_DIR = Path(__file__).resolve().parents[2] / "mcm"
DEFAULT_MECH = MECH_DIR / "mcm_isoprene_ch3ono_chamber.yaml"

MECH_ALIASES = {
    "ch3ono": MECH_DIR / "mcm_isoprene_ch3ono_chamber.yaml",
    "ch3ono_0605": MECH_DIR / "mcm_export_0530_ch3ono_chamber_0605.yaml",
    "sens50": MECH_DIR / "mcm_export_0530_ch3ono_chamber_sens50.yaml",
    "sens20": MECH_DIR / "mcm_export_0530_ch3ono_chamber_sens20.yaml",
    "sens0": MECH_DIR / "mcm_export_0530_ch3ono_chamber_sens0.yaml",
    "kho2_3x": MECH_DIR / "mcm_export_0530_ch3ono_chamber_kho2_3x.yaml",
    "kho2_5x": MECH_DIR / "mcm_export_0530_ch3ono_chamber_kho2_5x.yaml",
    "ho2no2_3x": MECH_DIR / "mcm_export_0530_ch3ono_chamber_ho2no2_3x.yaml",
    "ho2no2_5x": MECH_DIR / "mcm_export_0530_ch3ono_chamber_ho2no2_5x.yaml",
    "combo": MECH_DIR / "mcm_export_0530_ch3ono_chamber_combo.yaml",
    "ch3ono_zenith": MECH_DIR / "mcm_isoprene_ch3ono.yaml",
    "fzj": MECH_DIR / "mcm_isoprene_fzj.yaml",
    "fzj_cit": MECH_DIR / "mcm_isoprene_fzj_cit.yaml",
    "noisom": MECH_DIR / "mcm_isoprene_noisom.yaml",
}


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

# Species observed in FIXCIT data — initialized at experiment start (InitOnly mode)
# Format: obs_data_key -> (MCM_species_name, unit, floor_value)
OBSERVED_SPECIES = {
    "no":         ("NO",       "ppbv", 0.0),
    "no2":        ("NO2",      "ppbv", 0.0),
    "o3":         ("O3",       "ppbv", 0.0),
    "co":         ("CO",       "ppbv", 0.0),
    "h2o2":       ("H2O2",     "pptv", 0.0),
    "hno3":       ("HNO3",     "ppbv", 0.0),
    "pna":        ("HO2NO2",   "ppbv", 0.0),
    "oh":         ("OH",       "pptv", 1e-5),
    "ho2":        ("HO2",      "pptv", 1e-5),
    "isoprene":   ("C5H8",     "ppbv", 0.0),
    "hcho":       ("HCHO",     "ppbv", 0.0),
    "mvk":        ("MVK",      "ppbv", 0.0),
    "macr":       ("MACR",     "ppbv", 0.0),
    "ch3ooh":     ("CH3OOH",   "ppbv", 0.0),
    "acetic":     ("CH3CO2H",  "ppbv", 0.0),
    "hcooh":      ("HCOOH",    "ppbv", 0.0),
    "mglyox":     ("MGLYOX",   "ppbv", 0.0),
    "hac":        ("ACETOL",   "ppbv", 0.0),
}

# Environment species: define the oxidant regime / boundary conditions and MUST be
# constrained every timestep. Without per-step constraint:
#   - NO is consumed by RO2+NO and NO+O3 within hours -> NOx collapse -> H2O2 explosion.
#   - Isoprene (injected reactant, monotonic 113->0 ppbv decay) is the RO2 source;
#     free evolution over-consumes it 2-3x, collapsing RO2 production and compressing
#     ISOPOOH into an early burst that then photolyzes away.
ENVIRONMENT_SPECIES = {
    "no":         ("NO",       "ppbv", 0.0),
    "no2":        ("NO2",      "ppbv", 0.0),
    "o3":         ("O3",       "ppbv", 0.0),
    "h2o2":       ("H2O2",     "pptv", 0.0),
    "isoprene":   ("C5H8",     "ppbv", 0.0),
}

# Species injected/filled during experiment — constrained per-step
# Format: obs_data_key -> (MCM_species_name, unit, floor_value)
INJECTED_SPECIES = {
    "ch3ono":     ("CH3ONO",   "ppbv", 0.0),
}

# Species that need summation of multiple MCM species
SPECIES_SUM = {
    "iepox": ["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"],
    "isopooh": ["ISOP34OOH", "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH"],
}


# Key reactions to monitor for ROP debugging (verified against Cantera internal representation)
MONITOR_REACTIONS = [
    # === H2O2 formation (HO2 self-reaction, 4 channels) ===
    "H2O + 2 HO2 + M => H2O + H2O2 + M",   # H2O-enhanced three-body
    "2 HO2 + M => H2O2 + M",                 # M-enhanced three-body
    "2 HO2 + H2O => H2O2 + H2O",             # H2O-catalyzed Arrhenius
    "2 HO2 => H2O2",                          # pure Arrhenius
    # === H2O2 loss ===
    "H2O2 + OH => HO2",
    # === CH3OOH formation (2 channels, duplicate) ===
    "CH3O2 + HO2 => CH3OOH",
    # === ISOPOOH formation (5 primary + 2 cis-isomer) ===
    "HO2 + ISOPAO2 => ISOPAOOH",
    "HO2 + ISOPBO2 => ISOPBOOH",
    "HO2 + ISOPCO2 => ISOPCOOH",
    "HO2 + ISOPDO2 => ISOPDOOH",
    "HO2 + NISOPO2 => NISOPOOH",
    "CISOPAO2 + HO2 => ISOPAOOH",
    "CISOPCO2 + HO2 => ISOPCOOH",
    # === Isoprene + OH initial oxidation (7 channels) ===
    "C5H8 + OH => CISOPA",
    "C5H8 + OH => TISOPA",
    "C5H8 + OH => CISOPC",
    "C5H8 + OH => TISOPC",
    "C5H8 + OH => HO2 + PE4E2CO",
    "C5H8 + OH => HO2 + ME3BU3ECHO",
    "C5H8 + OH => ISOP34O2",
    # === HO2 + NO cycle ===
    "HO2 + NO => NO2 + OH",
    # === CH3ONO photolysis ===
    "CH3ONO => HCHO + HO2 + NO",
    # === ISOPAO2: ALL consumption channels ===
    "ISOPAO2 + NO => ISOPAO + NO2",
    "ISOPAO2 + NO => ISOPANO3",
    "HO2 + ISOPAO2 => ISOPAOOH",
    "ISOPAO2 + M => ISOPAO + M",             # thermal decomposition → alkoxy
    "ISOPAO2 + M => HC4ACHO + M",            # thermal → aldehyde
    "ISOPAO2 + M => ISOPAOH + M",            # thermal → hydroxy
    "ISOPAO2 => TISOPA",                     # unimolecular isomerization
    # === ISOPBO2: ALL consumption channels ===
    "ISOPBO2 + NO => ISOPBO + NO2",
    "ISOPBO2 + NO => ISOPBNO3",
    "HO2 + ISOPBO2 => ISOPBOOH",
    "ISOPBO2 + M => ISOPBO + M",             # thermal decomposition → alkoxy
    "ISOPBO2 + M => ISOPBOH + M",            # thermal → hydroxy alkoxy
    "ISOPBO2 => CISOPA",                     # unimolecular isomerization
    "ISOPBO2 => TISOPA",                     # unimolecular isomerization
    "ISOPBO2 => HCHO + MVK + OH",           # direct MVK channel
    # === ISOPCO2: ALL consumption channels ===
    "ISOPCO2 + NO => CISOPCO + NO2",
    "ISOPCO2 + NO => ISOPCNO3",
    "HO2 + ISOPCO2 => ISOPCOOH",
    "ISOPCO2 + M => CISOPCO + M",
    "ISOPCO2 + M => HC4CCHO + M",
    "ISOPCO2 + M => ISOPAOH + M",
    "ISOPCO2 => TISOPC",
    # === ISOPDO2: ALL consumption channels ===
    "ISOPDO2 + NO => ISOPDO + NO2",
    "ISOPDO2 + NO => ISOPDNO3",
    "HO2 + ISOPDO2 => ISOPDOOH",
    "ISOPDO2 + M => ISOPDO + M",
    "ISOPDO2 + M => ISOPDOH + M",
    "ISOPDO2 + M => HCOC5 + M",
    "ISOPDO2 => CISOPC",
    "ISOPDO2 => TISOPC",
    "ISOPDO2 => HCHO + MACR + OH",
    # === NISOPO2: ALL consumption channels ===
    "NISOPO2 + NO => NISOPO + NO2",
    "NISOPO2 + NO => NISOPNO3",
    "HO2 + NISOPO2 => NISOPOOH",
    "NISOPO2 + M => NISOPO + M",
    "NISOPO2 + M => NC4CHO + M",
    "NISOPO2 + M => ISOPCNO3 + M",
]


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

    # HONO: FIXCIT did not inject HONO; let it evolve from chemistry (NO+OH)
    # or remain at zero if not present in initial conditions

    return X_init


def resolve_constraint_config(mode):
    """Resolve (init_species, constrained_species) for a given constraint mode.

    per_step : constrain ALL observed + injected species every timestep.
    hybrid   : per-step constrain ENVIRONMENT_SPECIES + INJECTED_SPECIES;
               init-only everything else in OBSERVED_SPECIES (products/radicals).
    init_only: init all observed at start; constrain only injected per-step.
    """
    if mode == "per_step":
        init_species = {}
        constrained_species = {**OBSERVED_SPECIES, **INJECTED_SPECIES}
    elif mode == "hybrid":
        constrained_species = {**ENVIRONMENT_SPECIES, **INJECTED_SPECIES}
        init_species = {
            k: v for k, v in OBSERVED_SPECIES.items() if k not in ENVIRONMENT_SPECIES
        }
    else:  # init_only
        init_species = OBSERVED_SPECIES
        constrained_species = INJECTED_SPECIES
    return init_species, constrained_species


def main():
    parser = argparse.ArgumentParser(description="FIXCIT chamber simulation")
    parser.add_argument(
        "--mech", default="ch3ono",
        help="Mechanism to use: ch3ono, fzj, fzj_cit, noisom, or a path to a YAML file"
    )
    parser.add_argument(
        "--mode", choices=["per_step", "init_only", "hybrid"], default="hybrid",
        help=(
            "Constraint mode: "
            "per_step resets ALL observed species to observations every timestep; "
            "init_only initializes all species at start then lets them evolve freely; "
            "hybrid (default) constrains NO/NO2/O3/CH3ONO every timestep, "
            "everything else is init_only (free evolution of products and radicals)"
        )
    )
    parser.add_argument(
        "--output-dir", default=None,
        help="Output directory (default: results/sim_OUTPUTNAME)"
    )
    parser.add_argument(
        "--kdil", type=float, default=1.0 / (24.0 * 3600.0),
        help=(
            "Dilution rate (s^-1), first-order loss applied to all non-background "
            "species each step. Default 1/(24*3600) ~ 1-day e-folding. Pass 0 to "
            "disable dilution (e.g. for a sealed chamber with no flush/leak)."
        ),
    )
    parser.add_argument(
        "--save-all-species", action="store_true", default=False,
        help=(
            "Save mole fractions for ALL species at every output step "
            "(writes all_species_concentrations.csv). Needed by "
            "reaction_flux_graph.py. Off by default to keep output small."
        ),
    )
    args = parser.parse_args()

    # Resolve mechanism path
    if args.mech in MECH_ALIASES:
        mech_path = MECH_ALIASES[args.mech]
        mech_name = args.mech
    else:
        mech_path = Path(args.mech).resolve()
        mech_name = mech_path.stem

    if not mech_path.exists():
        raise FileNotFoundError(f"Mechanism file not found: {mech_path}")

    print(f"Mechanism: {mech_name}")
    print(f"  Path: {mech_path}")

    # Output directory
    if args.output_dir:
        output_dir = Path(args.output_dir)
    else:
        output_dir = Path(__file__).resolve().parent.parent / "results" / f"sim_{mech_name}"

    # Load observational data
    print("\nLoading observational data from wide CSV...")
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
    gas_template = ct.Solution(str(mech_path))

    # Build initial conditions at experiment start
    X_init = build_initial_conditions(obs_data, gas_template, t_start_doy)
    print(f"Initial species ({len(X_init)}): {sorted(X_init.keys())}")

    # Temperature at start
    df_t = obs_data["temperature"]
    idx_t = (df_t["doy"] - t_start_doy).abs().idxmin()
    T_init = float(df_t.loc[idx_t, "value"]) + 273.15
    print(f"Initial temperature: {T_init:.2f} K")

    # Monitor all species of interest (constrained + free-evolving)
    # Must include all species from SPECIES_MAP + summed species components
    # so plot_simulation.py can compare every observed species
    monitor_names = sorted(set(
        # All species mapped from observations
        list(SPECIES_MAP.values()) +
        # IEPOX sum components
        ["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"] +
        # ISOPOOH sum components
        ["ISOP34OOH", "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH"] +
        # Additional observed species not in SPECIES_MAP
        ["CO", "HNO3", "HO2NO2", "CH3OOH", "CH3CO2H", "HCOOH", "MGLYOX"] +
        # RO2 radicals for ROP budget analysis
        ["ISOPAO2", "ISOPBO2", "ISOPCO2", "ISOPDO2", "NISOPO2",
         "CISOPAO2", "CISOPCO2", "ISOP34O2",
         "CH3O2"] if True else []
    ))

    # Build config — single continuous run
    cfg = GenericConfig({
        'yaml_file': str(mech_path),
        'output_dir': str(output_dir),
        'custom_rates_module': 'custom_rates',
        'T': T_init,
        'pressure_mode': 'given_pressure',
        'given_pressure_value': 101325.0,
        't_start': 0.0,
        't_end': exp_duration,
        'dt_output': 10.0,
        'dt_step': 10.0,
        'linear_solver': 'DENSE',
        'rtol': 1e-8,
        'atol': 1e-15,
        'output_units': 'cgs',
        'output_index_mode': 'cantera',
        'X_init': X_init,
        'monitor_species_names': monitor_names,
        'monitor_reaction_eqs': MONITOR_REACTIONS,
        'save_all_species': args.save_all_species,
        'save_selected_species': True,
        'save_all_rates': True,
        'save_selected_rates': True,
        'save_photolysis_rates': False,
        'output_files': {
            'all_species': 'all_species_concentrations.csv',
            'all_rates': 'all_reaction_rates.csv',
            'selected_species': 'selected_species_concentrations.csv',
            'selected_rates': 'selected_reaction_rates.csv',
        },
    })

    # Configure constraint mode
    init_species, constrained_species = resolve_constraint_config(args.mode)
    print(
        f"Mode: {args.mode} — per-step constraining {len(constrained_species)} species "
        f"({', '.join(sorted(constrained_species.keys()))}), "
        f"init-only {len(init_species)} species"
    )

    # OH/HO2 event-boundary re-initialization: reset radicals to observed
    # interpolation at lights-on/off and injection boundaries, matching F0AM's
    # event-segmented integration (avoids the over-constraint of full per-step
    # OH/HO2 pinning while preventing cumulative radical-budget drift).
    event_reset_species = {
        "oh":  OBSERVED_SPECIES["oh"],
        "ho2": OBSERVED_SPECIES["ho2"],
    }

    # Build environment (T, H2O, J-values, per-step constraints, event reset,
    # dilution, wall loss)
    env = ChamberEnvironment(
        obs_data=obs_data,
        t_start_doy=t_start_doy,
        t_end_doy=t_end_doy,
        kdil=args.kdil,
        dt_step=10.0,
        wall_loss_iepox=True,
        init_species=init_species,
        constrained_species=constrained_species,
        event_reset_species=event_reset_species,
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
