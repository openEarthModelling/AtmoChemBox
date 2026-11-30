#!/usr/bin/env python3
"""FIXCIT chamber simulation entry point (paper Sect. 3.3; Brune et al. 2024, Fig. 2).

Single continuous simulation of one FIXCIT chamber experiment with the
MCM v3.3.1 isoprene subset converted to Cantera YAML:

- initialize once from the observations at experiment start
- T, H2O, photolysis J-values and the constrained species reset from the
  observations at every environment step
- dilution (first-order loss of all trace species) and IEPOX wall loss applied
  by operator splitting at every environment step
- OH/HO2 re-initialized to the observed interpolation at each detected event
  boundary (lights on/off, CH3ONO injection), mirroring F0AM's event-segmented
  integration of Brune et al. (2024)

Usage (from this directory, examples/fixcit/src):

    python fixcit_simulate.py --kdil 1.2e-5 --save-all-species   # the paper run (../run_all.sh)
    python fixcit_simulate.py                                    # default kdil = 1/(24 h), as in the archived F0AM driver
    python fixcit_simulate.py --kdil 0                           # no-dilution sensitivity
    python fixcit_simulate.py --kdil 0 --dt 60                   # 60 s environment step (sensitivity)
    python fixcit_simulate.py --mode per_step|init_only|hybrid  # constraint mode
    python fixcit_simulate.py --mech <alias or path/to.yaml>

Outputs go to ../output/<run name>/ (override with --output-dir).
"""

import sys
import argparse
from pathlib import Path

# Make cantera_runner/ (cantera_sim + custom_rates) importable
RUNNER_DIR = Path(__file__).resolve().parents[3]
if str(RUNNER_DIR) not in sys.path:
    sys.path.insert(0, str(RUNNER_DIR))

import cantera as ct
from cantera_sim.simulator import CanteraSimulator
from cantera_sim.environment import ChamberEnvironment
from cantera_sim.config import GenericConfig

from data_extractor import load_from_wide_csv, get_experiment_bounds_from_csv


# Converted mechanisms (examples/mcm). The paper run uses the chamber YAML:
# the MCM v3.3.1 inorganic + isoprene subset with one CH3ONO photolysis
# reaction appended and photolysis rewritten to external-input-photolysis.
MECH_DIR = Path(__file__).resolve().parents[2] / "mcm"
DEFAULT_MECH = MECH_DIR / "mcm_isoprene_ch3ono_chamber.yaml"
OUTPUT_ROOT = Path(__file__).resolve().parents[1] / "output"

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
    # zenith-angle (outdoor) form of the same mechanism, before chamber_postprocess
    "ch3ono_zenith": MECH_DIR / "mcm_isoprene_ch3ono_v2.yaml",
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


def _iepox_wall_loss_kwargs(args) -> dict:
    """Translate --iepox-wall-loss into ChamberEnvironment keyword arguments.

    brune2024 (default)
        The H2O-dependent pair used by the archived F0AM scripts of Brune et
        al. (2024): 1/(48 h) before water is added and 1/(2 h) once the H2O
        mixing ratio reaches 0.4 %.
    constant
        A single first-order rate given by --iepox-wall-loss-rate, e.g. the
        2.2e-4 s^-1 quoted in the text of Brune et al. (2024).
    off
        No IEPOX wall loss.
    """
    if args.iepox_wall_loss == "off":
        return {"wall_loss_iepox": False}
    if args.iepox_wall_loss == "constant":
        if args.iepox_wall_loss_rate is None:
            raise SystemExit(
                "--iepox-wall-loss constant needs --iepox-wall-loss-rate <s^-1>")
        return {"wall_loss_iepox": True,
                "iepox_wall_loss_constant": args.iepox_wall_loss_rate}
    if args.iepox_wall_loss_rate is not None:
        raise SystemExit(
            "--iepox-wall-loss-rate only applies to --iepox-wall-loss constant")
    return {"wall_loss_iepox": True}


def main():
    parser = argparse.ArgumentParser(
        description="FIXCIT chamber simulation (AtmoCantera / Cantera)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument(
        "--mech", default="ch3ono",
        help="Mechanism: an alias in MECH_ALIASES or a path to a YAML file")
    parser.add_argument(
        "--mode", choices=["per_step", "init_only", "hybrid"], default="hybrid",
        help=(
            "Constraint mode: per_step resets ALL observed species to the "
            "observations every step; init_only initializes all species at the "
            "start and lets them evolve freely; hybrid (the paper setting) "
            "constrains NO/NO2/O3/H2O2/isoprene/CH3ONO every step and lets "
            "products and radicals evolve freely"))
    parser.add_argument(
        "--experiment", type=int, default=14,
        help=(
            "Experiment number in data/reference/experiment_metadata.csv "
            "(14 = 28 January, moderate-NOx; Brune et al. 2024, Fig. 2)"))
    parser.add_argument(
        "--output-dir", default=None,
        help="Output directory (default: examples/fixcit/output/<run name>)")
    parser.add_argument(
        "--kdil", type=float, default=1.0 / (24.0 * 3600.0),
        help=(
            "Dilution rate (s^-1): first-order loss applied to all non-background "
            "species at each step. The default is the value in the archived F0AM "
            "driver of Brune et al. (2024); the paper run passes --kdil 1.2e-5"))
    parser.add_argument(
        "--dt", type=float, default=10.0,
        help=(
            "Environment step and output interval in seconds. Constraints, dilution and "
            "wall loss are applied every dt seconds (operator splitting). The paper uses "
            "10; 60 is the step-sensitivity run quoted in Sect. 3.1"))
    parser.add_argument(
        "--iepox-wall-loss", choices=["brune2024", "constant", "off"],
        default="brune2024",
        help="IEPOX wall-loss scheme (see _iepox_wall_loss_kwargs)")
    parser.add_argument(
        "--iepox-wall-loss-rate", type=float, default=None,
        help="Constant IEPOX wall-loss rate in s^-1 (--iepox-wall-loss constant)")
    parser.add_argument(
        "--no-event-reset", action="store_true", default=False,
        help="Do not re-initialize OH/HO2 at the detected event boundaries")
    parser.add_argument(
        "--no-rate-table", action="store_true", default=False,
        help=(
            "Do not write all_reaction_rates.csv (about 200 MB per run). It is the "
            "input of manuscript figure 5, so leave it on for the paper run"))
    parser.add_argument(
        "--save-all-species", action="store_true", default=False,
        help=(
            "Save mole fractions for ALL species at every output step "
            "(writes all_species_concentrations.csv). Needed by "
            "reaction_flux_graph.py. Off by default to keep output small."))
    args = parser.parse_args()

    # Resolve mechanism path
    if args.mech in MECH_ALIASES:
        mech_path = MECH_ALIASES[args.mech]
        mech_name = args.mech
    else:
        mech_path = Path(args.mech).resolve()
        mech_name = mech_path.stem

    if not mech_path.exists():
        raise FileNotFoundError(f"Mechanism file not found: {mech_path}. For local variants, pass --mech <path>.")

    print(f"Mechanism: {mech_name}")
    print(f"  Path: {mech_path}")

    # Output directory
    if args.output_dir:
        output_dir = Path(args.output_dir)
    else:
        run_name = f"sim_{mech_name}_{args.mode}" + (
            "_nodil" if args.kdil == 0 else f"_kdil{args.kdil:g}")
        if args.iepox_wall_loss != "brune2024":
            run_name += f"_iepox_{args.iepox_wall_loss}"
        output_dir = OUTPUT_ROOT / run_name

    # Load observational data
    print("\nLoading observational data from the wide CSV...")
    obs_data = load_from_wide_csv()

    # Experiment window (14 = 28 January, moderate-NOx; Brune et al. 2024, Fig. 2)
    bounds = get_experiment_bounds_from_csv()
    if not 1 <= args.experiment <= len(bounds):
        raise SystemExit(
            f"--experiment must be in 1..{len(bounds)} (got {args.experiment})")
    t_start_doy, t_end_doy = bounds[args.experiment - 1]
    exp_duration = (t_end_doy - t_start_doy) * 86400.0

    print(f"Experiment {args.experiment}: DOY {t_start_doy:.4f} -> {t_end_doy:.4f} "
          f"({exp_duration/3600:.2f} h)")
    print(f"Settings: mode={args.mode}, kdil={args.kdil:g} s^-1, "
          f"IEPOX wall loss={args.iepox_wall_loss}"
          + (f" ({args.iepox_wall_loss_rate:g} s^-1)"
             if args.iepox_wall_loss_rate is not None else "")
          + f", OH/HO2 event reset={'off' if args.no_event_reset else 'on'}, "
          f"dt_step=dt_output={args.dt:g} s")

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

    # Monitor all species of interest (constrained + free-evolving), so the
    # output holds every observed species: the SPECIES_MAP species, the
    # components of the summed observables (IEPOX, ISOPOOH), other observed
    # species, and the RO2 radicals used in rate-of-progress budgets.
    monitor_names = sorted(set(
        list(SPECIES_MAP.values())
        + ["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"]
        + ["ISOP34OOH", "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH"]
        + ["CO", "HNO3", "HO2NO2", "CH3OOH", "CH3CO2H", "HCOOH", "MGLYOX"]
        + ["ISOPAO2", "ISOPBO2", "ISOPCO2", "ISOPDO2", "NISOPO2",
           "CISOPAO2", "CISOPCO2", "ISOP34O2", "CH3O2"]
    ))

    # Build config — single continuous run. Rates are recorded every 10 s.
    cfg = GenericConfig({
        'yaml_file': str(mech_path),
        'output_dir': str(output_dir),
        'custom_rates_module': 'custom_rates',
        'T': T_init,
        'pressure_mode': 'given_pressure',
        'given_pressure_value': 101325.0,
        't_start': 0.0,
        't_end': exp_duration,
        'dt_output': args.dt,
        'dt_step': args.dt,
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
    if args.no_rate_table:
        cfg._data['save_all_rates'] = False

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
    event_reset_species = (
        {} if args.no_event_reset else
        {"oh": OBSERVED_SPECIES["oh"], "ho2": OBSERVED_SPECIES["ho2"]})

    # Build environment (T, H2O, J-values, per-step constraints, event reset,
    # dilution, wall loss)
    env = ChamberEnvironment(
        obs_data=obs_data,
        t_start_doy=t_start_doy,
        t_end_doy=t_end_doy,
        kdil=args.kdil,
        dt_step=args.dt,
        init_species=init_species,
        constrained_species=constrained_species,
        event_reset_species=event_reset_species,
        **_iepox_wall_loss_kwargs(args),
    )

    # Run simulation
    print(f"\nRunning single continuous simulation: 0 -> {exp_duration:.0f} s "
          f"({exp_duration/3600:.2f} h)")
    sim = CanteraSimulator(cfg, cfg.output_dir, env_model=env)
    env.set_gas(sim.gas)
    sim.run()
    sim.save()

    print(f"\nSimulation complete. Output directory: {output_dir}")


if __name__ == "__main__":
    main()
