"""FIXCIT experiment settings and construction of the Cantera inputs."""

from dataclasses import dataclass, replace
from pathlib import Path

import cantera as ct

from cantera_runner.cantera_sim.config import OUTPUT_FILES, GenericConfig
from cantera_runner.cantera_sim.environment import ChamberEnvironment
import custom_rates.generic  # noqa: F401 (register rates before reading the mechanism)

from .observations import FIELD_MAP, PAPER_EXPERIMENT, SPECIES_SUM


FIXCIT_DIR = Path(__file__).resolve().parent
DEFAULT_MECH = FIXCIT_DIR / "mechanism" / "mcm_isoprene_ch3ono_chamber.yaml"
OUTPUT_ROOT = FIXCIT_DIR / "output"
PEAK_RATIOS_TABLE = "peak_ratios.csv"     # written next to the tables of a published run


@dataclass(frozen=True)
class RunOptions:
    """The default options for an ad hoc run of the archived experiment."""

    mech: str = "ch3ono"
    mode: str = "hybrid"
    experiment: int = PAPER_EXPERIMENT
    output_dir: Path | None = None
    kdil: float = 1.0 / (24.0 * 3600.0)
    dt: float = 10.0
    iepox_wall_loss: str = "brune2024"
    iepox_wall_loss_rate: float | None = None
    no_event_reset: bool = False
    no_rate_table: bool = False
    save_all_species: bool = False
    peak_ratios: bool = False


PAPER = RunOptions(kdil=1.2e-5, output_dir=OUTPUT_ROOT / "sim_ch3ono_hybrid_dil", peak_ratios=True)
NO_DILUTION = replace(PAPER, kdil=0.0, output_dir=OUTPUT_ROOT / "sim_ch3ono_hybrid_nodil", no_rate_table=True)
NO_DILUTION_60S = replace(NO_DILUTION, dt=60.0, output_dir=OUTPUT_ROOT / "sim_ch3ono_hybrid_nodil_dt60")

CASES = {
    "paper": (PAPER,),
    "no-dilution": (NO_DILUTION,),
    "no-dilution-60s": (NO_DILUTION_60S,),
    "sensitivity": (NO_DILUTION, NO_DILUTION_60S),
}


# Observed species -> (MCM species, unit of the observation, lowest value applied).
# The hybrid case initializes all of them once and prescribes BOUNDARY_SPECIES at every step.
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

# Prescribed at every step in the hybrid case, because the mechanism alone does not
# hold this regime: NO is consumed by RO2 + NO and NO + O3 within hours (NOx collapse,
# then runaway H2O2), and isoprene is over-consumed two to three times over. CH3ONO is
# prescribed in every mode.
BOUNDARY_SPECIES = ("no", "no2", "o3", "h2o2", "isoprene")
INJECTED_SPECIES = {"ch3ono": ("CH3ONO", "ppbv", 0.0)}
INITIAL_MEASUREMENTS = (
    "isoprene", "hcho", "macr", "mvk", "hac", "oh", "ho2", "o3", "no", "no2",
    "h2o2", "ch3ono",
)
MONITOR_RADICALS = (
    "ISOPAO2", "ISOPBO2", "ISOPCO2", "ISOPDO2", "NISOPO2", "CISOPAO2", "CISOPCO2",
    "ISOP34O2", "CH3O2",
)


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


def build_initial_conditions(data: dict, gas: ct.Solution, doy_start: float):
    """Build X_init dict from observational data at experiment start."""
    M_air = gas.density_mole * ct.avogadro / 1e6  # molec/cm3

    X_init = {}

    X_init["N2"] = 0.78
    X_init["O2"] = 0.21

    mappings = {**OBSERVED_SPECIES, **INJECTED_SPECIES}
    for obs_name in INITIAL_MEASUREMENTS:
        mcm_name, unit, _ = mappings[obs_name]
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
        X_init[mcm_name] = _convert_to_mole_fraction(float(value), unit, M_air)

    for obs_name, mcm_names in SPECIES_SUM.items():
        if obs_name not in data:
            continue
        df = data[obs_name]
        idx = (df["doy"] - doy_start).abs().idxmin()
        value = df.loc[idx, "value"]
        if float(value) < 0:
            value = 0.0
        unit = FIELD_MAP[obs_name][1]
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

    The modes differ in which observed species are prescribed at every step.
    The injected species are prescribed in all three modes.
    """
    if mode == "per_step":
        return {}, {**OBSERVED_SPECIES, **INJECTED_SPECIES}
    if mode == "init_only":
        return OBSERVED_SPECIES, INJECTED_SPECIES
    boundary = {key: OBSERVED_SPECIES[key] for key in BOUNDARY_SPECIES}
    initial = {key: value for key, value in OBSERVED_SPECIES.items() if key not in boundary}
    return initial, {**boundary, **INJECTED_SPECIES}


def _iepox_wall_loss_kwargs(options) -> dict:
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
    if options.iepox_wall_loss == "off":
        return {"wall_loss_iepox": False}
    if options.iepox_wall_loss == "constant":
        if options.iepox_wall_loss_rate is None:
            raise SystemExit(
                "--iepox-wall-loss constant needs --iepox-wall-loss-rate <s^-1>")
        return {"wall_loss_iepox": True,
                "iepox_wall_loss_constant": options.iepox_wall_loss_rate}
    if options.iepox_wall_loss_rate is not None:
        raise SystemExit(
            "--iepox-wall-loss-rate only applies to --iepox-wall-loss constant")
    return {"wall_loss_iepox": True}


def build_simulation(options, mechanism, output, observations, bounds):
    """Construct the solver and environment settings for one experiment window."""
    t_start_doy, t_end_doy = bounds
    gas_template = ct.Solution(str(mechanism))
    initial = build_initial_conditions(observations, gas_template, t_start_doy)

    temperature = observations["temperature"]
    nearest = (temperature["doy"] - t_start_doy).abs().idxmin()
    initial_temperature = float(temperature.loc[nearest, "value"]) + 273.15

    monitor_names = sorted({
        *(entry[0] for entry in OBSERVED_SPECIES.values()),
        *(entry[0] for entry in INJECTED_SPECIES.values()),
        *(name for group in SPECIES_SUM.values() for name in group),
        *MONITOR_RADICALS,
    })

    cfg = GenericConfig({
        'yaml_file': str(mechanism),
        'output_dir': str(output),
        'custom_rates_module': 'custom_rates',
        'T': initial_temperature,
        'pressure_mode': 'given_pressure',
        'given_pressure_value': 101325.0,
        't_start': 0.0,
        't_end': (t_end_doy - t_start_doy) * 86400.0,
        'dt_output': options.dt,
        'dt_step': options.dt,
        'linear_solver': 'DENSE',
        'rtol': 1e-8,
        'atol': 1e-15,
        'output_units': 'cgs',
        'output_index_mode': 'cantera',
        'X_init': initial,
        'monitor_species_names': monitor_names,
        'save_all_species': options.save_all_species,
        'save_selected_species': True,
        'save_all_rates': not options.no_rate_table,
        'save_selected_rates': False,
        'save_photolysis_rates': False,
        'output_files': {key: OUTPUT_FILES[key] for key in ("all_species", "all_rates", "selected_species")},
    })

    init_species, constrained_species = resolve_constraint_config(options.mode)
    event_reset_species = (
        {} if options.no_event_reset else {key: OBSERVED_SPECIES[key] for key in ("oh", "ho2")}
    )
    environment = ChamberEnvironment(
        obs_data=observations,
        t_start_doy=t_start_doy,
        t_end_doy=t_end_doy,
        kdil=options.kdil,
        dt_step=options.dt,
        init_species=init_species,
        constrained_species=constrained_species,
        event_reset_species=event_reset_species,
        **_iepox_wall_loss_kwargs(options),
    )
    return cfg, environment
