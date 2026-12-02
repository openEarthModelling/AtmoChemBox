"""The runs of the FIXCIT chamber benchmark and the Cantera inputs they need.

The published runs are declared here; their settings are in configs/paper.yaml.
The temperature, the end time, the initial concentrations and the species to
write follow from the observations and are computed here.
"""

from dataclasses import dataclass, field
from pathlib import Path

import cantera as ct
from ruamel.yaml import YAML

from cantera_runner.cantera_sim.config import GenericConfig, resolve_config_paths
from cantera_runner.cantera_sim.environment import ChamberEnvironment

from .observations import FIELD_MAP, SPECIES_SUM


FIXCIT_DIR = Path(__file__).resolve().parent
OUTPUT_ROOT = FIXCIT_DIR / "output"
PAPER_CONFIG = FIXCIT_DIR / "configs" / "paper.yaml"
PEAK_RATIOS_TABLE = "peak_ratios.csv"     # written next to the tables of a published run

CONSTRAINT_MODES = ("per_step", "init_only", "hybrid")
IEPOX_WALL_LOSSES = ("brune2024", "constant", "off")


@dataclass(frozen=True)
class RunOptions:
    """The settings of one run that the observations do not fix: the top level of a configuration file.

    ``config`` is that file; its ``sim`` section holds the settings of the
    runtime. A run without ``output_dir`` writes under output/custom/, in a
    directory named after its settings.
    """

    experiment: int = field(metadata={"help": "Experiment of data/experiment_metadata.csv whose window is simulated"})
    constraints: str = field(metadata={"choices": CONSTRAINT_MODES,
                                       "help": "per_step, init_only or hybrid: which observed species are prescribed at every step"})
    kdil: float = field(metadata={"help": "First-order dilution rate in s^-1"})
    dt: float = field(metadata={"help": "Environment step and output step in s"})
    iepox_wall_loss: str = field(metadata={"choices": IEPOX_WALL_LOSSES,
                                           "help": "brune2024: the H2O-dependent pair of the archived F0AM scripts; "
                                                   "constant: given by --iepox-wall-loss-rate; off"})
    iepox_wall_loss_rate: float | None = field(metadata={"metavar": "RATE",
                                                         "help": "Constant IEPOX wall-loss rate in s^-1 (with constant only)"})
    event_reset: bool = field(metadata={"help": "OH and HO2 start anew at every detected event"})
    rate_table: bool = field(metadata={"help": "Write all_reaction_rates.csv"})
    all_species: bool = field(metadata={"help": "Write all_species_concentrations.csv"})
    peak_ratios: bool = field(metadata={"help": "Write peak_ratios.csv"})
    config: Path = field(default=PAPER_CONFIG, metadata={"help": "Configuration file the settings come from"})
    output_dir: Path | None = field(default=None,
                                    metadata={"help": "Directory of the output (default: output/custom/ and a name from the settings)"})
    mech: Path | None = field(default=None, metadata={"help": "Another mechanism than the one of the configuration"})


@dataclass(frozen=True)
class Run:
    """A published run: the paper configuration, the settings that differ from it, its directory."""

    output: str                                  # directory under OUTPUT_ROOT
    changes: dict = field(default_factory=dict)  # settings that differ from the paper configuration

    @property
    def directory(self) -> Path:
        return OUTPUT_ROOT / self.output

    def options(self) -> RunOptions:
        return load_options(PAPER_CONFIG, {**self.changes, "output_dir": self.directory})


RUNS = {
    "paper": Run("sim_ch3ono_hybrid_dil"),
    "no-dilution": Run("sim_ch3ono_hybrid_nodil", {"kdil": 0.0, "rate_table": False}),
    "no-dilution-60s": Run("sim_ch3ono_hybrid_nodil_dt60", {"kdil": 0.0, "dt": 60.0, "rate_table": False}),
}
PAPER, NO_DILUTION, NO_DILUTION_60S = RUNS["paper"], RUNS["no-dilution"], RUNS["no-dilution-60s"]
CASES = {name: (run,) for name, run in RUNS.items()}
CASES["sensitivity"] = (NO_DILUTION, NO_DILUTION_60S)


def read_config(config: Path) -> tuple[dict, dict]:
    """A configuration file as written: its settings and its ``sim`` section, paths resolved."""
    with open(config) as stream:
        document = YAML(typ="safe").load(stream) or {}
    settings = {key: value for key, value in document.items() if key != "sim"}
    sim = resolve_config_paths({"sim": document.get("sim") or {}}, Path(config).resolve().parent)["sim"]
    return settings, sim


def load_options(config: Path = PAPER_CONFIG, overrides=None) -> RunOptions:
    """The settings of a configuration file, with the overrides that are not None applied."""
    settings, _ = read_config(config)
    settings.update({key: value for key, value in (overrides or {}).items() if value is not None})
    return RunOptions(**settings, config=Path(config))


def published(case: str) -> tuple[RunOptions, ...]:
    """The settings of a published case: one run, or both sensitivity runs."""
    return tuple(run.options() for run in CASES[case])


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


def resolve_constraint_config(constraints):
    """Resolve (init_species, constrained_species) for a constraint mode.

    The modes differ in which observed species are prescribed at every step.
    The injected species are prescribed in all three modes.
    """
    if constraints == "per_step":
        return {}, {**OBSERVED_SPECIES, **INJECTED_SPECIES}
    if constraints == "init_only":
        return OBSERVED_SPECIES, INJECTED_SPECIES
    boundary = {key: OBSERVED_SPECIES[key] for key in BOUNDARY_SPECIES}
    initial = {key: value for key, value in OBSERVED_SPECIES.items() if key not in boundary}
    return initial, {**boundary, **INJECTED_SPECIES}


def _iepox_wall_loss_kwargs(options) -> dict:
    """Translate the IEPOX wall-loss setting into ChamberEnvironment keyword arguments.

    brune2024 (the paper run)
        The H2O-dependent pair used by the archived F0AM scripts of Brune et
        al. (2024): 1/(48 h) before water is added and 1/(2 h) once the H2O
        mixing ratio reaches 0.4 %.
    constant
        A single first-order rate, iepox_wall_loss_rate, e.g. the
        2.2e-4 s^-1 quoted in the text of Brune et al. (2024).
    off
        No IEPOX wall loss.
    """
    if options.iepox_wall_loss == "off":
        return {"wall_loss_iepox": False}
    if options.iepox_wall_loss == "constant":
        if options.iepox_wall_loss_rate is None:
            raise ValueError("iepox_wall_loss constant needs iepox_wall_loss_rate (s^-1)")
        return {"wall_loss_iepox": True,
                "iepox_wall_loss_constant": options.iepox_wall_loss_rate}
    if options.iepox_wall_loss_rate is not None:
        raise ValueError("iepox_wall_loss_rate only applies to iepox_wall_loss constant")
    return {"wall_loss_iepox": True}


def build_simulation(options, output, observations, bounds):
    """The configuration of the runtime and the chamber environment for one experiment window.

    The configuration file states the solver settings; it is used as written and
    not merged with the defaults of the runtime, because the run manifest records
    these settings. What follows from the observations (temperature, end time,
    initial concentrations, the species to write) and from the options (mechanism,
    step, tables) is added here.
    """
    _, sim = read_config(options.config)
    mechanism = Path(options.mech).resolve() if options.mech else Path(sim["yaml_file"])
    if not mechanism.is_file():
        raise FileNotFoundError(f"Mechanism file not found: {mechanism}")
    import custom_rates.generic  # noqa: F401 (register rates before reading the mechanism)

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
        **sim,
        'yaml_file': str(mechanism),
        'output_dir': str(output),
        'T': initial_temperature,
        't_end': (t_end_doy - t_start_doy) * 86400.0,
        'dt_output': options.dt,
        'dt_step': options.dt,
        'X_init': initial,
        'monitor_species_names': monitor_names,
        'save_all_species': options.all_species,
        'save_all_rates': options.rate_table,
    })

    init_species, constrained_species = resolve_constraint_config(options.constraints)
    event_reset_species = (
        {} if not options.event_reset else {key: OBSERVED_SPECIES[key] for key in ("oh", "ho2")}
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
