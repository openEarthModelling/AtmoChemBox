"""Command-line entry point for the observation-driven FIXCIT chamber case."""

import argparse
from pathlib import Path
import sys

from cantera_runner.cantera_sim.simulator import CanteraSimulator

from .case import CASES, DEFAULT_MECH, OUTPUT_ROOT, RunOptions, build_simulation
from .observations import WIDE_CSV, experiment_bounds, load_observations
from .peak_ratios import peak_ratios


def parse_args(argv=None) -> tuple[RunOptions, ...]:
    parser = argparse.ArgumentParser(description=__doc__, argument_default=argparse.SUPPRESS)
    parser.add_argument(
        "--case", choices=CASES,
        help="Run a fixed reproduction case or both cases with 'sensitivity'")
    parser.add_argument("--mech", help="Mechanism YAML path (default: bundled 'ch3ono')")
    parser.add_argument("--mode", choices=("per_step", "init_only", "hybrid"),
                        help="Treatment of measured species (default: hybrid)")
    parser.add_argument("--experiment", type=int, help="FIXCIT experiment number (default: 14)")
    parser.add_argument("--output-dir", type=Path, help="Directory for simulation output")
    parser.add_argument("--kdil", type=float, help="Dilution rate in s^-1 (default: 1/(24 h))")
    parser.add_argument("--dt", type=float, help="Environment and output step in seconds (default: 10)")
    parser.add_argument("--iepox-wall-loss", choices=("brune2024", "constant", "off"),
                        help="IEPOX wall-loss treatment (default: brune2024)")
    parser.add_argument("--iepox-wall-loss-rate", type=float, help="Constant IEPOX wall-loss rate in s^-1")
    parser.add_argument("--no-event-reset", action="store_true",
                        help="Skip OH/HO2 re-initialization at detected events")
    parser.add_argument("--no-rate-table", action="store_true", help="Skip the full reaction-rate table")
    parser.add_argument("--save-all-species", action="store_true", help="Write the full species table")
    parser.add_argument("--peak-ratios", action="store_true", help="Write peak_ratios.csv")

    overrides = vars(parser.parse_args(argv))
    case_name = overrides.pop("case", None)
    if case_name is None:
        return (RunOptions(**overrides),)
    if overrides:
        parser.error("--case runs the published settings. Omit --case to specify custom settings.")
    return CASES[case_name]


def run(options: RunOptions) -> None:
    mechanism = DEFAULT_MECH if options.mech == "ch3ono" else Path(options.mech).resolve()
    if not mechanism.is_file():
        raise FileNotFoundError(f"Mechanism file not found: {mechanism}")

    output = options.output_dir
    if output is None:
        dilution = "nodil" if options.kdil == 0 else f"kdil{options.kdil:g}"
        mechanism_name = "ch3ono" if options.mech == "ch3ono" else mechanism.stem
        name = f"sim_{mechanism_name}_{options.mode}_{dilution}"
        if options.iepox_wall_loss != "brune2024":
            name += f"_iepox_{options.iepox_wall_loss}"
        output = OUTPUT_ROOT / name

    bounds = experiment_bounds(options.experiment)
    if not WIDE_CSV.is_file():
        from .prepare_input import prepare_input_or_exit

        prepare_input_or_exit()
    observations = load_observations()
    cfg, environment = build_simulation(options, mechanism, output, observations, bounds)
    print(f"FIXCIT experiment {options.experiment}: {options.mode}, "
          f"kdil={options.kdil:g} s^-1, dt={options.dt:g} s")
    simulator = CanteraSimulator(cfg, cfg.output_dir, env_model=environment)
    simulator.run()
    simulator.save()

    if options.peak_ratios:
        table = peak_ratios(output, observations, bounds)
        table.to_csv(output / "peak_ratios.csv", index=False)
        print(table.to_string(index=False, float_format=lambda value: f"{value:.3f}"))
    print(f"Simulation complete. Output directory: {output}")


def main() -> None:
    try:
        for options in parse_args():
            run(options)
    except (OSError, ValueError) as error:
        sys.exit(f"FIXCIT run: {error}")


if __name__ == "__main__":
    main()
