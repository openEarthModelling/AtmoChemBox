"""Command-line entry point for the observation-driven FIXCIT chamber case.

    python -m cantera_runner.examples.fixcit.run [--case CASE] [--config FILE] [options]

A case runs published settings and takes no other option: paper, no-dilution,
no-dilution-60s, or sensitivity (the last two). Without --case a run starts from
a configuration file, configs/paper.yaml unless --config names another one, and
every option overrides one setting of the file. Such a run writes under
output/custom/.
"""

import argparse
from dataclasses import fields
from pathlib import Path
import sys

from cantera_runner.cantera_sim.simulator import simulate

from . import case
from .analysis import peak_ratios
from .observations import WIDE_CSV, experiment_bounds, load_observations


def add_options(parser):
    """One option per field of RunOptions; a boolean takes --flag and --no-flag."""
    for setting in fields(case.RunOptions):
        flag = "--" + setting.name.replace("_", "-")
        info = dict(setting.metadata)
        if setting.type is bool:
            parser.add_argument(flag, action=argparse.BooleanOptionalAction, help=info.pop("help", None))
        elif setting.type in (Path, Path | None):
            parser.add_argument(flag, type=Path, **info)
        elif setting.type is int:
            parser.add_argument(flag, type=int, **info)
        elif setting.type in (float, float | None):
            parser.add_argument(flag, type=float, **info)
        else:
            parser.add_argument(flag, **info)


def parse_args(argv=None) -> tuple[case.RunOptions, ...]:
    parser = argparse.ArgumentParser(description=__doc__, argument_default=argparse.SUPPRESS)
    parser.add_argument("--case", choices=case.CASES,
                        help="Run published settings and take no other option")
    add_options(parser)

    given = vars(parser.parse_args(argv))
    case_name = given.pop("case", None)
    if case_name is not None:
        if given:
            parser.error("--case runs the published settings. Omit --case to specify custom settings.")
        return case.published(case_name)
    config = given.pop("config", None)
    return (case.load_options(config or case.PAPER_CONFIG, given),)


def output_directory(options: case.RunOptions) -> Path:
    """The directory of a custom run under output/custom/, named after its settings."""
    dilution = "nodil" if options.kdil == 0 else f"kdil{options.kdil:g}"
    mechanism = options.mech.stem if options.mech else "ch3ono"
    name = f"sim_{mechanism}_{options.constraints}_{dilution}"
    if options.iepox_wall_loss != "brune2024":
        name += f"_iepox_{options.iepox_wall_loss}"
    return case.OUTPUT_ROOT / "custom" / name


def run(options: case.RunOptions) -> None:
    output = options.output_dir or output_directory(options)
    bounds = experiment_bounds(options.experiment)
    if not WIDE_CSV.is_file():
        from .prepare_input import prepare_input_or_exit

        prepare_input_or_exit()
    observations = load_observations()
    cfg, environment = case.build_simulation(options, output, observations, bounds)
    print(f"FIXCIT experiment {options.experiment}: {options.constraints}, "
          f"kdil={options.kdil:g} s^-1, dt={options.dt:g} s")
    simulate(cfg, environment)

    if options.peak_ratios:
        table = peak_ratios(output, observations, bounds)
        table.to_csv(output / case.PEAK_RATIOS_TABLE, index=False)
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
