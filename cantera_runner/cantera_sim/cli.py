#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Command line of the runtime, started by cantera_runner/cantera_sim.py.

Configuration priority: command line > YAML configuration file > DEFAULT_CONFIG
(config.py). Every plain ``sim`` key (number, string, boolean) also exists as a
command-line override.
"""

import argparse
import copy
import sys
from pathlib import Path

from .config import DEFAULT_CONFIG, ConfigError, GenericConfig, load_config
from .plotter import SimulationPlotter
from .simulator import simulate


def parse_dict_arg(arg_str):
    """Parse 'O3:1e-8, NO:1e-11' into a dict (numbers when they parse as float)."""
    if not arg_str:
        return {}
    d = {}
    for pair in arg_str.split(','):
        if ':' in pair:
            k, v = pair.split(':')
            try:
                d[k.strip()] = float(v)
            except ValueError:
                d[k.strip()] = v.strip()
    return d


def parse_arguments_and_update_config(argv=None):
    """
    Parses CLI arguments, loads the configuration (YAML file merged over the
    defaults), applies the overrides and returns the final configuration object.
    """
    parser = argparse.ArgumentParser(description="Modular Simulation & Plotting")

    # Top Level & Directory Control
    parser.add_argument('--config', type=str, help="Path to a YAML configuration file.")
    parser.add_argument('--mode', choices=['sim', 'plot', 'full'],
                        help="'sim': Sim only, 'plot': Plot only, 'full': Both. Overrides config.")
    parser.add_argument('--sim_out', type=str, help="Directory to save simulation CSVs.")
    parser.add_argument('--plot_in', type=str, help="Directory to read CSVs for plotting.")
    parser.add_argument('--plot_out', type=str, help="Directory to save PDF plots.")
    parser.add_argument('--input', type=str, help="Custom CSV for plot mode.")

    # Sim Args (Mapped to the 'sim' config)
    for key, val in DEFAULT_CONFIG['sim'].items():
        if key in ('output_units', 'output_index_mode'):
            continue
        if isinstance(val, bool):
            parser.add_argument(f'--{key}', type=lambda x: (str(x).lower() == 'true'), default=None)
        elif isinstance(val, (int, float, str)):
            parser.add_argument(f'--{key}', type=type(val), default=None)

    # Plot Args
    parser.add_argument('--type', choices=['auto', 'rates', 'species', 'generic'], default=None)
    parser.add_argument('--title', type=str)
    parser.add_argument('--ylabel', type=str)

    # Special Complex Args
    parser.add_argument('--X_init', type=str,
                        help="Species overrides, e.g. \"O3:1e-7,NO:1e-10\".")
    parser.add_argument('--monitor_species', type=str, help="Comma-separated species names.")
    parser.add_argument('--monitor_reactions', type=str, help="Comma-separated reaction equations.")
    parser.add_argument('--output_units', choices=['SI', 'cgs'],
                        help="Unit system for output CSVs: 'SI' or 'cgs'.")
    parser.add_argument('--output_index_mode', choices=['kpp_id', 'sequential', 'cantera'],
                        help="Index naming in CSVs.")

    args = parser.parse_args(argv)

    if args.config:
        yaml_path = Path(args.config)
        if not yaml_path.exists():
            print(f"Error: Config file {yaml_path} not found.")
            sys.exit(1)
        print(f"Loading configuration from {yaml_path}...")
        try:
            final_config_dict = load_config(yaml_path)
        except ConfigError as error:
            print("\nERROR: Configuration file invalid:")
            for err in error.errors:
                print(f" - {err}")
            sys.exit(1)
    else:
        final_config_dict = copy.deepcopy(DEFAULT_CONFIG)

    def pick(*values):
        for v in values:
            if v is not None:
                return v
        return None

    mode = pick(args.mode, final_config_dict.get('mode'), 'full')

    if 'sim' not in final_config_dict:
        final_config_dict['sim'] = {}
    if 'plot' not in final_config_dict:
        final_config_dict['plot'] = {}

    # 1. Resolve Simulation Output Directory
    # Priority: CLI --sim_out > CLI --output_dir > YAML sim.output_dir > YAML top-level output_dir > Default
    sim_output_dir = pick(
        args.sim_out,
        args.output_dir,
        final_config_dict['sim'].get('output_dir'),
        final_config_dict.get('output_dir'),
        './sim_output'
    )

    # 2. Resolve Plotting Input Directory
    # Priority: CLI --plot_in > YAML plot.input_dir > sim_output_dir
    plot_input_dir = pick(
        args.plot_in,
        final_config_dict['plot'].get('input_dir'),
        sim_output_dir
    )

    # 3. Resolve Plotting Output Directory
    # Priority: CLI --plot_out > YAML plot.output_dir > plot_input_dir
    plot_output_dir = pick(
        args.plot_out,
        final_config_dict['plot'].get('output_dir'),
        plot_input_dir
    )

    config = GenericConfig(final_config_dict)
    config._data['mode'] = mode
    config._data['output_dir'] = sim_output_dir   # legacy alias

    sim_conf = config.sim._data
    sim_conf['output_dir'] = sim_output_dir
    # Scalar command-line overrides of 'sim' keys
    for key, val in vars(args).items():
        if key in DEFAULT_CONFIG['sim'] and val is not None:
            sim_conf[key] = val

    if args.X_init:
        if 'X_init' not in sim_conf:
            sim_conf['X_init'] = {}
        sim_conf['X_init'].update(parse_dict_arg(args.X_init))
    if args.monitor_species:
        sim_conf['monitor_species_names'] = [s.strip() for s in args.monitor_species.split(',')]
    if args.monitor_reactions:
        sim_conf['monitor_reaction_eqs'] = [r.strip() for r in args.monitor_reactions.split(',')]

    plot_conf = config.plot._data
    plot_conf['input_dir'] = plot_input_dir
    plot_conf['output_dir'] = plot_output_dir

    if args.input:
        p_in = Path(args.input).resolve()
        plot_conf['input_dir'] = str(p_in.parent)
        plot_conf['mappings'] = {
            p_in.name: {
                'out': str(p_in.with_suffix('.pdf').name),
                'title': args.title if args.title else f"Data from {p_in.name}",
                'ylabel': args.ylabel,
                'type': args.type if args.type else 'auto'
            }
        }
    return config


def main(argv=None):
    config = parse_arguments_and_update_config(argv)

    if config.mode in ['full', 'sim']:
        simulate(config.sim)

    if config.mode in ['full', 'plot']:
        plotter = SimulationPlotter(config.plot, config.plot.input_dir, config.plot.output_dir)
        plotter.plot_outputs()
