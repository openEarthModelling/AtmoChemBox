#!/usr/bin/env python3
# -*- coding: utf-8 -*-
'''
Cantera Simulator CLI
---------------------
Run 0D chemical kinetics simulations using Cantera-based mechanisms.
'''

import sys
import argparse
from pathlib import Path
from ruamel.yaml import YAML

# Import modular components
from cantera_sim.utils import recursive_update, validate_config
from cantera_sim.config import DEFAULT_CONFIG, CONFIG_SCHEMA, GenericConfig
from cantera_sim.environment import build_environment
from cantera_sim.simulator import CanteraSimulator
from cantera_sim.plotter import SimulationPlotter

def parse_dict_arg(arg_str):
    if not arg_str: return {}
    d = {}
    for pair in arg_str.split(','):
        if ':' in pair:
            k, v = pair.split(':')
            try: d[k.strip()] = float(v)
            except ValueError: d[k.strip()] = v.strip()
    return d

def parse_arguments_and_update_config(argv=None):
    """
    Parses CLI arguments, loads configuration (YAML or Default),
    applies overrides, and returns the final configuration object.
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

    # Sim Args (Mapped to 'sim' config)
    sim_def = DEFAULT_CONFIG['sim']
    for key, val in sim_def.items():
        if key in ['output_units', 'output_index_mode']: continue 
        if isinstance(val, (int, float, str, bool)):
            if isinstance(val, bool):
                parser.add_argument(f'--{key}', type=lambda x: (str(x).lower() == 'true'), default=None)
            else:
                parser.add_argument(f'--{key}', type=type(val), default=None)

    # Plot Args
    parser.add_argument('--type', choices=['auto', 'rates', 'species', 'generic'], default=None)
    parser.add_argument('--title', type=str)
    parser.add_argument('--ylabel', type=str)
    
    # Special Complex Args
    parser.add_argument('--X_init', type=str)
    parser.add_argument('--monitor_species', type=str)
    parser.add_argument('--monitor_reactions', type=str)
    parser.add_argument('--output_units', choices=['SI', 'cgs'],
                        help="Unit system for output CSVs: 'SI' or 'cgs'.")
    parser.add_argument('--output_index_mode', choices=['kpp_id', 'sequential', 'cantera'],
                        help="Index naming in CSVs.")

    if argv is None:
        args = parser.parse_args()
    else:
        args = parser.parse_args(argv)
    
    if args.config:
        final_config_dict = {}
        yaml_path = Path(args.config)
        if yaml_path.exists():
            print(f"Loading configuration from {yaml_path}...")
            yaml = YAML(typ='safe', pure=True)
            with open(yaml_path, 'r') as f:
                user_config = yaml.load(f) or {}
                final_config_dict = user_config
            validation_errors = validate_config(final_config_dict, CONFIG_SCHEMA)
            if validation_errors:
                print("\nERROR: Configuration file invalid:")
                for err in validation_errors: print(f" - {err}")
                sys.exit(1)
        else:
            print(f"Error: Config file {yaml_path} not found.")
            sys.exit(1)
    else:
        final_config_dict = DEFAULT_CONFIG.copy()

    def pick(*values):
        for v in values:
            if v is not None: return v
        return None

    mode = pick(args.mode, final_config_dict.get('mode'), 'full')
    
    if 'sim' not in final_config_dict: final_config_dict['sim'] = {}
    if 'plot' not in final_config_dict: final_config_dict['plot'] = {}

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
    # Legacy: Ensure config.output_dir points to sim_output_dir for any old code
    config._data['output_dir'] = sim_output_dir 
    
    sim_conf = config.sim._data
    sim_conf['output_dir'] = sim_output_dir
    for key in sim_conf: 
        if hasattr(args, key):
            val = getattr(args, key)
            if val is not None: sim_conf[key] = val
    for key, val in vars(args).items():
        if key in DEFAULT_CONFIG['sim'] and val is not None:
             sim_conf[key] = val

    if args.X_init:
        if 'X_init' not in sim_conf: sim_conf['X_init'] = {}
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

def main():
    config = parse_arguments_and_update_config()
    
    if config.mode in ['full', 'sim']:
        env_cfg = config.sim.get('environment')
        crm = config.sim.get('custom_rates_module')
        env = build_environment(env_cfg, custom_rates_module=crm)
        simulator = CanteraSimulator(config.sim, config.sim.output_dir, env_model=env)
        simulator.run()
        simulator.save()
        
    if config.mode in ['full', 'plot']:
        plotter = SimulationPlotter(config.plot, config.plot.input_dir, config.plot.output_dir)
        plotter.plot_outputs()

if __name__ == "__main__":
    if str(Path.cwd()) not in sys.path:
        sys.path.append(str(Path.cwd()))
    main()
