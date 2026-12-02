#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import copy
import os
from pathlib import Path

import cantera as ct
from ruamel.yaml import YAML

from .utils import recursive_update, validate_config

# ==============================================================================
# Configuration Data
# ==============================================================================

# Minimal schema for critical fields to prevent crashes
CONFIG_SCHEMA = {
    'sim': {
        'yaml_file': str,
        't_end': (int, float),
        'dt_output': (int, float),
    },
    'plot': {
    }
}

# --- Files a run writes ---
# The tables are named by what they hold; the key is what the settings and the readers use.
OUTPUT_FILES = {
    'all_species': 'all_species_concentrations.csv',
    'all_rates': 'all_reaction_rates.csv',
    'selected_species': 'selected_species_concentrations.csv',
    'photolysis_rates': 'all_photolysis_rates.csv',
    'selected_rates': 'selected_reaction_rates.csv'
}
ENVIRONMENT_FILE = 'environment_variables.csv'
RUN_MANIFEST = 'run_manifest.json'

# --- Configuration ---
DEFAULT_CONFIG = {
    # --- 1. Top-Level Control ---
    'mode': 'full',

    # --- 2. Simulation Configuration ---
    'sim': {
        'output_dir': './sim_output', # Master default moved here
        # File I/O
        'yaml_file': 'mcm_test.yaml',
        'custom_rates_module': 'custom_rates',

        # Photolysis environment ('diurnal' = sine day/night; 'constant' = fixed SUN for analytical checks)
        'environment': {'type': 'diurnal', 'sun_value': 1.0},
        # KPP reaction ids to disable at runtime (e.g. pure-Chapman subset: [5,6,7,8,9,10])
        'disabled_reactions': [],

        # Output Filenames
        'output_files': OUTPUT_FILES,

        # Thermodynamics
        'T': 298.0,  # [K]
        'pressure_mode': 'air_density_cgs_derived', # 'given_pressure' or 'air_density_cgs_derived'
        'air_density_cgs': 2.5e19,  # [molecules/cm^3]
        'given_pressure_value': ct.one_atm,      # [Pa] 
        
        # Unit Output Control
        'output_units': 'cgs', # Options: 'SI' (kmol, m^3, s), 'cgs' (molecules, cm^3, s)
        'output_index_mode': 'kpp_id', 
        
        # Initial concentrations
        'X_init': {
            'O3': 3.0E-08, 'NO2': 1.0E-10, 'CH4': 1.8E-06, 'C5H8': 1.0E-09,
            'O2': 0.21, 'N2': 0.78, 'H2O': 1.0E-2
        },

        # Time Integration
        't_start': 0.0,
        't_end': 864000.0,
        'dt_output': 1200.0,
        'dt_step': 60.0,
        'linear_solver': 'DENSE',
        'rtol': 1e-8,
        'atol': 1e-15,
        
        # Save Control
        'save_all_species': True,
        'save_all_rates': True,
        'save_selected_species': True,
        'save_photolysis_rates': False,
        'save_selected_rates': True,
        
        # Monitoring lists
        'monitor_species_names': ['O3', 'HO2', 'H2O', 'CH4', 'NO', 'NO2', 'NO3', 'C5H8', 'OH'],
        'monitor_reaction_eqs': [
            "NO2 + OH => HNO3", "O3 => O1D", "O3 => O", "H2O2 => 2 OH",
            "NO2 => NO + O", "NO3 => NO", "NO3 => NO2 + O",
            "HONO => NO + OH", "HNO3 => NO2 + OH"
        ]
    },

    # --- 3. Plotting Configuration ---
    'plot': {
        'input_dir': None,  
        'output_dir': None, 
        
        # Mapping: CSV Filename -> Plot Settings
        'mappings': {
            OUTPUT_FILES['selected_species']: {
                'out': 'simulation_plot_mixrat.pdf',
                'title': 'Selected Species Mixing Ratios',
                'ylabel': 'Mole Fraction',
                'type': 'species'
            },
            OUTPUT_FILES['photolysis_rates']: {
                'out': 'simulation_plot_photolysis.pdf',
                'title': 'Photolysis Rates (ROP & k)',
                'ylabel': 'Value',
                'type': 'rates'
            },
            OUTPUT_FILES['selected_rates']: {
                'out': 'simulation_plot_selected_rxns.pdf',
                'title': 'User Monitored Reaction Rates',
                'ylabel': 'Value',
                'type': 'rates'
            }
        }
    }
}

class GenericConfig:
    """Simple dictionary wrapper that supports attribute access."""
    def __init__(self, data):
        self._data = data
        
    def __getattr__(self, item):
        if item in self._data:
            val = self._data[item]
            if isinstance(val, dict):
                return GenericConfig(val)
            return val
        raise AttributeError(f"'GenericConfig' object has no attribute '{item}'")

    def get(self, key, default=None):
        return self._data.get(key, default)

    def __getitem__(self, item):
        return self._data[item]


class ConfigError(ValueError):
    """A configuration file that does not state what the runtime needs. *errors* lists why."""

    def __init__(self, errors):
        super().__init__("\n".join(errors))
        self.errors = list(errors)


def resolve_config_paths(config, base):
    """Resolve the relative paths of a configuration against *base*, the directory of its file."""
    for section, keys in ((config, ('output_dir',)),
                          (config.get('sim') or {}, ('yaml_file', 'output_dir')),
                          (config.get('plot') or {}, ('input_dir', 'output_dir'))):
        for key in keys:
            value = section.get(key)
            if isinstance(value, str) and value and not Path(value).is_absolute():
                section[key] = os.path.normpath(str(Path(base) / value))
    return config


def load_config(path, overrides=None):
    """The configuration of a YAML file, merged over the defaults.

    The file has to state the mechanism, the end time and the output step itself.
    An X_init or output_files given in the file replaces the default wholesale:
    merging them would silently inject default species into a mechanism. Relative
    paths inside the file are resolved against the file's directory, so a
    configuration behaves the same from any working directory.

    *overrides* holds keys of the ``sim`` section that replace the file's values.
    Raises ConfigError when the file is invalid.
    """
    path = Path(path)
    with open(path, 'r') as f:
        user_config = YAML(typ='safe', pure=True).load(f) or {}
    # The keys a config has to state itself ...
    errors = validate_config(user_config, {'sim': CONFIG_SCHEMA['sim']})
    if errors:
        raise ConfigError(errors)
    config = recursive_update(copy.deepcopy(DEFAULT_CONFIG), user_config)
    for key in ('X_init', 'output_files'):
        if key in (user_config.get('sim') or {}):
            config['sim'][key] = user_config['sim'][key]
    if overrides:
        config['sim'].update(overrides)
    # ... and, once merged over the defaults, the complete configuration.
    errors = validate_config(config, CONFIG_SCHEMA)
    if errors:
        raise ConfigError(errors)
    return resolve_config_paths(config, path.resolve().parent)
