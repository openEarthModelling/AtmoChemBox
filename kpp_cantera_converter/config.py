# kpp_cantera_converter/config.py
import os
from pathlib import Path
import ruamel.yaml

# Default configuration aligned with main.py groups
DEFAULT_CONFIG = {
    # Input/Output
    "kpp_input": None,
    "output": None,
    "fortran_file": None,
    "encoding": "utf-8",
    
    # Conversion Options
    "convert_units": False,
    "parse_compositions": False,  # Parse species compositions from KPP (default: False for MCM compatibility)
    "emit_species_thermo": True,  # Emit per-species constant-cp thermo blocks (--no-species-thermo strips them)
    # Target-engine dialect for species-on-both-sides rows:
    #   "cantera"      — convert TRUE catalysts (equal coefficients both sides) to
    #                    three-body M rows with a single-species efficiency (legacy
    #                    Cantera 3.0 loading quirk protection). Recycle rows (unequal
    #                    coefficients) always keep the full equation — deleting a
    #                    partially-regenerated species breaks element conservation.
    #   "chemmechsim"  — no conversion at all: ChemMechSim parses species on both
    #                    sides natively (rate over reactant-side coefficients, ODE via
    #                    net products-minus-reactants).
    "engine": "cantera",
    "dialect": "auto",

    # Debugging & Outputs
    "debug": False,      # Corresponds to --debug
    "save_agg": False,   # Corresponds to --save-agg
    "save_tree": False,  # Corresponds to --save-tree
    "save_ir": False     # Corresponds to --save-ir
}

# Allowed engine dialects (load_yaml_config validates YAML values; the CLI's
# argparse choices does the same for --engine).
VALID_ENGINES = frozenset({"cantera", "chemmechsim"})


def load_yaml_config(config_path):
    """
    Loads YAML config and maps it to flat keys.
    Aligned with main.py argument groups.
    """
    if not config_path or not os.path.exists(config_path):
        return {}
    
    yaml = ruamel.yaml.YAML(typ='safe')
    with open(config_path, 'r', encoding='utf-8') as f:
        data = yaml.load(f)
    
    flat_config = {}
    if not data:
        return flat_config

    # 1. Input/Output Group
    io = data.get('input_output', {})
    if 'input' in io: flat_config['kpp_input'] = io['input']
    if 'output' in io: flat_config['output'] = io['output']
    if 'fortran_file' in io: flat_config['fortran_file'] = io['fortran_file']
    if 'encoding' in io: flat_config['encoding'] = io['encoding']
    
    # 2. Conversion Options Group
    conv = data.get('conversion', {})
    if 'convert_units' in conv: flat_config['convert_units'] = bool(conv['convert_units'])
    if 'emit_species_thermo' in conv: flat_config['emit_species_thermo'] = bool(conv['emit_species_thermo'])
    if 'dialect' in conv: flat_config['dialect'] = conv['dialect']
    if 'engine' in conv: flat_config['engine'] = str(conv['engine'])
    
    # 3. Debugging & Outputs Group
    debug_cfg = data.get('debugging', {})
    if 'debug' in debug_cfg: flat_config['debug'] = bool(debug_cfg['debug'])
    if 'save_agg' in debug_cfg: flat_config['save_agg'] = bool(debug_cfg['save_agg'])
    if 'save_tree' in debug_cfg: flat_config['save_tree'] = bool(debug_cfg['save_tree'])
    if 'save_ir' in debug_cfg: flat_config['save_ir'] = bool(debug_cfg['save_ir'])
    
    # Also support direct flat keys for simplicity
    for k in DEFAULT_CONFIG.keys():
        if k in data:
            # If it's a known key and wasn't already set by groups
            if k not in flat_config:
                flat_config[k] = data[k]

    # Engine dialect is an enum: a typo'd or mis-cased YAML value would
    # otherwise silently fall back to the cantera behavior (the wiring tests
    # `!= 'chemmechsim'`), so validate BOTH config paths here (the CLI's
    # argparse choices already rejects bad --engine values).
    engine = flat_config.get('engine', DEFAULT_CONFIG['engine'])
    if not isinstance(engine, str) or engine not in VALID_ENGINES:
        raise ValueError(
            f"config: engine must be one of {sorted(VALID_ENGINES)}, "
            f"got {engine!r}"
        )

    if flat_config.get("dialect", "auto") not in ("auto", "wrf", "geoschem", "mcm"):
        raise ValueError("config: dialect must be auto, wrf, geoschem or mcm")
    return flat_config

def get_final_config(cli_args):
    """
    Priority: CLI > YAML Config > Defaults
    """
    final_cfg = DEFAULT_CONFIG.copy()
    
    # YAML update
    if hasattr(cli_args, 'config') and cli_args.config:
        yaml_cfg = load_yaml_config(cli_args.config)
        final_cfg.update(yaml_cfg)
    
    # CLI update (only if not None)
    cli_dict = vars(cli_args)
    for key, value in cli_dict.items():
        if key == 'config': continue
        if value is not None:
            final_cfg[key] = value
            
    return final_cfg
