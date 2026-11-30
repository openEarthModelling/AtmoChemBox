"""AtmoCantera runtime: configuration, environment models and the Cantera simulator.

Modules
-------
config       DEFAULT_CONFIG, CONFIG_SCHEMA and the GenericConfig wrapper
environment  EnvironmentModel base class + constant / diurnal / chamber models
simulator    CanteraSimulator: reactor set-up, time integration, output
plotter      quick-look PDF plots from the output CSVs
utils        config helpers

Importing this package also makes the sibling ``custom_rates`` package
importable; importing that registers the extensible rate types the converted
YAML mechanisms refer to.
"""
from pathlib import Path as _Path
import sys as _sys

_RUNNER_DIR = str(_Path(__file__).resolve().parent.parent)
if _RUNNER_DIR not in _sys.path:
    _sys.path.insert(0, _RUNNER_DIR)

__all__ = ["config", "environment", "simulator", "plotter", "utils"]
