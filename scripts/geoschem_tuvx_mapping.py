#!/usr/bin/env python3
"""Compatibility entry point for geoschem tuvx mapping."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from kpp_cantera_converter.postprocess import geoschem_tuvx_mapping

if __name__ == "__main__":
    geoschem_tuvx_mapping.main()
else:
    sys.modules[__name__] = geoschem_tuvx_mapping
