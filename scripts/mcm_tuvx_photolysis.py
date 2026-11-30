#!/usr/bin/env python3
"""Compatibility entry point for MCM TUV-x mechanism preparation."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from kpp_cantera_converter.postprocess import mcm_tuvx

if __name__ == "__main__":
    mcm_tuvx.main()
else:
    sys.modules[__name__] = mcm_tuvx
