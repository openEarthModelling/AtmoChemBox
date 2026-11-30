#!/usr/bin/env python3
"""Compatibility entry point for extract gas phase."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from kpp_cantera_converter.postprocess import extract_gas_phase

if __name__ == "__main__":
    extract_gas_phase.main()
else:
    sys.modules[__name__] = extract_gas_phase
