#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
AtmoCantera simulation CLI
--------------------------
Run 0-D gas-phase kinetics simulations with Cantera mechanisms.

    python cantera_runner/cantera_sim.py --config <config.yaml> [--mode sim|plot|full]

Configuration priority: command line > YAML config file > DEFAULT_CONFIG
(cantera_sim/config.py). Every plain ``sim`` key (number, string, boolean)
also exists as a command-line override, e.g. ``--t_end 86400 --rtol 1e-6
--sim_out runs/case1``.

Relative paths given *inside a config file* (``sim.yaml_file``,
``sim.output_dir``, ``plot.input_dir``, ``plot.output_dir``) are resolved
against the config file's directory, so a config behaves the same from any
working directory. Paths given on the command line are relative to the current
directory.

The command line itself is cantera_sim/cli.py; this file only starts it.
"""

from cantera_sim.cli import main

if __name__ == "__main__":
    main()
