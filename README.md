# KPP to Cantera Tools

A unified toolkit for atmospheric chemistry mechanism conversion and simulation.

## Installation
`pip install -r requirements.txt`

## Conversion

Convert KPP chemical mechanisms to Cantera YAML format:

```bash
python kpp_cantera_converter.py --input examples/small_strato/small_strato.kpp --output small_strato.yaml
```

## Simulation

Run 0D chemical kinetics simulations using converted Cantera mechanisms:

```bash
python cantera_sim.py --config examples/small_strato/small_strato_sim.yaml
```

## Mechanism sources and outputs
- `origin_mechanisms/`: vendored upstream KPP sources, one directory per family (`geoschem_14.5.0/`, `wrf_chem_v4.8.0/`, `mcm_v3.3.1/`), with full provenance in each family's `NOTES.md`. The conversion source-of-truth index (origin file → upstream URL/tag → conversion command → output YAML) is `origin_mechanisms/README.md`.
- `mechanisms/`: converted Cantera-format YAML mechanisms, one versioned family dir per origin (`geoschem_14.5.0/`, `wrf_chem_v4.8.0/`, `mcm_v3.3.1/`; formerly flat, and before that `julia/mechanisms/`).

## Examples
- `examples/small_strato`: A simple stratospheric model (conversion + simulation).
- `examples/mcm`: Master Chemical Mechanism (MCM) converted-output variants and repro configs (the KPP sources are vendored under `origin_mechanisms/mcm_v3.3.1/`).
- `examples/fixcit`: FIXCIT chamber study reproduction (Brune et al. 2024).