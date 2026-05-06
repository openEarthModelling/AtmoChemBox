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

## Examples
- `examples/small_strato`: A simple stratospheric model (conversion + simulation).
- `examples/mcm`: Master Chemical Mechanism (MCM) example.
- `examples/geoschem_fullchem`: GEOS-Chem full chemistry mechanism.