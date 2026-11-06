# KPP to Cantera Tools

A unified toolkit for atmospheric chemistry mechanism conversion and simulation.

## Repository layout

- `kpp_cantera_converter/` (+ root CLI) — the converter pipeline (Aggregate → Parse → Transform → Write).
- `julia_runner/` — the Julia/ChemMechSim runtime: `src/` (BoxCore + the shared photolysis core Photolysis.jl + the GEOS_Chem/ family tree — GEOS_Chem_Gas.jl, GEOS_Chem_Het.jl, the hosted env module GEOS_Chem_State.jl, host.jl, over gas/ het/ state/ shards — and the WRF_Chem/ family tree: WRF_Chem.jl over laws/symbolic/parse.jl), `drivers/` (wrf_box, het_box, flux_audit), `test/` (golden suites), `fixtures/`, `data/` (crosswalk, X_INIT defaults, photolysis tables), `output/{data,figs}`.
- `cantera_runner/` — the Python/Cantera runtime: `cantera_sim/` package + CLI, `custom_rates/` extensible-rate classes, `examples/` (fixcit, mcm, small_strato).
- `tools/` — runner-side analysis/QA tooling (8 plot scripts, rerun_output_boxes.sh, zero-perturbation/N-ledger audits, measure_lowering, figure_qa).
- `scripts/` — the conversion pipeline drivers (convert_*.sh, freeze + photolysis generators).
- `mechanisms/`, `origin_mechanisms/` — converted YAMLs (versioned family dirs) and vendored upstream sources.

## Installation
`pip install -r requirements.txt`

## Conversion

Convert KPP chemical mechanisms to Cantera YAML format:

```bash
python kpp_cantera_converter.py --input cantera_runner/examples/small_strato/small_strato.kpp --output small_strato.yaml
```

## Simulation

Run 0D chemical kinetics simulations using converted Cantera mechanisms:

```bash
python cantera_runner/cantera_sim.py --config cantera_runner/examples/small_strato/small_strato_sim.yaml
```

## Mechanism sources and outputs
- `origin_mechanisms/`: vendored upstream KPP sources, one directory per family (`geoschem_14.5.0/`, `wrf_chem_v4.8.0/`, `mcm_v3.3.1/`), with full provenance in each family's `NOTES.md`. The conversion source-of-truth index (origin file → upstream URL/tag → conversion command → output YAML) is `origin_mechanisms/README.md`.
- `mechanisms/`: converted Cantera-format YAML mechanisms, one versioned family dir per origin (`geoschem_14.5.0/`, `wrf_chem_v4.8.0/`, `mcm_v3.3.1/`; formerly flat, and before that `julia/mechanisms/`).

## Examples
- `cantera_runner/examples/small_strato`: A simple stratospheric model (conversion + simulation).
- `cantera_runner/examples/mcm`: Master Chemical Mechanism (MCM) converted-output variants and repro configs (the KPP sources are vendored under `origin_mechanisms/mcm_v3.3.1/`).
- `cantera_runner/examples/fixcit`: FIXCIT chamber study reproduction (Brune et al. 2024).