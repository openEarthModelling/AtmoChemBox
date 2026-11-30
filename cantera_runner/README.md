# cantera_runner — the Python/Cantera runtime of AtmoCantera

This directory runs 0-D gas-phase chemistry with mechanisms in Cantera YAML.
Together with the converter (`kpp_cantera_converter/`) it is the software
described in the AtmoCantera v1.0 paper:

```
KPP files (.kpp/.eqn/.spc [+ Fortran rates])          cantera_runner/ (this directory)
        │                                                   │
        ▼                                                   ▼
  kpp_cantera_converter  ── YAML ──►   custom_rates/   registers the rate-law families
                                        cantera_sim/    loads YAML, applies the environment,
                                                       integrates with CVODE, writes output
                                        examples/       the cases of the paper
```

## Layout

| Path | Content | Paper |
|---|---|---|
| `cantera_sim.py` | command-line interface: `--config <case.yaml>` | Listings B2–B3 |
| `cantera_sim/config.py` | `DEFAULT_CONFIG`, `CONFIG_SCHEMA`, `GenericConfig` | Sect. 2.5, Appendix C2 |
| `cantera_sim/environment.py` | `EnvironmentModel`, `ConstantSunEnvironment`, `MCMDiurnalEnvironment`, `ChamberEnvironment`, `build_environment` | Sect. 2.4–2.5, Appendix C2 |
| `cantera_sim/simulator.py` | `CanteraSimulator`: reactor, integration, output, run manifest | Sect. 2.1, Appendix C2 |
| `cantera_sim/plotter.py`, `utils.py` | quick-look PDFs, config helpers | — |
| `custom_rates/generic.py` | the six extensible rate classes, `ENV_STATE`, CGS ↔ SI helpers | Sect. 2.3–2.4, Appendix C3 |
| `custom_rates/geoschem_heterogeneous/` | schema stubs of GEOS-Chem heterogeneous families (Julia runtime elsewhere) | not in the paper |
| `examples/small_strato/` | Chapman + NOx verification | Sect. 3.2, Table 2, Fig. 3, Listing B1–B3 |
| `examples/fixcit/` | FIXCIT chamber benchmark and flux analysis | Sect. 3.3, Fig. 4–5, Listing B4 |
| `examples/mcm/` | converted MCM v3.3.1 isoprene mechanisms | Sect. 3.3.1 |
| `examples/fixcit/sensitivity/` | exploratory HO2-budget study | not in the paper |
| `tests/` | regression tests of the runtime and the cases (`pytest cantera_runner/tests` from the repository root) | — |

## Install

```bash
python -m pip install -r cantera_runner/requirements.txt     # Cantera >= 3.0, numpy, scipy, pandas, ...
```

Cantera's Python wheels include SUNDIALS/CVODE; nothing else has to be compiled.
Graphviz is optional (manuscript figure 5 and the SVG/PNG output of the flux diagnostic).

## Run the cases of the paper

The single entry point is `bash paper_v1.0/reproduce.sh all`: it runs both
cases, redraws the figures and compares the result with the archived data
(see `paper_v1.0/README.md`). The individual pieces, from the repository
root (each script takes the Python executable as first argument if `python`
is not the right one):

```bash
bash cantera_runner/examples/small_strato/run_all.sh   # ~2 min:  Fig. 3, ends with the analytical checks
bash cantera_runner/examples/fixcit/run_all.sh          # ~20 min: Fig. 4, the peak table and the rate
                                                       #          table behind Fig. 5
pytest cantera_runner/tests                            # ~20 s
```

A single configuration:

```bash
python cantera_runner/cantera_sim.py --config cantera_runner/examples/small_strato/configs/full_diurnal.yaml
python cantera_runner/cantera_sim.py --config <config.yaml> --mode plot     # quick-look PDFs only
```

Relative paths inside a configuration file are resolved against the file's
directory, so the commands above work from any working directory.

## How a simulation is assembled

1. `import custom_rates` registers the extensible rate types with Cantera.
2. `CanteraSimulator` loads the YAML with `ct.Solution`, sets the initial
   mole fractions and T, P (or the air number density), and builds an
   `IdealGasConstPressureReactor` (energy equation off) in a `ReactorNet`.
3. Before every step (`dt_step`) the simulator calls `environment.update(t, gas)`:
   temperature, water vapour, photolysis state and observation constraints are
   pushed into the gas object and the shared `ENV_STATE` dict. When the
   environment changed the gas state the reactor is re-synchronized and the
   solver re-initialized.
4. Species mole fractions, rates of progress and rate constants are captured at
   every output time (`dt_output`) and written as CSV, in CGS or SI units.
5. `run_manifest.json` records mechanism (path, SHA-256, size), settings,
   environment and software versions of the run.

Rate parameters in the YAML are in CGS units (cm, molecule, s, K); the custom
rate classes convert concentrations to CGS for the formula and the rate
constant back to SI for Cantera, by reaction order.

## Notes

- `examples/small_strato/small_strato.yaml` is the mechanism used in the paper
  (Listing B1). It is a curated conversion of `small_strato.eqn/.spc`: the
  generic KPP collider `M` is mapped to Cantera's bath gas and the element
  compositions are filled in. The converter's raw output for the same input
  differs in these two points (see the README of the example).
- `custom_rates/geoschem_heterogeneous/` and `examples/fixcit/sensitivity/`
  are development material for later work and are not needed for anything in
  the paper.
