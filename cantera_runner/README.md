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
| `cantera_sim.py`, `cantera_sim/cli.py` | command-line interface: `--config <case.yaml>`; the script starts `cli.py` | Listings B2–B3 |
| `cantera_sim/config.py` | `DEFAULT_CONFIG`, `CONFIG_SCHEMA`, `GenericConfig`, `load_config` (reads a configuration file); `OUTPUT_FILES`, `ENVIRONMENT_FILE`, `RUN_MANIFEST` name the files a run writes | Sect. 2.5, Appendix C2 |
| `cantera_sim/environment.py` | `EnvironmentModel`, `ConstantSunEnvironment`, `MCMDiurnalEnvironment`, `ChamberEnvironment`, `build_environment` | Sect. 2.4–2.5, Appendix C2 |
| `cantera_sim/simulator.py` | `CanteraSimulator`: reactor, integration, output, run manifest; `simulate` runs one configuration | Sect. 2.1, Appendix C2 |
| `cantera_sim/plotter.py`, `utils.py` | quick-look PDFs, config helpers | — |
| `custom_rates/generic.py` | the five Chapman and MCM rate classes, `ENV_STATE`, CGS ↔ SI helpers | Sect. 2.3–2.4, Appendix C3 |
| `examples/small_strato/` | Chapman + NOx verification | Sect. 3.2, Table 2, Fig. 3, Listing B1–B3 |
| `examples/mcm_diurnal/` | Idealised MCM box, KPP versus AtmoCantera | Sect. 3.3, Fig. 4 |
| `examples/fixcit/` | FIXCIT chamber benchmark | Sect. 3.4, Figs. 5–6, Listing B4 |
| `tests/` | regression tests of the runtime and the cases (`pytest cantera_runner/tests` from the repository root) | — |

Each of the stratospheric and FIXCIT examples has the same three modules: `run.py` is the entry point, `case.py`
declares the runs it publishes and where they write, `analysis.py` holds its
derived quantities. The mechanism is in `mechanism/` of the example.

## Install

```bash
python -m pip install -r cantera_runner/requirements.txt     # Cantera >= 3.0, numpy, scipy, pandas, ...
```

The stratospheric and chamber cases use the Cantera wheel. For the KPP comparison,
follow the [additional installation steps](examples/mcm_diurnal/README.md).
Graphviz is optional (manuscript Figure 6, drawn by `AtmoCantera_v1.0_GMD/scripts/fig6.py`).

## Run the cases of the paper

The single entry point is `bash AtmoCantera_v1.0_GMD/reproduce.sh all`: it runs all three
cases, redraws the figures and compares the result with the archived data
(see `AtmoCantera_v1.0_GMD/README.md`). The individual pieces, from the repository
root (each script takes the Python executable as first argument if `python`
is not the right one):

```bash
bash cantera_runner/examples/small_strato/run_all.sh   # ~2 min, ends with the analytical checks
bash cantera_runner/examples/mcm_diurnal/run_all.sh     # KPP and CVODE comparison
bash cantera_runner/examples/fixcit/run_all.sh          # ~20 min, writes the peak table and the rates behind Fig. 6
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

`cantera_sim.simulate(config, environment)` does this for one configuration
(the `sim` section of a file, as `load_config` returns it) and builds the
environment from the configuration when none is given. The command line and
the stratospheric and FIXCIT examples call it. The diurnal comparison integrates the
concentration equations directly using Cantera kinetics and CVODE.

Rate parameters in the YAML are in CGS units (cm, molecule, s, K); the custom
rate classes convert concentrations to CGS for the formula and the rate
constant back to SI for Cantera, by reaction order.

## Notes

- `examples/small_strato/mechanism/small_strato.yaml` is the mechanism used in the paper
  (Listing B1). It is a curated conversion of the KPP sources in `mechanism/kpp/`: the
  generic KPP collider `M` is mapped to Cantera's bath gas and the element
  compositions are filled in. The converter's raw output for the same input
  differs in these two points (see the README of the example).
