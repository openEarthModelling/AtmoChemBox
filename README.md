# AtmoChemBox

AtmoChemBox is a research codebase for converting atmospheric chemical
mechanisms and running zero-dimensional box simulations. It includes the
AtmoCantera converter and Cantera runner, the ChemMechSim Julia runner, and
a KPP/Fortran reference box.

AtmoCantera converts KPP-style mechanisms to [Cantera](https://cantera.org)
YAML. Its runtime supplies temperature, water vapour, photolysis frequencies,
observation constraints, dilution and wall loss through an environment object.

## Reproduce the paper

The reproduction package accompanies the Geoscientific Model Development
manuscript *AtmoCantera v1.0: A Flexible Atmospheric Chemical Kinetics
Simulator Based on Cantera*.

```bash
uv venv --python 3.11 .venv
uv pip install --python .venv/bin/python -r AtmoCantera_v1.0_GMD/requirements.txt
bash AtmoCantera_v1.0_GMD/reproduce.sh numbers .venv/bin/python
bash AtmoCantera_v1.0_GMD/reproduce.sh figures .venv/bin/python
# Full rerun on Linux with gfortran and KPP 3.5.0 installed:
uv pip install --python .venv/bin/python -r AtmoCantera_v1.0_GMD/requirements-mcm.txt
export KPP=/path/to/KPP-3.5.0/bin/kpp
bash AtmoCantera_v1.0_GMD/reproduce.sh all .venv/bin/python
```

`numbers` recomputes the reported values from the archived results.
`figures` redraws Figures 3–6 and compares them with the archive.
`all` reruns all three cases and compares the results.

The [reproduction guide](AtmoCantera_v1.0_GMD/README.md) maps the figures
and reported values to their data and scripts, lists additional commands,
and identifies the inputs each command reads. See the [FIXCIT input
guide](cantera_runner/examples/fixcit/data/README.md) for the upstream data
and the command that rebuilds the observation table.

## Citation and archive

Use [CITATION.cff](CITATION.cff) to cite the AtmoChemBox development
repository. For work using the AtmoCantera v1.0 results, cite the paper
and the [versioned Zenodo archive](https://doi.org/10.5281/zenodo.24743761).

The diurnal KPP comparison and revised figure numbering postdate this archive.
The *AtmoCantera v1.0 reproduction package* by Fan Zhang and Weijun Li
contains the paper's code, benchmark inputs, source data, figures, and a
reproduction guide with checksums. Its source revision is tagged
[`atmocantera-v1.0`](https://github.com/openEarthModelling/AtmoChemBox/tree/atmocantera-v1.0).
See [Third-party material](THIRD_PARTY.md) for upstream attribution and
license information.

## Repository map

### The software described and verified in the paper

| Path | Content | Paper |
|---|---|---|
| `kpp_cantera_converter/`, `kpp_cantera_converter.py` | the converter: Aggregate → Parse (Lark grammar) → Transform (SymPy rate-law detectors) → Write (YAML) | Sect. 2.2–2.3 |
| `kpp_cantera_converter/postprocess/` | steps applied to a converted mechanism: add the chamber radical source, chamber photolysis, TUV-x-hosted photolysis; the scripts in `scripts/` chain them | Sect. 2.4 |
| `cantera_runner/cantera_sim/`, `cantera_sim.py` | the runtime: configuration, environment models, `CanteraSimulator`, command line | Sect. 2.5 |
| `cantera_runner/custom_rates/` | extensible rate classes for laws Cantera lacks (photolysis, tunnelling, branching) | Sect. 2.3–2.4 |
| `cantera_runner/examples/small_strato/` | Chapman + NOx verification: KPP files, mechanism, three configurations, ensemble and analytical checks | Sect. 3.2, Figure 3 |
| `cantera_runner/examples/mcm_diurnal/` | Diurnal KPP and AtmoCantera comparison with the MCM isoprene mechanism | Sect. 3.3, Figure 4 |
| `cantera_runner/examples/fixcit/` | FIXCIT chamber benchmark: observation table, `configs/paper.yaml`, converted MCM v3.3.1 isoprene mechanism | Sect. 3.4, Figures 5–6 |
| `cantera_runner/tests/` | regression tests of the runtime | – |
| `AtmoCantera_v1.0_GMD/` | the results: simulation data, figures, source tables, figure code, `reproduce.sh` | the results |

### Mechanism sources

| Path | Content | In the paper |
|---|---|---|
| `origin_mechanisms/` | vendored upstream KPP sources, one directory per family (`geoschem_14.5.0/`, `geoschem_14.8.0/`, `wrf_chem_v4.8.0/`, `mcm_v3.3.1/`), with provenance in each family's `NOTES.md`; the index from origin file to upstream URL, conversion command and output YAML is `origin_mechanisms/README.md` | partly |
| `mechanisms/` | converted Cantera YAML mechanisms, one versioned directory per family | partly |
| `scripts/` | the conversion drivers that regenerate `mechanisms/` | – |

### In development, for follow-up publications

These components are under development and are not described or evaluated
in the paper.

| Path | Content |
|---|---|
| `julia_runner/` | Julia runtime (ChemMechSim) for the GEOS-Chem, WRF-Chem and MCM mechanism families, including heterogeneous chemistry; start from `julia_runner/README.md` |
| `kpp_reference_box/` | reference box built from the KPP preprocessor and the GEOS-Chem Fortran chain |
| `webapp/` | MechBox Explorer, a local web interface for box simulations |
| `tools/`, `docs/` | analysis tooling for the box-model outputs; design notes |
| `tests/` | regression tests of the converter and of the components above |

## Install, convert, simulate

```bash
pip install -r cantera_runner/requirements.txt      # Cantera >= 3.0 (wheels include CVODE), numpy, scipy, pandas, matplotlib
pip install -r requirements.txt                     # the full stack, including the converter and the web app

# convert a KPP mechanism
python kpp_cantera_converter.py cantera_runner/examples/small_strato/mechanism/kpp/small_strato.kpp -o small_strato.yaml

# run a 0-D simulation from a configuration file
python cantera_runner/cantera_sim.py --config cantera_runner/examples/small_strato/configs/full_diurnal.yaml

# the three cases of the paper
bash cantera_runner/examples/small_strato/run_all.sh            # 2 min, ends with the analytical checks
bash cantera_runner/examples/mcm_diurnal/run_all.sh             # requires KPP and gfortran
bash cantera_runner/examples/fixcit/run_all.sh                  # 20 min, writes the peak table and the rates behind Fig. 6

pytest cantera_runner/tests                                     # 20 s, run from the repository root
```

The converter accepts `--dialect auto|mcm|geoschem|wrf` (or
`conversion.dialect` in YAML). The default detects WRF-Chem markers.
Run `bash scripts/convert_mcm.sh` to check both FIXCIT and Julia TUV-x
mechanisms from fresh MCM KPP input.

## License

The [MIT License](LICENSE) covers the authors' original code. See
[Third-party material](THIRD_PARTY.md) for upstream license notices and
the redistribution status of individual files.
