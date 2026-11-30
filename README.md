# AtmoCantera — KPP to Cantera

AtmoCantera converts KPP-style atmospheric chemistry mechanisms to
[Cantera](https://cantera.org) YAML and runs them as 0-D box simulations:
the mechanism file describes species and reactions only; temperature, water
vapour, photolysis frequencies, observation constraints, dilution and wall
loss are supplied at run time by an environment object.

## Reproduce the paper

*AtmoCantera v1.0: A Flexible Atmospheric Chemical Kinetics Simulator Based on
Cantera* — Geoscientific Model Development. Citation and archive DOI: to be
added.

```bash
uv venv --python 3.11 .venv
uv pip install -r paper_v1.0/requirements.txt
bash paper_v1.0/reproduce.sh numbers      # the numbers quoted in the paper, recomputed (5 s)
bash paper_v1.0/reproduce.sh figures      # Figures 3-5 from the archived data, compared with the archived files (1–2 min)
bash paper_v1.0/reproduce.sh all          # rerun both cases and compare every file (20 min)
```

The observations of the chamber experiment are third-party data and not
part of the repository: `figures`, `all` and `sensitivity` fetch them from
their source the first time, so they need internet once
(`bash paper_v1.0/reproduce.sh input` does that step on its own). The
[README of paper_v1.0](paper_v1.0/README.md) maps every figure and number to
data and script and lists the remaining commands (`sensitivity`, `check`,
`tests`, `input`).

## Repository map

### The software described and verified in the paper

| Path | Content | Paper |
|---|---|---|
| `kpp_cantera_converter/`, `kpp_cantera_converter.py` | the converter: Aggregate → Parse (Lark grammar) → Transform (SymPy rate-law detectors) → Write (YAML) | Sect. 2.2–2.3 |
| `kpp_cantera_converter/postprocess/` | steps applied to a converted mechanism: add the chamber radical source, chamber photolysis, TUV-x-hosted photolysis; the scripts in `scripts/` chain them | Sect. 2.4 |
| `cantera_runner/cantera_sim/`, `cantera_sim.py` | the runtime: configuration, environment models, `CanteraSimulator`, CLI | Sect. 2.5 |
| `cantera_runner/custom_rates/` | extensible rate classes for laws Cantera lacks (photolysis, tunnelling, branching) | Sect. 2.3–2.4 |
| `cantera_runner/examples/small_strato/` | Chapman + NOx verification: KPP files, mechanism, configs, ensemble script | Sect. 3.2, Figure 3 |
| `cantera_runner/examples/fixcit/` | FIXCIT chamber benchmark (with an observation fetcher) and the converted MCM v3.3.1 isoprene mechanism | Sect. 3.3, Figures 4–5 |
| `cantera_runner/tests/` | regression tests of the runtime | – |
| `paper_v1.0/` | the results: simulation data, figures, source tables, figure code, `reproduce.sh` | the results |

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
python kpp_cantera_converter.py cantera_runner/examples/small_strato/small_strato.kpp -o small_strato.yaml

# run a 0-D simulation from a configuration file
python cantera_runner/cantera_sim.py --config cantera_runner/examples/small_strato/configs/full_diurnal.yaml

# the two cases of the paper
bash cantera_runner/examples/small_strato/run_all.sh            # 2 min, ends with the analytical checks
bash cantera_runner/examples/fixcit/run_all.sh                  # 20 min: Fig. 4, the peak table, the rate table of Fig. 5

pytest cantera_runner/tests                                     # 20 s, run from the repository root
```

The converter accepts `--dialect auto|mcm|geoschem|wrf` (or
`conversion.dialect` in YAML). The default detects WRF-Chem markers.
Run `bash scripts/convert_mcm.sh` to check both FIXCIT and Julia TUV-x
mechanisms from fresh MCM KPP input.

## License

MIT (LICENSE). The repository also contains material from other sources,
which keeps its own terms; it is listed in `THIRD_PARTY.md`.
