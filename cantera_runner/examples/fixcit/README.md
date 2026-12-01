# FIXCIT chamber benchmark — MCM v3.3.1 isoprene oxidation

Reproduces the MCM v3.3.1 case of Brune et al. (2024, Fig. 2): the
moderate-NOx FIXCIT experiment of 28 January 2014, in which isoprene was
oxidized with CH3ONO photolysis as the radical source. It is the second
benchmark of the paper (Sect. 3.3, Figs. 4 and 5): 616 species and 1982
reactions with every rate-law family of the converter in use at once.

The mechanism is `mcm_isoprene_ch3ono_chamber.yaml` — the MCM v3.3.1
inorganic + isoprene subset converted to Cantera YAML, one CH3ONO photolysis
reaction appended (CH3ONO is not an MCM species) and photolysis rewritten to
`external-input-photolysis`, so that the observed chamber J-values drive it. Run
`bash scripts/convert_mcm.sh` from the repository root to verify the full
KPP → CH₃ONO extension → chamber YAML chain against this file.

## Layout

```
fixcit/
├── data/                     inputs (see data/README.md)
│   ├── fetch_input.sh             verifies the table below; rebuilds it from the archive of Brune et al. (2024)
│   ├── d789025_wide.csv          observations + chamber conditions (input table; origin in data/README.md)
│   ├── reference/                experiment bounds, J-value and species mappings
│   └── brune2024/                download target for the archive of Brune et al. (2024)
├── src/                      the pipeline used in the paper
│   ├── mat_loader.py             .mat file -> DataFrames
│   ├── data_extractor.py         .mat -> data/d789025_wide.csv; loaders
│   ├── fixcit_simulate.py        chamber simulation
│   ├── peak_ratios.py            sim/obs peak table (Sect. 3.3.3)
│   ├── reaction_flux_graph.py    replayed forward fluxes of the core network (diagnostic)
│   ├── paper_figure4.py          manuscript figure 4
│   └── plot_simulation.py        quick-look J-value and species plots
├── sensitivity/              local exploratory HO2-budget / isomerization study
├── results/                  local results from earlier runs
└── output/                   simulation output (not committed)
```

## Run

Generate the local input table with `bash cantera_runner/examples/fixcit/data/fetch_input.sh`. See `data/README.md` for its provenance.

```bash
bash cantera_runner/examples/fixcit/run_all.sh          # from the repository root
```

or step by step, from `cantera_runner/examples/fixcit/src`:

```bash
python fixcit_simulate.py --kdil 1.2e-5 --save-all-species --output-dir ../output/sim_ch3ono_hybrid_dil      # ~20 min on one core
python peak_ratios.py ../output/sim_ch3ono_hybrid_dil    # sim/obs peak table
python reaction_flux_graph.py --results-dir ../output/sim_ch3ono_hybrid_dil --replay
python plot_simulation.py ../output/sim_ch3ono_hybrid_dil
python paper_figure4.py ../output/sim_ch3ono_hybrid_dil  # manuscript figure 4
```

Each run directory holds `run_manifest.json` with the mechanism (path, SHA-256,
size), the solver settings, the environment settings and the software
versions it was produced with.

## Settings of the paper run

| Item | Value | Where |
|---|---|---|
| Mechanism | `mcm_isoprene_ch3ono_chamber.yaml`, 616 species, 1982 reactions | `--mech ch3ono` (default) |
| Experiment | index 14, day of year 28.7493–29.1061 (8.56 h) | `--experiment 14` |
| Constraint mode | hybrid: NO, NO2, O3, H2O2, isoprene and CH3ONO reset to the observations every step; products and radicals evolve freely | `--mode hybrid` |
| OH, HO2 | re-initialized to the observed interpolation at the detected event boundaries (0.60 h CH3ONO on, 1.11 h lights on, 4.11 h lights off) | default |
| Temperature, H2O, J-values | interpolated from the observations every step; 309 photolysis reactions in 32 J-groups | `ChamberEnvironment` |
| Dilution | 1.2 × 10⁻⁵ s⁻¹ | `--kdil 1.2e-5` |
| IEPOX wall loss | 1/(48 h) before, 1/(2 h) after the water addition — the pair used by the archived F0AM scripts of Brune et al. (2024) | `--iepox-wall-loss brune2024` |
| Pressure | 101325 Pa | fixed in `fixcit_simulate.py` |
| Environment step | 10 s (constraints, dilution and wall loss are applied by operator splitting) | fixed in `fixcit_simulate.py` |
| Solver | CVODE (Cantera `ReactorNet`), DENSE linear solver, rtol 1e-8, atol 1e-15 | fixed in `fixcit_simulate.py` |

Simulated/observed peak mixing-ratio ratios of the free products are the
benchmark criterion. With the settings above this code gives

| | isoprene | O3 | NO | NO2 | MACR | MVK | HAC | IEPOX | ISOPOOH |
|---|---|---|---|---|---|---|---|---|---|
| sim/obs peak | 1.00 | 1.00 | 0.99 | 1.00 | 1.38 | 1.38 | 1.88 | 0.56 | 0.50 |

(`peak_ratios.py` prints them for a run directory, with the peak times). The
first four species are constrained, so their agreement checks the forcing
rather than the chemistry. Without dilution (`--kdil 0`) the ratios of HAC,
IEPOX, MVK and MACR are 2.32, 0.63, 1.44 and 1.44; the constrained species
are unaffected.

### Variants

```bash
python fixcit_simulate.py --kdil 0                            # no-dilution sensitivity
python fixcit_simulate.py --iepox-wall-loss constant --iepox-wall-loss-rate 2.2e-4
python fixcit_simulate.py --mode per_step                     # every observed species constrained
python fixcit_simulate.py --no-event-reset                    # no OH/HO2 re-initialization
```

## Outputs (`output/<run name>/`)

| File | Content |
|---|---|
| `selected_species_concentrations.csv` | 39 observed and diagnostic species, molec cm⁻³, every 10 s |
| `selected_reaction_rates.csv` | rates of progress and rate constants of 59 monitored reactions |
| `all_reaction_rates.csv` | rates of progress and rate constants of all 1982 reactions, every 10 s (about 200 MB) |
| `all_species_concentrations.csv` | all 616 species (`--save-all-species`; input of the flux analysis) |
| `environment_variables.csv` | `zenith`, `sun` (both unused by the chamber environment; written for a common format) |
| `run_manifest.json` | provenance of the run |
| `Fig4.png` | manuscript figure 4 (time series) |
| `Fig4_source.csv` | model and observed mixing ratios plotted in figure 4 |
| `rpa/avg_rop.csv`, `rpa/{core,extended}/` | reaction-flux analysis: time-averaged forward rates, `edge_list.csv`, `top_edges.txt`, `flux_graph.dot` (+ `.svg`/`.png` if Graphviz is installed) |

## Notes on the method

- *Operator splitting.* Constraints, dilution and wall loss are applied at
  the environment steps (10 s), not inside the ODE, and the step is part of
  the published configuration: in the no-dilution sensitivity run, with a 60 s step the simulated peaks of MACR,
  MVK and HAC rise by about 45 % and those of IEPOX and ISOPOOH fall by
  40–50 %.
- *Output interval.* Peaks of short-lived features depend on the sampling:
  the simulated NO peak of the paper run is 280.5 ppbv at a 10 s output
  interval; sampled at 60 s, the same trajectory gives 257.4 ppbv (checked on
  the no-dilution run).
- *Event boundaries* are detected from the observations, not hard-coded: edges
  of J(NO2) crossing 30 % of its maximum within the experiment window and
  CH3ONO jumps above 100 ppbv per day (`ChamberEnvironment._detect_events`).
- *Manuscript figure 5* (the Graphviz reaction-flux network) is not drawn in
  this directory. It is produced by `AtmoCantera_v1.0_GMD/figures/fig_gen/fig_6_flux_graph.py`,
  which reads `all_reaction_rates.csv`, `rpa/avg_rop.csv` and
  `all_species_concentrations.csv` of the run directory and needs the `dot`
  and `rsvg-convert` executables:

  ```bash
  python AtmoCantera_v1.0_GMD/figures/fig_gen/fig_6_flux_graph.py \
      --rates-csv           <run>/all_reaction_rates.csv \
      --avg-rop-csv         <run>/rpa/avg_rop.csv \
      --concentrations-csv  <run>/all_species_concentrations.csv \
      --source-csv <out>/fig_6_flux_graph_data.csv \
      --out-dir <out> --stem Fig5
  ```

  `bash AtmoCantera_v1.0_GMD/reproduce.sh figures` does this together with Figures 3
  and 4, from the archived data under `AtmoCantera_v1.0_GMD/data/` (the archived
  tables are `.csv.xz`; pandas reads them directly).

  Edge weights there are time means of the recorded net rates of progress
  over 0–6 h, aggregated per pair of core species.
- *Replayed flux diagnostic.* `reaction_flux_graph.py` is a different,
  Graphviz-free diagnostic: it re-evaluates the mechanism at every saved
  composition (fixed 298.15 K, 101325 Pa, no photolysis) and averages the
  forward rates of progress over the experiment; it covers the thermal
  reactions between the species of the core node set. Its `edge_list.csv` is
  not what figure 5 shows.
