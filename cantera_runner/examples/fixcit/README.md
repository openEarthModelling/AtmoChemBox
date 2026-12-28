# FIXCIT chamber benchmark — MCM v3.3.1 isoprene oxidation

Reproduces the MCM v3.3.1 case of Brune et al. (2024, Fig. 2): the
moderate-NOx FIXCIT experiment of 28 January 2014, in which isoprene was
oxidized with CH3ONO photolysis as the radical source. It is the chamber
benchmark of the paper (Sect. 3.4, Figs. 5 and 6): 616 species and 1982
reactions with every rate-law family of the converter in use at once.

The mechanism is `mechanism/mcm_isoprene_ch3ono_chamber.yaml` — the MCM v3.3.1
inorganic + isoprene subset converted to Cantera YAML, one CH3ONO photolysis
reaction appended (CH3ONO is not an MCM species) and photolysis rewritten to
`external-input-photolysis`, so that the observed chamber J-values drive it. Run
`bash scripts/convert_mcm.sh` from the repository root to verify the full
KPP → CH₃ONO extension → chamber YAML chain against this file.

## Run the benchmark

From the repository root:

```bash
bash cantera_runner/examples/fixcit/run_all.sh
bash AtmoCantera_v1.0_GMD/reproduce.sh sensitivity
bash AtmoCantera_v1.0_GMD/reproduce.sh figures
```

The first command runs the chamber simulation and writes the peak table and
the net reaction rates used for Figure 6. The second runs and compares the
two no-dilution cases (10 s and 60 s). The third draws the paper figures
from the archived data. Use `reproduce.sh all` to draw them from fresh simulations.

- [`configs/paper.yaml`](configs/paper.yaml) states the paper run: the ten
  settings of the experiment at the top, the solver and output settings of
  the runtime in its `sim` section.
- [`case.py`](case.py) declares the published runs (the paper run and the two
  sensitivity runs, which differ from it in a few settings) and computes what
  follows from the observations: temperature, end time, initial conditions and
  the species to write.
- [`run.py`](run.py) selects the case, calls the simulator and writes the peak table.
- [`analysis.py`](analysis.py) computes the numerical model–observation comparison.
- [`observations.py`](observations.py) loads the two CSV inputs in [`data/`](data/).
- [`prepare_input.py`](prepare_input.py) verifies or rebuilds the observation table.
  The bundled table lets the benchmarks run offline. See [data provenance](data/README.md).

## Settings of the paper run

The published run is [`configs/paper.yaml`](configs/paper.yaml), started as
the case `paper` by `run_all.sh`. The last column names the setting and the
option of a custom run that set the same item. What the observations fix
(temperature, H2O, J-values, initial concentrations) is not in the file.

| Item | Value | Setting, option |
|---|---|---|
| Mechanism | `mechanism/mcm_isoprene_ch3ono_chamber.yaml`, 616 species, 1982 reactions | `sim.yaml_file`, `--mech` |
| Experiment | index 14, day of year 28.7493–29.1061 (8.56 h) | `experiment`, `--experiment` |
| Constraint mode | hybrid: NO, NO2, O3, H2O2, isoprene and CH3ONO reset to the observations every step; products and radicals evolve freely | `constraints`, `--constraints` |
| OH, HO2 | re-initialized to the observed interpolation at the detected event boundaries (0.60 h CH3ONO on, 1.11 h lights on, 4.11 h lights off) | `event_reset`, `--event-reset` |
| Temperature, H2O, J-values | interpolated from the observations every step; 309 photolysis reactions in 32 J-groups | `ChamberEnvironment` |
| Dilution | 1.2 × 10⁻⁵ s⁻¹ | `kdil`, `--kdil` |
| IEPOX wall loss | 1/(48 h) before, 1/(2 h) after the water addition — the pair used by the archived F0AM scripts of Brune et al. (2024) | `iepox_wall_loss`, `--iepox-wall-loss` |
| Pressure | 101325 Pa | `sim.given_pressure_value` |
| Environment step | 10 s (constraints, dilution and wall loss are applied by operator splitting) | `dt`, `--dt` |
| Solver | CVODE (Cantera `ReactorNet`), DENSE linear solver, rtol 1e-8, atol 1e-15 | `sim.linear_solver`, `sim.rtol`, `sim.atol` |

The configuration file is used as written. It is not merged with the
defaults of the runtime (`cantera_runner/cantera_sim/config.py`), because
the run manifest records these settings and the archived manifests of the
paper package have to stay comparable.

Simulated/observed peak mixing-ratio ratios of the free products are the
benchmark criterion. With the settings above this code gives

| | isoprene | O3 | NO | NO2 | MACR | MVK | HAC | IEPOX | ISOPOOH |
|---|---|---|---|---|---|---|---|---|---|
| sim/obs peak | 1.00 | 1.00 | 0.99 | 1.00 | 1.38 | 1.38 | 1.88 | 0.56 | 0.50 |

The run writes these ratios and the peak times to `peak_ratios.csv`. The
first four species are constrained, so their agreement checks the forcing
rather than the chemistry. Without dilution the ratios of HAC, IEPOX, MVK
and MACR are 2.32, 0.63, 1.44 and 1.44; the constrained species are
unaffected.

### Variants

Run `python -m cantera_runner.examples.fixcit.run --case paper` for the
published configuration. The other named cases are `no-dilution` (10 s),
`no-dilution-60s`, and `sensitivity` to run both. The two sensitivity
cases are the paper configuration with `kdil: 0` and, for the second, also
`dt: 60`; both leave the rate table out.

Omit `--case` for a custom run. It starts from `configs/paper.yaml` (or
from the file named by `--config`), and every option overrides one setting
of the file; each boolean takes `--flag` and `--no-flag`. A custom run
writes to `output/custom/`, so it cannot overwrite a published run. Use
`--help` for the available options.

```bash
python -m cantera_runner.examples.fixcit.run --kdil 0 --no-rate-table
python -m cantera_runner.examples.fixcit.run --iepox-wall-loss constant --iepox-wall-loss-rate 2.2e-4
python -m cantera_runner.examples.fixcit.run --config my-run.yaml
```

## Outputs

The paper run writes to `output/sim_ch3ono_hybrid_dil/` within this example.

| File | Content |
|---|---|
| `selected_species_concentrations.csv` | Selected species in molec cm⁻³, every 10 s |
| `peak_ratios.csv` | Model and observation peaks, their times, and their ratios |
| `all_reaction_rates.csv` | Net rates of progress and rate constants of all 1982 reactions, every 10 s (about 200 MB). Used for Figure 6 and omitted by the sensitivity presets. |
| `environment_variables.csv` | Environmental output in the runtime's common format |
| `run_manifest.json` | Mechanism hash, solver and environment settings, and software versions |

`--all-species` opts a custom run into a full species table.

## Notes on the method

- *Operator splitting.* Constraints, dilution and wall loss are applied at
  the environment steps (10 s), not inside the ODE, and the step is part of
  the published configuration: in the no-dilution sensitivity run, with a 60 s step the simulated peaks of MACR,
  MVK and HAC rise by about 45 % and those of IEPOX and ISOPOOH fall by
  40–50 %.
- *Time-step sensitivity.* Both the environment step and the output
  interval change between the no-dilution runs. The simulated NO peak is
  280.6 ppbv at 10 s and 257.4 ppbv at 60 s.
- *Event boundaries* are detected from the observations, not hard-coded: edges
  of J(NO2) crossing 30 % of its maximum within the experiment window and
  CH3ONO jumps above 100 ppbv per day (`ChamberEnvironment._detect_events`).
- *Manuscript figure 6* (the Graphviz reaction-flux network) is not drawn in
  this directory. `AtmoCantera_v1.0_GMD/scripts/fig6.py` draws it from the
  `all_reaction_rates.csv` of the run directory and needs the `dot` and
  `rsvg-convert` executables:

  ```bash
  python AtmoCantera_v1.0_GMD/scripts/fig6.py --out <out> --rates <run>/all_reaction_rates.csv
  ```

  `bash AtmoCantera_v1.0_GMD/reproduce.sh figures` draws it from the archived
  edge table, together with Figures 3 and 4; `reproduce.sh all` redraws it from
  the rate table of the new run.

  The edge weights are time means of the recorded net rates of progress over
  0–6 h, aggregated per pair of core species.
