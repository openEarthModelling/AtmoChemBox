# AtmoCantera v1.0: results of the GMD paper

This directory holds the data, the figures, and the reproduction commands of
the paper *AtmoCantera v1.0: A Flexible Atmospheric Chemical Kinetics
Simulator Based on Cantera* (Geoscientific Model Development). The code that
produces the data is in `kpp_cantera_converter/` and `cantera_runner/`.

## Reproduce the results in three commands

Run the commands from the root of the repository.

1. Create the Python environment. The Cantera wheel brings the solver, so
   nothing is compiled.

   ```bash
   uv venv --python 3.11 .venv
   uv pip install -r AtmoCantera_v1.0_GMD/requirements.txt
   ```

2. Print every number quoted in the paper next to the value recomputed from
   the archived data.

   ```bash
   bash AtmoCantera_v1.0_GMD/reproduce.sh numbers
   ```

3. Redraw Figures 3 to 6 from the archived data and compare them with the
   archive. Figure 6 needs Graphviz and librsvg, see
   [Install the tools for Figure 6](#install-the-tools-for-figure-6).

   ```bash
   bash AtmoCantera_v1.0_GMD/reproduce.sh figures
   ```

The second command takes about a second and the third about 1 min on one
core. Neither runs a simulation.

## Rerun the numerical comparison

The new Figure 4 compares the same MCM isoprene subset in KPP and AtmoCantera.
The [case instructions](../cantera_runner/examples/mcm_diurnal/README.md) describe the
fixed-condition rate corrections, raw checkpoints and timing protocol.
Use Linux, gfortran and a built KPP 3.5.0 distribution with its supporting files.

```bash
uv pip install --python .venv/bin/python -r AtmoCantera_v1.0_GMD/requirements-mcm.txt
export KPP=/path/to/KPP-3.5.0/bin/kpp
bash AtmoCantera_v1.0_GMD/reproduce.sh mcm .venv/bin/python
```

For all three cases use `all` in place of `mcm`. This also requires the figure tools.
The archived data and original wall times remain unchanged. New output goes to the
examples' ignored `output/` directories. Only the KPP comparison needs the extra
Python packages, KPP and gfortran.

`reproduce.sh` prints the interpreter it uses. It takes the interpreter from
the second argument (`bash AtmoCantera_v1.0_GMD/reproduce.sh all
.venv/bin/python`), from `$PYTHON`, or it looks for `python`,
`.venv/bin/python`, and `python3` in that order.

## Run one reproduction command

Run each command as `bash AtmoCantera_v1.0_GMD/reproduce.sh <command>`. The
times are what the commands took on one core of a shared cluster node.

| Command | What it does | Needs | Time |
|---|---|---|---|
| `numbers` | Prints every number quoted in the paper next to the value recomputed from `data/` and `source_data/`. | pandas, numpy | 1 s |
| `check` | Verifies the SHA-256 of the 107 archived files against `MANIFEST.tsv`, which also lists their size. | none | 1 s |
| `tests` | Runs the regression tests of the runtime and of the code in `scripts/`. | pytest; the packages of the converter for the two tests in `tests/` | 10 s |
| `figures` | Redraws Figures 3 to 6 and their tables from `data/` into `regenerated/`, then compares them with `source_data/` and `figures/`. | matplotlib; Graphviz and librsvg for Figure 6 | about 1 min |
| `mcm` | Builds both solvers, audits rates, runs 32 paired cases and five timing trials per solver, and compares the results. | Linux, KPP 3.5.0, gfortran, requirements-mcm.txt | machine-dependent |
| `all` | Reruns all three cases from their inputs, redraws the figures from the new output, and compares the runs with `data/` and the redraw with the archive. | requirements of `mcm` and `figures` | machine-dependent |
| `sensitivity` | Runs the two sensitivity cases quoted in Sects. 3.1 and 3.4.3 (no dilution; no dilution and 60 s steps) and compares their peak tables with `data/`. | Cantera | about 18 min |
| `input` | Verifies the SHA-256 of the observation table of the chamber experiment and rebuilds it from the archive of Brune et al. (2024) when the table is missing or changed. | internet, only for a rebuild | 1 s |

A rerun writes to `regenerated/` and to the `output/` directories of the three
examples. It never writes to `data/`, `source_data/`, or `figures/`.

## Find the data and the code behind a figure

| Path | Content |
|---|---|
| `data/` | Simulation outputs, initial conditions and run metadata for three cases. 90 files. |
| `source_data/` | The eight tables behind the figures. |
| `figures/` | Figures 3 to 6 as in the manuscript, the four panels of Figure 3, and the Graphviz source of Figure 6. 9 files. |
| `scripts/` | The code. `fig3.py`, `fig4.py` and `fig5.py` draw Figures 3, 4 and 5. `fig6_edges.py` and `fig6.py` draw Figure 6, `paper_numbers.py` prints the numbers of the text, and `archive.py` draws the four figures at once (`redraw`), holds the manifest and the comparisons, and refreshes the archive (`collect`). |
| `reproduce.sh` | The entry point. |
| `MANIFEST.tsv` | The size and the SHA-256 of every archived file. |
| `requirements.txt` | Base environment. The full numerical rerun adds `requirements-mcm.txt`. |

| Figure | Shows | Table in `source_data/` | Comes from | Drawn by |
|---|---|---|---|---|
| 3a | 20 Chapman runs that converge to the analytical steady state of O3 | `fig3a_chapman_steady_state.csv` | `data/stratospheric/chapman_ensemble/` | `scripts/fig3.py` |
| 3b | NO/NO2 against the Leighton relation over 20 days | `fig3b_leighton_ratio.csv` | `data/stratospheric/full_diurnal/` | `scripts/fig3.py` |
| 3c | Diurnal O3 over 20 days | `fig3c_o3_diurnal.csv` | `data/stratospheric/full_diurnal/` | `scripts/fig3.py` |
| 3d | Diurnal NO and NO2 over 20 days | `fig3d_nox_diurnal.csv` | `data/stratospheric/full_diurnal/` | `scripts/fig3.py` |
| 4a | 32 sets of initial conditions including CO | `fig4_initial_conditions.csv` | `data/mcm_diurnal/ensemble/initial_conditions.csv` | `scripts/fig4.py` |
| 4b–i | 1024 paired concentrations at four first-day hours | `fig4_concentration_pairs.csv` | `data/mcm_diurnal/ensemble/lhs-*/` | `scripts/fig4.py` |
| none | First-day timing medians in Sect. 4.1 | none | `data/mcm_diurnal/timing/*/checkpoints.csv` | `scripts/paper_numbers.py` |
| 5 | The FIXCIT chamber experiment, model and observations | `fig5_mcm_vs_fixcit.csv` | `data/fixcit/output/` and the observation table | `scripts/fig5.py` |
| 6 | The isoprene reaction-flux network from 0 to 6 h | `fig6_flux_edges.csv` | the rate table of a run, `all_reaction_rates.csv` (200 MB, not archived) | `scripts/fig6_edges.py`, `scripts/fig6.py` |
| none | Sensitivity of the peak ratios to dilution and to the time step | none | `data/fixcit/sensitivity/` | `analysis.py` of `cantera_runner/examples/fixcit/` |

`figures/Fig3.png` is the composite of the four panels as printed in the
manuscript. No script redraws that composite. `reproduce.sh` redraws the four
panels (`figures/Fig3a_chapman_steady_state.png` to
`figures/Fig3d_nox_diurnal.png`) and compares them.

## Read the output of a comparison

Three commands compare files with the archive.

- `check` compares bytes. It lists each archived file whose SHA-256 differs
  from `MANIFEST.tsv` and ends with `107 files checked: all OK`.
- `all` compares the new simulation output with `data/`, file by file, and
  then the redraw with the archive.
- `figures` compares the redraw with `source_data/` and `figures/`.

For a table, the comparison reads the bytes first. Two tables with different
bytes agree when every number differs by at most 10⁻⁶ of the largest value of
its column. The verdict is then `same numbers`. For concentrations, the
comparison adds an absolute tolerance of 2.5 × 10⁵ molec cm⁻³ (0.01 ppt) and
does not judge a column whose largest value stays below it, because the
solver integrates with an absolute tolerance of 10⁻¹⁵ and such values are
round-off. Two run manifests must agree in their settings. The command
reports other software versions. For a PNG whose bytes differ, the
command compares the pixels and reports the result. An image never changes the
exit status, because a PNG stores the version of the program that wrote it.

The archived images of Figures 3–5 are the files used in the manuscript.
Fonts and Matplotlib versions can change the rendered pixels. In Figure 5,
simulated O₃, NO and NO₂ are smoothed twice with centred 10 min windows
within each light or dark interval. The table and peak statistics use
unsmoothed values. Figure 6 uses the archived edge table when the full rate
table is unavailable. Only a new chamber run can regenerate that edge table.

The MCM check requires all 64 concentration records and the initial-condition
table. It checks the time grid, tolerances and physical settings, and reports
the first-day median for each solver from five complete runs. Wall times depend
on the machine. They are never used as regression thresholds.

The exit status is 1 when a table or the Graphviz source of Figure 6 differs
from the archived file or is missing, and after `all` also when an archived
table was not redrawn.

## Know what a command needs from the rest of the repository

| Command | Reads or runs outside this directory |
|---|---|
| `numbers` | The Chapman and Leighton relations and their error statistics in `cantera_runner/examples/small_strato/analysis.py`. The diurnal case supplies `report.py` for pairing concentrations and reading timed checkpoints. |
| `check` | Nothing. |
| `tests` | `cantera_runner/tests/`, `cantera_runner/cantera_sim/`, `cantera_runner/custom_rates/`, `tests/test_ch3ono_extension.py`, `tests/test_postprocess_compare.py`, and `pytest.ini` in the root of the repository. |
| `figures` | `cantera_runner/cantera_sim/` for the names of the files, `cantera_runner/examples/small_strato/` (`case.py`, `analysis.py`), for Figure 4 `cantera_runner/examples/mcm_diurnal/`, and for Figure 5 `cantera_runner/examples/fixcit/`: `case.py`, `analysis.py`, `observations.py`, `data/d789025_wide.csv`, and `data/experiment_metadata.csv`. |
| `mcm` | `cantera_runner/examples/mcm_diurnal/`, `cantera_runner/custom_rates/`, the converter and `origin_mechanisms/mcm_v3.3.1/`. |
| `all` | Everything in `mcm`, plus `cantera_runner/examples/small_strato/` in full: `run_all.sh`, `run.py`, `case.py`, `analysis.py`, the configurations in `configs/`, and `mechanism/small_strato.yaml`. `cantera_runner/examples/fixcit/` in full: `run_all.sh`, `run.py`, `case.py`, `analysis.py`, `observations.py`, `configs/paper.yaml`, `mechanism/mcm_isoprene_ch3ono_chamber.yaml`, and the two tables in `data/`. Both use the runtime `cantera_runner/cantera_sim/` and `cantera_runner/custom_rates/`. |
| `sensitivity` | The FIXCIT files named under `all`, started with the case `sensitivity` of `run.py`, and the same runtime. |
| `input` | `cantera_runner/examples/fixcit/prepare_input.py` and the bundled observation table. |

`julia_runner/`, `kpp_reference_box/`,
`webapp/`, `tools/`, and `docs/` belong to follow-up work. No code outside
this directory imports the code in it.

## Install the tools for Figure 6

`scripts/fig6.py` draws the network with Graphviz and needs two executables on
`PATH`, `dot` and `rsvg-convert`.

- On Debian or Ubuntu, run `sudo apt-get install graphviz librsvg2-bin`.
- On macOS, run `brew install graphviz librsvg`.

`reproduce.sh figures` and `reproduce.sh all` stop before any work when one of
the two is missing.

## Know where the archive comes from

- The diurnal archive retains the original solver checkpoint CSVs, sampled
  inputs and portable metadata. Its source tables are rebuilt by `fig4.py`
  from those files. Keep new timing measurements separate from the published
  results. The original Zenodo release predates this comparison.
- `python scripts/archive.py collect` refreshes the Chapman and FIXCIT outputs
  and associated redrawn tables from this directory. It preserves the MCM
  archive, both Figure 4 tables and the manuscript images for Figures 3–5.
  Run `python scripts/archive.py manifest` after reviewing any deliberate
  archive changes. Normal reproduction commands never update the manifest.
- The observation table `cantera_runner/examples/fixcit/data/d789025_wide.csv`
  is a direct export of the model-input archive of Brune et al. (2024) on Penn
  State Data Commons (https://doi.org/10.26208/1HV3-4S20).
  `cantera_runner/examples/fixcit/data/README.md` describes its origin and how
  `reproduce.sh input` rebuilds it.
