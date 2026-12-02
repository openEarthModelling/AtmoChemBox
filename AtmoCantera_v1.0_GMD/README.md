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

3. Redraw Figures 3 to 5 from the archived data and compare them with the
   archive. Figure 5 needs Graphviz and librsvg, see
   [Install the tools for Figure 5](#install-the-tools-for-figure-5).

   ```bash
   bash AtmoCantera_v1.0_GMD/reproduce.sh figures
   ```

The second command takes about a second and the third about 1 min on one
core. Neither runs a simulation.

To reproduce everything from the inputs, run
`bash AtmoCantera_v1.0_GMD/reproduce.sh all`. It reruns the two cases of the
paper (about 20 min on one core), redraws the figures from the new output,
and compares every file with the archive.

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
| `check` | Verifies the SHA-256 of the 27 archived files against `MANIFEST.tsv`, which also lists their size. | none | 1 s |
| `tests` | Runs the regression tests of the runtime and of the code in `scripts/`. | pytest; the packages of the converter for the two tests in `tests/` | 10 s |
| `figures` | Redraws Figures 3 to 5 and their tables from `data/` into `regenerated/`, then compares them with `source_data/` and `figures/`. | matplotlib; Graphviz and librsvg for Figure 5 | about 1 min |
| `all` | Reruns both cases from their inputs, redraws the figures from the new output, and compares the runs with `data/` and the redraw with the archive. | Cantera, and the tools of `figures` | about 20 min |
| `sensitivity` | Runs the two sensitivity cases quoted in Sects. 3.1 and 3.3.3 (no dilution; no dilution and 60 s steps) and compares their peak tables with `data/`. | Cantera | about 18 min |
| `input` | Verifies the SHA-256 of the observation table of the chamber experiment and rebuilds it from the archive of Brune et al. (2024) when the table is missing or changed. | internet, only for a rebuild | 1 s |

A rerun writes to `regenerated/` and to the `output/` directories of the two
examples. It never writes to `data/`, `source_data/`, or `figures/`.

## Find the data and the code behind a figure

| Path | Content |
|---|---|
| `data/` | The simulation output of the two cases, as the runs wrote it. 13 files. |
| `source_data/` | The table each figure plots. 6 files. |
| `figures/` | Figures 3 to 5 as in the manuscript, the four panels of Figure 3, and the Graphviz source of Figure 5. 8 files. |
| `scripts/` | The code. `fig3.py` and `fig4.py` draw Figures 3 and 4. `fig5_edges.py` and `fig5.py` draw Figure 5, `paper_numbers.py` prints the numbers of the text, and `archive.py` draws the three figures at once (`redraw`), holds the manifest and the comparisons, and refreshes the archive (`collect`). |
| `reproduce.sh` | The entry point. |
| `MANIFEST.tsv` | The size and the SHA-256 of every archived file. |
| `requirements.txt` | The Python environment in which every command was run, with exact versions. |

| Figure | Shows | Table in `source_data/` | Comes from | Drawn by |
|---|---|---|---|---|
| 3a | 20 Chapman runs that converge to the analytical steady state of O3 | `fig3a_chapman_steady_state.csv` | `data/stratospheric/chapman_ensemble/` | `scripts/fig3.py` |
| 3b | NO/NO2 against the Leighton relation over 20 days | `fig3b_leighton_ratio.csv` | `data/stratospheric/full_diurnal/` | `scripts/fig3.py` |
| 3c | Diurnal O3 over 20 days | `fig3c_o3_diurnal.csv` | `data/stratospheric/full_diurnal/` | `scripts/fig3.py` |
| 3d | Diurnal NO and NO2 over 20 days | `fig3d_nox_diurnal.csv` | `data/stratospheric/full_diurnal/` | `scripts/fig3.py` |
| 4 | The FIXCIT chamber experiment, model and observations | `fig4_mcm_vs_fixcit.csv` | `data/fixcit/output/` and the observation table | `scripts/fig4.py` |
| 5 | The isoprene reaction-flux network from 0 to 6 h | `fig5_flux_edges.csv` | the rate table of a run, `all_reaction_rates.csv` (200 MB, not archived) | `scripts/fig5_edges.py`, `scripts/fig5.py` |
| none | Sensitivity of the peak ratios to dilution and to the time step | none | `data/fixcit/sensitivity/` | `analysis.py` of `cantera_runner/examples/fixcit/` |

`figures/Fig3.png` is the composite of the four panels as printed in the
manuscript. No script redraws that composite. `reproduce.sh` redraws the four
panels (`figures/Fig3a_chapman_steady_state.png` to
`figures/Fig3d_nox_diurnal.png`) and compares them.

## Read the output of a comparison

Three commands compare files with the archive.

- `check` compares bytes. It lists each archived file whose SHA-256 differs
  from `MANIFEST.tsv` and ends with `27 files checked: all OK`.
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

In the environment of `requirements.txt`, `reproduce.sh figures` ends with
this line:

```
tables and figures: 11 of 14 byte-identical, 0 more with the same numbers, 0 more with the same picture, 1 different, 2 not redrawn
```

Three archived files are not byte-identical, for known reasons.

- `figures/Fig4.png` is the file of the manuscript, which was rendered with
  matplotlib 3.10.8. 7.3 % of its pixels differ from the redrawn figure in
  `regenerated/figures/Fig4.png`.
- `figures/Fig3.png` is the composite of the manuscript.
- `source_data/fig5_flux_edges.csv` needs the rate table of a run.
  `reproduce.sh all` redraws it from the new run and compares it.

The exit status is 1 when a table or the Graphviz source of Figure 5 differs
from the archived file or is missing, and after `all` also when an archived
table was not redrawn.

## Know what a command needs from the rest of the repository

| Command | Reads or runs outside this directory |
|---|---|
| `numbers` | The Chapman and Leighton relations and their error statistics in `cantera_runner/examples/small_strato/analysis.py`. The names of the runs and of their files come from `case.py` of the two examples. |
| `check` | Nothing. |
| `tests` | `cantera_runner/tests/`, `cantera_runner/cantera_sim/`, `cantera_runner/custom_rates/`, `tests/test_ch3ono_extension.py`, `tests/test_postprocess_compare.py`, and `pytest.ini` in the root of the repository. |
| `figures` | `cantera_runner/cantera_sim/` for the names of the files, `cantera_runner/examples/small_strato/` (`case.py`, `analysis.py`), and for Figure 4 `cantera_runner/examples/fixcit/`: `case.py`, `analysis.py`, `observations.py`, `data/d789025_wide.csv`, and `data/experiment_metadata.csv`. |
| `all` | `cantera_runner/examples/small_strato/` in full: `run_all.sh`, `run.py`, `case.py`, `analysis.py`, the configurations in `configs/`, and `mechanism/small_strato.yaml`. `cantera_runner/examples/fixcit/` in full: `run_all.sh`, `run.py`, `case.py`, `analysis.py`, `observations.py`, `configs/paper.yaml`, `mechanism/mcm_isoprene_ch3ono_chamber.yaml`, and the two tables in `data/`. Both use the runtime `cantera_runner/cantera_sim/` and `cantera_runner/custom_rates/`. |
| `sensitivity` | The FIXCIT files named under `all`, started with the case `sensitivity` of `run.py`, and the same runtime. |
| `input` | `cantera_runner/examples/fixcit/prepare_input.py` and the bundled observation table. |

Nothing else in the repository is needed. `julia_runner/`, `kpp_reference_box/`,
`webapp/`, `tools/`, and `docs/` belong to follow-up work. No code outside
this directory imports the code in it.

## Install the tools for Figure 5

`scripts/fig5.py` draws the network with Graphviz and needs two executables on
`PATH`, `dot` and `rsvg-convert`.

- On Debian or Ubuntu, run `sudo apt-get install graphviz librsvg2-bin`.
- On macOS, run `brew install graphviz librsvg`.

`reproduce.sh figures` and `reproduce.sh all` stop before any work when one of
the two is missing.

## Know where the archive comes from

- `data/`, `source_data/` and `figures/` are what
  `python scripts/archive.py collect` puts there, run from this directory
  after the simulations and a redraw (`python scripts/archive.py redraw`).
  It copies the simulation output into `data/` and takes from `regenerated/`
  the tables and figures the archive already holds. It never replaces
  `figures/Fig3.png` and `figures/Fig4.png`, the files of the manuscript, and
  never adds a file the archive does not hold. Then it rewrites `MANIFEST.tsv`.
- The observation table `cantera_runner/examples/fixcit/data/d789025_wide.csv`
  is a direct export of the model-input archive of Brune et al. (2024) on Penn
  State Data Commons (https://doi.org/10.26208/1HV3-4S20).
  `cantera_runner/examples/fixcit/data/README.md` describes its origin and how
  `reproduce.sh input` rebuilds it.
