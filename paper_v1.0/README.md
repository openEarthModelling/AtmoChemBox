# AtmoCantera v1.0 — results of the GMD paper

This directory holds the simulation data, the figures and the reproduction
entry point of the paper *AtmoCantera v1.0: A Flexible Atmospheric Chemical
Kinetics Simulator Based on Cantera*. The code that produces the data is in
`kpp_cantera_converter/` and `cantera_runner/`.

```
paper_v1.0/
├── reproduce.sh          the single entry point (commands below)
├── requirements.txt      the Python environment the results were verified in, exact versions
├── data/                 archived simulation output of the figures
│   └── MANIFEST.tsv      size and SHA-256 of every archived file
├── figures/              Fig1–5.png as in the manuscript
│   ├── images/           vector versions and the single panels of Figure 3
│   └── source_data/      the numbers behind the figures
├── figures/fig_gen/      the figure code (figures/export/: Figure 3 source-data export)
└── scripts/              make_fig3.py, make_figures.sh, compare_figures.py,
                         paper_numbers.py, archive.py
```

## Quick start

```bash
# 1. environment (Cantera wheels include CVODE; nothing to compile)
uv venv --python 3.11 .venv
uv pip install -r paper_v1.0/requirements.txt

# 2. the numbers quoted in the paper, recomputed from the archived data (5 s)
bash paper_v1.0/reproduce.sh numbers

# 3. Figures 3-5 and their source tables from the archived data (1–2 min),
#    then a comparison with the archived files
bash paper_v1.0/reproduce.sh figures

# 4. everything from the inputs: both simulations, the figures, and a
#    comparison of every file with data/ (about 20 min on one core)
bash paper_v1.0/reproduce.sh all
```

| Command | What it does | Needs | Time |
|---|---|---|---|
| `reproduce.sh numbers` | prints every number quoted in the paper next to the value recomputed from `data/` | pandas, numpy | 5 s |
| `reproduce.sh check` | verifies `data/` against `data/MANIFEST.tsv` (size and SHA-256) | – | 5 s |
| `reproduce.sh tests` | regression tests of the runtime (`cantera_runner/tests`) and of the figure code | pytest; lark and sympy for the one test that runs the converter | 10 s |
| `reproduce.sh figures` | Figures 3–5 and their source tables from `data/`, into `regenerated/figures/`, then the comparison with `figures/` | matplotlib; `dot` and `rsvg-convert` for Figure 5 | 1–2 min |
| `reproduce.sh all` | reruns both cases from their inputs, redraws the figures from the rerun, compares every file with `data/` and the figures with `figures/` | Cantera | 20 min |
| `reproduce.sh sensitivity` | the two sensitivity runs quoted in Sects. 3.1 and 3.3.3, then the comparison with `data/` | Cantera | 18 min |
| `reproduce.sh input` | optional: checks the SHA-256 of the observation table of the chamber experiment, `cantera_runner/examples/fixcit/data/d789025_wide.csv`, and rebuilds it from the archive of Brune et al. (2024) if it is missing or changed | internet, only for a rebuild | 5 s |

Everything needed is in the repository. `numbers`, `check` and `tests`
need nothing else; the other commands read the observation table, which is
part of the repository.

`reproduce.sh` prints the interpreter it uses: the second argument or
`$PYTHON` if given, else the first of `python`, `.venv/bin/python` in the
repository root and `python3` that has pandas and numpy — so an environment
created as above is found without activating it. Examples:

```bash
bash paper_v1.0/reproduce.sh all /path/to/python
srun -n 1 -c 1 --mem=8G bash paper_v1.0/reproduce.sh all     # on a Slurm cluster
```

Figure 5 is drawn by Graphviz and needs two system executables, `dot` and
`rsvg-convert`: `apt-get install graphviz librsvg2-bin` on Debian or Ubuntu,
`brew install graphviz librsvg` on macOS.

Reruns never write into `data/` or `figures/`: simulation output goes to the
`output/` directories of the examples and to `regenerated/`.

## Verified environment

`requirements.txt` pins the environment in which every command above was
run on a fresh copy of the repository: Python 3.11.2, Cantera 3.2.0, numpy
2.4.6, pandas 3.1.1, scipy 1.17.1, matplotlib 3.11.2 (Linux x86_64). There
`all` reran both cases in 20 minutes and `sensitivity` its two runs in 18
minutes: 109 of the 115 archived files came out byte for byte; the other
six (the combined ensemble table, the three flux-diagnostic tables and the
two sensitivity peak tables) hold the same numbers written with other
digits. The figures drawn from the rerun have the same source tables, and
every number quoted in the paper is unchanged.

The archived data were produced in an earlier environment (Python 3.12,
numpy 2.4.0, pandas 2.3.3, scipy 1.16.3, matplotlib 3.10.8; recorded in
each `run_manifest.json`). Those six files are not byte-identical because
pandas 3 writes a float in its shortest form where pandas 2 wrote 16
digits.

The comparisons therefore compare numbers as well as bytes. Two values in a
table agree when they differ by at most 10⁻⁶ of the larger value and of the
largest value of their column. Concentrations below 2.5 × 10⁵ molec cm⁻³
(0.01 ppt) are not judged: the solver integrates with an absolute tolerance
of 10⁻¹⁵, about 2.5 × 10⁴ molec cm⁻³, so such a value is round-off of the
integrator. The same holds for the rate of progress of a reaction whose
reactant stays below that level. Run manifests must agree in their
settings; other software versions are reported. The same packages with
version ranges instead of pins, for using the runtime with other versions,
are in `cantera_runner/requirements.txt`.

## Figures

| Figure | File | Source data | Produced by |
|---|---|---|---|
| 1, 2 | `figures/Fig1.png`, `Fig2.png` | – | schematic diagrams (no script) |
| 3 a–d | `figures/Fig3.png` | `figures/source_data/fig_4_{1,2,3,4}_*_data.csv` ← `data/stratospheric/` | `figures/export/make_figures.py`, then `figures/fig_gen/fig_4_*.py` and `compose_fig4.py` (`scripts/make_fig3.py` runs the three steps) |
| 4 | `figures/Fig4.png` | `figures/source_data/Fig4_source.csv` ← `data/fixcit/output/selected_species_concentrations.csv` and the observations | `cantera_runner/examples/fixcit/src/paper_figure4.py` |
| 5 | `figures/Fig5.png` | `figures/source_data/fig_6_flux_graph_data.csv` ← `data/fixcit/output/all_reaction_rates.csv.xz` | `figures/fig_gen/fig_6_flux_graph.py` (Graphviz) |

`figures/images/` holds the single panels of Figure 3 with vector copies and
the vector versions of Figures 3–5.

The figure code keeps the numbering of the first draft in its file names:
`fig_4_1` … `fig_4_4` are the panels (a)–(d) of Figure 3 and `fig_6` is
Figure 5.

`reproduce.sh figures` ends with a comparison of the redrawn files with the
archived ones (`scripts/compare_figures.py`); its exit status follows the
source tables and the Graphviz source of Figure 5. Images are reported in
three classes: byte-identical; the same picture with other file metadata
(a PNG stores the version of the program that wrote it); a different
picture. In the environment above the source tables hold the same numbers,
Figure 5 is byte-identical, and Figures 3 and 4, which matplotlib draws,
come out as the same picture with sub-pixel rendering differences (the
manuscript PNGs were rendered with matplotlib 3.10.8): about 7 % of the
pixels of Figure 4 differ.

One file is not reproduced as it is in the manuscript: the composite
`Fig3.png`. The manuscript's PNG is about 5 % smaller in canvas than the
composite that `compose_fig4.py` writes, and no version of the script that
gives the manuscript's spacing is preserved. The script composes the same
four panels.

## Data

`data/MANIFEST.tsv` lists every file with its size and the SHA-256 of its
content. All concentrations are in molec cm⁻³, times in seconds.

### `data/stratospheric/` — Chapman + NOx verification (Sect. 3.2, Figure 3)

Output of `bash cantera_runner/examples/small_strato/run_all.sh`. The inputs
are the KPP files and the converted mechanism in `cantera_runner/examples/small_strato/`.

| Directory | Run |
|---|---|
| `chapman_constant/` | reactions R1–R4 only, constant photolysis, 14 days |
| `full_constant/` | R1–R10, constant photolysis, 14 days (steady-state Leighton check) |
| `full_diurnal/` | R1–R10, day/night cycle, 20 days (Figure 3b–d) |
| `chapman_ensemble/` | 20 runs with initial [O₃] from 10⁹ to 10¹⁴ molec cm⁻³, 30 days (Figure 3a): the combined `chapman_ensemble.csv` and the 20 `run_XX/` directories |

### `data/fixcit/` — FIXCIT chamber experiment (Sect. 3.3, Figures 4–5)

`output/` is the paper run (`bash cantera_runner/examples/fixcit/run_all.sh`):
dilution 1.2 × 10⁻⁵ s⁻¹, environment steps of 10 s, 8.56 h of experiment.

| File | Content | Size |
|---|---|---|
| `selected_species_concentrations.csv` | 39 observed and diagnostic species, every 10 s | 2.1 MB |
| `selected_reaction_rates.csv` | rates of progress and rate constants of 59 reactions, every 10 s | 7.0 MB |
| `all_species_concentrations.csv.xz` | all 616 species, every 10 s (uncompressed 35 MB) | 16 MB |
| `all_reaction_rates.csv.xz` | rates of progress and rate constants of all 1982 reactions, every 10 s (uncompressed 208 MB); input of Figure 5 | 49 MB |
| `peak_ratios.csv` | simulated and observed peaks and their ratio for nine species | – |
| `environment_variables.csv`, `run_manifest.json` | photolysis environment flags; mechanism SHA-256, solver and environment settings, software versions | – |
| `rpa/` | replayed forward fluxes of the core network (a diagnostic; not what Figure 5 shows) | – |

pandas reads the `.csv.xz` tables directly: `pd.read_csv("all_reaction_rates.csv.xz")`.

`sensitivity/kdil0/` and `sensitivity/kdil0_dt60/` hold the peak table, the
selected species and the run manifest of the two sensitivity runs (no
dilution; no dilution and 60 s steps).

`bash paper_v1.0/reproduce.sh all` reruns the simulations from their inputs
and compares every archived file with the new output (`scripts/archive.py`:
bytes first, then numbers for CSV tables, see *Verified environment*).

### Inputs

The mechanism of the chamber experiment,
`cantera_runner/examples/mcm/mcm_isoprene_ch3ono_chamber.yaml`, and its
observation table, `cantera_runner/examples/fixcit/data/d789025_wide.csv`,
are part of the repository. The table is a direct export of the model-input
archive of Brune et al. (2024) on Penn State Data Commons
(https://doi.org/10.26208/1HV3-4S20); its origin and the way to rebuild it
are described in `cantera_runner/examples/fixcit/data/README.md`.
